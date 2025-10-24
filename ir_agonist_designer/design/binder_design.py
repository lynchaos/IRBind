"""
Binder design using ProteinMPNN for de novo protein design.
"""

import os
import logging
from dataclasses import dataclass, field
from typing import List, Optional, Dict, Tuple
import warnings
import numpy as np
from Bio import PDB
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

try:
    import torch
    TORCH_AVAILABLE = True
except ImportError:
    TORCH_AVAILABLE = False

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


@dataclass
class TargetDomain:
    """Insulin receptor domain target."""
    name: str
    pdb_id: str
    chain: str
    residue_range: Tuple[int, int]
    structure: Optional[PDB.Structure.Structure] = None
    coordinates: Optional[np.ndarray] = None
    mutations: List[str] = field(default_factory=list)
    description: str = ""
    
    def load_structure(self, pdb_dir: str) -> None:
        """Load structure from PDB file."""
        domain_pdb = os.path.join(pdb_dir, f"{self.name}_{self.pdb_id}.pdb")
        if os.path.exists(domain_pdb):
            pdb_file = domain_pdb
        else:
            pdb_file = os.path.join(pdb_dir, f"{self.pdb_id}.pdb")
        
        parser = PDB.PDBParser(QUIET=True)
        self.structure = parser.get_structure(self.pdb_id, pdb_file)
        self._extract_coordinates()
        logger.info(f"Loaded structure for {self.name}")
    
    def _extract_coordinates(self) -> None:
        """Extract coordinates for backbone atoms."""
        coords = []
        for model in self.structure:
            for chain in model:
                if chain.id != self.chain:
                    continue
                for residue in chain:
                    res_id = residue.id[1]
                    if self.residue_range[0] <= res_id <= self.residue_range[1]:
                        for atom_name in ['N', 'CA', 'C', 'O']:
                            if atom_name in residue:
                                coords.append(residue[atom_name].coord)
        self.coordinates = np.array(coords) if coords else None


@dataclass
class DesignedBinder:
    """Protein binder designed using ProteinMPNN."""
    sequence: str
    target_domain: str
    score: float
    metadata: Dict = field(default_factory=dict)
    binding_affinity: Optional[float] = None
    stability_score: Optional[float] = None
    
    @property
    def length(self) -> int:
        return len(self.sequence)


class BinderDesigner:
    """Design binders using ProteinMPNN."""
    
    def __init__(self, config: Dict):
        """Initialize with ProteinMPNN."""
        self.config = config
        self.designer = None
        self._initialize_designer()
        logger.info("BinderDesigner initialized")
    
    def _initialize_designer(self):
        """Initialize ProteinMPNN designer."""
        from .proteinmpnn_designer import initialize_designer
        
        try:
            self.designer = initialize_designer(self.config)
        except Exception as e:
            logger.error(f"Failed to initialize ProteinMPNN: {e}")
            raise RuntimeError(f"Cannot initialize ProteinMPNN: {e}")
    
    def design_binders(
        self, 
        target: TargetDomain, 
        num_sequences: int = 100,
        temperature: float = 0.1, 
        max_length: int = 200,
        min_length: int = 50
    ) -> List[DesignedBinder]:
        """Generate binders using ProteinMPNN."""
        logger.info(f"Designing {num_sequences} binders for {target.name}")
        
        pdb_dir = self.config.get('paths', {}).get('structures_dir', './data/structures')
        target_pdb = os.path.join(pdb_dir, f"{target.name}_{target.pdb_id}.pdb")
        
        if not os.path.exists(target_pdb):
            target_pdb = os.path.join(pdb_dir, f"{target.pdb_id}.pdb")
        
        if not os.path.exists(target_pdb):
            raise FileNotFoundError(f"PDB file not found: {target_pdb}")
        
        sequences_with_scores = self.designer.design_sequences_for_target(
            pdb_path=target_pdb,
            chain_id=target.chain,
            num_sequences=num_sequences,
            temperature=temperature,
            omit_AAs='X'
        )
        
        binders = []
        for i, (sequence, mpnn_score) in enumerate(sequences_with_scores):
            if min_length <= len(sequence) <= max_length:
                binders.append(DesignedBinder(
                    sequence=sequence,
                    target_domain=target.name,
                    score=mpnn_score,
                    metadata={'design_id': i, 'temperature': temperature}
                ))
        
        logger.info(f"Generated {len(binders)} binders")
        return binders
    
    def filter_binders(
        self,
        binders: List[DesignedBinder],
        min_score: float = -10.0,
        top_n: Optional[int] = None
    ) -> List[DesignedBinder]:
        """Filter binders by score."""
        filtered = [b for b in binders if b.score <= min_score]
        filtered.sort(key=lambda b: b.score)
        
        if top_n is not None:
            filtered = filtered[:top_n]
        
        logger.info(f"Filtered {len(binders)} -> {len(filtered)} binders")
        return filtered
    
    def save_designs(self, binders: List[DesignedBinder], output_dir: str) -> None:
        """Save binders to FASTA file and metadata."""
        os.makedirs(output_dir, exist_ok=True)
        
        fasta_path = os.path.join(output_dir, 'designed_binders.fasta')
        save_binders_to_fasta(binders, fasta_path)
        
        import json
        metadata_path = os.path.join(output_dir, 'metadata.json')
        metadata = {
            'num_binders': len(binders),
            'target_domain': binders[0].target_domain if binders else 'unknown',
            'binders': [
                {
                    'id': i,
                    'sequence': b.sequence,
                    'length': b.length,
                    'score': b.score,
                    'metadata': b.metadata
                }
                for i, b in enumerate(binders)
            ]
        }
        
        with open(metadata_path, 'w') as f:
            json.dump(metadata, f, indent=2)
        
        logger.info(f"Saved {len(binders)} binders to {output_dir}")


def load_target_domains(config: Dict) -> List[TargetDomain]:
    """Load IR domains from config."""
    domains = []
    for name, info in config.get('ir_domains', {}).items():
        target = TargetDomain(
            name=name,
            pdb_id=info['pdb_id'],
            chain=info['chain'],
            residue_range=tuple(info['residue_range'])
        )
        try:
            structures_dir = config.get('paths', {}).get('structures_dir', './data/structures')
            target.load_structure(structures_dir)
            domains.append(target)
        except Exception as e:
            logger.warning(f"Failed to load {name}: {e}")
    return domains


def save_binders_to_fasta(binders: List[DesignedBinder], output_path: str) -> None:
    """Save binders to FASTA file."""
    from Bio import SeqIO
    records = [
        SeqRecord(
            Seq(b.sequence),
            id=f"binder_{i}",
            description=f"target={b.target_domain} score={b.score:.2f}"
        )
        for i, b in enumerate(binders)
    ]
    SeqIO.write(records, output_path, "fasta")
    logger.info(f"Saved {len(binders)} sequences to {output_path}")


def assess_solubility(sequence: str) -> float:
    """Estimate solubility based on amino acid composition."""
    if not sequence:
        return 0.0
    
    hydrophobic = sum(sequence.count(aa) for aa in 'VILMFWP')
    charged = sum(sequence.count(aa) for aa in 'DEKR')
    
    total = len(sequence)
    hydrophobic_ratio = hydrophobic / total
    charged_ratio = charged / total
    
    score = 0.0
    if 0.3 <= hydrophobic_ratio <= 0.5:
        score += 0.5
    if charged_ratio > 0.15:
        score += 0.5
    
    return min(score, 1.0)
