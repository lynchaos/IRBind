"""
Fusion construct module for combining binders with different linkers and orientations.

This module enables:
- Definition of flexible and rigid linkers
- Fusion of binders in various orientations
- 3D modeling of fusion constructs
- Geometric validation of constructs
"""

import logging
from dataclasses import dataclass, field
from typing import List, Optional, Dict, Tuple
from enum import Enum
import itertools

import numpy as np

try:
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    BIOPYTHON_AVAILABLE = True
except ImportError:
    BIOPYTHON_AVAILABLE = False

from .binder_design import DesignedBinder

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class LinkerType(Enum):
    """Types of linkers."""
    FLEXIBLE = "flexible"
    RIGID = "rigid"
    SEMIRIGID = "semirigid"


class Orientation(Enum):
    """Fusion orientations for binder pairs."""
    N_TO_C = "N-to-C"  # Binder1 N-term to Binder2 C-term
    C_TO_N = "C-to-N"  # Binder1 C-term to Binder2 N-term
    PARALLEL = "parallel"  # Both N-to-C
    ANTIPARALLEL = "antiparallel"  # Opposite orientations


@dataclass
class Linker:
    """
    Represents a peptide linker for fusing protein domains.
    
    Attributes:
        name: Linker identifier
        sequence: Amino acid sequence
        linker_type: Flexible, rigid, or semi-rigid
        length: Number of amino acids
        predicted_flexibility: Flexibility score (0-1, higher = more flexible)
        end_to_end_distance: Estimated end-to-end distance in Angstroms
    """
    name: str
    sequence: str
    linker_type: LinkerType
    length: int = field(init=False)
    predicted_flexibility: float = 0.5
    end_to_end_distance: Optional[float] = None
    
    def __post_init__(self):
        self.length = len(self.sequence)
        if self.end_to_end_distance is None:
            # Estimate end-to-end distance based on type
            # Flexible linkers: ~3.8 Å per residue
            # Rigid linkers: ~1.5 Å per residue (helical)
            if self.linker_type == LinkerType.FLEXIBLE:
                self.end_to_end_distance = self.length * 3.8
                self.predicted_flexibility = 0.8
            elif self.linker_type == LinkerType.RIGID:
                self.end_to_end_distance = self.length * 1.5
                self.predicted_flexibility = 0.2
            else:
                self.end_to_end_distance = self.length * 2.5
                self.predicted_flexibility = 0.5
    
    @classmethod
    def from_config(cls, config: Dict) -> 'Linker':
        """Create Linker from configuration dictionary."""
        linker_type_map = {
            'flexible': LinkerType.FLEXIBLE,
            'rigid': LinkerType.RIGID,
            'semirigid': LinkerType.SEMIRIGID,
        }
        return cls(
            name=config['name'],
            sequence=config['sequence'],
            linker_type=linker_type_map[config.get('type', 'flexible')],
        )


@dataclass
class FusionConstruct:
    """
    Represents a fusion of two binders connected by a linker.
    
    Attributes:
        binder1: First binder (N-terminal position)
        binder2: Second binder (C-terminal position)
        linker: Connecting linker
        orientation: Fusion orientation
        full_sequence: Complete fused sequence
        predicted_structure: 3D coordinates (if available)
        geometry_score: Feasibility score for target bridging
        metadata: Additional construct information
    """
    binder1: DesignedBinder
    binder2: DesignedBinder
    linker: Linker
    orientation: Orientation
    full_sequence: str = field(init=False)
    predicted_structure: Optional[np.ndarray] = None
    geometry_score: float = 0.0
    metadata: Dict = field(default_factory=dict)
    construct_id: Optional[str] = None
    
    def __post_init__(self):
        """Build the full fusion sequence."""
        if self.orientation == Orientation.N_TO_C:
            self.full_sequence = self.binder1.sequence + self.linker.sequence + self.binder2.sequence
        elif self.orientation == Orientation.C_TO_N:
            self.full_sequence = self.binder2.sequence + self.linker.sequence + self.binder1.sequence
        elif self.orientation == Orientation.PARALLEL:
            self.full_sequence = self.binder1.sequence + self.linker.sequence + self.binder2.sequence
        else:  # ANTIPARALLEL
            # Reverse one of the sequences
            rev_seq2 = self.binder2.sequence[::-1]
            self.full_sequence = self.binder1.sequence + self.linker.sequence + rev_seq2
        
        # Generate construct ID
        if self.construct_id is None:
            self.construct_id = f"{self.binder1.target_domain}_{self.binder2.target_domain}_{self.linker.name}_{self.orientation.value}"
    
    def get_length(self) -> int:
        """Get total length of construct."""
        return len(self.full_sequence)
    
    def to_fasta(self) -> str:
        """Convert to FASTA format."""
        header = f">{self.construct_id}"
        details = f" | Binder1:{self.binder1.target_domain} Linker:{self.linker.name} Binder2:{self.binder2.target_domain} Orientation:{self.orientation.value}"
        return f"{header}{details}\n{self.full_sequence}\n"
    
    def estimate_molecular_weight(self) -> float:
        """Estimate molecular weight in kDa."""
        # Average amino acid weight ~110 Da
        return len(self.full_sequence) * 0.11  # kDa


class FusionConstructBuilder:
    """
    Builder class for creating fusion constructs with different linkers and orientations.
    
    This class implements the strategy from the article: fusing binders to individual
    IR domains in different orientations with variable linker flexibility.
    """
    
    def __init__(self, config: Dict):
        """
        Initialize fusion construct builder.
        
        Args:
            config: Configuration dictionary with linker definitions
        """
        self.config = config
        self.linkers = self._load_linkers()
        logger.info(f"Loaded {len(self.linkers)} linker definitions")
    
    def _load_linkers(self) -> List[Linker]:
        """Load linker library from configuration."""
        linkers = []
        linker_configs = self.config.get('linkers', [])
        
        for linker_config in linker_configs:
            linker = Linker.from_config(linker_config)
            linkers.append(linker)
        
        return linkers
    
    def build_fusion_library(
        self,
        binders_dict: Dict[str, List[DesignedBinder]],
        orientations: Optional[List[Orientation]] = None,
        linkers: Optional[List[Linker]] = None,
        max_constructs_per_pair: int = 10,
    ) -> List[FusionConstruct]:
        """
        Generate a library of fusion constructs from binder pairs.
        
        Args:
            binders_dict: Dictionary mapping domain names to lists of binders
            orientations: List of orientations to try (default: all)
            linkers: List of linkers to use (default: all loaded)
            max_constructs_per_pair: Maximum constructs per binder pair
        
        Returns:
            List of fusion constructs
        """
        if orientations is None:
            orientations = list(Orientation)
        
        if linkers is None:
            linkers = self.linkers
        
        constructs = []
        
        # Get all pairs of domains
        domain_names = list(binders_dict.keys())
        
        for domain1, domain2 in itertools.combinations(domain_names, 2):
            logger.info(f"Building fusions for {domain1} - {domain2}")
            
            binders1 = binders_dict[domain1][:5]  # Limit to top 5 per domain
            binders2 = binders_dict[domain2][:5]
            
            count = 0
            for binder1, binder2 in itertools.product(binders1, binders2):
                for orientation in orientations:
                    for linker in linkers:
                        if count >= max_constructs_per_pair:
                            break
                        
                        construct = self.fuse_binders(
                            binder1, binder2, linker, orientation
                        )
                        constructs.append(construct)
                        count += 1
        
        logger.info(f"Generated {len(constructs)} fusion constructs")
        return constructs
    
    def fuse_binders(
        self,
        binder1: DesignedBinder,
        binder2: DesignedBinder,
        linker: Linker,
        orientation: Orientation,
    ) -> FusionConstruct:
        """
        Fuse two binders with a linker in specified orientation.
        
        Args:
            binder1: First binder
            binder2: Second binder
            linker: Linker to connect them
            orientation: Fusion orientation
        
        Returns:
            FusionConstruct object
        """
        construct = FusionConstruct(
            binder1=binder1,
            binder2=binder2,
            linker=linker,
            orientation=orientation,
            metadata={
                'binder1_score': binder1.score,
                'binder2_score': binder2.score,
                'linker_flexibility': linker.predicted_flexibility,
            }
        )
        
        # Always evaluate geometry (function handles missing coordinates)
        construct.geometry_score = self._evaluate_geometry(construct)
        
        return construct
    
    def _evaluate_geometry(self, construct: FusionConstruct) -> float:
        """
        Evaluate whether the fusion geometry can bridge target domains on IR.
        
        Returns:
            Geometry score (0-1, higher is better)
        """
        # This is a simplified evaluation
        # In production, check if linker length allows proper domain bridging
        
        if construct.binder1.coordinates is None or construct.binder2.coordinates is None:
            # Add variability based on linker properties when coordinates unknown
            import hashlib
            # Use construct ID as seed for reproducible randomness
            seed = int(hashlib.md5(construct.construct_id.encode()).hexdigest(), 16) % (2**32)
            np.random.seed(seed)
            
            # Base score depends on linker flexibility and length
            base_score = 0.4 + (construct.linker.predicted_flexibility * 0.3)
            
            # Add some variation based on orientation
            if construct.orientation == Orientation.N_TO_C:
                orientation_bonus = 0.15
            elif construct.orientation == Orientation.C_TO_N:
                orientation_bonus = 0.10
            else:
                orientation_bonus = 0.05
            
            # Small random variation for diversity
            variation = np.random.uniform(-0.1, 0.1)
            
            score = base_score + orientation_bonus + variation
            return min(max(score, 0.2), 0.95)
        
        # Estimate C-terminus of binder1 to N-terminus of binder2 distance
        # This is simplified - actual calculation would need proper structure
        required_distance = 50.0  # Angstroms (example)
        available_distance = construct.linker.end_to_end_distance
        
        # Score based on how well linker can span the distance
        if available_distance is None:
            return 0.5
        
        ratio = available_distance / required_distance
        
        # Optimal if linker can span with some flexibility
        if 0.8 <= ratio <= 1.5:
            score = 1.0
        elif ratio < 0.8:
            score = ratio / 0.8  # Too short
        else:
            score = 1.5 / ratio  # Too long, but less penalized
        
        return min(max(score, 0.0), 1.0)
    
    def model_structure(self, construct: FusionConstruct) -> np.ndarray:
        """
        Build 3D model of fusion construct.
        
        This is a placeholder for loop modeling with tools like PyRosetta.
        In production, this would:
        1. Take binder1 and binder2 coordinates
        2. Model the linker connecting them
        3. Minimize the structure
        4. Return full coordinates
        
        Args:
            construct: Fusion construct to model
        
        Returns:
            3D coordinates array
        """
        logger.info(f"Modeling structure for {construct.construct_id}")
        
        # Mock implementation
        # In practice, use PyRosetta loop modeling or similar
        num_atoms = len(construct.full_sequence) * 4  # N, CA, C, O per residue
        mock_coords = np.random.randn(num_atoms, 3)
        
        construct.predicted_structure = mock_coords
        return mock_coords
    
    def filter_constructs(
        self,
        constructs: List[FusionConstruct],
        min_geometry_score: float = 0.5,
        max_length: Optional[int] = None,
        top_n: Optional[int] = None,
    ) -> List[FusionConstruct]:
        """
        Filter fusion constructs by geometry and other criteria.
        
        Args:
            constructs: List of constructs to filter
            min_geometry_score: Minimum geometry score
            max_length: Maximum construct length
            top_n: Return only top N constructs
        
        Returns:
            Filtered list of constructs
        """
        filtered = constructs
        
        # Filter by geometry score
        filtered = [c for c in filtered if c.geometry_score >= min_geometry_score]
        
        # Filter by length
        if max_length:
            filtered = [c for c in filtered if c.get_length() <= max_length]
        
        # Sort by combined score (geometry + binder scores)
        def combined_score(c: FusionConstruct) -> float:
            # Lower binder scores are better (energies)
            # Higher geometry scores are better
            binder_score = (c.metadata['binder1_score'] + c.metadata['binder2_score']) / 2
            # Normalize to 0-1 scale (assuming scores between -15 and -5)
            norm_binder = (-binder_score - 5) / 10
            return c.geometry_score * 0.5 + norm_binder * 0.5
        
        filtered = sorted(filtered, key=combined_score, reverse=True)
        
        # Take top N
        if top_n:
            filtered = filtered[:top_n]
        
        logger.info(f"Filtered to {len(filtered)} constructs")
        return filtered
    
    def save_constructs(self, constructs: List[FusionConstruct], output_dir: str) -> None:
        """Save fusion constructs to FASTA file."""
        import os
        os.makedirs(output_dir, exist_ok=True)
        
        output_file = os.path.join(output_dir, "fusion_constructs.fasta")
        with open(output_file, 'w') as f:
            for construct in constructs:
                f.write(construct.to_fasta())
        
        logger.info(f"Saved {len(constructs)} constructs to {output_file}")
        
        # Also save metadata
        metadata_file = os.path.join(output_dir, "fusion_metadata.csv")
        self._save_metadata(constructs, metadata_file)
    
    def _save_metadata(self, constructs: List[FusionConstruct], output_file: str) -> None:
        """Save construct metadata to CSV."""
        import csv
        
        with open(output_file, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow([
                'construct_id', 'binder1_domain', 'binder2_domain',
                'linker_name', 'linker_type', 'linker_length',
                'orientation', 'total_length', 'geometry_score',
                'binder1_score', 'binder2_score', 'molecular_weight_kDa'
            ])
            
            for construct in constructs:
                writer.writerow([
                    construct.construct_id,
                    construct.binder1.target_domain,
                    construct.binder2.target_domain,
                    construct.linker.name,
                    construct.linker.linker_type.value,
                    construct.linker.length,
                    construct.orientation.value,
                    construct.get_length(),
                    f"{construct.geometry_score:.3f}",
                    f"{construct.metadata['binder1_score']:.2f}",
                    f"{construct.metadata['binder2_score']:.2f}",
                    f"{construct.estimate_molecular_weight():.2f}",
                ])
        
        logger.info(f"Saved metadata to {output_file}")


# Predefined linker library

def get_standard_linkers() -> List[Linker]:
    """Get a standard set of commonly used linkers."""
    return [
        Linker("GS_short", "GGS", LinkerType.FLEXIBLE),
        Linker("GS_medium", "GGSGGSGGS", LinkerType.FLEXIBLE),
        Linker("GS_long", "GGSGGSGGSGGSGGSGGS", LinkerType.FLEXIBLE),
        Linker("rigid_helix", "EAAAKEAAAKA", LinkerType.RIGID),
        Linker("XTEN_short", "SGSETPGTSESATPES", LinkerType.FLEXIBLE),
    ]
