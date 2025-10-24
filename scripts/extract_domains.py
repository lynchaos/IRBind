"""
Analyze real insulin receptor PDB structures and set up for binder design.

This script:
1. Analyzes downloaded PDB structures
2. Identifies IR domains (L1, CR, FnIII)
3. Extracts domain coordinates
4. Updates config.yaml with real structure information
"""

from Bio.PDB import PDBParser, PDBIO, Select
import os
import yaml

class DomainSelect(Select):
    """Select specific residue range from a chain."""
    def __init__(self, chain_id, start_res, end_res):
        self.chain_id = chain_id
        self.start_res = start_res
        self.end_res = end_res
    
    def accept_chain(self, chain):
        return chain.id == self.chain_id
    
    def accept_residue(self, residue):
        res_id = residue.id[1]
        return self.start_res <= res_id <= self.end_res


def analyze_structure(pdb_file, base_dir):
    """Analyze a PDB structure and print domain information."""
    parser = PDBParser(QUIET=True)
    path = os.path.join(base_dir, pdb_file)
    structure = parser.get_structure(pdb_file.split('.')[0], path)
    
    print(f"\n{'='*70}")
    print(f"Structure: {pdb_file}")
    print(f"{'='*70}")
    
    for model in structure:
        for chain in model:
            residues = list(chain.get_residues())
            if len(residues) < 50:  # Skip small chains (likely ligands/glycans)
                continue
                
            print(f"\nChain {chain.id}:")
            print(f"  Total residues: {len(residues)}")
            print(f"  Residue range: {residues[0].id[1]} to {residues[-1].id[1]}")
            
            # Try to identify first few residues (helps identify domain)
            first_10 = [r.get_resname() for r in residues[:10]]
            print(f"  First 10 residues: {' '.join(first_10)}")


def extract_domain(pdb_file, chain_id, start_res, end_res, output_name, base_dir):
    """Extract a specific domain from a PDB structure."""
    parser = PDBParser(QUIET=True)
    io = PDBIO()
    
    input_path = os.path.join(base_dir, pdb_file)
    output_path = os.path.join(base_dir, output_name)
    
    structure = parser.get_structure('temp', input_path)
    io.set_structure(structure)
    io.save(output_path, DomainSelect(chain_id, start_res, end_res))
    
    print(f"  ✓ Extracted {output_name}: Chain {chain_id}, residues {start_res}-{end_res}")


def setup_real_ir_domains():
    """
    Set up insulin receptor domains based on known structure.
    
    Based on 4ZXB (IR ectodomain):
    - Chain E is the insulin receptor (residues 1-910)
    - L1 domain: approximately residues 1-150
    - CR domain: approximately residues 150-300
    - L2 domain: approximately residues 300-470
    - FnIII-1: approximately residues 470-600
    - FnIII-2: approximately residues 600-750
    - FnIII-3: approximately residues 750-910
    """
    
    base_dir = '/Users/kemalyaylali/Documents/codes/protein_design/data/structures'
    
    print("\n" + "="*70)
    print("SETTING UP REAL INSULIN RECEPTOR DOMAINS")
    print("="*70)
    
    # Domain definitions based on literature
    # These are approximate and should be refined based on actual structure
    domains = {
        'L1': {
            'pdb': '4ZXB.pdb',
            'chain': 'E',
            'start': 1,
            'end': 150,
            'description': 'L1 domain - primary insulin binding site'
        },
        'CR': {
            'pdb': '4ZXB.pdb',
            'chain': 'E',
            'start': 150,
            'end': 310,
            'description': 'Cysteine-rich domain'
        },
        'FnIII-1': {
            'pdb': '4ZXB.pdb',
            'chain': 'E',
            'start': 470,
            'end': 600,
            'description': 'Fibronectin type III domain 1'
        },
        'FnIII-2': {
            'pdb': '4ZXB.pdb',
            'chain': 'E',
            'start': 600,
            'end': 750,
            'description': 'Fibronectin type III domain 2'
        },
        'FnIII-3': {
            'pdb': '4ZXB.pdb',
            'chain': 'E',
            'start': 750,
            'end': 910,
            'description': 'Fibronectin type III domain 3'
        }
    }
    
    print("\nExtracting domains...")
    for domain_name, info in domains.items():
        output_name = f"{domain_name}_4ZXB.pdb"
        extract_domain(
            info['pdb'],
            info['chain'],
            info['start'],
            info['end'],
            output_name,
            base_dir
        )
        print(f"    {info['description']}")
    
    # Create updated config for real structures
    config_update = {
        'ir_domains': {
            'L1': {
                'pdb_id': '4ZXB',
                'pdb_file': 'L1_4ZXB.pdb',
                'chain': 'E',
                'residue_range': [1, 150],
                'description': 'L1 domain - primary insulin binding site'
            },
            'CR': {
                'pdb_id': '4ZXB',
                'pdb_file': 'CR_4ZXB.pdb',
                'chain': 'E',
                'residue_range': [150, 310],
                'description': 'Cysteine-rich domain'
            },
            'FnIII-1': {
                'pdb_id': '4ZXB',
                'pdb_file': 'FnIII-1_4ZXB.pdb',
                'chain': 'E',
                'residue_range': [470, 600],
                'description': 'Fibronectin type III domain 1'
            },
            'FnIII-2': {
                'pdb_id': '4ZXB',
                'pdb_file': 'FnIII-2_4ZXB.pdb',
                'chain': 'E',
                'residue_range': [600, 750],
                'description': 'Fibronectin type III domain 2'
            }
        }
    }
    
    print("\n" + "="*70)
    print("DOMAIN EXTRACTION COMPLETE")
    print("="*70)
    print("\nExtracted domain structures:")
    for domain in domains.keys():
        print(f"  • {domain}_4ZXB.pdb")
    
    print("\nNext steps:")
    print("  1. Verify domain boundaries using PyMOL or ChimeraX")
    print("  2. Update config.yaml with the new domain information")
    print("  3. Run binder design: ir-designer design-binders")
    
    return config_update


if __name__ == '__main__':
    base_dir = '/Users/kemalyaylali/Documents/codes/protein_design/data/structures'
    
    # Analyze all structures
    print("\nANALYZING DOWNLOADED STRUCTURES")
    print("="*70)
    for pdb_file in ['4ZXB.pdb', '6HN4.pdb', '6PXV.pdb']:
        if os.path.exists(os.path.join(base_dir, pdb_file)):
            analyze_structure(pdb_file, base_dir)
    
    # Setup IR domains
    config_update = setup_real_ir_domains()
    
    print("\n" + "="*70)
    print("READY FOR REAL DATA WORKFLOW!")
    print("="*70)
