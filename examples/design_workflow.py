#!/usr/bin/env python3
"""
IR Agonist Design Workflow

Demonstrates the complete insulin receptor agonist design pipeline:
- Loading IR domain structures
- Designing binders using ProteinMPNN
- Generating and analyzing fusion constructs
"""

import os
import sys
import yaml
import logging
from pathlib import Path

# Add to path
project_root = Path(__file__).parent.parent
sys.path.insert(0, str(project_root))

from ir_agonist_designer.design.binder_design import (
    TargetDomain,
    BinderDesigner,
    save_binders_to_fasta
)

logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
logger = logging.getLogger(__name__)


def main():
    logger.info("="*80)
    logger.info("IR Agonist Design Workflow")
    logger.info("="*80)
    
    # Load config
    config_path = project_root / 'config.yaml'
    with open(config_path) as f:
        config = yaml.safe_load(f)
    
    # Check model
    model_path = config['paths']['proteinmpnn_weights']
    if not os.path.exists(model_path):
        logger.error(f"ProteinMPNN model not found: {model_path}")
        return 1
    
    logger.info(f"✓ ProteinMPNN model: {model_path}")
    
    # Load L1 domain
    logger.info("\nStep 1: Loading IR domain structure")
    pdb_dir = config['paths']['structures_dir']
    
    l1_domain = TargetDomain(
        name='L1',
        pdb_id='4ZXB',
        chain='E',
        residue_range=(1, 150)
    )
    
    domain_pdb = os.path.join(pdb_dir, 'L1_4ZXB.pdb')
    if not os.path.exists(domain_pdb):
        logger.error(f"Domain PDB not found: {domain_pdb}")
        return 1
    
    l1_domain.load_structure(pdb_dir)
    logger.info(f"✓ Loaded L1: {l1_domain.coordinates.shape[0]} atoms")
    
    # Design with ProteinMPNN
    logger.info("\nStep 2: Designing sequences with ProteinMPNN")
    
    try:
        designer = BinderDesigner(config)
        logger.info("✓ ProteinMPNN initialized")
        
        # Design sequences
        logger.info("\nGenerating 5 sequences...")
        binders = designer.design_binders(
            target=l1_domain,
            num_sequences=5,
            temperature=0.1,
            min_length=50,
            max_length=100
        )
        
        logger.info(f"\n✓ Generated {len(binders)} sequences:")
        for i, b in enumerate(binders):
            logger.info(f"  {i+1}. {b.sequence[:30]}... (len={b.length}, score={b.score:.3f})")
        
        # Save
        output_dir = project_root / 'outputs'
        output_dir.mkdir(exist_ok=True)
        fasta_path = output_dir / 'designed_binders.fasta'
        save_binders_to_fasta(binders, str(fasta_path))
        
        logger.info(f"\n✓ Saved to: {fasta_path}")
        logger.info("\n" + "="*80)
        logger.info("Workflow Complete")
        logger.info("="*80)
        
        return 0
        
    except Exception as e:
        logger.error(f"\nFailed: {e}")
        logger.error("Please ensure ProteinMPNN model is properly installed")
        import traceback
        traceback.print_exc()
        return 1


if __name__ == '__main__':
    sys.exit(main())
