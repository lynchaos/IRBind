"""
Unit tests for the IR Agonist Designer platform.

Run with: pytest tests/test_basic.py
"""

import pytest
import numpy as np
from dataclasses import dataclass


# Test design module
def test_target_domain_creation():
    """Test creating a target domain."""
    from design.binder_design import TargetDomain
    
    target = TargetDomain(
        name='L1',
        pdb_id='4ZXB',
        chain='A',
        residue_range=(1, 150),
        description='L1 domain'
    )
    
    assert target.name == 'L1'
    assert target.pdb_id == '4ZXB'
    assert target.residue_range == (1, 150)


def test_designed_binder():
    """Test creating a designed binder."""
    from design.binder_design import DesignedBinder
    
    binder = DesignedBinder(
        sequence='ACDEFGHIKLMNPQRST',
        target_domain='L1',
        score=-12.5
    )
    
    assert len(binder.sequence) == 17
    assert binder.target_domain == 'L1'
    assert binder.score < 0
    
    fasta = binder.to_fasta()
    assert '>L1_binder' in fasta
    assert 'ACDEFGHIKLMNPQRST' in fasta


# Test fusion module
def test_linker_creation():
    """Test creating a linker."""
    from design.fusion_constructs import Linker, LinkerType
    
    linker = Linker(
        name='GS_short',
        sequence='GGS',
        linker_type=LinkerType.FLEXIBLE
    )
    
    assert linker.length == 3
    assert linker.linker_type == LinkerType.FLEXIBLE
    assert linker.predicted_flexibility > 0.5


def test_fusion_construct():
    """Test creating a fusion construct."""
    from design.binder_design import DesignedBinder
    from design.fusion_constructs import FusionConstruct, Linker, LinkerType, Orientation
    
    binder1 = DesignedBinder('ACDEFG', 'L1', -10.0)
    binder2 = DesignedBinder('HILMNP', 'CR', -9.5)
    linker = Linker('GS', 'GGS', LinkerType.FLEXIBLE)
    
    construct = FusionConstruct(
        binder1=binder1,
        binder2=binder2,
        linker=linker,
        orientation=Orientation.N_TO_C
    )
    
    assert construct.full_sequence == 'ACDEFGGGSHLMNP'
    assert construct.get_length() == 15


# Test simulation module
def test_signaling_parameters():
    """Test signaling parameters."""
    from simulation.signaling import SignalingParameters
    
    params = SignalingParameters()
    
    assert params.k_on > 0
    assert params.k_off > 0
    assert params.ir_total > 0


def test_cell_model():
    """Test cell model creation."""
    from simulation.signaling import CellModel, CellType
    
    cell = CellModel(
        cell_type=CellType.NORMAL,
        akt_sensitivity=1.0,
        mapk_sensitivity=0.5
    )
    
    assert cell.cell_type == CellType.NORMAL
    assert cell.akt_sensitivity == 1.0


def test_receptor_model():
    """Test receptor model."""
    from simulation.signaling import ReceptorModel, ReceptorState
    
    model = ReceptorModel(
        name='test_construct',
        binding_affinity=1.2
    )
    
    assert model.name == 'test_construct'
    assert model.binding_affinity == 1.2
    assert ReceptorState.FULLY_ACTIVE in model.state_preferences


def test_simulation_result():
    """Test simulation result."""
    from simulation.signaling import SimulationResult
    
    t = np.linspace(0, 100, 1000)
    receptor = np.sin(t) + 2
    akt = np.exp(-t/50) * 10
    mapk = np.exp(-t/40) * 5
    internalized = 1 - np.exp(-t/30)
    
    result = SimulationResult(
        timepoints=t,
        receptor_active=receptor,
        akt_active=akt,
        mapk_active=mapk,
        internalized=internalized
    )
    
    assert len(result.timepoints) == 1000
    assert result.get_akt_auc() > 0
    assert result.get_mapk_akt_ratio() > 0


# Test assessment module
def test_construct_classification():
    """Test construct classification."""
    from analysis.assessment import ConstructClass
    
    assert ConstructClass.SUPER_AGONIST.value == 'super_agonist'
    assert ConstructClass.FULL_AGONIST.value == 'full_agonist'
    assert ConstructClass.PARTIAL_AGONIST.value == 'partial_agonist'


def test_assessment_metrics():
    """Test assessment metrics."""
    from analysis.assessment import AssessmentMetrics, ConstructClass
    
    metrics = AssessmentMetrics(
        construct_id='test_construct',
        potency_vs_insulin=1.5,
        duration_vs_insulin=1.8,
        glucose_lowering_score=1.2,
        safety_score=0.9,
        classification=ConstructClass.SUPER_AGONIST
    )
    
    assert metrics.construct_id == 'test_construct'
    assert metrics.potency_vs_insulin == 1.5
    assert metrics.classification == ConstructClass.SUPER_AGONIST
    
    data = metrics.to_dict()
    assert 'construct_id' in data
    assert 'potency_vs_insulin' in data


# Integration tests
def test_basic_workflow():
    """Test basic workflow integration."""
    from design.binder_design import DesignedBinder
    from design.fusion_constructs import FusionConstructBuilder, Orientation
    
    # Mock config
    config = {
        'linkers': [
            {'name': 'GS', 'sequence': 'GGS', 'type': 'flexible', 'length': 3}
        ]
    }
    
    # Create binders
    binders_dict = {
        'L1': [DesignedBinder('ACDEFG', 'L1', -10.0)],
        'CR': [DesignedBinder('HILMNP', 'CR', -9.5)]
    }
    
    # Build constructs
    builder = FusionConstructBuilder(config)
    constructs = builder.build_fusion_library(
        binders_dict,
        orientations=[Orientation.N_TO_C],
        max_constructs_per_pair=5
    )
    
    assert len(constructs) > 0
    assert all(c.construct_id is not None for c in constructs)


def test_simulation_workflow():
    """Test simulation workflow."""
    from simulation.signaling import (
        SignalingSimulator, CellModel, CellType,
        create_insulin_model
    )
    
    config = {
        'simulation': {
            'dt': 0.1,
            'k_on_insulin': 0.01,
            'k_off_insulin': 0.1,
            'k_autophosphorylation': 0.5,
            'k_akt_activation': 0.3,
            'k_mapk_activation': 0.2,
            'k_internalization': 0.05
        }
    }
    
    simulator = SignalingSimulator(config, use_pysb=False)
    cell = CellModel(CellType.NORMAL, akt_sensitivity=1.0, mapk_sensitivity=0.5)
    insulin = create_insulin_model()
    
    result = simulator.simulate(insulin, cell, duration=10.0)
    
    assert len(result.timepoints) > 0
    assert result.get_akt_auc() > 0


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
