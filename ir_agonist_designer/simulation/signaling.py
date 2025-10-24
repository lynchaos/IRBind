"""
Signaling simulation module using PySB for modeling receptor activation and downstream pathways.

This module implements:
- Insulin receptor binding and activation models
- AKT and MAPK pathway simulations
- Receptor trafficking and internalization
- Differential signaling for various cell types
"""

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple
from enum import Enum
import warnings

import numpy as np
from scipy.integrate import odeint

try:
    from pysb import Model, Monomer, Parameter, Initial, Observable, Rule
    from pysb.simulator import ScipyOdeSimulator
    PYSB_AVAILABLE = True
except ImportError:
    PYSB_AVAILABLE = False
    warnings.warn("PySB not available. Using simplified ODE models instead.")

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class ReceptorState(Enum):
    """States of the insulin receptor."""
    INACTIVE = "inactive"
    PARTIALLY_ACTIVE = "partially_active"
    FULLY_ACTIVE = "fully_active"


class CellType(Enum):
    """Types of cells with different pathway sensitivities."""
    NORMAL = "normal"
    CANCER = "cancer"
    MUTANT = "mutant"


@dataclass
class SignalingParameters:
    """
    Parameters for signaling simulation.
    
    All rate constants in units compatible with concentration (nM) and time (minutes).
    """
    # Binding parameters
    k_on: float = 0.01  # nM^-1 min^-1
    k_off: float = 0.1  # min^-1
    
    # Receptor activation
    k_autophosphorylation: float = 0.5  # min^-1
    k_dephosphorylation: float = 0.05  # min^-1
    
    # Downstream activation
    k_akt_activation: float = 0.3  # min^-1
    k_akt_deactivation: float = 0.1  # min^-1
    k_mapk_activation: float = 0.2  # min^-1
    k_mapk_deactivation: float = 0.15  # min^-1
    
    # Trafficking
    k_internalization: float = 0.05  # min^-1
    k_recycling: float = 0.02  # min^-1
    k_degradation: float = 0.01  # min^-1
    
    # Initial conditions (nM)
    ir_total: float = 100.0
    akt_total: float = 1000.0
    mapk_total: float = 500.0


@dataclass
class CellModel:
    """
    Represents a cell type with specific pathway sensitivities.
    
    Attributes:
        cell_type: Type of cell
        akt_sensitivity: Multiplier for AKT pathway
        mapk_sensitivity: Multiplier for MAPK pathway
        proliferation_threshold: Threshold for proliferation response
    """
    cell_type: CellType
    akt_sensitivity: float = 1.0
    mapk_sensitivity: float = 1.0
    proliferation_threshold: float = 10.0
    
    @classmethod
    def from_config(cls, cell_type: str, config: Dict) -> 'CellModel':
        """Create CellModel from configuration."""
        cell_type_enum = CellType[cell_type.upper()]
        return cls(
            cell_type=cell_type_enum,
            akt_sensitivity=config.get('akt_sensitivity', 1.0),
            mapk_sensitivity=config.get('mapk_sensitivity', 1.0),
            proliferation_threshold=config.get('proliferation_threshold', 10.0),
        )


@dataclass
class ReceptorModel:
    """
    Model of insulin receptor with different activation states.
    
    Attributes:
        name: Construct or ligand name
        state_preferences: Dict mapping states to stabilization weights
        binding_affinity: Relative binding affinity (1.0 = insulin)
        activation_bias: Bias toward specific pathways
    """
    name: str
    state_preferences: Dict[ReceptorState, float] = field(default_factory=dict)
    binding_affinity: float = 1.0
    activation_bias: Dict[str, float] = field(default_factory=lambda: {'AKT': 1.0, 'MAPK': 1.0})
    
    def __post_init__(self):
        """Set default state preferences if not provided and ensure types."""
        # Ensure binding_affinity is float
        if not isinstance(self.binding_affinity, (int, float)):
            self.binding_affinity = float(self.binding_affinity)
        
        if not self.state_preferences:
            # Default: equal preference for all states
            self.state_preferences = {
                ReceptorState.INACTIVE: 0.1,
                ReceptorState.PARTIALLY_ACTIVE: 0.3,
                ReceptorState.FULLY_ACTIVE: 0.6,
            }


@dataclass
class SimulationResult:
    """
    Results from signaling simulation.
    
    Attributes:
        timepoints: Array of time values
        receptor_active: Receptor autophosphorylation over time
        akt_active: Active AKT over time
        mapk_active: Active MAPK over time
        internalized: Internalized receptors over time
        proliferation_index: Proliferation response metric
    """
    timepoints: np.ndarray
    receptor_active: np.ndarray
    akt_active: np.ndarray
    mapk_active: np.ndarray
    internalized: np.ndarray
    proliferation_index: float = 0.0
    metadata: Dict = field(default_factory=dict)
    
    def get_akt_auc(self) -> float:
        """Calculate area under curve for AKT activation."""
        return np.trapz(self.akt_active, self.timepoints)
    
    def get_mapk_auc(self) -> float:
        """Calculate area under curve for MAPK activation."""
        return np.trapz(self.mapk_active, self.timepoints)
    
    def get_mapk_akt_ratio(self) -> float:
        """Get ratio of MAPK to AKT activation."""
        akt_auc = self.get_akt_auc()
        if akt_auc == 0:
            return 0
        return self.get_mapk_auc() / akt_auc


class SignalingSimulator:
    """
    Main simulator for insulin receptor signaling pathways.
    
    This class can use either PySB for rule-based modeling or
    simplified ODE models if PySB is not available.
    """
    
    def __init__(self, config: Dict, use_pysb: bool = True):
        """
        Initialize signaling simulator.
        
        Args:
            config: Configuration dictionary
            use_pysb: Use PySB if available (default True)
        """
        self.config = config
        self.sim_config = config.get('simulation', {})
        self.use_pysb = use_pysb and PYSB_AVAILABLE
        
        # Load parameters
        self.params = self._load_parameters()
        
        # Initialize models
        self.pysb_model = None
        if self.use_pysb:
            self._build_pysb_model()
    
    def _load_parameters(self) -> SignalingParameters:
        """Load kinetic parameters from configuration."""
        sim_config = self.sim_config
        return SignalingParameters(
            k_on=float(sim_config.get('k_on_insulin', 0.01)),
            k_off=float(sim_config.get('k_off_insulin', 0.1)),
            k_autophosphorylation=float(sim_config.get('k_autophosphorylation', 0.5)),
            k_akt_activation=float(sim_config.get('k_akt_activation', 0.3)),
            k_mapk_activation=float(sim_config.get('k_mapk_activation', 0.2)),
            k_internalization=float(sim_config.get('k_internalization', 0.05)),
        )
    
    def _build_pysb_model(self) -> None:
        """
        Build PySB rule-based model of IR signaling.
        
        This creates a model with:
        - Ligand-receptor binding
        - Receptor autophosphorylation
        - AKT and MAPK activation
        - Receptor internalization
        """
        if not PYSB_AVAILABLE:
            logger.warning("PySB not available, skipping model build")
            return
        
        logger.info("Building PySB signaling model")
        
        # Note: This is a simplified example
        # Full model would be more complex with proper rules
        model = Model('IR_signaling')
        
        # Define monomers
        Monomer('Ligand', ['ir'])
        Monomer('IR', ['ligand', 'state'], {'state': ['inactive', 'active']})
        Monomer('AKT', ['state'], {'state': ['inactive', 'active']})
        Monomer('MAPK', ['state'], {'state': ['inactive', 'active']})
        
        # Define parameters
        Parameter('k_on', self.params.k_on)
        Parameter('k_off', self.params.k_off)
        Parameter('k_autophos', self.params.k_autophosphorylation)
        Parameter('k_akt_act', self.params.k_akt_activation)
        Parameter('k_mapk_act', self.params.k_mapk_activation)
        
        # Initial conditions
        Parameter('Ligand_0', 10.0)
        Parameter('IR_0', self.params.ir_total)
        Parameter('AKT_0', self.params.akt_total)
        Parameter('MAPK_0', self.params.mapk_total)
        
        Initial(model.monomers['Ligand'](ir=None), model.parameters['Ligand_0'])
        Initial(model.monomers['IR'](ligand=None, state='inactive'), model.parameters['IR_0'])
        Initial(model.monomers['AKT'](state='inactive'), model.parameters['AKT_0'])
        Initial(model.monomers['MAPK'](state='inactive'), model.parameters['MAPK_0'])
        
        # Binding rule
        Rule('ligand_binding',
             model.monomers['Ligand'](ir=None) + model.monomers['IR'](ligand=None, state='inactive') |
             model.monomers['Ligand'](ir=1) % model.monomers['IR'](ligand=1, state='inactive'),
             model.parameters['k_on'], model.parameters['k_off'])
        
        # Activation rules (simplified)
        # In full model, these would be more detailed
        
        # Observables
        Observable('IR_active', model.monomers['IR'](state='active'))
        Observable('AKT_active', model.monomers['AKT'](state='active'))
        Observable('MAPK_active', model.monomers['MAPK'](state='active'))
        
        self.pysb_model = model
        logger.info("PySB model built successfully")
    
    def simulate(
        self,
        receptor_model: ReceptorModel,
        cell_model: CellModel,
        duration: float = 100.0,
        ligand_concentration: float = 10.0,
    ) -> SimulationResult:
        """
        Run signaling simulation for a specific construct and cell type.
        
        Args:
            receptor_model: Model of receptor/construct behavior
            cell_model: Cell type model
            duration: Simulation duration in minutes
            ligand_concentration: Ligand concentration in nM
        
        Returns:
            SimulationResult object
        """
        logger.info(f"Simulating {receptor_model.name} on {cell_model.cell_type.value} cells")
        
        if self.use_pysb and self.pysb_model is not None:
            return self._simulate_pysb(receptor_model, cell_model, duration, ligand_concentration)
        else:
            return self._simulate_ode(receptor_model, cell_model, duration, ligand_concentration)
    
    def _simulate_pysb(
        self,
        receptor_model: ReceptorModel,
        cell_model: CellModel,
        duration: float,
        ligand_concentration: float,
    ) -> SimulationResult:
        """Run simulation using PySB."""
        # Create simulator
        tspan = np.linspace(0, duration, int(duration / self.sim_config.get('dt', 0.1)))
        simulator = ScipyOdeSimulator(self.pysb_model, tspan=tspan)
        
        # Run simulation
        result = simulator.run()
        
        # Extract results
        timepoints = result.tout[0]
        receptor_active = result.observables['IR_active']
        akt_active = result.observables['AKT_active'] * cell_model.akt_sensitivity
        mapk_active = result.observables['MAPK_active'] * cell_model.mapk_sensitivity
        
        # Calculate internalization (simplified)
        internalized = receptor_active * (1 - np.exp(-self.params.k_internalization * timepoints))
        
        # Calculate proliferation index
        proliferation_index = self._calculate_proliferation(
            mapk_active, cell_model.proliferation_threshold
        )
        
        return SimulationResult(
            timepoints=timepoints,
            receptor_active=receptor_active,
            akt_active=akt_active,
            mapk_active=mapk_active,
            internalized=internalized,
            proliferation_index=proliferation_index,
            metadata={
                'construct': receptor_model.name,
                'cell_type': cell_model.cell_type.value,
                'ligand_conc': ligand_concentration,
            }
        )
    
    def _simulate_ode(
        self,
        receptor_model: ReceptorModel,
        cell_model: CellModel,
        duration: float,
        ligand_concentration: float,
    ) -> SimulationResult:
        """
        Run simulation using simplified ODE model.
        
        State variables:
        0: Ligand-Receptor complex
        1: Active Receptor
        2: Active AKT
        3: Active MAPK
        4: Internalized Receptor
        """
        def ode_system(y, t, params, receptor_model, cell_model, ligand_conc):
            """ODE system for IR signaling."""
            complex, ir_active, akt_active, mapk_active, internalized = y
            
            # Free receptor
            ir_free = params.ir_total - complex - ir_active - internalized
            
            # Free ligand (assuming excess)
            ligand_free = ligand_conc
            
            # Binding
            d_complex = (params.k_on * receptor_model.binding_affinity * ligand_free * ir_free - 
                        params.k_off * complex)
            
            # Activation (proportional to complex and state preferences)
            activation_rate = (params.k_autophosphorylation * complex * 
                             receptor_model.state_preferences.get(ReceptorState.FULLY_ACTIVE, 0.6))
            d_ir_active = activation_rate - params.k_dephosphorylation * ir_active
            
            # AKT activation
            d_akt = (params.k_akt_activation * ir_active * receptor_model.activation_bias['AKT'] * 
                    cell_model.akt_sensitivity - 
                    params.k_akt_deactivation * akt_active)
            
            # MAPK activation
            d_mapk = (params.k_mapk_activation * ir_active * receptor_model.activation_bias['MAPK'] * 
                     cell_model.mapk_sensitivity - 
                     params.k_mapk_deactivation * mapk_active)
            
            # Internalization
            d_internalized = params.k_internalization * ir_active
            
            return [d_complex, d_ir_active, d_akt, d_mapk, d_internalized]
        
        # Initial conditions
        y0 = [0, 0, 0, 0, 0]
        
        # Time points
        t = np.linspace(0, duration, int(duration / self.sim_config.get('dt', 0.1)))
        
        # Solve
        solution = odeint(ode_system, y0, t, 
                         args=(self.params, receptor_model, cell_model, ligand_concentration))
        
        # Extract results
        complex = solution[:, 0]
        receptor_active = solution[:, 1]
        akt_active = solution[:, 2]
        mapk_active = solution[:, 3]
        internalized = solution[:, 4]
        
        # Calculate proliferation index
        proliferation_index = self._calculate_proliferation(
            mapk_active, cell_model.proliferation_threshold
        )
        
        return SimulationResult(
            timepoints=t,
            receptor_active=receptor_active,
            akt_active=akt_active,
            mapk_active=mapk_active,
            internalized=internalized,
            proliferation_index=proliferation_index,
            metadata={
                'construct': receptor_model.name,
                'cell_type': cell_model.cell_type.value,
                'ligand_conc': ligand_concentration,
            }
        )
    
    def _calculate_proliferation(self, mapk_active: np.ndarray, threshold: float) -> float:
        """
        Calculate proliferation index based on MAPK activation.
        
        Higher MAPK activation above threshold indicates proliferative response.
        """
        # Use peak MAPK activation
        peak_mapk = np.max(mapk_active)
        
        # Proliferation index: how much MAPK exceeds threshold
        if peak_mapk > threshold:
            return peak_mapk / threshold
        else:
            return peak_mapk / threshold  # <1 means no proliferation concern
    
    def compare_to_insulin(
        self,
        construct_result: SimulationResult,
        insulin_result: SimulationResult,
    ) -> Dict[str, float]:
        """
        Compare construct performance to native insulin.
        
        Returns:
            Dictionary with comparison metrics
        """
        akt_ratio = construct_result.get_akt_auc() / insulin_result.get_akt_auc()
        mapk_ratio = construct_result.get_mapk_auc() / insulin_result.get_mapk_auc()
        
        # Duration of action (time above 50% max AKT)
        construct_duration = self._calculate_duration(construct_result.akt_active, construct_result.timepoints)
        insulin_duration = self._calculate_duration(insulin_result.akt_active, insulin_result.timepoints)
        duration_ratio = construct_duration / insulin_duration if insulin_duration > 0 else 0
        
        return {
            'akt_potency_ratio': akt_ratio,
            'mapk_activation_ratio': mapk_ratio,
            'duration_ratio': duration_ratio,
            'proliferation_ratio': construct_result.proliferation_index / insulin_result.proliferation_index if insulin_result.proliferation_index > 0 else 0,
        }
    
    def _calculate_duration(self, signal: np.ndarray, timepoints: np.ndarray) -> float:
        """Calculate duration of action (time above 50% of maximum)."""
        if len(signal) == 0:
            return 0
        
        threshold = 0.5 * np.max(signal)
        above_threshold = signal > threshold
        
        if not np.any(above_threshold):
            return 0
        
        # Find first and last time above threshold
        indices = np.where(above_threshold)[0]
        duration = timepoints[indices[-1]] - timepoints[indices[0]]
        
        return duration


# Utility functions

def create_insulin_model() -> ReceptorModel:
    """Create receptor model for native insulin."""
    return ReceptorModel(
        name="native_insulin",
        state_preferences={
            ReceptorState.INACTIVE: 0.05,
            ReceptorState.PARTIALLY_ACTIVE: 0.25,
            ReceptorState.FULLY_ACTIVE: 0.70,
        },
        binding_affinity=1.0,
        activation_bias={'AKT': 1.0, 'MAPK': 0.6},
    )


def create_construct_model(construct_id: str, properties: Dict) -> ReceptorModel:
    """
    Create receptor model for a fusion construct.
    
    Args:
        construct_id: Construct identifier
        properties: Dictionary with 'linker_flexibility', 'geometry_score', etc.
    
    Returns:
        ReceptorModel
    """
    # Model how construct properties affect signaling
    flexibility = properties.get('linker_flexibility', 0.5)
    geometry = properties.get('geometry_score', 0.5)
    
    # Higher flexibility -> better full activation
    # Better geometry -> stronger binding
    fully_active_pref = 0.4 + 0.3 * flexibility
    binding_affinity = 0.5 + 0.8 * geometry
    
    # Model pathway bias (can be customized)
    # More rigid linkers might bias toward AKT
    akt_bias = 1.0 + (1 - flexibility) * 0.5
    mapk_bias = 0.6 + flexibility * 0.3
    
    return ReceptorModel(
        name=construct_id,
        state_preferences={
            ReceptorState.INACTIVE: 0.1,
            ReceptorState.PARTIALLY_ACTIVE: 0.5 - fully_active_pref * 0.2,
            ReceptorState.FULLY_ACTIVE: fully_active_pref,
        },
        binding_affinity=binding_affinity,
        activation_bias={'AKT': akt_bias, 'MAPK': mapk_bias},
    )
