"""
Assessment module for evaluating designed constructs.

This module provides:
- Potency assessment relative to insulin
- Mutant receptor rescue evaluation
- Mitogenicity/safety checks
- Construct classification (agonist/antagonist/partial)
"""

import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple
from enum import Enum

import numpy as np
import pandas as pd

from ..simulation.signaling import SimulationResult, CellType

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class ConstructClass(Enum):
    """Classification of designed constructs."""
    SUPER_AGONIST = "super_agonist"
    FULL_AGONIST = "full_agonist"
    PARTIAL_AGONIST = "partial_agonist"
    ANTAGONIST = "antagonist"
    BIASED_AGONIST = "biased_agonist"  # Preferentially activates one pathway


@dataclass
class AssessmentMetrics:
    """
    Comprehensive assessment metrics for a construct.
    
    Attributes:
        construct_id: Construct identifier
        potency_vs_insulin: Relative potency (AUC ratio)
        duration_vs_insulin: Relative duration of action
        peak_response_ratio: Peak AKT activation ratio
        glucose_lowering_score: Predicted glucose-lowering efficacy
        mutant_rescue_score: Activity on disease-mutant receptors
        mitogenicity_score: Cancer proliferation risk
        mapk_akt_ratio: Pathway selectivity ratio
        safety_score: Overall safety assessment (0-1, higher is safer)
        classification: Construct class
    """
    construct_id: str
    potency_vs_insulin: float = 0.0
    duration_vs_insulin: float = 0.0
    peak_response_ratio: float = 0.0
    glucose_lowering_score: float = 0.0
    mutant_rescue_score: float = 0.0
    mitogenicity_score: float = 0.0
    mapk_akt_ratio: float = 0.0
    safety_score: float = 0.0
    classification: ConstructClass = ConstructClass.PARTIAL_AGONIST
    metadata: Dict = field(default_factory=dict)
    
    def to_dict(self) -> Dict:
        """Convert to dictionary for DataFrame creation."""
        return {
            'construct_id': self.construct_id,
            'potency_vs_insulin': f"{self.potency_vs_insulin:.2f}",
            'duration_vs_insulin': f"{self.duration_vs_insulin:.2f}",
            'peak_response_ratio': f"{self.peak_response_ratio:.2f}",
            'glucose_lowering_score': f"{self.glucose_lowering_score:.2f}",
            'mutant_rescue': f"{self.mutant_rescue_score:.2f}",
            'mitogenicity': f"{self.mitogenicity_score:.2f}",
            'mapk_akt_ratio': f"{self.mapk_akt_ratio:.3f}",
            'safety_score': f"{self.safety_score:.2f}",
            'classification': self.classification.value,
        }


class PotencyAssessor:
    """
    Assess potency and efficacy of designed constructs.
    
    Implements the key assessment criteria from the article:
    - Comparison to native insulin
    - Prolonged glucose-lowering effects
    - Rescue of mutant receptor activity
    - Avoidance of cancer cell proliferation
    """
    
    def __init__(self, config: Dict):
        """
        Initialize potency assessor.
        
        Args:
            config: Configuration dictionary with thresholds
        """
        self.config = config
        self.assessment_config = config.get('assessment', {})
        
        # Thresholds from config
        self.superagonist_threshold = self.assessment_config.get('superagonist_threshold', 1.5)
        self.partial_agonist_threshold = self.assessment_config.get('partial_agonist_threshold', 0.5)
        self.max_mapk_akt_ratio = self.assessment_config.get('max_mapk_akt_ratio', 0.8)
        self.max_proliferation_index = self.assessment_config.get('max_proliferation_index', 1.2)
        self.min_rescue_activity = self.assessment_config.get('min_rescue_activity', 0.3)
    
    def assess_construct(
        self,
        construct_id: str,
        normal_cell_result: SimulationResult,
        insulin_result: SimulationResult,
        cancer_cell_result: Optional[SimulationResult] = None,
        mutant_cell_results: Optional[List[SimulationResult]] = None,
    ) -> AssessmentMetrics:
        """
        Comprehensive assessment of a construct.
        
        Args:
            construct_id: Identifier for the construct
            normal_cell_result: Simulation on normal cells
            insulin_result: Reference insulin simulation
            cancer_cell_result: Simulation on cancer cells (optional)
            mutant_cell_results: List of simulations on mutant receptors (optional)
        
        Returns:
            AssessmentMetrics object
        """
        logger.info(f"Assessing construct: {construct_id}")
        
        # Calculate potency metrics
        potency_ratio = self._calculate_potency(normal_cell_result, insulin_result)
        duration_ratio = self._calculate_duration_ratio(normal_cell_result, insulin_result)
        peak_ratio = self._calculate_peak_ratio(normal_cell_result, insulin_result)
        
        # Glucose-lowering score (combines potency and duration)
        glucose_score = self._calculate_glucose_lowering_score(potency_ratio, duration_ratio)
        
        # Pathway selectivity
        mapk_akt_ratio = normal_cell_result.get_mapk_akt_ratio()
        
        # Mutant rescue
        rescue_score = 0.0
        if mutant_cell_results:
            rescue_score = self._calculate_rescue_score(mutant_cell_results, insulin_result)
        
        # Mitogenicity/safety
        mitogenicity_score = 0.0
        if cancer_cell_result:
            mitogenicity_score = self._calculate_mitogenicity(
                cancer_cell_result, insulin_result
            )
        
        # Overall safety score
        safety_score = self._calculate_safety_score(
            mapk_akt_ratio, mitogenicity_score, normal_cell_result
        )
        
        # Classify construct
        classification = self._classify_construct(
            potency_ratio, mapk_akt_ratio, mitogenicity_score
        )
        
        return AssessmentMetrics(
            construct_id=construct_id,
            potency_vs_insulin=potency_ratio,
            duration_vs_insulin=duration_ratio,
            peak_response_ratio=peak_ratio,
            glucose_lowering_score=glucose_score,
            mutant_rescue_score=rescue_score,
            mitogenicity_score=mitogenicity_score,
            mapk_akt_ratio=mapk_akt_ratio,
            safety_score=safety_score,
            classification=classification,
        )
    
    def _calculate_potency(
        self,
        construct_result: SimulationResult,
        insulin_result: SimulationResult,
    ) -> float:
        """Calculate relative potency as AUC ratio."""
        construct_auc = construct_result.get_akt_auc()
        insulin_auc = insulin_result.get_akt_auc()
        
        if insulin_auc == 0:
            return 0.0
        
        return construct_auc / insulin_auc
    
    def _calculate_duration_ratio(
        self,
        construct_result: SimulationResult,
        insulin_result: SimulationResult,
    ) -> float:
        """Calculate relative duration of action."""
        construct_duration = self._get_duration(construct_result.akt_active, construct_result.timepoints)
        insulin_duration = self._get_duration(insulin_result.akt_active, insulin_result.timepoints)
        
        if insulin_duration == 0:
            return 0.0
        
        return construct_duration / insulin_duration
    
    def _get_duration(self, signal: np.ndarray, timepoints: np.ndarray) -> float:
        """Get duration of action (time above 50% max)."""
        if len(signal) == 0:
            return 0.0
        
        threshold = 0.5 * np.max(signal)
        above_threshold = signal > threshold
        
        if not np.any(above_threshold):
            return 0.0
        
        indices = np.where(above_threshold)[0]
        duration = timepoints[indices[-1]] - timepoints[indices[0]]
        
        return duration
    
    def _calculate_peak_ratio(
        self,
        construct_result: SimulationResult,
        insulin_result: SimulationResult,
    ) -> float:
        """Calculate peak response ratio."""
        construct_peak = np.max(construct_result.akt_active)
        insulin_peak = np.max(insulin_result.akt_active)
        
        if insulin_peak == 0:
            return 0.0
        
        return construct_peak / insulin_peak
    
    def _calculate_glucose_lowering_score(
        self,
        potency_ratio: float,
        duration_ratio: float,
    ) -> float:
        """
        Calculate predicted glucose-lowering efficacy.
        
        This combines potency and duration - prolonged glucose lowering
        is a key goal from the article.
        """
        # Weight duration more heavily for therapeutic benefit
        score = 0.4 * potency_ratio + 0.6 * duration_ratio
        return score
    
    def _calculate_rescue_score(
        self,
        mutant_results: List[SimulationResult],
        insulin_result: SimulationResult,
    ) -> float:
        """
        Calculate ability to rescue activity on disease-mutant receptors.
        
        Returns average activity across mutants relative to insulin on WT.
        """
        if not mutant_results:
            return 0.0
        
        insulin_auc = insulin_result.get_akt_auc()
        if insulin_auc == 0:
            return 0.0
        
        rescue_scores = []
        for mutant_result in mutant_results:
            mutant_auc = mutant_result.get_akt_auc()
            rescue_scores.append(mutant_auc / insulin_auc)
        
        return np.mean(rescue_scores)
    
    def _calculate_mitogenicity(
        self,
        cancer_result: SimulationResult,
        insulin_result: SimulationResult,
    ) -> float:
        """
        Calculate mitogenic potential on cancer cells.
        
        Higher values indicate MORE mitogenic (worse for safety).
        Article shows designed agonists avoid cancer cell proliferation.
        """
        # Use proliferation index ratio
        if insulin_result.proliferation_index == 0:
            return cancer_result.proliferation_index
        
        return cancer_result.proliferation_index / insulin_result.proliferation_index
    
    def _calculate_safety_score(
        self,
        mapk_akt_ratio: float,
        mitogenicity_score: float,
        result: SimulationResult,
    ) -> float:
        """
        Calculate overall safety score (0-1, higher is safer).
        
        Considers:
        - Low MAPK/AKT ratio (avoid proliferation)
        - Low mitogenicity on cancer cells
        - No excessive signaling
        """
        # Penalty for high MAPK/AKT ratio
        mapk_penalty = 1.0 if mapk_akt_ratio <= self.max_mapk_akt_ratio else (self.max_mapk_akt_ratio / mapk_akt_ratio)
        
        # Penalty for mitogenicity
        mito_penalty = 1.0 if mitogenicity_score <= self.max_proliferation_index else (self.max_proliferation_index / mitogenicity_score)
        
        # Combined safety score
        safety = (mapk_penalty * 0.6 + mito_penalty * 0.4)
        
        return min(max(safety, 0.0), 1.0)
    
    def _classify_construct(
        self,
        potency_ratio: float,
        mapk_akt_ratio: float,
        mitogenicity_score: float,
    ) -> ConstructClass:
        """
        Classify construct based on activity profile.
        
        - Super-agonist: >150% insulin potency
        - Full agonist: 80-150% insulin potency
        - Partial agonist: <80% insulin potency
        - Biased agonist: Strong pathway selectivity
        - Antagonist: Minimal activity
        """
        # Check for biased agonist (strong AKT preference)
        if mapk_akt_ratio < 0.3 and potency_ratio > 0.5:
            return ConstructClass.BIASED_AGONIST
        
        # Check potency
        if potency_ratio >= self.superagonist_threshold:
            return ConstructClass.SUPER_AGONIST
        elif potency_ratio >= 0.8:
            return ConstructClass.FULL_AGONIST
        elif potency_ratio >= self.partial_agonist_threshold:
            return ConstructClass.PARTIAL_AGONIST
        else:
            return ConstructClass.ANTAGONIST


class ConstructClassifier:
    """
    Classifier for ranking and selecting top constructs.
    """
    
    def __init__(self, config: Dict):
        """Initialize classifier."""
        self.config = config
        self.assessment_config = config.get('assessment', {})
    
    def rank_constructs(
        self,
        assessments: List[AssessmentMetrics],
        prioritize: str = 'efficacy',
    ) -> List[AssessmentMetrics]:
        """
        Rank constructs by specified criteria.
        
        Args:
            assessments: List of assessment metrics
            prioritize: 'efficacy', 'safety', or 'rescue'
        
        Returns:
            Sorted list of assessments
        """
        if prioritize == 'efficacy':
            # Rank by glucose-lowering score
            key = lambda a: a.glucose_lowering_score
        elif prioritize == 'safety':
            # Rank by safety score
            key = lambda a: a.safety_score
        elif prioritize == 'rescue':
            # Rank by mutant rescue
            key = lambda a: a.mutant_rescue_score
        else:
            # Balanced score
            key = lambda a: (a.glucose_lowering_score * 0.4 + 
                           a.safety_score * 0.4 + 
                           a.mutant_rescue_score * 0.2)
        
        return sorted(assessments, key=key, reverse=True)
    
    def filter_safe_constructs(
        self,
        assessments: List[AssessmentMetrics],
        min_safety_score: float = 0.7,
    ) -> List[AssessmentMetrics]:
        """Filter to only safe constructs."""
        return [a for a in assessments if a.safety_score >= min_safety_score]
    
    def get_super_agonists(
        self,
        assessments: List[AssessmentMetrics],
    ) -> List[AssessmentMetrics]:
        """Get constructs classified as super-agonists."""
        return [a for a in assessments if a.classification == ConstructClass.SUPER_AGONIST]
    
    def get_biased_agonists(
        self,
        assessments: List[AssessmentMetrics],
    ) -> List[AssessmentMetrics]:
        """Get biased agonists (pathway-selective)."""
        return [a for a in assessments if a.classification == ConstructClass.BIASED_AGONIST]
    
    def create_summary_table(
        self,
        assessments: List[AssessmentMetrics],
    ) -> pd.DataFrame:
        """
        Create summary DataFrame of all assessments.
        
        Returns:
            Pandas DataFrame with assessment data
        """
        data = [a.to_dict() for a in assessments]
        df = pd.DataFrame(data)
        
        return df
    
    def export_results(
        self,
        assessments: List[AssessmentMetrics],
        output_file: str,
    ) -> None:
        """Export assessment results to CSV."""
        df = self.create_summary_table(assessments)
        df.to_csv(output_file, index=False)
        logger.info(f"Exported {len(assessments)} assessments to {output_file}")


# Utility functions

def identify_best_constructs(
    assessments: List[AssessmentMetrics],
    top_n: int = 10,
) -> Dict[str, List[AssessmentMetrics]]:
    """
    Identify top constructs in different categories.
    
    Returns:
        Dictionary with categories and top constructs
    """
    classifier = ConstructClassifier({})
    
    results = {
        'top_efficacy': classifier.rank_constructs(assessments, 'efficacy')[:top_n],
        'top_safety': classifier.rank_constructs(assessments, 'safety')[:top_n],
        'top_rescue': classifier.rank_constructs(assessments, 'rescue')[:top_n],
        'super_agonists': classifier.get_super_agonists(assessments),
        'biased_agonists': classifier.get_biased_agonists(assessments),
    }
    
    return results


def compare_to_benchmarks(
    assessment: AssessmentMetrics,
    benchmarks: Dict[str, float],
) -> Dict[str, str]:
    """
    Compare construct to benchmark values.
    
    Args:
        assessment: Assessment metrics
        benchmarks: Dictionary of benchmark values (e.g., from known analogues)
    
    Returns:
        Dictionary with comparison results
    """
    comparisons = {}
    
    for key, benchmark_value in benchmarks.items():
        if hasattr(assessment, key):
            construct_value = getattr(assessment, key)
            if construct_value > benchmark_value:
                comparisons[key] = "Better than benchmark"
            elif construct_value == benchmark_value:
                comparisons[key] = "Equal to benchmark"
            else:
                comparisons[key] = "Below benchmark"
    
    return comparisons
