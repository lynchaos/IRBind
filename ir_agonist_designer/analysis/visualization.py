"""
Visualization module for plotting simulation results and assessments.

This module provides:
- Time-course plots for signaling pathways
- Comparison plots (construct vs insulin)
- Summary heatmaps and bar charts
- Publication-quality figures
"""

import logging
import os
from typing import List, Optional, Dict, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
import seaborn as sns

from ..simulation.signaling import SimulationResult
from .assessment import AssessmentMetrics, ConstructClass

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class ResultVisualizer:
    """
    Main visualization class for generating plots and figures.
    
    Follows the guideline: one plot per figure for clarity.
    """
    
    def __init__(self, config: Dict):
        """
        Initialize visualizer.
        
        Args:
            config: Configuration dictionary with visualization settings
        """
        self.config = config
        self.viz_config = config.get('visualization', {})
        
        # Set style
        self.dpi = self.viz_config.get('dpi', 300)
        self.format = self.viz_config.get('figure_format', 'png')
        self.color_scheme = self.viz_config.get('color_scheme', 'Set2')
        
        # Apply style
        plt.style.use('seaborn-v0_8-darkgrid')
        sns.set_palette(self.color_scheme)
    
    def plot_time_course(
        self,
        result: SimulationResult,
        output_path: Optional[str] = None,
        show_legend: bool = True,
    ) -> plt.Figure:
        """
        Plot time course of all signaling components.
        
        Args:
            result: Simulation result to plot
            output_path: Path to save figure (optional)
            show_legend: Whether to show legend
        
        Returns:
            Matplotlib figure
        """
        fig, axes = plt.subplots(2, 2, figsize=(12, 10))
        fig.suptitle(f"Signaling Time Course: {result.metadata.get('construct', 'Unknown')}", 
                     fontsize=14, fontweight='bold')
        
        # Receptor activation
        axes[0, 0].plot(result.timepoints, result.receptor_active, 'b-', linewidth=2)
        axes[0, 0].set_xlabel('Time (min)')
        axes[0, 0].set_ylabel('Active Receptor (nM)')
        axes[0, 0].set_title('IR Autophosphorylation')
        axes[0, 0].grid(True, alpha=0.3)
        
        # AKT activation
        axes[0, 1].plot(result.timepoints, result.akt_active, 'g-', linewidth=2)
        axes[0, 1].set_xlabel('Time (min)')
        axes[0, 1].set_ylabel('Active AKT (nM)')
        axes[0, 1].set_title('AKT Pathway Activation')
        axes[0, 1].grid(True, alpha=0.3)
        
        # MAPK activation
        axes[1, 0].plot(result.timepoints, result.mapk_active, 'r-', linewidth=2)
        axes[1, 0].set_xlabel('Time (min)')
        axes[1, 0].set_ylabel('Active MAPK (nM)')
        axes[1, 0].set_title('MAPK Pathway Activation')
        axes[1, 0].grid(True, alpha=0.3)
        
        # Internalization
        axes[1, 1].plot(result.timepoints, result.internalized, 'm-', linewidth=2)
        axes[1, 1].set_xlabel('Time (min)')
        axes[1, 1].set_ylabel('Internalized Receptor (nM)')
        axes[1, 1].set_title('Receptor Trafficking')
        axes[1, 1].grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if output_path:
            fig.savefig(output_path, dpi=self.dpi, bbox_inches='tight')
            logger.info(f"Saved time course plot to {output_path}")
        
        return fig
    
    def plot_comparison(
        self,
        construct_result: SimulationResult,
        insulin_result: SimulationResult,
        pathway: str = 'AKT',
        output_path: Optional[str] = None,
    ) -> plt.Figure:
        """
        Plot comparison between construct and insulin.
        
        Args:
            construct_result: Construct simulation result
            insulin_result: Insulin simulation result
            pathway: Which pathway to plot ('AKT', 'MAPK', 'Receptor')
            output_path: Path to save figure
        
        Returns:
            Matplotlib figure
        """
        fig, ax = plt.subplots(figsize=(10, 6))
        
        # Select data based on pathway
        if pathway.upper() == 'AKT':
            construct_data = construct_result.akt_active
            insulin_data = insulin_result.akt_active
            ylabel = 'Active AKT (nM)'
            title = 'AKT Activation: Construct vs Insulin'
        elif pathway.upper() == 'MAPK':
            construct_data = construct_result.mapk_active
            insulin_data = insulin_result.mapk_active
            ylabel = 'Active MAPK (nM)'
            title = 'MAPK Activation: Construct vs Insulin'
        else:  # Receptor
            construct_data = construct_result.receptor_active
            insulin_data = insulin_result.receptor_active
            ylabel = 'Active Receptor (nM)'
            title = 'IR Activation: Construct vs Insulin'
        
        # Plot both
        ax.plot(construct_result.timepoints, construct_data, 
                'b-', linewidth=2.5, label=construct_result.metadata.get('construct', 'Construct'))
        ax.plot(insulin_result.timepoints, insulin_data, 
                'k--', linewidth=2.5, label='Native Insulin')
        
        ax.set_xlabel('Time (min)', fontsize=12)
        ax.set_ylabel(ylabel, fontsize=12)
        ax.set_title(title, fontsize=14, fontweight='bold')
        ax.legend(loc='best', fontsize=11)
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if output_path:
            fig.savefig(output_path, dpi=self.dpi, bbox_inches='tight')
            logger.info(f"Saved comparison plot to {output_path}")
        
        return fig
    
    def plot_assessment_summary(
        self,
        assessments: List[AssessmentMetrics],
        top_n: int = 20,
        output_path: Optional[str] = None,
    ) -> plt.Figure:
        """
        Plot summary bar chart of top constructs.
        
        Args:
            assessments: List of assessment metrics
            top_n: Number of top constructs to show
            output_path: Path to save figure
        
        Returns:
            Matplotlib figure
        """
        # Sort by glucose-lowering score
        sorted_assessments = sorted(assessments, 
                                   key=lambda a: a.glucose_lowering_score, 
                                   reverse=True)[:top_n]
        
        # Prepare data
        constructs = [a.construct_id[:30] for a in sorted_assessments]  # Truncate long names
        scores = [a.glucose_lowering_score for a in sorted_assessments]
        safety = [a.safety_score for a in sorted_assessments]
        
        # Create figure
        fig, ax = plt.subplots(figsize=(12, 8))
        
        x = np.arange(len(constructs))
        width = 0.35
        
        bars1 = ax.bar(x - width/2, scores, width, label='Glucose-Lowering Score', alpha=0.8)
        bars2 = ax.bar(x + width/2, safety, width, label='Safety Score', alpha=0.8)
        
        ax.set_xlabel('Construct', fontsize=12)
        ax.set_ylabel('Score', fontsize=12)
        ax.set_title(f'Top {top_n} Constructs by Efficacy', fontsize=14, fontweight='bold')
        ax.set_xticks(x)
        ax.set_xticklabels(constructs, rotation=45, ha='right', fontsize=9)
        ax.legend(fontsize=11)
        ax.grid(True, axis='y', alpha=0.3)
        ax.set_ylim(0, max(max(scores), max(safety)) * 1.1)
        
        plt.tight_layout()
        
        if output_path:
            fig.savefig(output_path, dpi=self.dpi, bbox_inches='tight')
            logger.info(f"Saved assessment summary to {output_path}")
        
        return fig
    
    def plot_pathway_selectivity(
        self,
        assessments: List[AssessmentMetrics],
        output_path: Optional[str] = None,
    ) -> plt.Figure:
        """
        Plot pathway selectivity (MAPK vs AKT) for constructs.
        
        Args:
            assessments: List of assessment metrics
            output_path: Path to save figure
        
        Returns:
            Matplotlib figure
        """
        fig, ax = plt.subplots(figsize=(10, 8))
        
        # Prepare data
        potencies = [a.potency_vs_insulin for a in assessments]
        mapk_ratios = [a.mapk_akt_ratio for a in assessments]
        classifications = [a.classification for a in assessments]
        
        # Color by classification
        color_map = {
            ConstructClass.SUPER_AGONIST: 'green',
            ConstructClass.FULL_AGONIST: 'blue',
            ConstructClass.PARTIAL_AGONIST: 'orange',
            ConstructClass.BIASED_AGONIST: 'purple',
            ConstructClass.ANTAGONIST: 'red',
        }
        colors = [color_map[c] for c in classifications]
        
        # Scatter plot
        scatter = ax.scatter(potencies, mapk_ratios, c=colors, s=100, alpha=0.6, edgecolors='black')
        
        # Reference lines
        ax.axhline(y=0.8, color='red', linestyle='--', alpha=0.5, label='Safety threshold')
        ax.axvline(x=1.0, color='gray', linestyle='--', alpha=0.5, label='Insulin potency')
        
        ax.set_xlabel('Potency vs Insulin (AKT AUC ratio)', fontsize=12)
        ax.set_ylabel('MAPK/AKT Activation Ratio', fontsize=12)
        ax.set_title('Pathway Selectivity vs Potency', fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3)
        
        # Custom legend
        from matplotlib.patches import Patch
        legend_elements = [Patch(facecolor=color, label=class_type.value) 
                          for class_type, color in color_map.items()]
        ax.legend(handles=legend_elements, loc='upper right', fontsize=10)
        
        plt.tight_layout()
        
        if output_path:
            fig.savefig(output_path, dpi=self.dpi, bbox_inches='tight')
            logger.info(f"Saved selectivity plot to {output_path}")
        
        return fig
    
    def plot_safety_profile(
        self,
        assessments: List[AssessmentMetrics],
        output_path: Optional[str] = None,
    ) -> plt.Figure:
        """
        Plot safety profile (mitogenicity vs potency).
        
        Args:
            assessments: List of assessment metrics
            output_path: Path to save figure
        
        Returns:
            Matplotlib figure
        """
        fig, ax = plt.subplots(figsize=(10, 8))
        
        potencies = [a.potency_vs_insulin for a in assessments]
        mitogenicity = [a.mitogenicity_score for a in assessments]
        safety_scores = [a.safety_score for a in assessments]
        
        # Scatter with color by safety score
        scatter = ax.scatter(potencies, mitogenicity, c=safety_scores, 
                           s=100, alpha=0.7, cmap='RdYlGn', 
                           edgecolors='black', vmin=0, vmax=1)
        
        # Add colorbar
        cbar = plt.colorbar(scatter, ax=ax)
        cbar.set_label('Safety Score', fontsize=11)
        
        # Safety threshold line
        ax.axhline(y=1.2, color='red', linestyle='--', alpha=0.5, 
                  label='Proliferation threshold')
        
        ax.set_xlabel('Potency vs Insulin', fontsize=12)
        ax.set_ylabel('Mitogenicity Score (Cancer Cells)', fontsize=12)
        ax.set_title('Safety Profile: Potency vs Mitogenicity', fontsize=14, fontweight='bold')
        ax.legend(loc='upper right', fontsize=10)
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        if output_path:
            fig.savefig(output_path, dpi=self.dpi, bbox_inches='tight')
            logger.info(f"Saved safety profile to {output_path}")
        
        return fig
    
    def plot_mutant_rescue(
        self,
        assessments: List[AssessmentMetrics],
        output_path: Optional[str] = None,
    ) -> plt.Figure:
        """
        Plot mutant rescue capability.
        
        Args:
            assessments: List of assessment metrics
            output_path: Path to save figure
        
        Returns:
            Matplotlib figure
        """
        # Filter to constructs with rescue data
        with_rescue = [a for a in assessments if a.mutant_rescue_score > 0]
        
        if not with_rescue:
            logger.warning("No constructs with mutant rescue data")
            return None
        
        # Sort by rescue score
        sorted_assessments = sorted(with_rescue, 
                                   key=lambda a: a.mutant_rescue_score, 
                                   reverse=True)[:20]
        
        fig, ax = plt.subplots(figsize=(12, 8))
        
        constructs = [a.construct_id[:30] for a in sorted_assessments]
        rescue_scores = [a.mutant_rescue_score for a in sorted_assessments]
        
        bars = ax.barh(constructs, rescue_scores, alpha=0.7)
        
        # Color bars by score
        colors = ['green' if s >= 0.5 else 'orange' if s >= 0.3 else 'red' 
                 for s in rescue_scores]
        for bar, color in zip(bars, colors):
            bar.set_color(color)
        
        ax.axvline(x=0.3, color='red', linestyle='--', alpha=0.5, 
                  label='Minimum rescue threshold')
        
        ax.set_xlabel('Mutant Rescue Score', fontsize=12)
        ax.set_ylabel('Construct', fontsize=12)
        ax.set_title('Mutant Receptor Rescue Capability', fontsize=14, fontweight='bold')
        ax.legend(fontsize=10)
        ax.grid(True, axis='x', alpha=0.3)
        
        plt.tight_layout()
        
        if output_path:
            fig.savefig(output_path, dpi=self.dpi, bbox_inches='tight')
            logger.info(f"Saved mutant rescue plot to {output_path}")
        
        return fig
    
    def create_summary_report(
        self,
        assessments: List[AssessmentMetrics],
        output_dir: str,
    ) -> None:
        """
        Generate comprehensive summary report with multiple figures.
        
        Args:
            assessments: List of assessment metrics
            output_dir: Directory to save figures
        """
        os.makedirs(output_dir, exist_ok=True)
        
        logger.info(f"Generating summary report in {output_dir}")
        
        # Generate all plots
        self.plot_assessment_summary(assessments, 
                                    output_path=os.path.join(output_dir, 'summary_top_constructs.png'))
        
        self.plot_pathway_selectivity(assessments,
                                     output_path=os.path.join(output_dir, 'pathway_selectivity.png'))
        
        self.plot_safety_profile(assessments,
                                output_path=os.path.join(output_dir, 'safety_profile.png'))
        
        self.plot_mutant_rescue(assessments,
                               output_path=os.path.join(output_dir, 'mutant_rescue.png'))
        
        # Create summary table
        df = pd.DataFrame([a.to_dict() for a in assessments])
        df.to_csv(os.path.join(output_dir, 'assessment_summary.csv'), index=False)
        
        logger.info("Summary report complete")
    
    def display_dataframe(self, df: pd.DataFrame) -> None:
        """
        Display DataFrame in interactive format (for notebooks).
        
        Args:
            df: DataFrame to display
        """
        # For notebook environments, this could use ace_tools or similar
        # For now, just print
        print(df.to_string())


# Utility functions

def create_comparison_grid(
    results: List[SimulationResult],
    insulin_result: SimulationResult,
    output_path: str,
    max_plots: int = 9,
) -> None:
    """
    Create a grid of comparison plots.
    
    Args:
        results: List of construct simulation results
        insulin_result: Reference insulin result
        output_path: Path to save figure
        max_plots: Maximum number of subplots
    """
    n_results = min(len(results), max_plots)
    ncols = 3
    nrows = (n_results + ncols - 1) // ncols
    
    fig, axes = plt.subplots(nrows, ncols, figsize=(15, 5 * nrows))
    axes = axes.flatten() if nrows > 1 else [axes]
    
    for idx, result in enumerate(results[:max_plots]):
        ax = axes[idx]
        
        ax.plot(result.timepoints, result.akt_active, 'b-', linewidth=2, 
               label=result.metadata.get('construct', f'Construct {idx}')[:20])
        ax.plot(insulin_result.timepoints, insulin_result.akt_active, 'k--', 
               linewidth=2, label='Insulin')
        
        ax.set_xlabel('Time (min)')
        ax.set_ylabel('Active AKT (nM)')
        ax.set_title(result.metadata.get('construct', f'Construct {idx}')[:30])
        ax.legend(fontsize=8)
        ax.grid(True, alpha=0.3)
    
    # Hide unused subplots
    for idx in range(n_results, len(axes)):
        axes[idx].axis('off')
    
    plt.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches='tight')
    logger.info(f"Saved comparison grid to {output_path}")
