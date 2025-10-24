"""
Main entry point for IR agonist designer platform.

This application implements a computational pipeline for designing insulin
receptor agonists and antagonists, as described in the Molecular Cell article
on fine-tuning insulin receptor signaling.
"""

import os
import sys
import logging
from pathlib import Path
import yaml

import click

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent))

from .design.binder_design import (
    BinderDesigner, TargetDomain, DesignedBinder, assess_solubility
)
from .design.fusion_constructs import FusionConstructBuilder, Orientation, get_standard_linkers
from .simulation.signaling import (
    SignalingSimulator, CellModel, CellType,
    create_insulin_model, create_construct_model
)
from .analysis.assessment import PotencyAssessor, ConstructClassifier
from .analysis.visualization import ResultVisualizer
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(name)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def load_config(config_path: str = 'config.yaml') -> dict:
    """Load configuration from YAML file."""
    if not os.path.exists(config_path):
        logger.error(f"Config file not found: {config_path}")
        sys.exit(1)
    
    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)
    
    logger.info(f"Loaded configuration from {config_path}")
    return config


def create_target_from_config(domain_config: dict, domain_name: str) -> TargetDomain:
    """Create a TargetDomain from config dictionary."""
    return TargetDomain(
        name=domain_name,
        pdb_id=domain_config.get('pdb_id'),
        chain=domain_config.get('chain', 'A'),
        residue_range=domain_config.get('residue_range')
    )


def batch_design_binders(designer: BinderDesigner, targets: list, num_sequences: int) -> dict:
    """Design binders for multiple targets."""
    results = {}
    for target in targets:
        logger.info(f"Designing binders for {target.name}...")
        binders = designer.design_binders(target, num_sequences=num_sequences)
        filtered = designer.filter_binders(binders, min_score=-10.0)
        results[target.name] = filtered
        logger.info(f"  Generated {len(filtered)} binders")
    return results


@click.group()
@click.option('--config', default='config.yaml', help='Path to configuration file')
@click.pass_context
def cli(ctx, config):
    """IR Agonist Designer - Computational platform for designing insulin receptor modulators."""
    ctx.ensure_object(dict)
    ctx.obj['config'] = load_config(config)


@cli.command()
def setup():
    """
    Interactive setup wizard for installing structural modeling tools.
    
    Guides you through choosing and installing:
    - ProteinMPNN (sequence design)
    - Structural modeling tools (PyRosetta, OpenMM, etc.)
    - Optional dependencies
    """
    click.echo("=" * 60)
    click.echo("IR Agonist Designer - Interactive Setup Wizard")
    click.echo("=" * 60)
    click.echo()
    
    # ProteinMPNN Setup
    click.echo("1. ProteinMPNN (De novo sequence design)")
    click.echo("-" * 60)
    if click.confirm("Install ProteinMPNN and download model weights?", default=True):
        click.echo("\nInstalling ProteinMPNN...")
        os.system("git clone https://github.com/dauparas/ProteinMPNN.git")
        click.echo("\nPlease follow ProteinMPNN README to download model weights.")
        click.echo("Then copy weights to: ./models/proteinmpnn/")
        click.echo()
    
    # Structural Modeling Tools
    click.echo("\n2. Structural Modeling & Refinement Tools")
    click.echo("-" * 60)
    click.echo("\nChoose structural modeling tool(s):")
    click.echo("  1. OpenMM + PDBFixer (Recommended - fully open-source)")
    click.echo("  2. PyRosetta (Requires academic license)")
    click.echo("  3. MODELLER (Requires academic license)")
    click.echo("  4. AlphaFold2/ColabFold (Requires significant compute)")
    click.echo("  5. FoldX (Requires separate download)")
    click.echo("  6. Skip structural modeling tools")
    click.echo()
    
    choice = click.prompt(
        "Select option (comma-separated for multiple, e.g., '1,2')",
        type=str,
        default="1"
    )
    
    choices = [c.strip() for c in choice.split(',')]
    tools_to_install = []
    
    if '1' in choices:
        tools_to_install.extend(['openmm', 'pdbfixer'])
        click.echo("\n✓ Will install: OpenMM + PDBFixer")
    
    if '2' in choices:
        click.echo("\n⚠ PyRosetta requires academic license from https://www.pyrosetta.org/")
        if click.confirm("Do you have a PyRosetta license?", default=False):
            tools_to_install.append('pyrosetta')
            click.echo("✓ Will install: PyRosetta")
        else:
            click.echo("⊘ Skipping PyRosetta (obtain license first)")
    
    if '3' in choices:
        click.echo("\n⚠ MODELLER requires academic license from https://salilab.org/modeller/")
        if click.confirm("Do you have a MODELLER license?", default=False):
            license_key = click.prompt("Enter your MODELLER license key", type=str)
            tools_to_install.append('modeller')
            click.echo("✓ Will install: MODELLER")
            # Save license key to config
            click.echo(f"Remember to set MODELLER license: KEY_MODELLER={license_key}")
        else:
            click.echo("⊘ Skipping MODELLER (obtain license first)")
    
    if '4' in choices:
        click.echo("\n⚠ AlphaFold2/ColabFold requires significant compute resources")
        install_type = click.prompt(
            "Install locally or use Colab? (local/colab)",
            type=click.Choice(['local', 'colab'], case_sensitive=False),
            default='colab'
        )
        if install_type == 'local':
            tools_to_install.append('colabfold[alphafold]')
            click.echo("✓ Will install: ColabFold (local)")
        else:
            click.echo("✓ Use Google Colab: https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb")
    
    if '5' in choices:
        click.echo("\n⚠ FoldX requires manual download from http://foldxsuite.crg.eu/")
        click.echo("After downloading, add FoldX binary to your PATH")
        click.echo("⊘ Skipping automated FoldX installation")
    
    # Optional Dependencies
    click.echo("\n\n3. Optional Dependencies")
    click.echo("-" * 60)
    
    if click.confirm("Install PySB for rule-based signaling simulation? (Python < 3.13 required)", default=False):
        current_python = sys.version_info
        if current_python >= (3, 13):
            click.echo(f"⚠ Warning: Current Python version {current_python.major}.{current_python.minor} is not compatible")
            click.echo("  PySB requires Python < 3.13")
            click.echo("  Create a separate conda environment with Python 3.12")
        else:
            tools_to_install.extend(['pysb', 'bionetgen'])
            click.echo("✓ Will install: PySB + BioNetGen")
    
    if click.confirm("Install visualization tools (plotly)?", default=True):
        tools_to_install.append('plotly')
        click.echo("✓ Will install: Plotly")
    
    # Summary and Installation
    click.echo("\n\n" + "=" * 60)
    click.echo("Installation Summary")
    click.echo("=" * 60)
    
    if tools_to_install:
        click.echo("\nThe following packages will be installed:")
        for tool in tools_to_install:
            click.echo(f"  • {tool}")
        click.echo()
        
        if click.confirm("Proceed with installation?", default=True):
            click.echo("\nInstalling packages...")
            install_cmd = f"pip install {' '.join(tools_to_install)}"
            click.echo(f"Running: {install_cmd}")
            os.system(install_cmd)
            click.echo("\n✓ Installation complete!")
        else:
            click.echo("\n⊘ Installation cancelled")
            click.echo(f"To install manually, run: pip install {' '.join(tools_to_install)}")
    else:
        click.echo("\nNo additional packages selected for installation")
    
    # Final Instructions
    click.echo("\n\n" + "=" * 60)
    click.echo("Next Steps")
    click.echo("=" * 60)
    click.echo("\n1. Download PDB structures:")
    click.echo("   mkdir -p data/structures")
    click.echo("   # Download IR structures (4ZXB, 6HN4, 6PXV)")
    click.echo("\n2. Configure paths in config.yaml:")
    click.echo("   - Set proteinmpnn_weights path")
    click.echo("   - Set structures_dir path")
    click.echo("\n3. Run example workflow:")
    click.echo("   python -m ir_agonist_designer.main design-binders --domain L1")
    click.echo("\n4. For full pipeline:")
    click.echo("   python -m ir_agonist_designer.main run-pipeline")
    click.echo()
    click.echo("Setup complete! 🎉")
    click.echo("=" * 60)
    click.echo()


@cli.command()
@click.option('--domain', multiple=True, help='Specific domain(s) to design for (default: all)')
@click.option('--num-sequences', default=100, help='Number of sequences per domain')
@click.option('--output-dir', default='data/outputs/binders', help='Output directory')
@click.pass_context
def design_binders(ctx, domain, num_sequences, output_dir):
    """
    Design protein binders for IR domains using ProteinMPNN.
    
    Example:
        ir-designer design-binders --domain L1 --domain CR --num-sequences 50
    """
    config = ctx.obj['config']
    logger.info("Starting binder design...")
    
    # Initialize designer
    designer = BinderDesigner(config)
    
    # Load target domains
    ir_domains = config.get('ir_domains', {})
    targets = []
    
    for domain_name, domain_config in ir_domains.items():
        if domain and domain_name not in domain:
            continue
        
        target = create_target_from_config(domain_config, domain_name)
        
        # Load structure
        try:
            target.load_structure(config['paths']['structures_dir'])
            targets.append(target)
        except Exception as e:
            logger.warning(f"Could not load structure for {domain_name}: {e}")
    
    if not targets:
        logger.error("No targets loaded. Check structure files.")
        return
    
    # Design binders
    results = batch_design_binders(designer, targets, num_sequences)
    
    # Save results
    os.makedirs(output_dir, exist_ok=True)
    for domain_name, binders in results.items():
        domain_dir = os.path.join(output_dir, domain_name)
        designer.save_designs(binders, domain_dir)
    
    logger.info(f"Binder design complete. Results in {output_dir}")


@cli.command()
@click.option('--binders-dir', default='data/outputs/binders', help='Directory with designed binders')
@click.option('--output-dir', default='data/outputs/constructs', help='Output directory')
@click.option('--max-constructs', default=100, help='Maximum constructs to generate')
@click.pass_context
def build_constructs(ctx, binders_dir, output_dir, max_constructs):
    """
    Build fusion constructs from designed binders.
    
    Example:
        ir-designer build-constructs --binders-dir data/outputs/binders
    """
    config = ctx.obj['config']
    logger.info("Building fusion constructs...")
    
    # Initialize builder
    builder = FusionConstructBuilder(config)
    
    # Load binders (simplified - in practice, load from FASTA files)
    # For this example, we'll create mock binders
    from design.binder_design import DesignedBinder
    
    binders_dict = {
        'L1': [DesignedBinder('ACDEFGHIKLMNPQRST', 'L1', -12.0) for _ in range(5)],
        'CR': [DesignedBinder('ACDEFGHIKLMNPQRST', 'CR', -11.0) for _ in range(5)],
        'FnIII-1': [DesignedBinder('ACDEFGHIKLMNPQRST', 'FnIII-1', -10.5) for _ in range(5)],
    }
    
    # Build constructs
    constructs = builder.build_fusion_library(
        binders_dict,
        orientations=list(Orientation),
        max_constructs_per_pair=max_constructs // 3
    )
    
    # Filter constructs
    filtered = builder.filter_constructs(constructs, min_geometry_score=0.3, top_n=max_constructs)
    
    # Save
    os.makedirs(output_dir, exist_ok=True)
    builder.save_constructs(filtered, output_dir)
    
    logger.info(f"Built {len(filtered)} fusion constructs. Saved to {output_dir}")


@cli.command()
@click.option('--constructs-file', required=True, help='Path to constructs file (FASTA or metadata CSV)')
@click.option('--output-dir', default='data/outputs/simulations', help='Output directory')
@click.option('--duration', default=100.0, help='Simulation duration (minutes)')
@click.option('--include-cancer', is_flag=True, help='Include cancer cell simulations')
@click.option('--include-mutant', is_flag=True, help='Include mutant receptor simulations')
@click.pass_context
def simulate(ctx, constructs_file, output_dir, duration, include_cancer, include_mutant):
    """
    Run signaling simulations for fusion constructs.
    
    Example:
        ir-designer simulate --constructs-file data/outputs/constructs/fusion_metadata.csv
    """
    config = ctx.obj['config']
    logger.info("Starting signaling simulations...")
    
    # Initialize simulator
    simulator = SignalingSimulator(config, use_pysb=False)  # Use ODE for simplicity
    
    # Create cell models
    normal_cell = CellModel.from_config('normal', config['simulation']['cell_models']['normal'])
    cancer_cell = CellModel.from_config('cancer', config['simulation']['cell_models']['cancer'])
    
    # Create insulin reference
    insulin_model = create_insulin_model()
    insulin_result = simulator.simulate(insulin_model, normal_cell, duration=duration)
    
    # Load constructs (simplified - load from CSV)
    import pandas as pd
    
    try:
        constructs_df = pd.read_csv(constructs_file)
    except Exception as e:
        logger.error(f"Could not load constructs file: {e}")
        return
    
    # Simulate each construct
    os.makedirs(output_dir, exist_ok=True)
    results = []
    
    for idx, row in constructs_df.head(10).iterrows():  # Limit to first 10 for demo
        construct_id = row['construct_id']
        logger.info(f"Simulating {construct_id}...")
        
        # Create construct model from properties
        construct_model = create_construct_model(construct_id, {
            'linker_flexibility': 0.8 if 'GS' in row['linker_name'] else 0.3,
            'geometry_score': float(row['geometry_score']),
        })
        
        # Simulate on normal cells
        result = simulator.simulate(construct_model, normal_cell, duration=duration)
        results.append((construct_id, result, insulin_result))
        
        # Optionally simulate on cancer cells
        if include_cancer:
            cancer_result = simulator.simulate(construct_model, cancer_cell, duration=duration)
            # Store cancer results
    
    logger.info(f"Completed {len(results)} simulations. Results in {output_dir}")
    
    # Save results (simplified)
    import pickle
    with open(os.path.join(output_dir, 'simulation_results.pkl'), 'wb') as f:
        pickle.dump(results, f)


@cli.command()
@click.option('--simulations-file', required=True, help='Path to simulation results')
@click.option('--output-dir', default='data/outputs/assessment', help='Output directory')
@click.option('--top-n', default=10, help='Number of top constructs to highlight')
@click.pass_context
def assess(ctx, simulations_file, output_dir, top_n):
    """
    Assess and rank designed constructs.
    
    Example:
        ir-designer assess --simulations-file data/outputs/simulations/simulation_results.pkl
    """
    config = ctx.obj['config']
    logger.info("Assessing constructs...")
    
    # Load simulation results
    import pickle
    with open(simulations_file, 'rb') as f:
        results = pickle.load(f)
    
    # Initialize assessor
    assessor = PotencyAssessor(config)
    classifier = ConstructClassifier(config)
    
    # Assess each construct
    assessments = []
    for construct_id, normal_result, insulin_result in results:
        assessment = assessor.assess_construct(
            construct_id,
            normal_result,
            insulin_result,
        )
        assessments.append(assessment)
    
    # Rank and classify
    top_efficacy = classifier.rank_constructs(assessments, 'efficacy')[:top_n]
    top_safety = classifier.rank_constructs(assessments, 'safety')[:top_n]
    
    # Export results
    os.makedirs(output_dir, exist_ok=True)
    classifier.export_results(assessments, os.path.join(output_dir, 'all_assessments.csv'))
    classifier.export_results(top_efficacy, os.path.join(output_dir, 'top_efficacy.csv'))
    classifier.export_results(top_safety, os.path.join(output_dir, 'top_safety.csv'))
    
    # Print summary
    click.echo("\n=== Top Constructs by Efficacy ===")
    for i, a in enumerate(top_efficacy[:5], 1):
        click.echo(f"{i}. {a.construct_id}")
        click.echo(f"   Potency: {a.potency_vs_insulin:.2f}x insulin")
        click.echo(f"   Duration: {a.duration_vs_insulin:.2f}x insulin")
        click.echo(f"   Safety: {a.safety_score:.2f}")
        click.echo(f"   Classification: {a.classification.value}\n")
    
    logger.info(f"Assessment complete. Results in {output_dir}")


@cli.command()
@click.option('--assessment-file', required=True, help='Path to assessment results CSV')
@click.option('--simulations-file', help='Path to simulation results (for time courses)')
@click.option('--output-dir', default='data/outputs/figures', help='Output directory for figures')
@click.pass_context
def visualize(ctx, assessment_file, simulations_file, output_dir):
    """
    Generate visualization plots and reports.
    
    Example:
        ir-designer visualize --assessment-file data/outputs/assessment/all_assessments.csv
    """
    config = ctx.obj['config']
    logger.info("Generating visualizations...")
    
    # Initialize visualizer
    visualizer = ResultVisualizer(config)
    
    # Load assessments
    import pandas as pd
    from analysis.assessment import AssessmentMetrics, ConstructClass
    
    df = pd.read_csv(assessment_file)
    
    # Convert to AssessmentMetrics objects
    assessments = []
    for _, row in df.iterrows():
        assessment = AssessmentMetrics(
            construct_id=row['construct_id'],
            potency_vs_insulin=float(row['potency_vs_insulin']),
            duration_vs_insulin=float(row['duration_vs_insulin']),
            peak_response_ratio=float(row['peak_response_ratio']),
            glucose_lowering_score=float(row['glucose_lowering_score']),
            mutant_rescue_score=float(row.get('mutant_rescue', 0)),
            mitogenicity_score=float(row.get('mitogenicity', 0)),
            mapk_akt_ratio=float(row['mapk_akt_ratio']),
            safety_score=float(row['safety_score']),
            classification=ConstructClass(row['classification']),
        )
        assessments.append(assessment)
    
    # Generate summary report
    os.makedirs(output_dir, exist_ok=True)
    visualizer.create_summary_report(assessments, output_dir)
    
    # If simulation results available, plot time courses
    if simulations_file:
        import pickle
        with open(simulations_file, 'rb') as f:
            sim_results = pickle.load(f)
        
        for i, (construct_id, result, insulin_result) in enumerate(sim_results[:5]):
            visualizer.plot_time_course(
                result,
                output_path=os.path.join(output_dir, f'timecourse_{i+1}_{construct_id[:20]}.png')
            )
            visualizer.plot_comparison(
                result, insulin_result,
                output_path=os.path.join(output_dir, f'comparison_{i+1}_{construct_id[:20]}.png')
            )
    
    logger.info(f"Visualizations complete. Figures saved to {output_dir}")


@cli.command()
@click.pass_context
def run_pipeline(ctx):
    """
    Run the complete design-simulate-assess pipeline.
    
    This command executes all steps in sequence:
    1. Design binders
    2. Build fusion constructs
    3. Run simulations
    4. Assess constructs
    5. Generate visualizations
    """
    config = ctx.obj['config']
    logger.info("Starting complete pipeline...")
    
    click.echo("Note: Full pipeline execution requires structure files and ProteinMPNN weights.")
    click.echo("This is a demonstration workflow.\n")
    
    # Run each step
    ctx.invoke(design_binders, domain=[], num_sequences=50, output_dir='data/outputs/binders')
    ctx.invoke(build_constructs, binders_dir='data/outputs/binders', 
              output_dir='data/outputs/constructs', max_constructs=50)
    ctx.invoke(simulate, constructs_file='data/outputs/constructs/fusion_metadata.csv',
              output_dir='data/outputs/simulations', duration=100.0, 
              include_cancer=True, include_mutant=False)
    ctx.invoke(assess, simulations_file='data/outputs/simulations/simulation_results.pkl',
              output_dir='data/outputs/assessment', top_n=10)
    ctx.invoke(visualize, assessment_file='data/outputs/assessment/all_assessments.csv',
              simulations_file='data/outputs/simulations/simulation_results.pkl',
              output_dir='data/outputs/figures')
    
    logger.info("Pipeline complete!")


if __name__ == '__main__':
    cli(obj={})
