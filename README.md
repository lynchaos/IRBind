<div align="center">

# 🧬 IRBind

### **Insulin Receptor Binder Design Platform**

*Computational platform for designing insulin receptor agonists and antagonists using AI-powered protein design*

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/python-3.8+-blue.svg)](https://www.python.org/downloads/)
[![Code style: black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)
[![PRs Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg)](CONTRIBUTING.md)
[![Development Status](https://img.shields.io/badge/status-alpha-orange.svg)](https://github.com/lynchaos/IRBind)

> ⚠️ **Early Development Notice**: IRBind is in active development (v0.1.0-alpha). Expect bugs, incomplete features, and breaking changes. Contributions and feedback are welcome!

[Installation](#-installation) • [Quick Start](#-quick-start) • [Documentation](#-documentation) • [Examples](#-examples) • [Contributing](#-contributing)

</div>

---

## 📋 Overview

**IRBind** is a computational platform for designing insulin receptor (IR) agonists and antagonists. Built on state-of-the-art protein design methods, it enables researchers to create novel therapeutic candidates with fine-tuned signaling properties.

> **🚧 Project Status**: This is an **early-stage research tool** (v0.1.0-alpha) under active development. While the core functionality is implemented, users should expect:
> - Potential bugs and edge cases
> - Incomplete documentation in some areas
> - API changes in future versions
> - Limited testing coverage
> 
> **We encourage experimentation and welcome bug reports, feature requests, and contributions!**

Inspired by recent advances in computational protein engineering for receptor modulation (Molecular Cell, 2023), IRBind implements an end-to-end workflow from sequence design to functional assessment.

### ✨ Key Features

| Feature | Description |
|---------|-------------|
| 🎯 **De Novo Design** | ProteinMPNN-based sequence generation for IR extracellular domains (L1, CR, FnIII-1) |
| 🔗 **Fusion Engineering** | Construct binders with flexible linkers and multiple orientations |
| 🧬 **Signaling Simulation** | Model AKT and MAPK pathway activation with cell-type specificity |
| 📊 **Automated Assessment** | Rank designs by potency, safety, and pathway selectivity |
| 📈 **Rich Visualizations** | Publication-quality plots and comparative analyses |
| 🛠️ **Interactive Setup** | Guided wizard for tool selection and installation |

### 🎯 Scientific Applications

- **Therapeutic Development**: Design insulin receptor agonists with reduced mitogenic effects
- **Mutant Rescue**: Create binders that maintain activity on disease-associated receptor variants  
- **Pathway Bias**: Engineer constructs with selective AKT vs MAPK pathway activation
- **Basic Research**: Study insulin receptor structure-function relationships

---

## 🚀 Installation

### Quick Start (Recommended)

```bash
# Clone repository
git clone https://github.com/lynchaos/IRBind.git
cd IRBind

# Create virtual environment
conda create -n irbind python=3.10
conda activate irbind

# Install package
pip install -e .

# Run interactive setup wizard
python -m ir_agonist_designer.main setup
```

The interactive setup wizard will guide you through:
- ✅ Installing ProteinMPNN and downloading model weights
- ✅ Choosing structural modeling tools (OpenMM, PyRosetta, MODELLER, etc.)
- ✅ Installing optional dependencies (PySB, visualization tools)
- ✅ Configuration and next steps

### Manual Installation

```bash
# Clone and navigate to repository
git clone <repository-url>
cd protein_design

# Create virtual environment
```bash
# Using conda (recommended)
conda create -n irbind python=3.10
conda activate irbind

# Or using venv
python -m venv .venv
source .venv/bin/activate  # On macOS/Linux
# .venv\Scripts\activate  # On Windows
```

3. **Install dependencies**
```bash
pip install -r requirements.txt
pip install -e .
```

#### Installing ProteinMPNN (Required for de novo design)

```bash
# Clone ProteinMPNN repository
git clone https://github.com/dauparas/ProteinMPNN.git

# Download model weights (follow ProteinMPNN README instructions)
cd ProteinMPNN
# Download weights from https://files.ipd.uw.edu/pub/ProteinMPNN/

# Copy weights to your models directory
mkdir -p ../models/proteinmpnn
cp vanilla_model_weights/*.pt ../models/proteinmpnn/
cd ..
```

Update `config.yaml`:
```yaml
paths:
  proteinmpnn_weights: "./models/proteinmpnn/v_48_020.pt"
  structures_dir: "./data/structures"
```

#### Structural Modeling Tools (Optional)

#### Structural Modeling Tools (Optional)

Choose one or more based on your needs:

**🔧 OpenMM (Recommended)** - Fully open-source
```bash
pip install openmm pdbfixer
```

**🔧 PyRosetta** - Requires academic license  
Visit [pyrosetta.org](https://www.pyrosetta.org/) for license, then:
```bash
pip install pyrosetta
```

**🔧 MODELLER** - Requires academic license  
Visit [salilab.org/modeller](https://salilab.org/modeller/) for license key

**🔧 AlphaFold2/ColabFold** - For structure prediction
```bash
pip install colabfold[alphafold]  # Local installation
# Or use Google Colab (free GPU)
```

---

## 🎯 Quick Start

### Interactive Setup

```bash
python -m ir_agonist_designer.main setup
```

This wizard will help you install and configure all necessary tools.

### Basic Workflow

```bash
# 1. Design binders for IR domains
python -m ir_agonist_designer.main design-binders --domain L1 --num-sequences 100

# 2. Build fusion constructs
python -m ir_agonist_designer.main build-constructs

# 3. Run signaling simulations
python -m ir_agonist_designer.main simulate --constructs-file data/outputs/constructs/fusion_metadata.csv

# 4. Assess and rank designs
python -m ir_agonist_designer.main assess --simulations-file data/outputs/simulations/simulation_results.pkl

# 5. Generate visualizations
python -m ir_agonist_designer.main visualize --assessment-file data/outputs/assessment/all_assessments.csv

# Or run complete pipeline
python -m ir_agonist_designer.main run-pipeline
```

---

## 📖 Documentation

The platform provides a CLI with the following commands:

#### 1. Design Binders

Generate protein binders for IR domains:

```bash
python main.py design-binders \
    --domain L1 \
    --domain CR \
    --num-sequences 100 \
    --output-dir data/outputs/binders
```

**Options:**
- `--domain`: Specify domain(s) to design for (can use multiple times)
- `--num-sequences`: Number of sequences to generate per domain (default: 100)
- `--output-dir`: Output directory for designs

#### 2. Build Fusion Constructs

Create fusion constructs from designed binders:

```bash
python main.py build-constructs \
    --binders-dir data/outputs/binders \
    --max-constructs 100 \
    --output-dir data/outputs/constructs
```

**Options:**
- `--binders-dir`: Directory containing designed binders
- `--max-constructs`: Maximum number of constructs to generate
- `--output-dir`: Output directory

#### 3. Simulate Signaling

Run signaling pathway simulations:

```bash
python main.py simulate \
    --constructs-file data/outputs/constructs/fusion_metadata.csv \
    --duration 100 \
    --include-cancer \
    --include-mutant \
    --output-dir data/outputs/simulations
```

**Options:**
- `--constructs-file`: Path to constructs metadata CSV
- `--duration`: Simulation duration in minutes (default: 100)
- `--include-cancer`: Include cancer cell simulations
- `--include-mutant`: Include mutant receptor simulations
- `--output-dir`: Output directory

#### 4. Assess Constructs

Evaluate and rank designed constructs:

```bash
python main.py assess \
    --simulations-file data/outputs/simulations/simulation_results.pkl \
    --top-n 20 \
    --output-dir data/outputs/assessment
```

**Options:**
- `--simulations-file`: Path to simulation results
- `--top-n`: Number of top constructs to highlight
- `--output-dir`: Output directory

#### 5. Generate Visualizations

Create plots and reports:

```bash
python main.py visualize \
    --assessment-file data/outputs/assessment/all_assessments.csv \
    --simulations-file data/outputs/simulations/simulation_results.pkl \
    --output-dir data/outputs/figures
```

**Options:**
- `--assessment-file`: Path to assessment CSV
- `--simulations-file`: Path to simulation results (optional, for time courses)
- `--output-dir`: Output directory for figures

#### 6. Run Complete Pipeline

Execute all steps in sequence:

```bash
python main.py run-pipeline
```

This command runs the entire workflow from binder design through visualization.

### Python API

You can also use the modules directly in Python scripts or notebooks:

```python
import yaml
from design.binder_design import BinderDesigner, TargetDomain
from design.fusion_constructs import FusionConstructBuilder
from simulation.signaling import SignalingSimulator, create_insulin_model
from analysis.assessment import PotencyAssessor
from analysis.visualization import ResultVisualizer

# Load configuration
with open('config.yaml', 'r') as f:
    config = yaml.safe_load(f)

# Design binders
designer = BinderDesigner(config)
target = TargetDomain(name='L1', pdb_id='4ZXB', chain='A', residue_range=(1, 150))
target.load_structure('data/structures')
binders = designer.design_binders(target, num_sequences=100)

# Build constructs
builder = FusionConstructBuilder(config)
constructs = builder.build_fusion_library({'L1': binders[:10], 'CR': binders[:10]})

# Simulate
simulator = SignalingSimulator(config)
insulin_model = create_insulin_model()
results = simulator.simulate(insulin_model, cell_model, duration=100)

# Assess
assessor = PotencyAssessor(config)
assessment = assessor.assess_construct('construct_1', result, insulin_result)

# Visualize
visualizer = ResultVisualizer(config)
visualizer.plot_time_course(result, 'output.png')
```

## Configuration

Edit `config.yaml` to customize:

### Paths
```yaml
paths:
  data_dir: "./data"
  structures_dir: "./data/structures"
  proteinmpnn_weights: "./models/vanilla_model_weights/v_48_002.pt"
```

### IR Domain Definitions
```yaml
ir_domains:
  L1:
    pdb_id: "4ZXB"
    chain: "A"
    residue_range: [1, 150]
  CR:
    pdb_id: "4ZXB"
    chain: "A"
    residue_range: [151, 300]
```

### Linker Library
```yaml
linkers:
  - name: "GS_medium"
    sequence: "GGSGGSGGS"
    type: "flexible"
```

### Simulation Parameters
```yaml
simulation:
  duration: 100  # minutes
  k_on_insulin: 1e6
  k_autophosphorylation: 0.1
  cell_models:
    normal:
      akt_sensitivity: 1.0
      mapk_sensitivity: 0.5
```

### Assessment Thresholds
```yaml
assessment:
  superagonist_threshold: 1.5  # >150% insulin potency
  max_mapk_akt_ratio: 0.8     # Safety threshold
  min_rescue_activity: 0.3     # Mutant rescue threshold
```

## Scientific Background

This platform implements computational methods inspired by recent advances in insulin receptor modulation:

### Design Strategy

1. **Domain-Specific Binders**: Generate binders for individual IR extracellular domains (L1, CR, FnIII-1) using ProteinMPNN
2. **Fusion Engineering**: Combine binders in different orientations with varying linker flexibility to create constructs that stabilize distinct IR conformations
3. **Fine-Tuned Signaling**: Different constructs induce different autophosphorylation patterns and downstream pathway activation
4. **Therapeutic Optimization**: Identify constructs that:
   - Prolong glucose-lowering effects vs native insulin
   - Rescue activity on disease-mutant receptors
   - Avoid cancer cell proliferation (low MAPK/AKT ratio)

### Key Innovations

- **Pathway Bias**: Designed agonists can preferentially activate AKT (metabolic) over MAPK (proliferative) pathways
- **Mutant Rescue**: Some constructs maintain activity on receptors with diabetes-causing mutations
- **Safety Profile**: Lower mitogenic potential compared to native insulin

## Output Files

### Binder Design
- `designed_binders.fasta`: Sequences of designed binders
- Scoring and filtering metrics

### Fusion Constructs
- `fusion_constructs.fasta`: Sequences of all constructs
- `fusion_metadata.csv`: Detailed construct properties

### Simulations
- `simulation_results.pkl`: Time-course data for all pathways
- Individual trajectory files

### Assessment
- `all_assessments.csv`: Complete assessment metrics
- `top_efficacy.csv`: Top constructs by glucose-lowering score
- `top_safety.csv`: Safest constructs

### Visualizations
- `summary_top_constructs.png`: Bar chart of top performers
- `pathway_selectivity.png`: MAPK vs AKT activation scatter
- `safety_profile.png`: Mitogenicity vs potency
- `mutant_rescue.png`: Rescue capability comparison
- `timecourse_*.png`: Individual time-course plots
- `comparison_*.png`: Construct vs insulin comparisons

## Model Context Protocol (MCP) Integration

This project is designed to work with MCP servers for enhanced AI-agent integration:

### Recommended MCP Servers

1. **GitHub MCP Server** - For repository management and code snippets
2. **Filesystem MCP Server** - For secure local file operations

### Using with MCP

```bash
# Start MCP server (example)
mcp-use github filesystem

# AI agent can now interact with the codebase
# Example queries:
# - "Show me the binder design implementation"
# - "Run the design pipeline for L1 domain"
# - "Visualize the top 5 constructs"
```

## Open-Source Resources

This project integrates several open-source tools:

| Resource | Purpose | Repository |
|----------|---------|------------|
| **ProteinMPNN** | Sequence design | [dauparas/ProteinMPNN](https://github.com/dauparas/ProteinMPNN) |
| **PySB** | Systems biology modeling | [pysb/pysb](https://github.com/pysb/pysb) |
| **Biopython** | Bioinformatics utilities | [biopython/biopython](https://github.com/biopython/biopython) |
| **dl_binder_design** | ProteinMPNN-FastRelax pipeline | [nrbennet/dl_binder_design](https://github.com/nrbennet/dl_binder_design) |

## Examples

### Example 1: Design and Simulate a Single Domain

```python
from design.binder_design import BinderDesigner, TargetDomain
from simulation.signaling import SignalingSimulator, create_construct_model, CellModel

# Load target
target = TargetDomain('L1', '4ZXB', 'A', (1, 150))
target.load_structure('data/structures')

# Design
designer = BinderDesigner(config)
binders = designer.design_binders(target, num_sequences=50)
top_binder = designer.filter_binders(binders, top_n=1)[0]

# Simulate
simulator = SignalingSimulator(config)
cell = CellModel.from_config('normal', config['simulation']['cell_models']['normal'])
construct = create_construct_model('L1_binder', {'geometry_score': 0.9, 'linker_flexibility': 0.8})
result = simulator.simulate(construct, cell, duration=100)

# Results
print(f"Peak AKT activation: {result.akt_active.max():.2f} nM")
print(f"AKT AUC: {result.get_akt_auc():.2f}")
```

---

## 🗂️ Project Structure

```
irbind/
├── ir_agonist_designer/     # Main package
│   ├── design/              # Protein design modules
│   │   ├── binder_design.py      # ProteinMPNN binder generation
│   │   ├── proteinmpnn_designer.py  # ProteinMPNN integration
│   │   └── fusion_constructs.py  # Fusion construct builder
│   ├── simulation/          # Signaling simulation
│   │   └── signaling.py          # Pathway models
│   ├── analysis/            # Assessment and visualization
│   │   ├── assessment.py         # Potency and safety metrics
│   │   └── visualization.py      # Plotting utilities
│   └── main.py             # CLI entry point
├── data/                   # Data directory
│   ├── structures/              # PDB files for IR domains
│   └── outputs/                 # Generated results
├── models/                 # Model weights
│   └── proteinmpnn/            # ProteinMPNN weights
├── examples/               # Example workflows
├── tests/                  # Unit tests
├── config.yaml            # Configuration file
├── requirements.txt       # Python dependencies
├── setup.py              # Package setup
├── LICENSE               # MIT License
├── CONTRIBUTING.md       # Contribution guidelines
└── README.md            # This file
```

---

## 🤝 Contributing

We **actively welcome** contributions from the community! As an early-stage project, there are many opportunities to make an impact:

### 🐛 **Bug Reports & Issues**
Found a bug? That's expected in alpha software! Please report it:
- Check [existing issues](https://github.com/lynchaos/IRBind/issues) first
- Provide detailed reproduction steps
- Include your environment details
- Share error messages and logs

### ✨ **Feature Requests**
Have ideas for improvements? We want to hear them!
- Open a [feature request](https://github.com/lynchaos/IRBind/issues/new)
- Describe the use case
- Explain why it would be valuable

### 📝 **Documentation**
Documentation is never complete, especially for new projects:
- Fix typos and clarify instructions
- Add examples and tutorials
- Improve API documentation

### 🧪 **Code Contributions**
- New features and enhancements
- Bug fixes
- Test coverage improvements
- Performance optimizations

Please see our [Contributing Guide](CONTRIBUTING.md) for details on:
- Code of conduct
- Development setup
- Pull request process
- Coding standards

### Quick Contribution Workflow

```bash
# Fork and clone
git clone https://github.com/lynchaos/IRBind.git
cd IRBind

# Create feature branch
git checkout -b feature/amazing-feature

# Make changes, test, and commit
git commit -m "feat: add amazing feature"

# Push and create PR
git push origin feature/amazing-feature
```

---

## 📄 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

**Third-party tools used by IRBind have their own licenses:**
- ProteinMPNN: MIT License
- BioPython: BSD 3-Clause License
- PySB: BSD 2-Clause License

---

## 📚 Citation

If you use IRBind in your research, please cite:

```bibtex
@software{irbind2025,
  title = {IRBind: Insulin Receptor Binder Design Platform},
  author = {Yaylali, Kemal},
  year = {2025},
  url = {https://github.com/lynchaos/IRBind},
  version = {0.1.0}
}
```

**Please also cite the underlying methods:**

```bibtex
@article{dauparas2022proteinmpnn,
  title={Robust deep learning--based protein sequence design using ProteinMPNN},
  author={Dauparas, J and Anishchenko, I and Bennett, N and Bai, H and Ragotte, RJ and Milles, LF and Wicky, BIM and Courbet, A and de Haas, RJ and Bethel, N and others},
  journal={Science},
  volume={378},
  number={6615},
  pages={49--56},
  year={2022},
  publisher={American Association for the Advancement of Science}
}
```

---

## 🙏 Acknowledgments

IRBind builds upon groundbreaking work in computational protein design and systems biology:

- **ProteinMPNN** ([Dauparas et al., Science 2022](https://doi.org/10.1126/science.add2187)) - Deep learning-based sequence design
- **PySB** ([Lopez et al., MSB 2013](https://doi.org/10.1038/msb.2013.1)) - Rule-based modeling framework  
- **BioPython** - Essential bioinformatics utilities
- **OpenMM** - Molecular dynamics and energy calculations

This project was inspired by recent advances in fine-tuning insulin receptor signaling through computational protein engineering (Molecular Cell, 2023).

Special thanks to the open-source scientific computing community for making this work possible.

---

## 💬 Support

**Having trouble? That's normal for alpha software!**

- 📖 **Documentation**: Check the [README](README.md) and inline documentation
- 💡 **Questions**: Open a [Discussion](https://github.com/lynchaos/IRBind/discussions)
- 🐛 **Bug Reports**: File an [Issue](https://github.com/lynchaos/IRBind/issues) - we appreciate all bug reports!
- 💬 **Contact**: Email [kemal@cellcraft.com](mailto:kemal@cellcraft.com)
- 🤝 **Community**: Star the repo, contribute, or just share your experience!

**Please be patient**: Response times may vary as this is an early-stage project. We'll do our best to help!

---

## 🗺️ Roadmap

**Current Status: v0.1.0-alpha** - Early development with core features implemented

### Immediate Priorities (v0.1.x)
- [ ] Bug fixes and stability improvements
- [ ] Expanded test coverage
- [ ] Documentation improvements
- [ ] Community feedback integration
- [ ] Performance optimizations

### Version 0.2.0 (Planned)
- [ ] AlphaFold2 integration for structure prediction
- [ ] Web interface for easier access
- [ ] Pre-computed database of common IR variants
- [ ] Docker container for reproducibility
- [ ] Testing suite and CI/CD

### Version 0.3.0 (Future)
- [ ] Machine learning potency predictor
- [ ] Experimental validation data integration
- [ ] Multi-objective optimization
- [ ] Cloud deployment support
- [ ] Production-ready stability

See [CHANGELOG.md](CHANGELOG.md) for detailed version history.

**Want to influence the roadmap?** Open an issue or discussion with your suggestions!

---

## ⚖️ Disclaimer

**IRBind is a research tool in early development (v0.1.0-alpha).**

⚠️ **Important Notices:**

- **Experimental Software**: This is alpha-stage software. Bugs, errors, and unexpected behavior should be expected.
- **No Experimental Validation**: Designs generated by this platform have not been experimentally validated unless explicitly stated.
- **Research Use Only**: This tool is intended for computational research purposes only. Always validate computationally designed proteins through appropriate experimental methods.
- **No Therapeutic Claims**: This software is not validated for therapeutic applications. Consult appropriate regulatory bodies and conduct thorough validation before considering any clinical use.
- **Active Development**: Features may change, break, or be removed in future versions. Pin your version if reproducibility is critical.

**Known Limitations:**
- ProteinMPNN integration is functional but may have edge cases
- Signaling simulation uses simplified models
- Assessment metrics are computational predictions only
- Limited testing on diverse systems

**Reporting Issues:**
If you encounter bugs or unexpected behavior, please [report them on GitHub](https://github.com/lynchaos/IRBind/issues). Your feedback helps improve the platform!

This software is provided "as is" without warranty of any kind. See the LICENSE file for full legal details.

---

<div align="center">

**Built with ❤️ for the computational biology community**

⭐ Star us on GitHub | 🐛 Report Issues | 🤝 Contribute

[GitHub](https://github.com/lynchaos/IRBind) • [Documentation](https://github.com/lynchaos/IRBind#readme) • [Issues](https://github.com/lynchaos/IRBind/issues)

</div>
