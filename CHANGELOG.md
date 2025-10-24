# Changelog

All notable changes to IRBind will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Planned
- Comprehensive test coverage
- Bug fixes based on community feedback
- Performance optimizations
- Documentation improvements
- AlphaFold2 integration for structure prediction
- Web interface for easier access
- Pre-computed database of common IR variants
- Machine learning potency predictor

## [0.1.0-alpha] - 2025-01-01

### ⚠️ Alpha Release Notice
This is an **early alpha release**. Expect bugs, incomplete features, and breaking changes in future versions. This software is provided for research and experimentation purposes. Please report any issues on GitHub!

### Added
- Initial release of IRBind
- ProteinMPNN integration for de novo binder design
- Fusion construct builder with multiple linker types
- Signaling pathway simulation (AKT and MAPK pathways)
- Automated potency and safety assessment
- Publication-quality visualization tools
- Interactive setup wizard for easy installation
- Command-line interface with six main commands:
  - `design-binders`: Generate binders for IR domains
  - `build-constructs`: Create fusion constructs
  - `simulate`: Run signaling simulations
  - `assess`: Evaluate and rank designs
  - `visualize`: Generate plots and reports
  - `setup`: Interactive installation wizard
- Support for multiple IR domains (L1, CR, FnIII-1)
- Multiple linker types (GS-flexible, rigid helical, XTEN)
- Various fusion orientations (N-to-C, C-to-N, parallel, antiparallel)
- Cell-type specific simulation (normal vs cancer cells)
- Mutant receptor support for rescue studies
- Comprehensive documentation and examples
- MIT License
- Contributing guidelines
- Citation file (CFF format)

### Documentation
- Complete README with installation instructions
- CONTRIBUTING.md with development guidelines
- CITATION.cff for proper attribution
- Inline code documentation with docstrings
- Example workflows and use cases

### Infrastructure
- Python package setup with setuptools
- Requirements management
- .gitignore for clean repository
- Project structure with modular design

---

## Release Notes

### v0.1.0-alpha - Initial Alpha Release

**⚠️ This is an alpha release - expect bugs and breaking changes!**

This is the first public release of IRBind, a computational platform for designing insulin receptor agonists and antagonists. The core functionality is implemented but the software is in early development.

**What Works:**
- ✅ AI-powered protein binder design using ProteinMPNN
- ✅ Fusion construct engineering with flexible workflow
- ✅ Signaling pathway simulation and analysis
- ✅ Automated ranking and visualization
- ✅ User-friendly CLI with interactive setup

**Known Issues & Limitations:**
- ⚠️ Limited test coverage - bugs are expected
- ⚠️ ProteinMPNN integration may have edge cases
- ⚠️ Signaling models are simplified
- ⚠️ Documentation incomplete in some areas
- ⚠️ Performance not optimized
- ⚠️ No experimental validation data

**Please Report Issues:**
We actively encourage bug reports and feedback! Open an issue on GitHub if you encounter problems.

**Requirements:**
- Python 3.8+
- ProteinMPNN model weights
- Optional: Structural modeling tools (OpenMM, PyRosetta, MODELLER)

**Getting Started:**
```bash
git clone https://github.com/lynchaos/IRBind.git
cd IRBind
pip install -e .
python -m ir_agonist_designer.main setup
```

**Acknowledgments:**
Built on ProteinMPNN (Dauparas et al., Science 2022), PySB (Lopez et al., MSB 2013), and BioPython.

---

## Version History

- **0.1.0-alpha** (2025-01-01): Initial alpha release - core features implemented, expect bugs

---

**Note:** This project follows semantic versioning. Version numbers are structured as MAJOR.MINOR.PATCH:
- MAJOR: Incompatible API changes
- MINOR: New functionality (backwards compatible)
- PATCH: Bug fixes (backwards compatible)
