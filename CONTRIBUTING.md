# Contributing to IRBind

First off, thank you for considering contributing to IRBind! It's people like you that make IRBind such a great tool for the computational biology community.

## 🤝 How Can I Contribute?

### Reporting Bugs

Before creating bug reports, please check the issue list as you might find out that you don't need to create one. When you are creating a bug report, please include as many details as possible:

* **Use a clear and descriptive title**
* **Describe the exact steps to reproduce the problem**
* **Provide specific examples** to demonstrate the steps
* **Describe the behavior you observed** and what you expected to see
* **Include screenshots** if relevant
* **Specify your environment**: OS, Python version, dependency versions

### Suggesting Enhancements

Enhancement suggestions are tracked as GitHub issues. When creating an enhancement suggestion, please include:

* **Use a clear and descriptive title**
* **Provide a detailed description** of the suggested enhancement
* **Provide specific examples** to demonstrate the use case
* **Explain why this enhancement would be useful** to most IRBind users

### Pull Requests

* Fill in the required template
* Follow the Python style guide (PEP 8)
* Include appropriate test cases
* Update documentation as needed
* End all files with a newline

## 💻 Development Setup

1. **Fork and clone the repository**
```bash
git clone https://github.com/yourusername/irbind.git
cd irbind
```

2. **Create a virtual environment**
```bash
conda create -n irbind-dev python=3.10
conda activate irbind-dev
```

3. **Install development dependencies**
```bash
pip install -e ".[dev]"
pip install black flake8 pytest
```

4. **Create a branch**
```bash
git checkout -b feature/your-feature-name
# or
git checkout -b fix/your-bug-fix
```

## 📝 Code Style

We use [Black](https://github.com/psf/black) for code formatting and [Flake8](https://flake8.pycqa.org/) for linting.

```bash
# Format code
black .

# Check linting
flake8 ir_agonist_designer/
```

## 🧪 Testing

Please ensure all tests pass before submitting a pull request:

```bash
pytest tests/
```

Add tests for new functionality:

```python
# tests/test_your_feature.py
def test_your_new_feature():
    """Test description."""
    # Your test code here
    assert result == expected
```

## 📚 Documentation

* Use docstrings for all public modules, functions, classes, and methods
* Follow Google-style docstrings
* Update README.md if you change functionality
* Add examples for new features

Example docstring:
```python
def design_binders(target: TargetDomain, num_sequences: int = 100) -> List[DesignedBinder]:
    """
    Generate protein binders using ProteinMPNN.
    
    Args:
        target: Target domain to design binders for
        num_sequences: Number of sequences to generate
        
    Returns:
        List of designed binders with scores
        
    Raises:
        FileNotFoundError: If PDB file is not found
        
    Example:
        >>> designer = BinderDesigner(config)
        >>> binders = designer.design_binders(target, num_sequences=50)
    """
    # Implementation
```

## 🎯 Commit Messages

* Use the present tense ("Add feature" not "Added feature")
* Use the imperative mood ("Move cursor to..." not "Moves cursor to...")
* Limit the first line to 72 characters or less
* Reference issues and pull requests liberally after the first line
* Use conventional commits format:

```
feat: add support for new linker types
fix: correct geometry score calculation
docs: update installation instructions
test: add tests for fusion construct builder
refactor: simplify signaling simulator code
style: format code with black
chore: update dependencies
```

## 🔍 Code Review Process

The core team looks at Pull Requests on a regular basis. After feedback has been given, we expect responses within two weeks. After two weeks, we may close the PR if it isn't showing any activity.

## 🌟 Areas for Contribution

We especially welcome contributions in these areas:

### High Priority
- Integration with AlphaFold2 for structure prediction
- Advanced loop modeling capabilities
- Machine learning models for potency prediction
- Experimental validation data integration
- Performance optimizations

### Documentation
- Tutorial notebooks
- Video walkthroughs
- API reference improvements
- Translation to other languages

### Features
- Additional disease mutation databases
- New linker library entries
- Alternative signaling pathway models
- Integration with other protein design tools

### Infrastructure
- CI/CD improvements
- Docker containerization
- Cloud deployment guides
- Benchmark datasets

## 📄 License

By contributing, you agree that your contributions will be licensed under the MIT License.

## 💬 Questions?

Feel free to open an issue with your question or contact the maintainers directly.

## 🙏 Acknowledgments

Thank you to all the contributors who have helped make IRBind better!

---

**Happy Contributing! 🎉**
