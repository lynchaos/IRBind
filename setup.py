"""Setup script for IRBind - Insulin Receptor Binder Design Platform."""

from setuptools import setup, find_packages
import os

# Read README for long description
readme_path = os.path.join(os.path.dirname(__file__), "README.md")
with open(readme_path, "r", encoding="utf-8") as fh:
    long_description = fh.read()

# Read requirements
requirements_path = os.path.join(os.path.dirname(__file__), "requirements.txt")
with open(requirements_path, "r", encoding="utf-8") as fh:
    requirements = [line.strip() for line in fh if line.strip() and not line.startswith("#")]

setup(
    name="irbind",
    version="0.1.0-alpha",
    author="Kemal Yaylali",
    author_email="kemal@cellcraft.com",
    description="Computational platform for designing insulin receptor agonists and antagonists",
    long_description=long_description,
    long_description_content_type="text/markdown",
    url="https://github.com/lynchaos/IRBind",
    project_urls={
        "Bug Reports": "https://github.com/lynchaos/IRBind/issues",
        "Source": "https://github.com/lynchaos/IRBind",
        "Documentation": "https://github.com/lynchaos/IRBind#readme",
    },
    packages=find_packages(exclude=["tests", "docs", "examples"]),
    classifiers=[
        "Development Status :: 3 - Alpha",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "Topic :: Scientific/Engineering :: Chemistry",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
        "Operating System :: OS Independent",
        "Natural Language :: English",
    ],
    python_requires=">=3.8",
    install_requires=requirements,
    extras_require={
        "dev": [
            "pytest>=7.0.0",
            "black>=22.0.0",
            "flake8>=4.0.0",
            "mypy>=0.950",
            "pytest-cov>=3.0.0",
        ],
        "structural": [
            "openmm>=8.0.0",
            "pdbfixer",
        ],
    },
    entry_points={
        "console_scripts": [
            "irbind=ir_agonist_designer.main:cli",
        ],
    },
    include_package_data=True,
    zip_safe=False,
    keywords="protein-design insulin-receptor drug-discovery computational-biology proteinmpnn",
)
