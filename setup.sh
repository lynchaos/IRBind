#!/bin/bash

# Setup script for IR Agonist Designer
# This script sets up the complete development environment

set -e  # Exit on error

echo "=========================================="
echo "IR Agonist Designer - Setup Script"
echo "=========================================="
echo ""

# Color codes for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Function to print colored output
print_info() {
    echo -e "${GREEN}[INFO]${NC} $1"
}

print_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

print_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Check Python version
print_info "Checking Python version..."
python_version=$(python --version 2>&1 | awk '{print $2}')
print_info "Found Python $python_version"

# Check if Python >= 3.8
if ! python -c 'import sys; exit(0 if sys.version_info >= (3,8) else 1)'; then
    print_error "Python 3.8 or higher is required"
    exit 1
fi

# Create virtual environment if it doesn't exist
if [ ! -d "venv" ]; then
    print_info "Creating virtual environment..."
    python -m venv venv
    print_info "Virtual environment created"
else
    print_warning "Virtual environment already exists"
fi

# Activate virtual environment
print_info "Activating virtual environment..."
source venv/bin/activate

# Upgrade pip
print_info "Upgrading pip..."
pip install --upgrade pip

# Install dependencies
print_info "Installing dependencies..."
pip install -r requirements.txt

# Install package in editable mode
print_info "Installing package in editable mode..."
pip install -e .

# Create necessary directories
print_info "Creating directory structure..."
mkdir -p data/structures
mkdir -p data/outputs/{binders,constructs,simulations,assessment,figures,examples}
mkdir -p models

print_info "Directory structure created"

# Check if config.yaml exists
if [ ! -f "config.yaml" ]; then
    print_error "config.yaml not found!"
    exit 1
else
    print_info "Configuration file found"
fi

# Optional: Download example PDB structure
echo ""
read -p "Download example IR structure (4ZXB) from RCSB? (y/n) " -n 1 -r
echo
if [[ $REPLY =~ ^[Yy]$ ]]; then
    print_info "Downloading 4ZXB.pdb..."
    if command -v wget &> /dev/null; then
        wget -q -O data/structures/4ZXB.pdb https://files.rcsb.org/download/4ZXB.pdb
        print_info "Structure downloaded successfully"
    elif command -v curl &> /dev/null; then
        curl -s -o data/structures/4ZXB.pdb https://files.rcsb.org/download/4ZXB.pdb
        print_info "Structure downloaded successfully"
    else
        print_warning "Neither wget nor curl found. Please download manually."
    fi
fi

# Optional: Clone ProteinMPNN
echo ""
read -p "Clone ProteinMPNN repository? (y/n) " -n 1 -r
echo
if [[ $REPLY =~ ^[Yy]$ ]]; then
    if [ ! -d "ProteinMPNN" ]; then
        print_info "Cloning ProteinMPNN..."
        git clone https://github.com/dauparas/ProteinMPNN.git
        print_info "ProteinMPNN cloned"
        print_warning "You need to download model weights separately"
        print_warning "Follow instructions at: https://github.com/dauparas/ProteinMPNN"
    else
        print_warning "ProteinMPNN directory already exists"
    fi
fi

# Verify installation
print_info "Verifying installation..."
python -c "import numpy; import pandas; import matplotlib; import Bio; print('Core packages OK')"
print_info "Core packages verified"

# Test CLI
print_info "Testing CLI..."
python main.py --help > /dev/null
print_info "CLI is working"

# Summary
echo ""
echo "=========================================="
echo "Setup Complete!"
echo "=========================================="
echo ""
print_info "Next steps:"
echo "  1. Activate the environment: source venv/bin/activate"
echo "  2. Run example workflow: python examples/example_workflow.py"
echo "  3. Try CLI commands: python main.py --help"
echo "  4. Read QUICKSTART.md for more details"
echo ""
print_info "Optional:"
echo "  - Download ProteinMPNN model weights (see README.md)"
echo "  - Add more PDB structures to data/structures/"
echo "  - Customize config.yaml for your needs"
echo ""
print_info "Happy designing! 🧬"
