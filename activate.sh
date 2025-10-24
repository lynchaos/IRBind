#!/bin/bash
# Activation script for IR Agonist Designer

# Colors for output
GREEN='\033[0.32m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

echo -e "${BLUE}================================================${NC}"
echo -e "${BLUE}   IR Agonist Designer - Activation Script${NC}"
echo -e "${BLUE}================================================${NC}"

# Activate virtual environment
source .venv/bin/activate

echo -e "${GREEN}✓ Virtual environment activated${NC}"
echo -e "${GREEN}✓ Python: $(which python)${NC}"
echo -e "${GREEN}✓ ir-designer CLI available${NC}"
echo ""
echo "Available commands:"
echo "  ir-designer --help               Show all commands"
echo "  ir-designer design-binders       Design protein binders"
echo "  ir-designer build-constructs     Build fusion constructs"
echo "  ir-designer simulate             Run signaling simulations"
echo "  ir-designer assess               Assess and rank constructs"
echo "  ir-designer visualize            Generate plots"
echo "  ir-designer run-pipeline         Run complete workflow"
echo ""
echo "Examples:"
echo "  python examples/example_workflow.py    Run example workflow"
echo "  pytest tests/                          Run tests"
echo ""
echo -e "${BLUE}================================================${NC}"
