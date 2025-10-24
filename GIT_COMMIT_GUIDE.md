# Git Commit Guide for IRBind

## Repository Information
- **Project Name**: IRBind
- **GitHub URL**: https://github.com/lynchaos/IRBind.git
- **Author**: Kemal Yaylali (kemal@cellcraft.com)
- **Version**: 0.1.0-alpha
- **License**: MIT

## Pre-Push Checklist

### ✅ Documentation Ready
- [x] README.md - Comprehensive with badges, icons, and disclaimers
- [x] LICENSE - MIT License with proper attribution
- [x] CONTRIBUTING.md - Contribution guidelines
- [x] CITATION.cff - Citation information
- [x] CHANGELOG.md - Version history
- [x] .gitignore - Proper exclusions

### ✅ Code Ready
- [x] Python package structure
- [x] setup.py with proper metadata
- [x] requirements.txt with dependencies
- [x] Interactive setup wizard
- [x] CLI commands functional

### ⚠️ Alpha Status Emphasized
- [x] Badge in README showing alpha status
- [x] Clear warning in Overview section
- [x] Detailed disclaimer section
- [x] Known limitations documented
- [x] Bug reporting encouraged

## Recommended Git Workflow

### 1. Initialize Repository
```bash
cd /Users/kemalyaylali/Documents/codes/protein_design
git init
git branch -M main
```

### 2. Add Files
```bash
# Add all project files
git add .

# Or add selectively:
git add README.md LICENSE CONTRIBUTING.md CITATION.cff CHANGELOG.md
git add setup.py requirements.txt config.yaml .gitignore
git add ir_agonist_designer/
git add examples/
```

### 3. Initial Commit
Use professional conventional commit format:

```bash
git commit -m "chore: initialize IRBind project

- Add comprehensive README with installation and usage docs
- Add MIT License and author attribution
- Add CONTRIBUTING.md with development guidelines
- Add CITATION.cff for proper academic citation
- Implement ProteinMPNN integration for binder design
- Add fusion construct builder with multiple linker types
- Implement signaling pathway simulation (AKT/MAPK)
- Add automated assessment and ranking system
- Add visualization tools for publication-quality plots
- Add interactive setup wizard for dependency installation
- Add CLI with 6 main commands
- Emphasize alpha status with appropriate disclaimers

Project Status: v0.1.0-alpha - Early development, expect bugs
Author: Kemal Yaylali <kemal@cellcraft.com>
Repository: https://github.com/lynchaos/IRBind"
```

### 4. Add Remote and Push
```bash
# Add remote repository
git remote add origin https://github.com/lynchaos/IRBind.git

# Push to GitHub
git push -u origin main
```

## Professional Commit Message Format

Follow Conventional Commits specification:

**Types:**
- `feat`: New feature
- `fix`: Bug fix
- `docs`: Documentation only
- `style`: Code style (formatting, no logic change)
- `refactor`: Code refactoring
- `test`: Add/update tests
- `chore`: Maintenance tasks
- `perf`: Performance improvement

**Format:**
```
<type>(<scope>): <short summary>

<detailed description>

<footer with breaking changes, issues, etc>
```

**Examples:**
```bash
git commit -m "feat(design): add ProteinMPNN integration for binder generation"
git commit -m "fix(simulation): correct AKT pathway activation calculation"
git commit -m "docs: add installation instructions for OpenMM"
git commit -m "chore: update dependencies to latest versions"
```

## Files to Exclude (Already in .gitignore)

- `__pycache__/`
- `.venv/`, `venv/`
- `data/structures/*.pdb` (large PDB files)
- `models/proteinmpnn/*.pt` (large model weights)
- `outputs/` (generated results)
- `.DS_Store`, `.idea/`, `.vscode/`

## After First Push

### Create GitHub Release
1. Go to: https://github.com/lynchaos/IRBind/releases
2. Click "Create a new release"
3. Tag: `v0.1.0-alpha`
4. Title: `v0.1.0-alpha - Initial Alpha Release`
5. Description: Copy from CHANGELOG.md
6. Check "This is a pre-release"
7. Publish release

### Set Repository Topics
Add topics for discoverability:
- `protein-design`
- `computational-biology`
- `proteinmpnn`
- `drug-discovery`
- `insulin-receptor`
- `machine-learning`
- `bioinformatics`
- `structural-biology`

### Enable Discussions
Settings → Features → Check "Discussions"

### Add README Badges (Optional)
GitHub Actions badges will auto-populate once CI/CD is set up.

## Quick Commands Reference

```bash
# Check status
git status

# Add all changes
git add .

# Commit with message
git commit -m "type: description"

# Push to GitHub
git push origin main

# Create new branch for feature
git checkout -b feature/feature-name

# View commit history
git log --oneline --graph

# Tag a release
git tag -a v0.1.0-alpha -m "Initial alpha release"
git push origin v0.1.0-alpha
```

## Support After Release

- Monitor GitHub Issues for bug reports
- Respond to Questions in Discussions
- Update CHANGELOG.md for each release
- Increment version numbers appropriately
- Write clear commit messages
- Keep documentation updated

---

**Ready to push!** Follow the workflow above to publish IRBind to GitHub.
