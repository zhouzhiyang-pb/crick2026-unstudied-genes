#!/bin/bash
# Step 5: install the analysis tools (alignment + tree + structure).
#   - mafft      : command-line aligner (Homebrew)
#   - Jalview    : GUI alignment viewer (Homebrew cask)
#   - bioinfo env: conda environment with python + clipkit
#     (clipkit pulls biopython/numpy/tqdm as its own dependencies)
#   - iqtree     : maximum-likelihood phylogenetic tree (conda, into bioinfo env; multicore)
#   - phykit     : phylogenetic signal QC (pip, into bioinfo env)
#   - foldseek   : structural alignment / TM-scores (conda, into bioinfo env)
#   - ChimeraX   : 3D structure viewer (manual download, UCSF site)
#   - ete3       : tree rendering / coloured tree figures (conda, optional)
# Run section by section. Skip a section if the tool is already installed.

set -e

# ---------------------------------------------------------------
# Section 1. mafft (sequence alignment)
# ---------------------------------------------------------------
# Check if it is already installed:
if command -v mafft >/dev/null 2>&1; then
    echo "mafft already installed: $(command -v mafft)"
else
    brew install mafft
fi

# ---------------------------------------------------------------
# Section 2. Jalview (GUI viewer; also usable headless from CLI)
# ---------------------------------------------------------------
# Check if the app is already installed:
if [ -d "/Applications/Jalview.app" ]; then
    echo "Jalview already installed"
else
    brew install --cask jalview
fi

# ---------------------------------------------------------------
# Section 3. bioinfo conda environment (python + clipkit)
# ---------------------------------------------------------------
# CONDA_SUBDIR=osx-arm64 forces native Apple Silicon packages.
if conda env list | grep -qw bioinfo; then
    echo "bioinfo env already exists"
else
    CONDA_SUBDIR=osx-arm64 conda create -n bioinfo python=3.12 clipkit \
        -c conda-forge -c bioconda -y --override-channels
fi

# Activate it in every new terminal before analysis:
#   conda activate bioinfo
# Verify (should print "arm64"):
#   python3 -c "import platform; print(platform.machine())"

# ---------------------------------------------------------------
# Section 4. iqtree (maximum-likelihood phylogenetic tree, multicore)
# ---------------------------------------------------------------
# Install into the bioinfo env (created in Section 3).
# The conda build is multicore (OpenMP); the Homebrew build is single-core,
# which errors on "-nt AUTO". Requires the bioinfo env to be active to use.
CONDA_SUBDIR=osx-arm64 conda install -n bioinfo iqtree -c bioconda -c conda-forge -y --override-channels

# ---------------------------------------------------------------
# Section 5. phykit (phylogenetic signal QC)
# ---------------------------------------------------------------
# Install into the bioinfo env (created in Section 3).
conda run -n bioinfo pip install phykit

# ---------------------------------------------------------------
# Section 6. foldseek (structural alignment / TM-scores)
# ---------------------------------------------------------------
# Install into the bioinfo env (created in Section 3).
# --override-channels skips the configured conda mirrors (which can time out);
# CONDA_SUBDIR forces the native Apple Silicon build.
CONDA_SUBDIR=osx-arm64 conda install -n bioinfo foldseek -c conda-forge -c bioconda -y --override-channels

# ---------------------------------------------------------------
# Section 7. ChimeraX (3D structure viewer; no Homebrew cask)
# ---------------------------------------------------------------
# Manual download from the UCSF site (not available via Homebrew):
#   https://www.cgl.ucsf.edu/chimerax/download.html
# Download the macOS .dmg, open it, and drag ChimeraX.app into /Applications.
if ls /Applications/ChimeraX*.app >/dev/null 2>&1; then
    echo "ChimeraX already installed"
else
    echo "ChimeraX not found -- download from https://www.cgl.ucsf.edu/chimerax/download.html"
fi

# ---------------------------------------------------------------
# Section 8. ete3 + PyQt5 (tree rendering; OPTIONAL -- only for drawing figures)
# ---------------------------------------------------------------
# ete3 renders the evolutionary (PANTHER-family) tree as a kingdom-coloured
# SVG (Ben's style). ete3's tree drawing imports Qt, so PyQt5 is also needed.
# NOT needed to BUILD the tree -- mafft/clipkit/iqtree do that.
/opt/anaconda3/envs/bioinfo/bin/python3 -m pip install ete3 PyQt5

# ---------------------------------------------------------------
# Section 9. python-pptx (PPT generation)
# ---------------------------------------------------------------
# Used by make_ppt.py to assemble the progress-report .pptx.
/opt/anaconda3/envs/bioinfo/bin/python3 -m pip install python-pptx

# ---------------------------------------------------------------
# Section 10. P2Rank (pocket detection; ML, for the DrugCLIP pocket)
# ---------------------------------------------------------------
# Standalone Java tool (bundles its own JRE + models); download the release
# and extract to ~/tools/. Requires Java (system `java`).
curl -sL -o /tmp/p2rank_2.5.1.tar.gz "https://github.com/rdk/p2rank/releases/download/2.5.1/p2rank_2.5.1.tar.gz"
mkdir -p ~/tools
tar -xzf /tmp/p2rank_2.5.1.tar.gz -C ~/tools/
# Run (use the alphafold profile for AlphaFold structures):
#   ~/tools/p2rank_2.5.1/prank predict -c alphafold -f <gene>/alphafold/<goi>.pdb -o <gene>/p2rank
