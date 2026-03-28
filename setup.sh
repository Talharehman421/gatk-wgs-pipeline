#!/usr/bin/env bash
# =============================================================================
# setup.sh
# One-time environment setup for the GATK WGS/WES Pipeline on WSL2 (Ubuntu).
# Run this ONCE from the project root:
#
#     bash setup.sh
#
# What it does:
#   1. Installs Miniconda (if not present)
#   2. Installs mamba (fast conda solver)
#   3. Creates the snakemake conda environment
#   4. Installs Google Cloud SDK (for GATK resource bundle download via gsutil)
#   5. Creates required project subdirectories
#   6. Downloads TruSeq adapter sequences for Trimmomatic
# =============================================================================

set -euo pipefail

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'; NC='\033[0m'
info()  { echo -e "${GREEN}[INFO]${NC}  $*"; }
warn()  { echo -e "${YELLOW}[WARN]${NC}  $*"; }
error() { echo -e "${RED}[ERROR]${NC} $*"; exit 1; }

PROJECT_DIR="$(cd "$(dirname "$0")" && pwd)"
info "Project directory: $PROJECT_DIR"

# ---------------------------------------------------------------------------
# 1. Miniconda
# ---------------------------------------------------------------------------
if ! command -v conda &>/dev/null; then
    info "Miniconda not found — downloading installer..."
    wget -q https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh \
         -O /tmp/miniconda.sh
    bash /tmp/miniconda.sh -b -p "$HOME/miniconda3"
    rm /tmp/miniconda.sh
    export PATH="$HOME/miniconda3/bin:$PATH"
    conda init bash
    source "$HOME/.bashrc" 2>/dev/null || true
    info "Miniconda installed. PATH updated."
else
    info "Miniconda already installed: $(conda --version)"
fi

# Make sure conda is on PATH for the rest of this script
export PATH="$HOME/miniconda3/bin:$PATH"
source "$HOME/miniconda3/etc/profile.d/conda.sh" 2>/dev/null || true

# ---------------------------------------------------------------------------
# 2. Mamba (much faster than conda for environment creation)
# ---------------------------------------------------------------------------
if ! command -v mamba &>/dev/null; then
    info "Installing mamba into base environment..."
    conda install -y -n base -c conda-forge mamba
else
    info "mamba already installed: $(mamba --version 2>&1 | head -1)"
fi

# ---------------------------------------------------------------------------
# 3. Snakemake environment
# ---------------------------------------------------------------------------
if conda env list | grep -q "^snakemake "; then
    info "conda env 'snakemake' already exists — skipping creation."
else
    info "Creating conda environment 'snakemake'..."
    mamba create -y -n snakemake \
        -c conda-forge -c bioconda \
        snakemake=8.10 \
        python=3.11
    info "snakemake environment created."
fi

# Verify
conda run -n snakemake snakemake --version \
    && info "snakemake version: $(conda run -n snakemake snakemake --version)" \
    || warn "Could not verify snakemake version."

# ---------------------------------------------------------------------------
# 4. Google Cloud SDK (for gsutil to download GATK resource bundle)
# ---------------------------------------------------------------------------
if ! command -v gsutil &>/dev/null; then
    info "Installing Google Cloud SDK..."
    sudo apt-get update -qq
    sudo apt-get install -y apt-transport-https ca-certificates gnupg curl

    curl -fsSL https://packages.cloud.google.com/apt/doc/apt-key.gpg \
        | sudo gpg --dearmor -o /usr/share/keyrings/cloud.google.gpg

    echo "deb [signed-by=/usr/share/keyrings/cloud.google.gpg] \
https://packages.cloud.google.com/apt cloud-sdk main" \
        | sudo tee /etc/apt/sources.list.d/google-cloud-sdk.list

    sudo apt-get update -qq
    sudo apt-get install -y google-cloud-cli
    info "Google Cloud SDK installed. Run 'gcloud auth login' to authenticate."
else
    info "gsutil already available: $(gsutil --version 2>&1 | head -1)"
fi

# ---------------------------------------------------------------------------
# 5. Project directory structure
# ---------------------------------------------------------------------------
info "Creating project subdirectories..."
cd "$PROJECT_DIR"
mkdir -p \
    config \
    workflow/rules \
    workflow/envs \
    scripts \
    docs \
    benchmark \
    resources/hg38 \
    resources/known_sites \
    resources/adapters \
    resources/annovar \
    data/samples \
    results/qc \
    results/align \
    results/preprocess \
    results/germline \
    results/somatic \
    logs

# .gitkeep so empty dirs are tracked by git
touch resources/hg38/.gitkeep
touch resources/known_sites/.gitkeep
touch data/samples/.gitkeep
touch benchmark/.gitkeep

# ---------------------------------------------------------------------------
# 6. TruSeq3 adapter sequences for Trimmomatic
# ---------------------------------------------------------------------------
ADAPTER_FILE="resources/adapters/TruSeq3-PE.fa"
if [ ! -f "$ADAPTER_FILE" ]; then
    info "Downloading TruSeq3-PE adapter sequences..."
    wget -q \
        "https://raw.githubusercontent.com/usadellab/Trimmomatic/main/adapters/TruSeq3-PE.fa" \
        -O "$ADAPTER_FILE"
    info "Adapters saved to $ADAPTER_FILE"
else
    info "Adapter file already present: $ADAPTER_FILE"
fi

# ---------------------------------------------------------------------------
# Done
# ---------------------------------------------------------------------------
echo ""
echo -e "${GREEN}============================================================${NC}"
echo -e "${GREEN}  Setup complete!${NC}"
echo -e "${GREEN}============================================================${NC}"
echo ""
echo "  Next steps:"
echo ""
echo "  1. Authenticate with Google Cloud (for resource bundle download):"
echo "       gcloud auth login"
echo ""
echo "  2. Follow docs/data_download.md to download:"
echo "       - chr20 reference genome"
echo "       - GATK resource bundle (dbSNP, Mills indels)"
echo "       - HG002 test FASTQ from GIAB"
echo ""
echo "  3. Dry-run the pipeline:"
echo "       conda activate snakemake"
echo "       snakemake --cores 4 --use-conda --snakefile workflow/Snakefile --dry-run"
echo ""
echo "  4. Run the full pipeline:"
echo "       snakemake --cores 4 --use-conda --snakefile workflow/Snakefile"
echo ""
