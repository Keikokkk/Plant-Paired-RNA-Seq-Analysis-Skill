#!/usr/bin/env bash
set -euo pipefail

# Stage 0: Check WSL bioinformatics tools, R packages, and disk space.
WORKDIR="."
ENV_NAME="plant_rnaseq"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --workdir) WORKDIR="$2"; shift 2 ;;
    --env) ENV_NAME="$2"; shift 2 ;;
    -h|--help)
      echo "Usage: $0 [--workdir DIR] [--env plant_rnaseq]"
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

mkdir -p "$WORKDIR"
echo "=== [Stage 0] Environment Preflight ==="
echo "Workdir: $(realpath "$WORKDIR")"
echo "CPU cores: $(nproc)"
free -h | head -n 2
df -h "$WORKDIR" | tail -n 1

if [[ "$(realpath "$WORKDIR")" == /mnt/* ]]; then
  echo "[WARN] Workdir is on a Windows mount (/mnt/*). For 5-10x faster I/O, prefer ~/rnaseq_work/<project>."
fi

export PYTHONNOUSERSITE=1

if ! command -v conda >/dev/null 2>&1; then
  for p in "$HOME/miniforge3" "$HOME/miniconda3" "$HOME/mambaforge" "$HOME/anaconda3"; do
    if [[ -f "$p/etc/profile.d/conda.sh" ]]; then
      # shellcheck disable=SC1091
      source "$p/etc/profile.d/conda.sh"
      break
    fi
  done
fi

if command -v conda >/dev/null 2>&1; then
  # shellcheck disable=SC1091
  source "$(conda info --base)/etc/profile.d/conda.sh"
  if conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
    conda activate "$ENV_NAME"
    echo "[OK] Activated conda env: $ENV_NAME"
  else
    echo "[WARN] Conda env '$ENV_NAME' not found; checking current PATH."
  fi
fi

MISSING=0
REQUIRED_BINS=(
  python3 Rscript fastqc fastp multiqc hisat2 hisat2-build
  samtools featureCounts gffread infer_experiment.py pigz aria2c
)
echo "--- CLI Tools ---"
for bin in "${REQUIRED_BINS[@]}"; do
  if command -v "$bin" >/dev/null 2>&1; then
    printf "  [OK]   %-22s -> %s\n" "$bin" "$(command -v "$bin")"
  else
    printf "  [MISS] %-22s\n" "$bin"
    MISSING=$((MISSING + 1))
  fi
done

OPTIONAL_BINS=(prefetch fasterq-dump trim_galore emapper.py diamond)
echo "--- Optional CLI Tools ---"
for bin in "${OPTIONAL_BINS[@]}"; do
  if command -v "$bin" >/dev/null 2>&1; then
    printf "  [OK]   %-22s -> %s\n" "$bin" "$(command -v "$bin")"
  else
    printf "  [OPT]  %-22s (not installed)\n" "$bin"
  fi
done

echo "--- Python Packages ---"
python3 - <<'PY' || MISSING=$((MISSING + 1))
import importlib, sys
missing = []
for pkg in ["pandas", "numpy", "yaml", "matplotlib", "seaborn"]:
    try:
        importlib.import_module(pkg)
        print(f"  [OK]   python:{pkg}")
    except ImportError:
        print(f"  [MISS] python:{pkg}")
        missing.append(pkg)
if missing:
    sys.exit(1)
PY

echo "--- R Packages ---"
Rscript - <<'RS' || MISSING=$((MISSING + 1))
pkgs <- c("optparse", "DESeq2", "ggplot2", "ggrepel", "pheatmap", "dplyr",
          "readr", "tibble", "RColorBrewer", "ashr", "clusterProfiler",
          "enrichplot", "GO.db", "AnnotationDbi")
missing <- character(0)
for (p in pkgs) {
  if (requireNamespace(p, quietly = TRUE)) {
    cat(sprintf("  [OK]   R:%s (%s)\n", p, as.character(packageVersion(p))))
  } else {
    cat(sprintf("  [MISS] R:%s\n", p))
    missing <- c(missing, p)
  }
}
if (length(missing) > 0) quit(status = 1)
RS

if [[ "$MISSING" -gt 0 ]]; then
  echo "[FAIL] Preflight detected missing dependencies. Install from resources/environment.yml." >&2
  exit 1
fi
echo "[PASS] All required dependencies are ready."
