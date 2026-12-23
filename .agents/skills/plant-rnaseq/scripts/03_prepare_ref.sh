#!/usr/bin/env bash
set -euo pipefail

# Stage 3: Fetch/decompress plant reference FASTA & GTF/GFF3, verify chromosome naming,
# extract splice sites & BED12, and build HISAT2 genome index.
WORKDIR="."
FASTA_SRC=""
ANNOT_SRC=""
THREADS=8
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --workdir) WORKDIR="$2"; shift 2 ;;
    --fasta) FASTA_SRC="$2"; shift 2 ;;
    --annot) ANNOT_SRC="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    -h|--help)
      echo "Usage: $0 --workdir DIR --fasta PATH_OR_URL --annot GTF_OR_GFF3_PATH_OR_URL [--threads 8] [--force]"
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

[[ -n "$FASTA_SRC" && -n "$ANNOT_SRC" ]] || { echo "[ERROR] Both --fasta and --annot are required." >&2; exit 1; }

REF_DIR="$WORKDIR/00_ref"
IDX_DIR="$REF_DIR/hisat2_index"
mkdir -p "$REF_DIR" "$IDX_DIR"

fetch_ref() {
  local src="$1"
  local base
  base="$(basename "${src%%\?*}")"
  local dst="$REF_DIR/$base"
  if [[ "$src" =~ ^https?:// || "$src" =~ ^ftp:// ]]; then
    if [[ "$FORCE" -eq 1 || ! -s "$dst" ]]; then
      echo "[INFO] Downloading reference: $src" >&2
      aria2c -x 8 -s 8 -c -d "$REF_DIR" -o "$base" "$src" >&2
    fi
    echo "$dst"
  else
    [[ -f "$src" ]] || { echo "[ERROR] Reference file not found: $src" >&2; exit 1; }
    echo "$(realpath "$src")"
  fi
}

echo "=== [Stage 3] Preparing Reference Genome & HISAT2 Index ==="
FA_LOCAL="$(fetch_ref "$FASTA_SRC")"
AN_LOCAL="$(fetch_ref "$ANNOT_SRC")"

# 1. Decompress genome FASTA (hisat2-build requires uncompressed FASTA)
if [[ "$FORCE" -eq 1 || ! -s "$REF_DIR/genome.fa" ]]; then
  if [[ "$FA_LOCAL" == *.gz ]]; then
    echo "[INFO] Decompressing genome FASTA..."
    gzip -dc "$FA_LOCAL" > "$REF_DIR/genome.fa"
  else
    ln -sf "$FA_LOCAL" "$REF_DIR/genome.fa"
  fi
fi

# 2. Decompress and convert GFF3 -> GTF if needed
if [[ "$FORCE" -eq 1 || ! -s "$REF_DIR/genome.gtf" ]]; then
  RAW_ANNOT="$REF_DIR/raw_annot_tmp"
  if [[ "$AN_LOCAL" == *.gz ]]; then
    gzip -dc "$AN_LOCAL" > "$RAW_ANNOT"
  else
    cp "$AN_LOCAL" "$RAW_ANNOT"
  fi

  if [[ "$AN_LOCAL" =~ \.(gff3|gff)(\.gz)?$ ]]; then
    echo "[INFO] Converting GFF3 -> GTF using gffread..."
    gffread "$RAW_ANNOT" -T -o "$REF_DIR/genome.gtf"
  else
    mv "$RAW_ANNOT" "$REF_DIR/genome.gtf"
  fi
  rm -f "$RAW_ANNOT"
fi

# 3. Verify chromosome name consistency between FASTA and GTF
echo "[INFO] Checking chromosome naming consistency..."
comm -12 \
  <(grep "^>" "$REF_DIR/genome.fa" | sed 's/^>//; s/[[:space:]].*//' | sort -u) \
  <(awk '$0 !~ /^#/ && NF >= 9 {print $1}' "$REF_DIR/genome.gtf" | sort -u) \
  > "$REF_DIR/shared_chroms.txt"

SHARED_N=$(wc -l < "$REF_DIR/shared_chroms.txt")
if [[ "$SHARED_N" -eq 0 ]]; then
  echo "[ERROR] 0 shared chromosome names between genome.fa and genome.gtf!" >&2
  echo "  FASTA examples: $(grep '^>' "$REF_DIR/genome.fa" | head -n 5 | tr '\n' ' ')" >&2
  echo "  GTF examples:   $(awk '$0 !~ /^#/ && NF>=9 {print $1}' "$REF_DIR/genome.gtf" | sort -u | head -n 5 | tr '\n' ' ')" >&2
  exit 1
fi
echo "[OK] Chromosome check MATCH: $SHARED_N shared contigs/chromosomes."

# 4. Extract known splice sites (low-RAM strategy for local PCs)
if [[ "$FORCE" -eq 1 || ! -s "$REF_DIR/splicesites.txt" ]]; then
  echo "[INFO] Extracting known splice sites..."
  hisat2_extract_splice_sites.py "$REF_DIR/genome.gtf" > "$REF_DIR/splicesites.txt"
fi

# 5. Build BED12 for RSeQC infer_experiment.py
if [[ "$FORCE" -eq 1 || ! -s "$REF_DIR/genome.bed" ]]; then
  echo "[INFO] Generating BED12 from GTF for RSeQC..."
  gffread "$REF_DIR/genome.gtf" --bed -o "$REF_DIR/genome.bed"
fi

# 6. Build HISAT2 index (supports both .ht2 and large .ht2l)
if [[ "$FORCE" -eq 1 || ( ! -s "$IDX_DIR/genome.1.ht2" && ! -s "$IDX_DIR/genome.1.ht2l" ) ]]; then
  echo "[INFO] Building HISAT2 index with $THREADS threads..."
  hisat2-build -p "$THREADS" "$REF_DIR/genome.fa" "$IDX_DIR/genome"
else
  echo "[SKIP] HISAT2 index already exists in $IDX_DIR"
fi

echo "[PASS] Stage 3 complete."
