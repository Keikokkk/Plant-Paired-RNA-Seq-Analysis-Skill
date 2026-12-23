#!/usr/bin/env bash
set -euo pipefail

# Stage 1: Fetch or symlink paired-end raw FASTQ data (local path, HTTP/FTP URL, or SRR accession).
WORKDIR="."
SAMPLES=""
THREADS=8
MD5_FILE=""
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --workdir) WORKDIR="$2"; shift 2 ;;
    --samples) SAMPLES="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --md5) MD5_FILE="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    -h|--help)
      echo "Usage: $0 --workdir DIR --samples config/samples.tsv [--threads 8] [--md5 md5.txt] [--force]"
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

[[ -n "$SAMPLES" && -f "$SAMPLES" ]] || { echo "[ERROR] samples.tsv not found: $SAMPLES" >&2; exit 1; }

RAW_DIR="$WORKDIR/00_rawdata"
mkdir -p "$RAW_DIR" "$RAW_DIR/sra_cache"

fetch_one() {
  local src="$1"
  local dst="$2"
  if [[ "$FORCE" -eq 0 && -s "$dst" && ! -f "${dst}.aria2" ]]; then
    if [[ "$dst" != *.gz ]] || gzip -t "$dst" 2>/dev/null; then
      echo "[SKIP] Already exists & verified: $dst"
      return 0
    else
      echo "[WARN] Existing file failed gzip integrity test, re-downloading: $dst"
      rm -f "$dst" "${dst}.aria2"
    fi
  fi
  if [[ "$src" =~ ^https:// ]]; then
    echo "[INFO] Downloading HTTPS URL -> $dst"
    aria2c -x 8 -s 8 -k 4M -c \
      --max-tries=20 --retry-wait=10 --timeout=60 --connect-timeout=30 \
      --auto-file-renaming=false \
      -d "$(dirname "$dst")" -o "$(basename "$dst")" "$src"
  elif [[ "$src" =~ ^http:// || "$src" =~ ^ftp:// ]]; then
    # Use single-stream download on plain HTTP/FTP to avoid range-chunk corruption on proxies/ENA HTTP
    echo "[INFO] Downloading HTTP/FTP URL (single-stream safe mode) -> $dst"
    curl -fSL -C - --retry 15 --retry-delay 10 -o "$dst" "$src"
  else
    # Resolve relative local path against WORKDIR if needed
    local resolved="$src"
    if [[ ! -f "$resolved" && -f "$WORKDIR/$src" ]]; then
      resolved="$WORKDIR/$src"
    fi
    [[ -f "$resolved" ]] || { echo "[ERROR] Local FASTQ not found: $src" >&2; exit 1; }
    if [[ "$(realpath "$resolved")" != "$(realpath -m "$dst")" ]]; then
      ln -sf "$(realpath "$resolved")" "$dst"
      echo "[OK] Linked $resolved -> $dst"
    fi
  fi
  if [[ "$dst" == *.gz ]]; then
    echo "[INFO] Verifying gzip integrity: $(basename "$dst")"
    gzip -t "$dst" || { echo "[ERROR] Corrupt gzip file: $dst" >&2; rm -f "$dst"; exit 1; }
  fi
}

echo "=== [Stage 1] Preparing Paired-End Raw Data ==="
tail -n +2 "$SAMPLES" | tr -d '\r' | while IFS=$'\t' read -r SAMPLE R1 R2 GROUP BATCH; do
  [[ -z "$SAMPLE" ]] && continue
  DST_R1="$RAW_DIR/${SAMPLE}_1.fastq.gz"
  DST_R2="$RAW_DIR/${SAMPLE}_2.fastq.gz"

  # Support SRA accession in R1 column (e.g., SRR12345678)
  if [[ "$R1" =~ ^[SED]RR[0-9]+$ && ( -z "$R2" || "$R2" == "-" || "$R2" == "$R1" ) ]]; then
    if [[ "$FORCE" -eq 0 && -s "$DST_R1" && -s "$DST_R2" ]] && gzip -t "$DST_R1" 2>/dev/null && gzip -t "$DST_R2" 2>/dev/null; then
      echo "[SKIP] SRA paired files already exist & verified for $SAMPLE ($R1)"
    else
      echo "[INFO] Downloading SRA $R1 for sample $SAMPLE via prefetch (HTTPS + vdb-validate)..."
      prefetch "$R1" -O "$RAW_DIR/sra_cache" --max-size 50G --verify yes
      SRA_FILE="$RAW_DIR/sra_cache/${R1}/${R1}.sra"
      vdb-validate "$SRA_FILE"
      fasterq-dump "$SRA_FILE" \
        --split-files --threads "$THREADS" --temp "$RAW_DIR/sra_cache" -O "$RAW_DIR"
      [[ -s "$RAW_DIR/${R1}_1.fastq" && -s "$RAW_DIR/${R1}_2.fastq" ]] || {
        echo "[ERROR] SRA $R1 did not produce paired-end _1/_2 FASTQ files!" >&2; exit 1;
      }
      pigz -f -p "$THREADS" "$RAW_DIR/${R1}_1.fastq" "$RAW_DIR/${R1}_2.fastq"
      mv -f "$RAW_DIR/${R1}_1.fastq.gz" "$DST_R1"
      mv -f "$RAW_DIR/${R1}_2.fastq.gz" "$DST_R2"
      rm -rf "$RAW_DIR/sra_cache/${R1}"
    fi
  else
    fetch_one "$R1" "$DST_R1"
    fetch_one "$R2" "$DST_R2"
  fi

  [[ -s "$DST_R1" && -s "$DST_R2" ]] || { echo "[ERROR] Missing or empty FASTQ for $SAMPLE" >&2; exit 1; }
done

if [[ -n "$MD5_FILE" && -f "$MD5_FILE" ]]; then
  echo "[INFO] Verifying MD5 checksums..."
  (cd "$RAW_DIR" && md5sum -c "$(realpath "$MD5_FILE")")
fi

echo "[PASS] Stage 1 complete. Paired-end raw files are ready in $RAW_DIR."
