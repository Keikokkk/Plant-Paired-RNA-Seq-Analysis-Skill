#!/usr/bin/env bash
set -euo pipefail

# Stage 4: Strandness detection (auto/unstranded/RF/FR), HISAT2 paired-end alignment
# piped directly to sorted BAM, RSeQC checks, and multi-sample featureCounts.
WORKDIR="."
SAMPLES=""
STRAND="auto"
THREADS=8
FEATURE_TYPE="exon"
ATTR_TYPE="gene_id"
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --workdir) WORKDIR="$2"; shift 2 ;;
    --samples) SAMPLES="$2"; shift 2 ;;
    --strand) STRAND="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --feature-type) FEATURE_TYPE="$2"; shift 2 ;;
    --attr-type) ATTR_TYPE="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    -h|--help)
      echo "Usage: $0 --workdir DIR --samples config/samples.tsv [--strand auto|unstranded|RF|FR] [--threads 8] [--force]"
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

[[ -n "$SAMPLES" && -f "$SAMPLES" ]] || { echo "[ERROR] samples.tsv not found: $SAMPLES" >&2; exit 1; }

REF_DIR="$WORKDIR/00_ref"
CLEAN_DIR="$WORKDIR/02_cleandata"
ALN_DIR="$WORKDIR/03_alignment"
QUANT_DIR="$WORKDIR/04_quantification"
mkdir -p "$ALN_DIR/logs" "$ALN_DIR/rseqc" "$QUANT_DIR"

echo "=== [Stage 4] Alignment (HISAT2) & Quantification (featureCounts) ==="

# Read sample list
mapfile -t SAMPLE_LIST < <(tail -n +2 "$SAMPLES" | tr -d '\r' | awk -F'\t' '$1 != "" {print $1}')
[[ "${#SAMPLE_LIST[@]}" -gt 0 ]] || { echo "[ERROR] No samples found in $SAMPLES" >&2; exit 1; }

# Auto-detect library strandness using the first sample (aligns first 200k read pairs)
if [[ "$STRAND" == "auto" ]]; then
  FIRST="${SAMPLE_LIST[0]}"
  PROBE_BAM="$ALN_DIR/rseqc/${FIRST}_strand_probe.bam"
  INFER_TXT="$ALN_DIR/rseqc/infer_experiment.txt"
  if [[ "$FORCE" -eq 1 || ! -s "$INFER_TXT" ]]; then
    echo "[INFO] Auto-detecting library strandness on sample $FIRST (first 200k read pairs)..."
    hisat2 -p "$THREADS" -u 200000 \
      -x "$REF_DIR/hisat2_index/genome" \
      -1 "$CLEAN_DIR/${FIRST}_clean_1.fastq.gz" \
      -2 "$CLEAN_DIR/${FIRST}_clean_2.fastq.gz" \
      --known-splicesite-infile "$REF_DIR/splicesites.txt" \
      2> "$ALN_DIR/rseqc/strand_probe.hisat2.log" \
      | samtools view -@ 2 -bS - \
      | samtools sort -@ 2 -o "$PROBE_BAM" -
    infer_experiment.py -r "$REF_DIR/genome.bed" -i "$PROBE_BAM" > "$INFER_TXT"
    rm -f "$PROBE_BAM"
  fi
  cat "$INFER_TXT"
  STRAND=$(python3 - "$INFER_TXT" <<'PY'
import re, sys
txt = open(sys.argv[1]).read()
m_fr = re.search(r'"1\+\+,1--,2\+-,2-\+":\s*([0-9.]+)', txt)
m_rf = re.search(r'"1\+-,1-\+,2\+\+,2--":\s*([0-9.]+)', txt)
fr = float(m_fr.group(1)) if m_fr else 0.5
rf = float(m_rf.group(1)) if m_rf else 0.5
if rf >= 0.80:
    print("RF")
elif fr >= 0.80:
    print("FR")
else:
    print("unstranded")
PY
  )
  echo "[OK] Detected strandness: $STRAND"
fi

case "$STRAND" in
  RF|rf)         HISAT_STRAND="--rna-strandness RF"; FC_STRAND=2 ;;
  FR|fr)         HISAT_STRAND="--rna-strandness FR"; FC_STRAND=1 ;;
  unstranded|no) HISAT_STRAND=""; FC_STRAND=0 ;;
  *) echo "[ERROR] Invalid --strand value: $STRAND (use auto|unstranded|RF|FR)" >&2; exit 1 ;;
esac
echo "$STRAND" > "$ALN_DIR/detected_strandness.txt"

# Align every sample via pipe -> sorted BAM
BAMS=()
SORT_THREADS=$(( THREADS > 4 ? 4 : THREADS ))
for SAMPLE in "${SAMPLE_LIST[@]}"; do
  BAM="$ALN_DIR/${SAMPLE}_sorted.bam"
  SUM="$ALN_DIR/logs/${SAMPLE}.hisat2.summary.txt"
  BAMS+=("$BAM")

  if [[ "$FORCE" -eq 0 && -s "$BAM" && -s "${BAM}.bai" && -s "$SUM" ]]; then
    echo "[SKIP] Alignment already completed for $SAMPLE"
    continue
  fi

  echo "[INFO] Aligning $SAMPLE (strand=$STRAND)..."
  # shellcheck disable=SC2086
  hisat2 -p "$THREADS" \
    -x "$REF_DIR/hisat2_index/genome" \
    -1 "$CLEAN_DIR/${SAMPLE}_clean_1.fastq.gz" \
    -2 "$CLEAN_DIR/${SAMPLE}_clean_2.fastq.gz" \
    --known-splicesite-infile "$REF_DIR/splicesites.txt" \
    --dta \
    --new-summary \
    --summary-file "$SUM" \
    $HISAT_STRAND \
    | samtools view -@ "$SORT_THREADS" -bS - \
    | samtools sort -@ "$SORT_THREADS" -m 1G -o "$BAM" -

  samtools index -@ "$SORT_THREADS" "$BAM"
  samtools flagstat -@ "$SORT_THREADS" "$BAM" > "$ALN_DIR/logs/${SAMPLE}.flagstat.txt"
done

# Summarize HISAT2 alignment rates
python3 - "$ALN_DIR/logs" "$SAMPLES" <<'PY'
import os, re, sys
log_dir, samples_file = sys.argv[1], sys.argv[2]
samples = [l.strip().split("\t")[0] for l in list(open(samples_file))[1:] if l.strip()]
out_tsv = os.path.join(log_dir, "alignment_summary.tsv")
rows = []
for s in samples:
    txt = open(os.path.join(log_dir, f"{s}.hisat2.summary.txt")).read()
    ov = re.search(r"Overall alignment rate:\s*([0-9.]+)%", txt)
    un = re.search(r"Aligned concordantly 1 time:\s*\d+\s*\(([0-9.]+)%\)", txt)
    mu = re.search(r"Aligned concordantly >1 times:\s*\d+\s*\(([0-9.]+)%\)", txt)
    rows.append([s, ov.group(1) if ov else "NA", un.group(1) if un else "NA", mu.group(1) if mu else "NA"])
with open(out_tsv, "w") as out:
    out.write("sample\toverall_align_pct\tconcordant_unique_pct\tconcordant_multi_pct\n")
    for r in rows:
        out.write("\t".join(r) + "\n")
print(f"[OK] Alignment summary written to {out_tsv}")
for r in rows:
    print("  " + "\t".join(r))
PY

# Multi-sample paired-end featureCounts
FC_OUT="$QUANT_DIR/featurecounts_raw.txt"
if [[ "$FORCE" -eq 1 || ! -s "$FC_OUT" ]]; then
  echo "[INFO] Running featureCounts (-p --countReadPairs -B -C -s $FC_STRAND)..."
  featureCounts \
    -T "$THREADS" \
    -p --countReadPairs \
    -B -C \
    -s "$FC_STRAND" \
    -t "$FEATURE_TYPE" \
    -g "$ATTR_TYPE" \
    -a "$REF_DIR/genome.gtf" \
    -o "$FC_OUT" \
    "${BAMS[@]}"
else
  echo "[SKIP] featureCounts output already exists: $FC_OUT"
fi

echo "[PASS] Stage 4 complete. Run calc_tpm_fpkm.py next."
