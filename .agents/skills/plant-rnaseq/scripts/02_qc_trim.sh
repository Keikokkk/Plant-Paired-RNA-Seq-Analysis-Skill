#!/usr/bin/env bash
set -euo pipefail

# Stage 2: Raw FastQC + fastp paired-end trimming + MultiQC + structured QC summary table.
WORKDIR="."
SAMPLES=""
THREADS=8
QUAL=20
MIN_LEN=50
SKIP_RAW_FASTQC=0
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --workdir) WORKDIR="$2"; shift 2 ;;
    --samples) SAMPLES="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --qual) QUAL="$2"; shift 2 ;;
    --min-len) MIN_LEN="$2"; shift 2 ;;
    --skip-raw-fastqc) SKIP_RAW_FASTQC=1; shift ;;
    --force) FORCE=1; shift ;;
    -h|--help)
      echo "Usage: $0 --workdir DIR --samples config/samples.tsv [--threads 8] [--qual 20] [--min-len 50] [--force]"
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

[[ -n "$SAMPLES" && -f "$SAMPLES" ]] || { echo "[ERROR] samples.tsv not found: $SAMPLES" >&2; exit 1; }

RAW_DIR="$WORKDIR/00_rawdata"
QC_RAW_DIR="$WORKDIR/01_qc_raw"
CLEAN_DIR="$WORKDIR/02_cleandata"
mkdir -p "$QC_RAW_DIR/fastqc" "$QC_RAW_DIR/multiqc" "$CLEAN_DIR/qc"

echo "=== [Stage 2] Raw QC & fastp Paired-End Trimming ==="

if [[ "$SKIP_RAW_FASTQC" -eq 0 ]]; then
  RAW_FILES=()
  while IFS=$'\t' read -r SAMPLE _R1 _R2 _GROUP _BATCH; do
    [[ -z "$SAMPLE" ]] && continue
    RAW_FILES+=("$RAW_DIR/${SAMPLE}_1.fastq.gz" "$RAW_DIR/${SAMPLE}_2.fastq.gz")
  done < <(tail -n +2 "$SAMPLES" | tr -d '\r')

  if [[ "$FORCE" -eq 1 || ! -s "$QC_RAW_DIR/multiqc/raw_multiqc_report.html" ]]; then
    fastqc -t "$THREADS" -o "$QC_RAW_DIR/fastqc" "${RAW_FILES[@]}"
    multiqc "$QC_RAW_DIR/fastqc" -o "$QC_RAW_DIR/multiqc" --filename raw_multiqc_report.html --force
  else
    echo "[SKIP] Raw FastQC/MultiQC report already exists."
  fi
fi

while IFS=$'\t' read -r SAMPLE _R1 _R2 _GROUP _BATCH; do
  [[ -z "$SAMPLE" ]] && continue
  IN_R1="$RAW_DIR/${SAMPLE}_1.fastq.gz"
  IN_R2="$RAW_DIR/${SAMPLE}_2.fastq.gz"
  OUT_R1="$CLEAN_DIR/${SAMPLE}_clean_1.fastq.gz"
  OUT_R2="$CLEAN_DIR/${SAMPLE}_clean_2.fastq.gz"
  JSON_OUT="$CLEAN_DIR/qc/${SAMPLE}_fastp.json"
  HTML_OUT="$CLEAN_DIR/qc/${SAMPLE}_fastp.html"

  if [[ "$FORCE" -eq 0 && -s "$OUT_R1" && -s "$OUT_R2" && -s "$JSON_OUT" ]]; then
    echo "[SKIP] fastp already completed for $SAMPLE"
    continue
  fi

  echo "[INFO] Running fastp for $SAMPLE..."
  fastp \
    -i "$IN_R1" \
    -I "$IN_R2" \
    -o "$OUT_R1" \
    -O "$OUT_R2" \
    --detect_adapter_for_pe \
    --trim_poly_g \
    --trim_poly_x \
    --qualified_quality_phred "$QUAL" \
    --unqualified_percent_limit 40 \
    --n_base_limit 5 \
    --length_required "$MIN_LEN" \
    --thread "$THREADS" \
    --html "$HTML_OUT" \
    --json "$JSON_OUT"
done < <(tail -n +2 "$SAMPLES" | tr -d '\r')

multiqc "$CLEAN_DIR/qc" -o "$CLEAN_DIR/qc" --filename clean_multiqc_report.html --force

# Summarize fastp JSON metrics for quick gate review
python3 - "$CLEAN_DIR/qc" "$SAMPLES" <<'PY'
import json, os, sys
qc_dir, samples_file = sys.argv[1], sys.argv[2]
samples = []
with open(samples_file) as f:
    next(f)
    for line in f:
        line = line.strip()
        if line:
            samples.append(line.split("\t")[0])

out_tsv = os.path.join(qc_dir, "fastp_summary.tsv")
header = ["sample", "raw_reads", "clean_reads", "retention_pct", "raw_q30_pct", "clean_q20_pct", "clean_q30_pct", "clean_gc_pct", "adapter_trimmed_reads"]
rows = []
for s in samples:
    jp = os.path.join(qc_dir, f"{s}_fastp.json")
    with open(jp) as f:
        d = json.load(f)
    bef = d["summary"]["before_filtering"]
    aft = d["summary"]["after_filtering"]
    ret = (aft["total_reads"] / bef["total_reads"] * 100.0) if bef["total_reads"] else 0.0
    adp = d.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0)
    rows.append([
        s,
        bef["total_reads"],
        aft["total_reads"],
        f"{ret:.2f}",
        f"{bef['q30_rate']*100:.2f}",
        f"{aft['q20_rate']*100:.2f}",
        f"{aft['q30_rate']*100:.2f}",
        f"{aft['gc_content']*100:.2f}",
        adp,
    ])

with open(out_tsv, "w") as out:
    out.write("\t".join(header) + "\n")
    for r in rows:
        out.write("\t".join(map(str, r)) + "\n")

print(f"[OK] Wrote fastp summary: {out_tsv}")
print("\t".join(header))
for r in rows:
    print("\t".join(map(str, r)))
PY

echo "[PASS] Stage 2 complete."
