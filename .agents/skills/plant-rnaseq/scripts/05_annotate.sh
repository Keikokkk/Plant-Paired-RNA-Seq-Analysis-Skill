#!/usr/bin/env bash
set -euo pipefail

# Stage 5: Plant functional annotation with:
#   1) Per-genome local annotation cache (default: ~/rnaseq_work/annot_cache/<genome_id>)
#      supporting both eggNOG-mapper and DIAMOND/TAIR10 cached outputs.
#   2) --plant-diamond : Fast local plant homology annotation (< 1 min, ~10 MB download)
#      using DIAMOND blastp vs Arabidopsis TAIR10 + org.At.tair.db (GO) + KEGG ath REST API.
#   3) --web-prepare / --eggnog-annotations : Web eggNOG-mapper workflow (auto-splits
#      > 95,000 sequences into upload batches and merges multi-batch *.emapper.annotations).
#   4) --eggnog-db : Optional local eggNOG-mapper execution.

WORKDIR="."
SCRIPTS_DIR=""
CACHE_DIR="${HOME}/rnaseq_work/annot_cache"
GENOME_ID=""
EGGNOG_DB=""
EGGNOG_ANNOT=""
PROTEIN_FAA=""
MAX_SEQS=95000
THREADS=8
WEB_PREPARE=0
PLANT_DIAMOND=0
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --workdir) WORKDIR="$2"; shift 2 ;;
    --scripts-dir) SCRIPTS_DIR="$2"; shift 2 ;;
    --cache-dir) CACHE_DIR="$2"; shift 2 ;;
    --genome-id) GENOME_ID="$2"; shift 2 ;;
    --eggnog-db) EGGNOG_DB="$2"; shift 2 ;;
    --eggnog-annotations) EGGNOG_ANNOT="$2"; shift 2 ;;
    --protein-faa) PROTEIN_FAA="$2"; shift 2 ;;
    --max-seqs) MAX_SEQS="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    --web-prepare|--extract-only) WEB_PREPARE=1; shift ;;
    --plant-diamond) PLANT_DIAMOND=1; shift ;;
    --force) FORCE=1; shift ;;
    -h|--help)
      cat <<EOF
Usage: $0 --workdir DIR [--scripts-dir DIR] [--genome-id ID] [--cache-dir DIR]
          [--web-prepare | --plant-diamond | --eggnog-annotations FILE_OR_DIR_OR_CSV | --eggnog-db DB_DIR]
          [--protein-faa OFFICIAL_PEP_FA] [--max-seqs 95000] [--threads 8] [--force]

Modes:
  --web-prepare                Check cache; if miss, extract longest proteins and split into <= --max-seqs batches for web upload.
  --plant-diamond              Fast local plant annotation (< 1 min): DIAMOND vs Arabidopsis TAIR10 + org.At.tair.db + KEGG ath, saved to cache.
  --eggnog-annotations PATH    Merge & parse downloaded *.emapper.annotations (file, CSV, or dir) and save to cache.
  --eggnog-db DIR              Optional: run local eggNOG-mapper against a local database directory and save to cache.
EOF
      exit 0 ;;
    *) echo "[ERROR] Unknown argument: $1" >&2; exit 1 ;;
  esac
done

export PYTHONNOUSERSITE=1
[[ -n "$SCRIPTS_DIR" ]] || SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

REF_DIR="$WORKDIR/00_ref"
QUANT_DIR="$WORKDIR/04_quantification"
ANNOT_DIR="$WORKDIR/05_annotation"
UPLOAD_DIR="$ANNOT_DIR/web_upload"
FINAL_EGGNOG="$ANNOT_DIR/plant_annot.emapper.annotations"
mkdir -p "$ANNOT_DIR" "$CACHE_DIR"

echo "=== [Stage 5] Plant Functional Annotation (Cache + Web eggNOG / Fast DIAMOND) ==="

# 1. Extract longest protein per gene
if [[ "$FORCE" -eq 1 || ! -s "$ANNOT_DIR/longest_proteins.fa" ]]; then
  if [[ -s "$REF_DIR/genome.fa" && -s "$REF_DIR/genome.gtf" ]]; then
    echo "[INFO] Extracting transcript proteins with gffread..."
    gffread -y "$ANNOT_DIR/all_proteins.fa" -g "$REF_DIR/genome.fa" "$REF_DIR/genome.gtf"
    python3 "$SCRIPTS_DIR/extract_longest_protein.py" \
      --gtf "$REF_DIR/genome.gtf" \
      --pep "$ANNOT_DIR/all_proteins.fa" \
      --out "$ANNOT_DIR/longest_proteins.fa"
  elif [[ -z "$EGGNOG_ANNOT" ]]; then
    echo "[ERROR] Missing $REF_DIR/genome.fa or $REF_DIR/genome.gtf." >&2
    exit 1
  fi
else
  echo "[SKIP] longest_proteins.fa already exists."
fi

# 2. Compute deterministic cache key
if [[ -n "$GENOME_ID" ]]; then
  CACHE_KEY="$(printf '%s' "$GENOME_ID" | tr -cs 'A-Za-z0-9._-' '_' | sed 's/^_//; s/_$//')"
elif [[ -s "$ANNOT_DIR/longest_proteins.fa" ]]; then
  CACHE_KEY="proteome_$(sha256sum "$ANNOT_DIR/longest_proteins.fa" | awk '{print substr($1,1,16)}')"
else
  CACHE_KEY="custom_annot"
fi
GENOME_CACHE="$CACHE_DIR/$CACHE_KEY"
echo "[INFO] Annotation cache key: $CACHE_KEY ($GENOME_CACHE)"

merge_matrices_with_annot() {
  python3 - "$QUANT_DIR" "$ANNOT_DIR/gene_annotation.tsv" <<'PY'
import os, sys, pandas as pd
quant_dir, annot_path = sys.argv[1], sys.argv[2]
annot = pd.read_csv(annot_path, sep="\t")
for name in ["tpm", "fpkm"]:
    mat_path = os.path.join(quant_dir, f"{name}_matrix.tsv")
    if os.path.exists(mat_path):
        mat = pd.read_csv(mat_path, sep="\t")
        merged = mat.merge(annot, on="gene_id", how="left").fillna("-")
        merged.to_csv(os.path.join(quant_dir, f"{name}_matrix_annotated.tsv"), sep="\t", index=False)
print("[OK] Merged annotations into TPM and FPKM matrices.")
PY
}

finalize_eggnog_and_cache() {
  python3 "$SCRIPTS_DIR/parse_eggnog_and_merge.py" \
    "$FINAL_EGGNOG" \
    "$QUANT_DIR" \
    "$ANNOT_DIR"

  mkdir -p "$GENOME_CACHE"
  cp -f "$FINAL_EGGNOG" "$GENOME_CACHE/plant_annot.emapper.annotations"
  for f in gene_annotation.tsv go_term2gene.tsv kegg_term2gene.tsv kegg_term2name.tsv; do
    [[ -s "$ANNOT_DIR/$f" ]] && cp -f "$ANNOT_DIR/$f" "$GENOME_CACHE/$f"
  done
  echo "[OK] Saved reusable genome annotation cache to: $GENOME_CACHE"
}

# 3. Check local genome annotation cache first (supports both eggNOG & DIAMOND/TAIR10 caches)
if [[ "$FORCE" -eq 0 && -z "$EGGNOG_ANNOT" ]]; then
  if [[ -s "$GENOME_CACHE/plant_annot.emapper.annotations" ]]; then
    echo "[CACHE HIT] Reusing cached eggNOG annotations from $GENOME_CACHE (no web upload needed!)."
    cp -f "$GENOME_CACHE/plant_annot.emapper.annotations" "$FINAL_EGGNOG"
    finalize_eggnog_and_cache
    echo "[PASS] Stage 5 complete (via eggNOG cache)."
    exit 0
  elif [[ -s "$GENOME_CACHE/gene_annotation.tsv" && -s "$GENOME_CACHE/go_term2gene.tsv" && -s "$GENOME_CACHE/kegg_term2gene.tsv" ]]; then
    echo "[CACHE HIT] Reusing cached plant homology annotations from $GENOME_CACHE (no download/upload needed!)."
    for f in gene_annotation.tsv go_term2gene.tsv kegg_term2gene.tsv kegg_term2name.tsv; do
      [[ -s "$GENOME_CACHE/$f" ]] && cp -f "$GENOME_CACHE/$f" "$ANNOT_DIR/$f"
    done
    merge_matrices_with_annot
    echo "[PASS] Stage 5 complete (via plant homology cache)."
    exit 0
  fi
fi

# 4. Mode D: Fast Local Plant Homology Annotation (DIAMOND vs Arabidopsis TAIR10 + org.At.tair.db + KEGG ath)
if [[ "$PLANT_DIAMOND" -eq 1 ]]; then
  DB_DIR="$CACHE_DIR/_shared_tair10_db"
  mkdir -p "$DB_DIR"

  if [[ ! -s "$DB_DIR/tair10_pep.dmnd" ]]; then
    echo "[INFO] Downloading Arabidopsis thaliana TAIR10 proteome (~10 MB)..."
    curl -fSL -o "$DB_DIR/tair10_pep.fa.gz" \
      "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/arabidopsis_thaliana/pep/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz"
    gzip -dc "$DB_DIR/tair10_pep.fa.gz" > "$DB_DIR/tair10_pep.fa"
    diamond makedb --in "$DB_DIR/tair10_pep.fa" -d "$DB_DIR/tair10_pep" --threads "$THREADS"
  fi
  if [[ ! -s "$DB_DIR/kegg_ath_link.tsv" || ! -s "$DB_DIR/kegg_ath_list.tsv" ]]; then
    curl -fSL -o "$DB_DIR/kegg_ath_link.tsv" "https://rest.kegg.jp/link/pathway/ath"
    curl -fSL -o "$DB_DIR/kegg_ath_list.tsv" "https://rest.kegg.jp/list/pathway/ath"
  fi
  if [[ ! -s "$DB_DIR/tair_go_map.tsv" ]]; then
    Rscript - "$DB_DIR/tair_go_map.tsv" <<'RS'
suppressPackageStartupMessages({
  library(org.At.tair.db); library(AnnotationDbi); library(dplyr); library(readr)
})
out_file <- commandArgs(trailingOnly = TRUE)[1]
keys_all <- keys(org.At.tair.db, keytype = "TAIR")
go_map <- suppressMessages(AnnotationDbi::select(
  org.At.tair.db, keys = keys_all, columns = c("GO", "ONTOLOGY", "SYMBOL"), keytype = "TAIR"
)) %>% filter(!is.na(GO)) %>% distinct(TAIR, GO, ONTOLOGY, SYMBOL)
write_tsv(go_map, out_file)
RS
  fi

  echo "[INFO] Running local DIAMOND blastp vs TAIR10 ($THREADS threads)..."
  diamond blastp \
    -q "$ANNOT_DIR/longest_proteins.fa" \
    -d "$DB_DIR/tair10_pep" \
    -o "$ANNOT_DIR/diamond_vs_tair10.tsv" \
    --evalue 1e-5 --max-target-seqs 1 \
    --outfmt 6 qseqid sseqid pident length evalue bitscore stitle \
    --threads "$THREADS"

  python3 - "$ANNOT_DIR/diamond_vs_tair10.tsv" "$DB_DIR/tair_go_map.tsv" \
            "$DB_DIR/kegg_ath_link.tsv" "$DB_DIR/kegg_ath_list.tsv" \
            "$ANNOT_DIR/longest_proteins.fa" "$PROTEIN_FAA" "$ANNOT_DIR" <<'PY'
import os, re, sys
from collections import defaultdict
import pandas as pd

hits_f, tair_go_f, kegg_link_f, kegg_list_f, longest_fa, prot_faa, annot_dir = sys.argv[1:8]

all_gids = []
with open(longest_fa, encoding="utf-8", errors="replace") as f:
    for line in f:
        if line.startswith(">"):
            all_gids.append(line[1:].split()[0])

gwh_map = {}
if prot_faa and os.path.isfile(prot_faa):
    with open(prot_faa, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                pid = line[1:].split()[0]
                mg = re.search(r"Gene=(\S+)", line)
                mo = re.search(r"OriGeneID=(\S+)", line)
                if mo:
                    gwh_map[mo.group(1)] = (mg.group(1) if mg else "-", pid)

tair_gos = defaultdict(set)
tair_sym = {}
tg = pd.read_csv(tair_go_f, sep="\t", dtype=str).fillna("")
for tair, go, sym in zip(tg["TAIR"], tg["GO"], tg["SYMBOL"]):
    if go.startswith("GO:"):
        tair_gos[tair].add(go)
    if sym and tair not in tair_sym:
        tair_sym[tair] = sym

tair_kegg = defaultdict(set)
with open(kegg_link_f, encoding="utf-8") as f:
    for line in f:
        p = line.strip().split("\t")
        if len(p) == 2:
            tair_kegg[p[0].replace("ath:", "")].add(p[1].replace("path:", ""))

kegg_names = []
with open(kegg_list_f, encoding="utf-8") as f:
    for line in f:
        p = line.strip().split("\t")
        if len(p) == 2:
            pw = p[0].replace("path:", "")
            nm = re.sub(r"\s*-\s*Arabidopsis thaliana.*$", "", p[1]).strip()
            kegg_names.append((pw, nm))
pd.DataFrame(kegg_names, columns=["TERM", "NAME"]).to_csv(
    os.path.join(annot_dir, "kegg_term2name.tsv"), sep="\t", index=False
)

rows, go_pairs, kegg_pairs, seen = [], [], [], set()
with open(hits_f, encoding="utf-8") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 7 or p[0] in seen:
            continue
        gid, sseqid, pident, _, evalue, _, stitle = p[:7]
        seen.add(gid)
        tair = sseqid.split(".")[0]
        m_sym = re.search(r"gene_symbol:(\S+)", stitle)
        m_desc = re.search(r"description:(.*)$", stitle)
        sym = tair_sym.get(tair) or (m_sym.group(1) if m_sym else "-")
        desc = re.sub(r"\s*\[Source:.*\]$", "", (m_desc.group(1).strip() if m_desc else stitle)).strip() or "-"
        gos = sorted(tair_gos.get(tair, set()))
        kps = sorted(tair_kegg.get(tair, set()))
        for g in gos:
            go_pairs.append((g, gid))
        for k in kps:
            kegg_pairs.append((k, gid))
        rec = {"gene_id": gid}
        if gwh_map:
            rec["GWH_Gene_ID"], rec["GWH_Protein_ID"] = gwh_map.get(gid, ("-", "-"))
        rec.update({
            "TAIR_homolog": tair, "Preferred_name": sym, "Description": desc,
            "Homolog_pident": pident, "Homolog_evalue": evalue,
            "GOs": ",".join(gos) if gos else "-",
            "KEGG_Pathway": ",".join(kps) if kps else "-",
        })
        rows.append(rec)

for gid in all_gids:
    if gid not in seen:
        rec = {"gene_id": gid}
        if gwh_map:
            rec["GWH_Gene_ID"], rec["GWH_Protein_ID"] = gwh_map.get(gid, ("-", "-"))
        rec.update({
            "TAIR_homolog": "-", "Preferred_name": "-", "Description": "Uncharacterized protein",
            "Homolog_pident": "-", "Homolog_evalue": "-", "GOs": "-", "KEGG_Pathway": "-",
        })
        rows.append(rec)

pd.DataFrame(rows).to_csv(os.path.join(annot_dir, "gene_annotation.tsv"), sep="\t", index=False)
pd.DataFrame(go_pairs, columns=["TERM", "GENE"]).drop_duplicates().to_csv(
    os.path.join(annot_dir, "go_term2gene.tsv"), sep="\t", index=False
)
pd.DataFrame(kegg_pairs, columns=["TERM", "GENE"]).drop_duplicates().to_csv(
    os.path.join(annot_dir, "kegg_term2gene.tsv"), sep="\t", index=False
)
print(f"[OK] Plant DIAMOND annotated {len(seen)}/{len(all_gids)} genes; GO pairs={len(go_pairs)}, KEGG pairs={len(kegg_pairs)}.")
PY

  merge_matrices_with_annot
  mkdir -p "$GENOME_CACHE"
  for f in gene_annotation.tsv go_term2gene.tsv kegg_term2gene.tsv kegg_term2name.tsv; do
    [[ -s "$ANNOT_DIR/$f" ]] && cp -f "$ANNOT_DIR/$f" "$GENOME_CACHE/$f"
  done
  echo "[OK] Saved reusable plant homology cache to: $GENOME_CACHE"
  echo "[PASS] Stage 5 complete (via fast local DIAMOND/TAIR10)."
  exit 0
fi

# 5. Mode A: Prepare FASTA batch(es) for Web eggNOG-mapper (auto-split > MAX_SEQS)
if [[ "$WEB_PREPARE" -eq 1 ]]; then
  rm -rf "$UPLOAD_DIR"
  mkdir -p "$UPLOAD_DIR"

  python3 - "$ANNOT_DIR/longest_proteins.fa" "$UPLOAD_DIR" "$MAX_SEQS" <<'PY'
import os, sys

in_fa, out_dir, max_seqs = sys.argv[1], sys.argv[2], int(sys.argv[3])
records = []
cur_hdr, cur_seq = None, []
with open(in_fa, encoding="utf-8", errors="replace") as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_hdr is not None:
                records.append((cur_hdr, "".join(cur_seq)))
            cur_hdr = line
            cur_seq = []
        else:
            cur_seq.append(line)
    if cur_hdr is not None:
        records.append((cur_hdr, "".join(cur_seq)))

total = len(records)
if total == 0:
    print("[ERROR] longest_proteins.fa contains 0 sequences!", file=sys.stderr)
    sys.exit(1)

n_batches = (total + max_seqs - 1) // max_seqs
manifest = os.path.join(out_dir, "batches.txt")
with open(manifest, "w", encoding="utf-8") as mf:
    for b in range(n_batches):
        chunk = records[b * max_seqs : (b + 1) * max_seqs]
        out_fa = os.path.join(out_dir, f"batch_{b + 1:02d}.fa")
        with open(out_fa, "w", encoding="utf-8") as out:
            for hdr, seq in chunk:
                out.write(f"{hdr}\n{seq}\n")
        mf.write(f"{out_fa}\n")
        print(f"[WEB_BATCH] {out_fa} ({len(chunk)} sequences)")

print(f"[INFO] Total proteins: {total}; split into {n_batches} batch(es) (limit={max_seqs}/batch).")
PY

  echo "[ACTION_REQUIRED] Cache miss for '$CACHE_KEY'."
  echo "Upload each batch in $UPLOAD_DIR/batches.txt to http://eggnog-mapper.embl.de/ (prefer stable v2.1.14),"
  echo "OR run fast local plant homology annotation (< 1 min) with:"
  echo "  bash $0 --workdir \"$WORKDIR\" --scripts-dir \"$SCRIPTS_DIR\" --genome-id \"$CACHE_KEY\" --plant-diamond --threads $THREADS"
  exit 0
fi

# 6. Mode B: Merge & parse downloaded Web eggNOG-mapper annotation file(s)
if [[ -n "$EGGNOG_ANNOT" ]]; then
  python3 - "$EGGNOG_ANNOT" "$FINAL_EGGNOG" <<'PY'
import glob, os, sys

src_arg, out_file = sys.argv[1], sys.argv[2]
inputs = []
if os.path.isdir(src_arg):
    inputs = sorted(glob.glob(os.path.join(src_arg, "*.emapper.annotations")))
    if not inputs:
        inputs = sorted(glob.glob(os.path.join(src_arg, "*.annotations")))
else:
    for part in src_arg.split(","):
        p = part.strip()
        if p:
            inputs.append(p)

if not inputs:
    print(f"[ERROR] No annotation files found from: {src_arg}", file=sys.stderr)
    sys.exit(1)

missing = [p for p in inputs if not os.path.isfile(p)]
if missing:
    print(f"[ERROR] Missing annotation file(s): {missing}", file=sys.stderr)
    sys.exit(1)

header_line = None
seen_genes = set()
merged_rows = []
for path in inputs:
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#query"):
                if header_line is None:
                    header_line = line
                continue
            if not line.strip():
                continue
            gid = line.split("\t", 1)[0]
            if gid not in seen_genes:
                seen_genes.add(gid)
                merged_rows.append(line)

if header_line is None:
    print("[ERROR] No '#query' header found in provided eggNOG annotation file(s).", file=sys.stderr)
    sys.exit(1)

with open(out_file, "w", encoding="utf-8") as out:
    out.write(header_line)
    out.writelines(merged_rows)

print(f"[OK] Merged {len(inputs)} eggNOG annotation file(s) -> {out_file} ({len(merged_rows)} unique genes).")
PY

  finalize_eggnog_and_cache
  echo "[PASS] Stage 5 complete (from Web eggNOG annotations, saved to cache)."
  exit 0
fi

# 7. Mode C (Optional fallback): Local eggNOG-mapper
if [[ -n "$EGGNOG_DB" ]]; then
  [[ -d "$EGGNOG_DB" ]] || { echo "[ERROR] eggNOG database dir not found: $EGGNOG_DB" >&2; exit 1; }
  if [[ "$FORCE" -eq 1 || ! -s "$FINAL_EGGNOG" ]]; then
    echo "[INFO] Running local eggNOG-mapper (--tax_scope Viridiplantae)..."
    emapper.py \
      -i "$ANNOT_DIR/longest_proteins.fa" \
      -o plant_annot \
      --output_dir "$ANNOT_DIR" \
      --cpu "$THREADS" \
      -m diamond \
      --tax_scope Viridiplantae \
      --data_dir "$EGGNOG_DB" \
      --override
  fi
  finalize_eggnog_and_cache
  echo "[PASS] Stage 5 complete (via local eggNOG-mapper, saved to cache)."
  exit 0
fi

echo "[ERROR] No cache hit and no mode specified. Use --plant-diamond, --web-prepare, --eggnog-annotations <path>, or --eggnog-db <dir>." >&2
exit 1
