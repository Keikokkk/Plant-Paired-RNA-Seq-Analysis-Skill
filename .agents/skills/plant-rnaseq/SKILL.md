---
name: plant-rnaseq
description: >-
  End-to-end paired-end, reference-based RNA-seq analysis workflow tailored for
  plant samples on Windows + WSL. Activate whenever the user provides plant
  paired-end FASTQ data (local paths, NCBI SRA accessions, or download URLs)
  and a reference genome (FASTA + GTF/GFF3, local or URL) and wants gene-level
  quantification (Counts, TPM, FPKM), functional annotation (eggNOG-mapper),
  differential expression (DESeq2), GO/KEGG/GSEA enrichment, QC reports, or
  publication-ready plots.
---

# Plant Paired-End Reference-Based RNA-seq Skill

Run a reproducible, quality-gated paired-end RNA-seq pipeline for **plant**
transcriptomes in WSL (`plant_rnaseq` conda environment), orchestrated from
Windows.

> Scope: **Paired-end + Reference-based + Plant samples only.** Do not use for
> single-end sequencing or de novo transcriptome assembly.

---

## 1. Pre-Flight Information Gathering (Ask Before Running)

Confirm the following inputs with the user before executing heavy compute (do
not invent sample groups, contrasts, or reference URLs):

1. **Raw Paired-End Data Source**:
   - Local directory/files (`*_1.fastq.gz` / `*_2.fastq.gz` or `*_R1.fq.gz` / `*_R2.fq.gz`), **or**
   - NCBI SRA accession list (`SRR...`), **or**
   - Direct download URLs (ENA / NGDC-GSA / sequencing provider links).
2. **Experimental Design**:
   - Sample-to-group mapping (biological replicates per group, optional `batch` column).
   - Desired pairwise contrasts (`treat` vs `control`).
3. **Reference Genome & Annotation**:
   - Local paths or download URLs for genome `.fa`/`.fa.gz` and annotation `.gtf`/`.gff3` (`.gz` supported).
   - Plant type: **dicot**, **monocot/grass**, or **polyploid** (used to apply correct QC thresholds in [plant_qc_thresholds.md](./references/plant_qc_thresholds.md)).
4. **Functional Annotation Mode (Default: Web eggNOG-mapper + Local Genome Cache)**:
   - **Default (No 50 GB local DB required)**: Automatically check the per-genome local cache (`~/rnaseq_work/annot_cache/<genome_id>/`). On cache miss, extract `longest_proteins.fa` (auto-splitting into ≤ 95,000-sequence batches if the plant genome exceeds the 100k web limit), upload automatically to `http://eggnog-mapper.embl.de/` via the `browser` subagent, download `.emapper.annotations` once finished, merge batches, and cache locally so future projects on the same plant genome reuse annotations instantly.
   - Ask the user for an optional email address (used on the eggNOG web submission form for job notification) and a short `<genome_id>` label (e.g., `arabidopsis_tair10`, `oryza_sativa_msu7`) for caching.
   - Optional overrides: reuse a user-provided `.emapper.annotations` file or a local `--eggnog-db` directory if explicitly requested.
5. **Output & Compute Settings**:
   - Working directory: check which Windows drive hosts WSL's `ext4.vhdx` (via `HKCU:\Software\Microsoft\Windows\CurrentVersion\Lxss` `BasePath`) and verify that physical drive's free space (`Get-PSDrive`), because `df -h /` inside WSL only shows the 1 TB virtual max size. Use native Linux `~/rnaseq_work/<project_name>` (5–10× faster I/O) whenever the host drive has ≥ 80 GB physical free space; otherwise place `--workdir` on a spacious Windows data drive (`/mnt/e/...` or `/mnt/d/...`).
   - Final Windows export directory (e.g., `D:\RNAseq_results\<project_name>`).
   - CPU threads (default: `8`) and DEG thresholds (default: `|log2FC| >= 1.0`, `padj < 0.05`).

---

## 2. Windows ↔ WSL Execution Convention

- Convert Windows paths (`D:\path\to\file`) to WSL paths (`/mnt/d/path/to/file`) before passing them to WSL scripts.
- Resolve the Skill scripts directory in WSL (e.g., `SKILL_DIR="/mnt/d/Google Antigravity/RNA seq analysis/.agents/skills/plant-rnaseq"`).
- Always run commands inside WSL with the `plant_rnaseq` conda environment activated (note: non-interactive WSL shells may not load `~/.bashrc`, so source `conda.sh` explicitly):

```bash
wsl -e bash -lc 'export PYTHONNOUSERSITE=1; for p in ~/miniforge3 ~/miniconda3 ~/mambaforge ~/anaconda3; do [ -f "$p/etc/profile.d/conda.sh" ] && source "$p/etc/profile.d/conda.sh" && break; done && conda activate plant_rnaseq && <command>'
```

---

## 3. Step-by-Step Pipeline & Mandatory Validation Gates

Run the pipeline stage by stage. All shell scripts are **idempotent** (they skip
completed outputs unless `--force` is passed) so interrupted runs can resume cleanly.

### Stage 0 — Environment & Resource Preflight
Run [00_check_env.sh](./scripts/00_check_env.sh):
```bash
bash "$SKILL_DIR/scripts/00_check_env.sh" --workdir "$WORKDIR" --env plant_rnaseq
```
- **Gate 0**: Verify all required CLI tools (`fastqc`, `fastp`, `multiqc`, `hisat2`, `samtools`, `featureCounts`, `gffread`, `infer_experiment.py`, `python3`, `Rscript`) and R packages (`DESeq2`, `clusterProfiler`, `enrichplot`, `ashr`, `GO.db`) report `OK`, and free disk space is sufficient (≥ 4× raw FASTQ size). If anything is missing, consult [troubleshooting.md](./references/troubleshooting.md) or install from [environment.yml](./resources/environment.yml).

### Stage 1 — Config & Raw Paired-End Data Acquisition
1. Create `$WORKDIR/config/samples.tsv` and `$WORKDIR/config/comparisons.tsv` matching [samples_template.tsv](./resources/samples_template.tsv) and [comparisons_template.tsv](./resources/comparisons_template.tsv).
2. Run [01_fetch_data.sh](./scripts/01_fetch_data.sh):
```bash
bash "$SKILL_DIR/scripts/01_fetch_data.sh" \
  --workdir "$WORKDIR" \
  --samples "$WORKDIR/config/samples.tsv" \
  --threads 8
```
- **Gate 1**: Confirm every sample in `samples.tsv` has both non-empty R1 and R2 `.fastq.gz`/`.fq.gz` files in `00_rawdata/` (and MD5 passes if provided).

### Stage 2 — Raw QC, Trimming (`fastp`), and Clean QC
Run [02_qc_trim.sh](./scripts/02_qc_trim.sh):
```bash
bash "$SKILL_DIR/scripts/02_qc_trim.sh" \
  --workdir "$WORKDIR" \
  --samples "$WORKDIR/config/samples.tsv" \
  --threads 8
```
- **Gate 2**: Inspect `$WORKDIR/02_cleandata/qc/fastp_summary.tsv` and MultiQC reports against [plant_qc_thresholds.md](./references/plant_qc_thresholds.md):
  - Clean Q20 ≥ 90%, Clean Q30 ≥ 85% (target ≥ 90%).
  - Clean reads retention ≥ 85% (warn if < 80%; stop & ask user if < 70%).
  - **Plant GC rule**: Do NOT flag GC > 50% as contamination in monocots/grasses (50%–58% is normal); check replicate consistency instead.

### Stage 3 — Reference Genome Preparation & HISAT2 Indexing
Run [03_prepare_ref.sh](./scripts/03_prepare_ref.sh):
```bash
bash "$SKILL_DIR/scripts/03_prepare_ref.sh" \
  --workdir "$WORKDIR" \
  --fasta "<local_path_or_url>" \
  --annot "<local_gtf_or_gff3_path_or_url>" \
  --threads 8
```
- **Gate 3**: Verify:
  - `00_ref/genome.fa` and `00_ref/genome.gtf` exist and are uncompressed.
  - Chromosome name intersection check reports **MATCH** (if `0` shared chromosomes, STOP and consult [troubleshooting.md](./references/troubleshooting.md)).
  - `00_ref/splicesites.txt`, `00_ref/genome.bed`, and `00_ref/hisat2_index/genome.*.ht2*` exist.

### Stage 4 — Strandness Detection, HISAT2 Alignment, featureCounts & TPM/FPKM
1. Run [04_align_quant.sh](./scripts/04_align_quant.sh) (auto-detects library strandness via RSeQC `infer_experiment.py` on the first sample unless `--strand` is explicitly specified as `unstranded`, `RF`, or `FR`):
```bash
bash "$SKILL_DIR/scripts/04_align_quant.sh" \
  --workdir "$WORKDIR" \
  --samples "$WORKDIR/config/samples.tsv" \
  --strand auto \
  --threads 8
```
2. Run [calc_tpm_fpkm.py](./scripts/calc_tpm_fpkm.py):
```bash
python3 "$SKILL_DIR/scripts/calc_tpm_fpkm.py" \
  "$WORKDIR/04_quantification/featurecounts_raw.txt" \
  "$WORKDIR/04_quantification"
```
- **Gate 4**: Check `$WORKDIR/03_alignment/logs/alignment_summary.tsv` and `04_quantification/featurecounts_raw.txt.summary` against [plant_qc_thresholds.md](./references/plant_qc_thresholds.md):
  - Overall alignment rate ≥ 80% (stop & ask user if < 70%).
  - Account for polyploid genomes when evaluating uniquely mapped rate (55%–75% can be normal).
  - Assigned fragment rate in `featureCounts` ≥ 60% (if < 40%, verify strandness and GTF `exon`/`gene_id` attributes!).
  - Confirm `counts_matrix.tsv`, `tpm_matrix.tsv`, and `fpkm_matrix.tsv` have expected sample and gene counts.

### Stage 5 — Plant Functional Annotation (Cache-First + Fast Local DIAMOND or Web `eggNOG-mapper`)
No 50 GB local database is required. Choose between two zero-large-DB paths (both automatically cache results under `~/rnaseq_work/annot_cache/<species_build_id>/` so the same plant genome is annotated only ONCE):

#### Path A (Recommended Fast Default — < 1 min, 100% Local & Reliable)
Run [05_annotate.sh](./scripts/05_annotate.sh) with `--plant-diamond` (downloads ~10 MB Arabidopsis TAIR10 proteome once + uses installed `org.At.tair.db` / `GO.db` + KEGG REST `ath`; optionally pass `--protein-faa` to append official portal IDs such as `GWHGAOSJ`/`GWHPAOSJ`):
```bash
bash "$SKILL_DIR/scripts/05_annotate.sh" \
  --workdir "$WORKDIR" \
  --scripts-dir "$SKILL_DIR/scripts" \
  --genome-id "<species_build_id>" \
  --protein-faa "<optional_official_Protein.faa>" \
  --plant-diamond \
  --threads 8
```

#### Path B (Web `eggNOG-mapper` — When COG/PFAM/eggNOG OGs Are Specifically Needed)
1. **Check cache & prepare web upload batch(es)** via [05_annotate.sh](./scripts/05_annotate.sh):
```bash
bash "$SKILL_DIR/scripts/05_annotate.sh" \
  --workdir "$WORKDIR" \
  --scripts-dir "$SKILL_DIR/scripts" \
  --genome-id "<species_build_id>" \
  --web-prepare
```
   - If the output prints **`[CACHE HIT]`**, skip steps 2–4 and proceed immediately to Stage 6!
   - Otherwise, `05_annotation/web_upload/batch_01.fa` (auto-split at ≤ 95,000 seqs/batch) is ready for upload.
2. **Upload via `browser` subagent** (`http://eggnog-mapper.embl.de/` → `https://eggnog-mapper.cgmlab.org/submit/`):
   - Stage each batch into `<Artifact Directory Path>/browser_sandbox/uploads/<batch_XX.fa>`.
   - **Critical**: Prefer **`v2.1.14` (eggNOG 5.0)** because `v3.0.0-beta6` frequently hangs for 4 hours with empty stdout (`squashfuse_ll timeout`); set taxonomic scope to **Viridiplantae**, fill the user's email & privacy consent, and ask the user to forward the private email start link (or click any CAPTCHA).
   - Monitor politely with `schedule`, download `*.emapper.annotations` into `$WORKDIR/05_annotation/web_results/`, then merge & cache:
```bash
bash "$SKILL_DIR/scripts/05_annotate.sh" \
  --workdir "$WORKDIR" \
  --scripts-dir "$SKILL_DIR/scripts" \
  --genome-id "<species_build_id>" \
  --eggnog-annotations "$WORKDIR/05_annotation/web_results"
```

*(Optional fallback: pass `--eggnog-db ~/databases/eggnog --threads 8` if the user maintains a local 50 GB eggNOG DB.)*

- **Gate 5**: Verify `05_annotation/gene_annotation.tsv`, `go_term2gene.tsv`, `kegg_term2gene.tsv`, `04_quantification/tpm_matrix_annotated.tsv`, and `04_quantification/fpkm_matrix_annotated.tsv` are non-empty and the cache directory was populated.

### Stage 6 — DESeq2 Differential Expression & Global Sample QC
All figures in Stages 6 and 7 **must** adhere to the custom 6-color academic blue–red palette (`#2267B0`, `#6BAED6`, `#C6E0EF`, `#F8E1D5`, `#F1996B`, `#B7182B`) and journal typography rules defined in [color_palette.md](./references/color_palette.md) (built into `run_deseq2.R` and `run_enrichment.R`).

Run [run_deseq2.R](./scripts/run_deseq2.R):
```bash
Rscript "$SKILL_DIR/scripts/run_deseq2.R" \
  --counts "$WORKDIR/04_quantification/counts_matrix.tsv" \
  --tpm "$WORKDIR/04_quantification/tpm_matrix.tsv" \
  --samples "$WORKDIR/config/samples.tsv" \
  --comparisons "$WORKDIR/config/comparisons.tsv" \
  --annot "$WORKDIR/05_annotation/gene_annotation.tsv" \
  --lfc 1.0 --padj 0.05 \
  --outdir "$WORKDIR/06_deg"
```
- **Gate 6**: Inspect `06_deg/DEG_summary.tsv`, `06_deg/PCA_plot.png`, and `06_deg/sample_correlation_heatmap.png`.
  - If intra-group Pearson correlation < 0.85 or PCA shows an obvious outlier replicate, report this to the user before proceeding or offer to re-run after excluding the outlier.

### Stage 7 — Plant GO, KEGG (All / Up / Down) & GSEA Enrichment
Run [run_enrichment.R](./scripts/run_enrichment.R) for each contrast in `config/comparisons.tsv` (pass `--kegg_t2n` when `05_annotation/kegg_term2name.tsv` exists):
```bash
KEGG_T2N_OPT=""
[[ -s "$WORKDIR/05_annotation/kegg_term2name.tsv" ]] && KEGG_T2N_OPT="--kegg_t2n $WORKDIR/05_annotation/kegg_term2name.tsv"
tail -n +2 "$WORKDIR/config/comparisons.tsv" | while IFS=$'\t' read -r CONTRAST TREAT CTRL; do
  [ -z "$CONTRAST" ] && continue
  # shellcheck disable=SC2086
  Rscript "$SKILL_DIR/scripts/run_enrichment.R" \
    --all_genes "$WORKDIR/06_deg/${CONTRAST}/${CONTRAST}_all_genes.tsv" \
    --go_t2g "$WORKDIR/05_annotation/go_term2gene.tsv" \
    --kegg_t2g "$WORKDIR/05_annotation/kegg_term2gene.tsv" \
    $KEGG_T2N_OPT \
    --contrast "$CONTRAST" \
    --outdir "$WORKDIR/07_enrichment"
done
```
- **Gate 7**: Verify each contrast folder under `07_enrichment/<contrast>/` contains GO/KEGG enrichment TSVs, dotplots (visually confirm no y-axis label overlap), emapplots/cnetplots (when ≥ 2 terms enriched), and GSEA tables/plots.

### Stage 8 — Final MultiQC, Summary Report, Export & Disk Cleanup Guidance
1. Aggregate full QC and generate a Markdown summary report using [generate_report.py](./scripts/generate_report.py):
```bash
mkdir -p "$WORKDIR/08_report"
multiqc "$WORKDIR/02_cleandata/qc" "$WORKDIR/03_alignment/logs" "$WORKDIR/04_quantification" \
  -o "$WORKDIR/08_report" --filename plant_rnaseq_full_multiqc.html --force

python3 "$SKILL_DIR/scripts/generate_report.py" \
  --workdir "$WORKDIR" \
  --out "$WORKDIR/08_report/analysis_summary.md"
```
2. Copy final deliverables (`04_quantification/`, `05_annotation/`, `06_deg/`, `07_enrichment/`, `08_report/`, `config/`) to the user's Windows export folder (skip bulky intermediate `.fastq.gz`, `.bam`, and `05_annotation/plant_homolog_db`).
3. Present a concise executive summary with key QC numbers, DEG counts per contrast, top enriched pathways, clickable links to exported Windows results, and an explicit keep-vs-delete cleanup summary for bulky intermediates (`00_rawdata/`, `02_cleandata/`, `03_alignment/`).
