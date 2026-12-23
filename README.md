# Plant Paired-End Reference-Based RNA-seq Analysis Skill (`plant-rnaseq`)

An end-to-end, quality-gated **Antigravity Agent Skill** for **plant paired-end, reference-based RNA-seq** analysis on **Windows + WSL2** (from raw FASTQ / NCBI SRA accessions to Counts, TPM, FPKM, functional annotation, DESeq2 differential expression, GO/KEGG/GSEA enrichment, and publication-ready plots).

---

## Key Features

- **Plant-Specific Design**:
  - Automatic GFF3 → GTF conversion (`gffread`), chromosome naming consistency verification, and library strandness auto-detection (`RSeQC infer_experiment.py`: `unstranded` / `RF` / `FR`).
  - Plant-aware QC thresholds ([plant_qc_thresholds.md](.agents/skills/plant-rnaseq/references/plant_qc_thresholds.md)) accounting for dicot vs. monocot/grass GC profiles (50%–58% normal in Poaceae) and polyploid multi-mapping rates.
  - Condition-aware low-expression filtering (`count >= 10` in `>= min_group_size` samples) that preserves stress/tissue-specific induced plant genes.
- **Data Integrity & Resume-Safe Execution**:
  - Official HTTPS `prefetch --verify yes` + `vdb-validate` + `fasterq-dump` + `pigz` + `gzip -t` for NCBI SRA accessions; single-stream safe mode + `gzip -t` for plain HTTP URLs.
  - Idempotent stage scripts that skip completed steps on resume, plus Windows host physical drive free-space check for WSL2 `ext4.vhdx`.
- **Zero-50GB-DB Plant Functional Annotation + Per-Genome Local Cache**:
  - **Fast Local Mode (`--plant-diamond`)**: Local `diamond blastp` vs. *Arabidopsis thaliana* TAIR10 (~10 MB) + `org.At.tair.db` (GO) + KEGG REST `ath` pathways (< 1 min runtime; optional `--protein-faa` to preserve official portal IDs such as `GWHGAOSJ`/`GWHPAOSJ`).
  - **Web `eggNOG-mapper` Mode (`--web-prepare`)**: Auto-splits proteomes > 95,000 sequences into batches, merges multi-batch `*.emapper.annotations`, and caches annotations per genome under `~/rnaseq_work/annot_cache/<genome_id>/` for instant reuse.
- **Publication-Ready Visual Identity**:
  - Unified 6-color academic blue–red diverging/discrete palette (`#2267B0`, `#6BAED6`, `#C6E0EF`, `#F8E1D5`, `#F1996B`, `#B7182B`) at 300 DPI across PCA, sample correlation heatmaps, volcano plots, `ashr`-shrunk MA plots, Top DEGs heatmaps, UpSet plots, and GO/KEGG/GSEA dotplots, emapplots, and cnetplots ([color_palette.md](.agents/skills/plant-rnaseq/references/color_palette.md)).

---

## Repository Layout

```text
.
├── .agents/skills/plant-rnaseq/
│   ├── SKILL.md                           # Main Antigravity skill instructions & validation gates
│   ├── scripts/
│   │   ├── 00_check_env.sh                # Preflight check (WSL tools, Python & R/Bioconductor pkgs)
│   │   ├── 01_fetch_data.sh               # Local symlink / URL / verified NCBI SRA fetch
│   │   ├── 02_qc_trim.sh                  # FastQC + fastp + MultiQC + structured summary TSV
│   │   ├── 03_prepare_ref.sh              # Genome decompression, GFF3->GTF, chr check, HISAT2 index
│   │   ├── 04_align_quant.sh              # Strandness auto-detect, HISAT2 -> BAM, featureCounts
│   │   ├── 05_annotate.sh                 # Per-genome cache + --plant-diamond or Web eggNOG batches
│   │   ├── calc_tpm_fpkm.py               # Counts, FPKM, and TPM matrices
│   │   ├── extract_longest_protein.py     # Longest protein isoform per gene_id
│   │   ├── parse_eggnog_and_merge.py      # Parse eggNOG annotations & merge into TPM/FPKM
│   │   ├── run_deseq2.R                   # DESeq2, ashr LFC shrinkage, PCA, heatmaps, volcano, MA
│   │   ├── run_enrichment.R               # Plant-universal GO/KEGG (All/Up/Down) + GSEA & plots
│   │   └── generate_report.py             # Automated Markdown executive summary report
│   ├── resources/
│   │   ├── environment.yml                # Pure conda-forge + bioconda environment spec
│   │   ├── samples_template.tsv           # Sample metadata template
│   │   └── comparisons_template.tsv       # Contrast config template
│   └── references/
│       ├── plant_qc_thresholds.md         # Plant-specific QC criteria
│       ├── color_palette.md               # Unified 6-color academic plotting specification
│       └── troubleshooting.md             # Battle-tested Windows + WSL2 + RNA-seq fixes
├── .gitattributes                         # Enforces LF endings for WSL scripts
├── .gitignore
└── README.md
```

---

## Quick Setup

### 1. Install the Skill in Antigravity
- **Project-level**: Clone this repository and open it as your workspace (Antigravity auto-discovers `.agents/skills/plant-rnaseq/SKILL.md`), **or**
- **Global (all workspaces)**: Copy `.agents/skills/plant-rnaseq/` into `~/.gemini/config/skills/plant-rnaseq/`.

### 2. Create the `plant_rnaseq` Conda Environment in WSL2
Use open-source `conda-forge` and `bioconda` channels (avoids Anaconda commercial ToS prompts):

```bash
CONDA_CHANNELS=conda-forge,bioconda conda env create -f .agents/skills/plant-rnaseq/resources/environment.yml
```

*(If running Ubuntu 24.04 with system Python 3.12 `~/.local` packages, add `export PYTHONNOUSERSITE=1` to `$CONDA_PREFIX/etc/conda/activate.d/python_isolate.sh`.)*

### 3. Run Preflight Verification
```bash
bash .agents/skills/plant-rnaseq/scripts/00_check_env.sh --workdir ~/rnaseq_work --env plant_rnaseq
```

### 4. Trigger in Antigravity
Simply prompt Antigravity with your paired-end plant FASTQ paths (or NCBI `SRR` accessions), reference FASTA + GTF/GFF3, and desired contrasts — for example:
> "Use the `plant-rnaseq` skill to analyze paired-end plant samples `SRR15080037, SRR15080045, SRR15080046` (Root) vs `SRR15080041, SRR15080042, SRR15080043` (Leaf) with reference genome `genome.fasta` and `genome.gff`."

---

## Pipeline Deliverables

| Directory | Contents |
| :--- | :--- |
| `04_quantification/` | `counts_matrix.tsv`, `tpm_matrix.tsv`, `fpkm_matrix.tsv`, `tpm_matrix_annotated.tsv`, `fpkm_matrix_annotated.tsv` |
| `05_annotation/` | `gene_annotation.tsv`, `go_term2gene.tsv`, `kegg_term2gene.tsv`, `kegg_term2name.tsv` |
| `06_deg/` | `PCA_plot.png/pdf`, `sample_correlation_heatmap.png`, `DEG_summary.tsv`, per-contrast all/up/down gene tables, volcano, MA & Top 100 heatmap |
| `07_enrichment/` | Per-contrast `GO` & `KEGG` (`All` / `Up` / `Down`) + `GSEA` tables, dotplots, emapplots & cnetplots |
| `08_report/` | `plant_rnaseq_full_multiqc.html` & `analysis_summary.md` |
