# Plant Paired-End RNA-seq QC Thresholds & Interpretation Guide

Use these plant-specific thresholds at each validation gate.

## 1. Raw & Trimmed Reads QC (`FastQC` / `fastp` / `MultiQC`)

| Metric | Pass | Warn | Action / Fail | Plant-Specific Notes |
| :--- | :--- | :--- | :--- | :--- |
| Clean Q20 | ≥ 90% | 85%–90% | < 85% | Low sequencing quality; verify trimming stringency (`-q 20`). |
| Clean Q30 | ≥ 85% (ideal ≥ 90%) | 80%–85% | < 80% | Inspect per-base quality drop at 3' ends. |
| Adapter content (post-trim) | < 0.1% | 0.1%–1% | > 1% | Re-check `fastp --detect_adapter_for_pe` or custom adapter sequence. |
| Clean reads retention | ≥ 85% | 75%–85% | < 70% | Low retention signals short inserts, severe adapter dimers, or degraded RNA (low RIN). |
| N base content | < 0.5% | 0.5%–1% | > 1% | Instrument signal issue. |
| **GC Content (%)** | **Matches species & consistent across replicates (SD < 2%)** | Replicate spread 2%–4% | Bimodal foreign spike or > 5% shift between replicates | **Dicots** (*Arabidopsis*, tomato, soybean, cotton): typically **40%–48%**. **Monocots / Grasses** (rice, maize, wheat, barley, sorghum): typically **50%–58%**, often with a natural high-GC shoulder/bimodal coding distribution. **Never flag GC > 50% as contamination in monocots!** |
| Overrepresented sequences | Expected abundant plant transcripts (e.g., Rubisco `rbcS`/`rbcL` in leaves) | 10%–20% chloroplast/rRNA | > 20% rRNA or bacterial/fungal sequences | Green leaf tissue naturally expresses abundant chloroplast/photosynthesis transcripts; excessive rRNA suggests suboptimal poly(A) capture or ribo-depletion. |

## 2. Alignment & Strandness QC (`HISAT2` / `samtools` / `RSeQC`)

| Metric | Diploid Plant Pass | Polyploid Plant Pass | Warn / Stop | Notes |
| :--- | :--- | :--- | :--- | :--- |
| Overall alignment rate | ≥ 80% | ≥ 75% | **Stop if < 70%** | Low rate indicates wrong reference assembly/species, heavy pathogen/endophyte RNA, or unclipped adapters. |
| Uniquely mapped rate | ≥ 70% | **55%–75% is normal** | Investigate if < 50% | Polyploid/paleopolyploid plants (wheat, cotton, rapeseed, soybean, maize) have duplicated homoeologs that map to multiple loci; do not misdiagnose as contamination. |
| Strandness (`infer_experiment.py`) | > 0.80 on one orientation (`RF` or `FR`), or 0.40–0.60 (`unstranded`) | Same | Ambiguous (0.65–0.79) | Most commercial plant libraries (Novogene, BGI, Majorbio) are dUTP `RF` (`featureCounts -s 2`). |
| Exonic read distribution (`RSeQC`) | ≥ 70% CDS + UTR | ≥ 65% | < 50% | High intronic/intergenic fraction (> 30%) points to gDNA contamination or incomplete gene annotation. |

## 3. Quantification & Biological Replicate QC (`featureCounts` / `DESeq2`)

| Metric | Pass | Warn / Action | Notes |
| :--- | :--- | :--- | :--- |
| `featureCounts` Assigned % | ≥ 60% | **Stop if < 40%** | Very low Assigned % with high `Unassigned_NoFeatures` almost always means **wrong strandness (`-s`)**, chromosome name mismatch, or wrong GTF attribute (`-g`). |
| Expressed genes retained | Typically 15,000–45,000 (species-dependent) | < 5,000 | Check `counts_matrix.tsv` and annotation quality. |
| Intra-group Pearson correlation (VST) | ≥ 0.92 | Warn < 0.85 | Inspect `PCA_plot.png` and `sample_correlation_heatmap.png` for swapped labels or outlier replicates. |
| PCA clustering | Replicates cluster tightly by group | Mixed groups or 1 outlier far away | Check for batch effects (add `batch` column in `samples.tsv`) or confirm whether outlier sample should be excluded. |
