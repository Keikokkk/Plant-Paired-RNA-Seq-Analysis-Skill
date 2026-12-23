#!/usr/bin/env python3
"""Generate a concise Markdown summary report across QC, alignment, DEG, and enrichment stages."""
import argparse
import os
import pandas as pd


def df_to_md(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in df.iterrows():
        lines.append("| " + " | ".join(str(row[c]) for c in cols) + " |")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    wd = args.workdir
    sections = ["# Plant Paired-End RNA-seq Analysis Summary\n"]

    # 1. Trimming QC
    fastp_tsv = os.path.join(wd, "02_cleandata", "qc", "fastp_summary.tsv")
    if os.path.exists(fastp_tsv):
        sections.append("## 1. Read Trimming & Quality Control (`fastp`)\n")
        sections.append(df_to_md(pd.read_csv(fastp_tsv, sep="\t")) + "\n")

    # 2. Alignment QC
    aln_tsv = os.path.join(wd, "03_alignment", "logs", "alignment_summary.tsv")
    strand_file = os.path.join(wd, "03_alignment", "detected_strandness.txt")
    if os.path.exists(aln_tsv):
        strand = open(strand_file).read().strip() if os.path.exists(strand_file) else "unknown"
        sections.append(f"## 2. Reference Alignment (`HISAT2`, strandness: `{strand}`)\n")
        sections.append(df_to_md(pd.read_csv(aln_tsv, sep="\t")) + "\n")

    # 3. Quantification summary
    fc_sum = os.path.join(wd, "04_quantification", "featurecounts_raw.txt.summary")
    if os.path.exists(fc_sum):
        fc_df = pd.read_csv(fc_sum, sep="\t")
        fc_df.columns = [
            "Status" if i == 0 else os.path.basename(c).replace("_sorted.bam", "")
            for i, c in enumerate(fc_df.columns)
        ]
        fc_df = fc_df.loc[(fc_df.iloc[:, 1:].sum(axis=1) > 0)]
        sections.append("## 3. Gene Quantification (`featureCounts`)\n")
        sections.append(df_to_md(fc_df) + "\n")

    # 4. Differential Expression summary
    deg_sum = os.path.join(wd, "06_deg", "DEG_summary.tsv")
    if os.path.exists(deg_sum):
        sections.append("## 4. Differential Expression Summary (`DESeq2`)\n")
        sections.append(df_to_md(pd.read_csv(deg_sum, sep="\t")) + "\n")

    # 5. Key Output Files
    sections.append("## 5. Key Deliverables\n")
    sections.append(
        "- **Annotated TPM matrix**: `04_quantification/tpm_matrix_annotated.tsv`\n"
        "- **Annotated FPKM matrix**: `04_quantification/fpkm_matrix_annotated.tsv`\n"
        "- **Raw counts matrix**: `04_quantification/counts_matrix.tsv`\n"
        "- **Gene functional annotation**: `05_annotation/gene_annotation.tsv`\n"
        "- **Global QC plots**: `06_deg/PCA_plot.png`, `06_deg/sample_correlation_heatmap.png`\n"
        "- **Per-contrast DEGs & plots**: `06_deg/<contrast>/`\n"
        "- **GO / KEGG / GSEA enrichment**: `07_enrichment/<contrast>/`\n"
        "- **Full MultiQC HTML**: `08_report/plant_rnaseq_full_multiqc.html`\n"
    )

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\n".join(sections))
    print(f"[OK] Wrote summary report: {args.out}")


if __name__ == "__main__":
    main()
