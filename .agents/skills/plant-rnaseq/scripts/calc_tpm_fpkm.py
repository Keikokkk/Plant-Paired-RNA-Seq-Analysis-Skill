#!/usr/bin/env python3
"""Parse featureCounts output to generate clean Counts, FPKM, and TPM matrices."""
import os
import sys
import numpy as np
import pandas as pd


def main() -> None:
    if len(sys.argv) < 3:
        print(f"Usage: {sys.argv[0]} <featurecounts_raw.txt> <out_dir>", file=sys.stderr)
        sys.exit(1)

    fc_file = sys.argv[1]
    out_dir = sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)

    df = pd.read_csv(fc_file, sep="\t", comment="#")
    lengths_bp = df["Length"].astype(float).values
    lengths_kb = np.where(lengths_bp > 0, lengths_bp / 1000.0, np.nan)

    sample_cols = list(df.columns[6:])
    clean_names = [
        os.path.basename(c).replace("_sorted.bam", "").replace(".bam", "")
        for c in sample_cols
    ]

    counts = df[sample_cols].copy()
    counts.columns = clean_names
    counts.index = df["Geneid"]
    counts.index.name = "gene_id"

    # 1. Raw integer counts matrix (for DESeq2)
    counts.to_csv(os.path.join(out_dir, "counts_matrix.tsv"), sep="\t")

    # 2. FPKM (computed independently per sample column)
    lib_sizes = counts.sum(axis=0).replace(0, np.nan)
    fpkm = counts.div(lengths_kb, axis=0).div(lib_sizes / 1e6, axis=1).fillna(0.0)
    fpkm.round(4).to_csv(os.path.join(out_dir, "fpkm_matrix.tsv"), sep="\t")

    # 3. TPM (computed independently per sample column; each column sums to 1e6)
    rpk = counts.div(lengths_kb, axis=0)
    rpk_sum = rpk.sum(axis=0).replace(0, np.nan)
    tpm = rpk.div(rpk_sum, axis=1).mul(1e6).fillna(0.0)
    tpm.round(4).to_csv(os.path.join(out_dir, "tpm_matrix.tsv"), sep="\t")

    # 4. Gene coordinates & effective exon length
    df[["Geneid", "Chr", "Start", "End", "Strand", "Length"]].rename(
        columns={"Geneid": "gene_id"}
    ).to_csv(os.path.join(out_dir, "gene_lengths.tsv"), sep="\t", index=False)

    print(f"[OK] Generated counts, FPKM, and TPM for {len(clean_names)} samples x {len(counts)} genes.")


if __name__ == "__main__":
    main()
