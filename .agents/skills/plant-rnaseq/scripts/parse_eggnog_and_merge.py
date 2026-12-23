#!/usr/bin/env python3
"""Parse eggNOG-mapper .annotations, build GO/KEGG TERM2GENE tables, and annotate TPM/FPKM."""
import os
import sys
import pandas as pd


def main() -> None:
    if len(sys.argv) < 4:
        print(
            f"Usage: {sys.argv[0]} <plant_annot.emapper.annotations> <quant_dir> <annot_dir>",
            file=sys.stderr,
        )
        sys.exit(1)

    eggnog_file, quant_dir, annot_dir = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(annot_dir, exist_ok=True)

    header = None
    rows = []
    with open(eggnog_file, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#query"):
                header = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if line.strip():
                rows.append(line.rstrip("\n").split("\t"))

    if not header:
        print(f"[ERROR] Could not find #query header in {eggnog_file}", file=sys.stderr)
        sys.exit(1)

    eggnog = pd.DataFrame(rows, columns=header).rename(columns={"query": "gene_id"})
    keep_cols = [
        c
        for c in [
            "gene_id",
            "Preferred_name",
            "Description",
            "COG_category",
            "GOs",
            "EC",
            "KEGG_ko",
            "KEGG_Pathway",
            "PFAMs",
        ]
        if c in eggnog.columns
    ]
    annot = eggnog[keep_cols].drop_duplicates(subset=["gene_id"])
    annot.to_csv(os.path.join(annot_dir, "gene_annotation.tsv"), sep="\t", index=False)

    # Build GO TERM2GENE
    go_records = []
    if "GOs" in annot.columns:
        for gid, gos in zip(annot["gene_id"], annot["GOs"]):
            if gos and gos != "-":
                for go_id in gos.split(","):
                    go_id = go_id.strip()
                    if go_id.startswith("GO:"):
                        go_records.append((go_id, gid))
    pd.DataFrame(go_records, columns=["TERM", "GENE"]).drop_duplicates().to_csv(
        os.path.join(annot_dir, "go_term2gene.tsv"), sep="\t", index=False
    )

    # Build KEGG Pathway TERM2GENE (keep canonical map* IDs to avoid ko/map duplication)
    kegg_records = []
    if "KEGG_Pathway" in annot.columns:
        for gid, kps in zip(annot["gene_id"], annot["KEGG_Pathway"]):
            if kps and kps != "-":
                for kp in kps.split(","):
                    kp = kp.strip()
                    if kp.startswith("map"):
                        kegg_records.append((kp, gid))
    pd.DataFrame(kegg_records, columns=["TERM", "GENE"]).drop_duplicates().to_csv(
        os.path.join(annot_dir, "kegg_term2gene.tsv"), sep="\t", index=False
    )

    # Merge annotation into TPM & FPKM matrices
    for name in ["tpm", "fpkm"]:
        mat_path = os.path.join(quant_dir, f"{name}_matrix.tsv")
        if os.path.exists(mat_path):
            mat = pd.read_csv(mat_path, sep="\t")
            merged = mat.merge(annot, on="gene_id", how="left").fillna("-")
            merged.to_csv(
                os.path.join(quant_dir, f"{name}_matrix_annotated.tsv"),
                sep="\t",
                index=False,
            )

    print(
        f"[OK] Annotated {len(annot)} genes; GO pairs={len(go_records)}, KEGG pairs={len(kegg_records)}."
    )


if __name__ == "__main__":
    main()
