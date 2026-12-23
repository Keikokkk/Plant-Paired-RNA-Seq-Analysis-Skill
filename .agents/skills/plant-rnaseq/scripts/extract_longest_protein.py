#!/usr/bin/env python3
"""Select the longest protein isoform per gene_id from GTF + gffread protein FASTA."""
import argparse
import re


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract longest protein per gene_id.")
    parser.add_argument("--gtf", required=True, help="Reference GTF file")
    parser.add_argument("--pep", required=True, help="All transcript proteins FASTA from gffread -y")
    parser.add_argument("--out", required=True, help="Output longest protein FASTA")
    parser.add_argument("--min-len", type=int, default=20, help="Minimum AA length [default 20]")
    args = parser.parse_args()

    tx2gene = {}
    with open(args.gtf, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            m_tx = re.search(r'transcript_id "([^"]+)"', parts[8])
            m_g = re.search(r'gene_id "([^"]+)"', parts[8])
            if m_tx and m_g:
                tx2gene[m_tx.group(1)] = m_g.group(1)

    best_seq = {}
    cur_id, cur_seq = None, []

    def commit(tid: str, seq_parts: list[str]) -> None:
        seq = "".join(seq_parts).replace("*", "").rstrip(".")
        gid = tx2gene.get(tid, tid)
        if len(seq) > len(best_seq.get(gid, "")):
            best_seq[gid] = seq

    with open(args.pep, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    commit(cur_id, cur_seq)
                cur_id = line[1:].split()[0]
                cur_seq = []
            else:
                cur_seq.append(line)
        if cur_id is not None:
            commit(cur_id, cur_seq)

    written = 0
    with open(args.out, "w", encoding="utf-8") as out:
        for gid, seq in best_seq.items():
            if len(seq) >= args.min_len:
                out.write(f">{gid}\n{seq}\n")
                written += 1

    print(f"[OK] Extracted longest proteins for {written} genes (min_len={args.min_len}).")


if __name__ == "__main__":
    main()
