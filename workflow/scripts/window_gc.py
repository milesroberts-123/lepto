#!/usr/bin/env python3
"""Calculate GC percentage of non-N bases for fixed BED windows."""

import argparse

from Bio import SeqIO


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--windows", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--chrom-prefix", default="")
    args = parser.parse_args()

    bed_rows = []
    windows = {}
    with open(args.windows) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start, end = line.rstrip().split("\t")[:3]
            start, end = int(start), int(end)
            bed_rows.append((chrom, start, end))
            windows.setdefault(chrom, []).append((start, end))

    gc_by_window = {}
    for record in SeqIO.parse(args.fasta, "fasta"):
        chrom = record.id
        if chrom not in windows:
            continue
        seq = str(record.seq)
        for start, end in windows[chrom]:
            sub = seq[start:end].upper()
            gc = sub.count("G") + sub.count("C")
            non_n = gc + sub.count("A") + sub.count("T")
            gc_by_window[(chrom, start, end)] = (
                100.0 * gc / non_n if non_n else "NA"
            )

    missing = set(bed_rows) - set(gc_by_window)
    if missing:
        raise ValueError(f"windows missing from fasta: {sorted(missing)[:5]}")

    with open(args.output, "w") as out:
        out.write("chrom\tstart\tend\tgc_pct\n")
        for chrom, start, end in bed_rows:
            value = gc_by_window[(chrom, start, end)]
            value = value if value == "NA" else f"{value:.4f}"
            out.write(
                f"{args.chrom_prefix}{chrom}\t{start + 1}\t{end}\t{value}\n"
            )


if __name__ == "__main__":
    main()
