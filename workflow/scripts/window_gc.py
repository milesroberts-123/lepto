#!/usr/bin/env python3
"""Calculate GC percentage of non-N bases for fixed-width genome windows."""

import argparse

from Bio import SeqIO


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--fai", required=True)
    parser.add_argument("--wlen", required=True, type=int)
    parser.add_argument("--output", required=True)
    parser.add_argument("--chrom-prefix", default="")
    args = parser.parse_args()

    windows = []
    windows_by_chrom = {}
    with open(args.fai) as handle:
        for line in handle:
            if not line.strip():
                continue
            chrom, length = line.rstrip().split("\t")[:2]
            length = int(length)
            for start0 in range(0, length, args.wlen):
                end0 = start0 + args.wlen
                row = (chrom, start0, end0)
                windows.append(row)
                windows_by_chrom.setdefault(chrom, []).append(row)

    gc_by_window = {}
    for record in SeqIO.parse(args.fasta, "fasta"):
        chrom = record.id
        if chrom not in windows_by_chrom:
            continue
        seq = str(record.seq)
        for _, start0, end0 in windows_by_chrom[chrom]:
            sub = seq[start0:end0].upper()
            gc = sub.count("G") + sub.count("C")
            non_n = gc + sub.count("A") + sub.count("T")
            gc_by_window[(chrom, start0, end0)] = (
                100.0 * gc / non_n if non_n else "NA"
            )

    with open(args.output, "w") as out:
        out.write("chrom\tstart\tend\tgc_pct\n")
        for chrom, start0, end0 in windows:
            value = gc_by_window[(chrom, start0, end0)]
            value = value if value == "NA" else f"{value:.4f}"
            out.write(
                f"{args.chrom_prefix}{chrom}\t{start0 + 1}\t{end0}\t{value}\n"
            )


if __name__ == "__main__":
    main()
