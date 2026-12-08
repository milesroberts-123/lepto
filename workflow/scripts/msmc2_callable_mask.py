#!/usr/bin/env python3
"""Build a genome-wide callable-site mask for msmc-tools.

A base is callable when it is an uppercase A/C/G/T in the backbone assembly and
is more than ``--indel-pad`` bases away from an indel called in the
variant-vs-backbone VCF. Lowercase (soft-masked) bases are excluded as well, so
the same script serves soft-masked and hard-masked assemblies; hard-masked
assemblies express their repeats as N and are handled by the uppercase rule.

Output is a gzipped BED (0-based, half-open) with one interval per callable run,
which is the format ``generate_multihetsep.py --mask`` expects.
"""
import argparse
import gzip
import re
import sys

import pysam

# byte -> 1 for a callable base, 0 otherwise
_TRANSLATE = bytes(bytearray(
    [1 if chr(i) in "ACGT" else 0 for i in range(256)]
))


def merge(windows):
    """Merge overlapping or adjacent (start, end) half-open windows."""
    windows.sort()
    merged = []
    for start, end in windows:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def indel_windows(vcf_path, pad):
    """Return per-chromosome merged windows to exclude around indels."""
    windows = {}
    with pysam.VariantFile(vcf_path) as vcf:
        for rec in vcf:
            ref = rec.ref or ""
            alts = rec.alts or ()
            if len(ref) == 1 and alts and all(a and len(a) == 1 for a in alts):
                continue  # SNP or MNP-free simple substitution
            start = max(0, rec.pos - 1 - pad)
            end = rec.pos - 1 + len(ref) + pad
            windows.setdefault(rec.chrom, []).append((start, end))
    return {chrom: merge(win) for chrom, win in windows.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True, help="backbone assembly (indexed)")
    ap.add_argument("--vcf", required=True,
                    help="variant-vs-backbone VCF used to place indel windows")
    ap.add_argument("--indel-pad", type=int, default=5,
                    help="bases to exclude either side of an indel [5]")
    ap.add_argument("--out", required=True, help="output BED, gzipped")
    args = ap.parse_args()

    exclude = indel_windows(args.vcf, args.indel_pad)
    fasta = pysam.FastaFile(args.fasta)

    total = 0
    n_intervals = 0
    with gzip.open(args.out, "wb") as out:
        for chrom, length in zip(fasta.references, fasta.lengths):
            seq = fasta.fetch(chrom)
            if not seq:
                continue
            mask = bytearray(seq.encode("ascii").translate(_TRANSLATE))
            for start, end in exclude.get(chrom, ()):
                if start < length:
                    mask[start:min(end, length)] = b"\x00" * (
                        min(end, length) - start)

            # emit every run of callable bases; regex keeps the scan in C
            prev = 0
            for hit in re.finditer(b"\x00+", bytes(mask)):
                if hit.start() > prev:
                    out.write(b"%s\t%d\t%d\n" % (
                        chrom.encode(), prev, hit.start()))
                    total += hit.start() - prev
                    n_intervals += 1
                prev = hit.end()
            if prev < length:
                out.write(b"%s\t%d\t%d\n" % (chrom.encode(), prev, length))
                total += length - prev
                n_intervals += 1

    sys.stderr.write(
        "callable mask: %d intervals, %.2f Gb callable\n"
        % (n_intervals, total / 1e9))


if __name__ == "__main__":
    main()
