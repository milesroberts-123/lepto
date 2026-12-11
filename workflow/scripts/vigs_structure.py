#!/usr/bin/env python3
"""Fold each VIGS candidate window with RNAfold -p and tabulate the summary.

For every FASTA in the extracted-windows directory this runs

    RNAfold -p --noPS < window.fasta

and reports length, MFE, length-normalised MFE, ensemble free energy, ensemble
diversity and the frequency of the MFE structure in the ensemble.

mfe_per_nt is the comparative number: strongly negative means a tightly folded
insert that may resist Dicer processing. It is a ranking aid across windows,
not a pass/fail threshold.
"""

import re
import subprocess
from pathlib import Path

windows_dir = Path(snakemake.input["windows"])  # noqa: F821
out_path = Path(snakemake.output["tsv"])       # noqa: F821

MFE_RE = re.compile(r"\(\s*(-?\d+(?:\.\d+)?)\s*\)\s*$")
ENS_RE = re.compile(r"\[\s*(-?\d+(?:\.\d+)?)\s*\]\s*$")
DIV_RE = re.compile(
    r"frequency of mfe structure in ensemble\s+([\d.eE+-]+);"
    r"\s*ensemble diversity\s+([\d.eE+-]+)"
)


def fasta_length(path: Path) -> int:
    n = 0
    with path.open() as fh:
        for line in fh:
            if not line.startswith(">"):
                n += len(line.strip())
    return n


def fold(path: Path) -> dict:
    seq = path.read_text()
    res = subprocess.run(
        ["RNAfold", "-p", "--noPS"],
        input=seq, text=True, capture_output=True, check=True,
    )
    mfe = ens = freq = div = None
    for line in res.stdout.splitlines():
        if line.startswith(">"):
            continue
        m = MFE_RE.search(line)
        if m and mfe is None:
            mfe = float(m.group(1))
            continue
        m = ENS_RE.search(line)
        if m and ens is None:
            ens = float(m.group(1))
            continue
        m = DIV_RE.search(line)
        if m:
            freq, div = float(m.group(1)), float(m.group(2))
    return {"len": fasta_length(path), "mfe": mfe, "ens": ens, "div": div, "freq": freq}


rows = []
for fa in sorted(windows_dir.glob("*.fasta")):
    r = fold(fa)
    if not r["len"]:
        continue
    rows.append(
        (
            fa.stem,
            r["len"],
            r["mfe"],
            r["mfe"] / r["len"],
            r["ens"],
            r["div"],
            r["freq"],
        )
    )

out_path.parent.mkdir(parents=True, exist_ok=True)
with out_path.open("w") as fh:
    fh.write("window\tlen\tmfe\tmfe_per_nt\tens_free_energy\tens_diversity\tmfe_freq\n")
    for w, ln, mfe, per, ens, div, freq in rows:
        fh.write(f"{w}\t{ln}\t{mfe:.2f}\t{per:.4f}\t{ens:.2f}\t{div:.2f}\t{freq:.3f}\n")
