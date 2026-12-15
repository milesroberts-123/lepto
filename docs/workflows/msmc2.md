# MSMC2

Inferring a population-size history from the two haplotypes of the assembly
individual (hap2 vs hap1 backbone). One diploid, so msmc2 runs with `-I 0-1`.

## Chain

```
vg/{backbone}_prefixed.fasta + {variant}_vs_{backbone}.vcf.gz
  -> masks/{mask}/{variant}_vs_{backbone}.bed.gz
  -> {mask}/{variant}_vs_{backbone}/{chrom}.multihetsep.txt   (generate_multihetsep)
  -> {mask}/{pset}/{variant}_vs_{backbone}/msmc2.final.txt
  -> bootstrap/{mask}/{pset}/{variant}_vs_{backbone}/msmc2.bootstrap.txt
```

The SNPs VCF (`1/1` rewritten to `0/1`) is shared by all masks and lives under
`results/msmc2/vcf/`.

## Masks

`config["msmc2_masks"]` selects which masks are run. Each mask is written as a
callable-site BED, which is what `generate_multihetsep.py --mask` takes: sites
**inside** the mask are the ones that are used.

| mask | definition | role |
| --- | --- | --- |
| `callable` | uppercase assembly bases (A/C/G/T), minus `config["msmc2_indel_pad"]` bases either side of every indel in the variant-vs-backbone VCF | **primary analysis** |
| `cds` | CDS positions of the backbone's *expressed* annotation (`degenotate/hap1/degeneracy-cds-sites.bed`), merged to intervals | sensitivity only |

Why `callable` is primary: MSMC's likelihood treats callable sites as a neutral,
representative sample of the genome with a constant mutation rate. Restricting
to exons changes both the selection regime (purifying/background selection
depresses heterozygosity, which MSMC reads as older coalescence) and the segment
structure (introns are masked, so callable blocks are exon-length and carry
almost no recombination information). The `cds` mask is retained so the two
curves can be shown side by side, but it must be labelled as exonic.

Repeat content is handled by the assembly: `hap1.fasta` is hard-masked with `N`,
so masked repeats drop out of `callable` automatically. The script also excludes
lowercase bases, which matters if a soft-masked assembly is used. Note that
repeat masking is not a neutral choice — see Patil 2021 below.

## Parameter sets

`config["msmc2_psets"]` holds named `-p` strings. The recent-time behaviour of
MSMC2 is strongly parameter dependent: default settings that place too few
intervals in the first time window produce a spurious recent peak followed by a
collapse (Hilgers 2025). Run at least one alternative set, e.g.

```yaml
msmc2_psets:
  default: "1*2+25*1+1*2+1*3"
  first4: "1*4+25*1+1*2+1*3"
```

and compare before interpreting recent dynamics. `msmc2_all` runs every
mask x parameter-set combination.

## Bootstrap

`msmc2_bootstrap_all` resamples 5 Mb chunks with `multihetsep_bootstrap.py` and
writes a long table (`rep`, `time_index`, `left_time_boundary`,
`right_time_boundary`, `lambda`) for confidence bands. It is split into three
rules so the replicates are separate Slurm jobs:

| rule | role |
| --- | --- |
| `msmc2_bootstrap_resample` (checkpoint) | writes `reps/rep_{N}/bootstrap_multihetsep.chr*.txt` |
| `msmc2_bootstrap_rep` | one msmc2 run per replicate, fanned out by the checkpoint |
| `msmc2_bootstrap_collect` | concatenates the replicates into `msmc2.bootstrap.txt` |

`config["msmc2_bootstrap_reps"]` sets the number of replicates; it must be at
least 1, otherwise the resample job exits with an explicit message rather than
producing an empty table. Threads come from the profile
(`set-threads: msmc2_bootstrap_rep: 4`), so each replicate uses the 4 CPUs the
job requests.

The first dry run after enabling the bootstrap shows only the checkpoint; the
per-replicate jobs appear once it has run (standard checkpoint behaviour).

## Targets

Run from the `workflow/` directory (the Snakefile resolves `../config`):

```bash
cd workflow
snakemake --sdm conda --profile profiles/default msmc2_all
snakemake --sdm conda --profile profiles/default msmc2_bootstrap_all
```

The `msmc2` conda environment changed when `bedtools`/`coreutils` were added,
so build it once on a login node before submitting:

```bash
snakemake --sdm conda --conda-create-envs-only --cores 2 msmc2_all
```

Old results live at `results/msmc2/hap2_vs_hap1/`; the new outputs are nested
under the mask and parameter-set labels, so the previous curve is untouched and
can be compared directly.

## References

- Schiffels & Durbin 2014, *Nat Genet* — MSMC, https://doi.org/10.1038/ng.3015
- Schiffels & Wang 2020, *Methods Mol Biol* — MSMC/MSMC2 protocol,
  https://doi.org/10.1007/978-1-0716-0199-0_7
- Terhorst et al. 2017, *Nat Genet* — phasing/switch errors distort inference,
  https://doi.org/10.1038/ng.3748
- Patil 2021, *Heredity* — repeat masking shifts inferred Ne,
  https://doi.org/10.1038/s41437-021-00443-8
- Hilgers et al. 2025, *Curr Biol* — false recent PSMC peaks from parameter
  settings, https://doi.org/10.1016/j.cub.2024.09.028
