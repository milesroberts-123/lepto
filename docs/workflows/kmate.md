# kMate panel building (`kmate.smk`)

`kmate build-index` (checkpoint `kmate_build_index`) turns the freqk-derived
`panel.vcf.gz` plus the hap1 backbone into the per-chromosome
`panel_<chrom>_kmers.tsv.gz` files that `kmate_build_kmer_pa` consumes.

The workflow pins **kmate 0.1.6** (PyPI, via `pip:` in
`workflow/envs/kmate.yaml`; bioconda carries 0.1.5 until
bioconda/bioconda-recipes#73129 merges). 0.1.4–0.1.6 removed the per-k-mer
`dna_jellyfish` queries against a hash memory-mapped on Lustre, and 0.1.6
parallelises stage 4.

## Node-local hash: `--tmp-dir`

`build-index` writes its jellyfish hash to `<out>_tmp` by default and queries
it through an `mmap` with random access. On Lustre every page fault is a
network round trip, so the query stage stalls. 0.1.2 had no `--tmp-dir`, which
is why this rule used to redirect `--out` to `SLURM_TMPDIR` and copy the TSVs
back. That workaround is gone:

```bash
kmate build-index --out {output}/panel \
    --tmp-dir ${SLURM_TMPDIR:-/tmp}/kmate_index \
    --workers {threads} --jellyfish-threads {threads} \
    --progress-every 100000 --haploid
```

`SLURM_TMPDIR` is node-local NVMe on Savio, so the `mmap` reads stay on the
box. The per-chromosome TSVs are written under `SLURM_TMPDIR` too and copied
into the declared output directory only after `build-index` returns: writing
them straight into that directory failed mid-run with
`FileNotFoundError: ...panel_<chrom>_kmers.tsv.gz.partial`, because the
directory is restored/stored around the job while it is running.

## Parallel stage 4

`--workers N` splits the bubbles into chunks, each with one bulk
`jellyfish query` against the shared hash; workers receive only their own
chunk, so memory does not grow with `N`, and the output is independent of `N`.

`kmate_workers` in `config/config.yaml` sets `N` (16 here). Measured on the
real `hap2_vs_hap1` panel (4,644,674 bubbles, 90 chromosomes):

| workers | stage 4 | total wall |
| --- | --- | --- |
| 16 | 9,231 bubbles/s, 8m23s | 14m16s |
| 1 | ~1,075 bubbles/s, 72m | 1h18m |

A 16-worker run once hung with all workers defunct and only 90 of 709 TSVs
written. That was **not** a kMate defect: `build-index` writes its
`*.tsv.gz.partial` files into the `--out` directory, and that directory is
Snakemake-managed, so it was restored/stored around the job while the run was
in flight. The rule now writes the TSVs under `SLURM_TMPDIR` and copies them
back afterwards, which fixed it (kMate issue #15).

The author's benchmark on a simulated panel matching this one (2.197 Gbp, 709
sequences, 10.51 M records → 4.64 M bubbles):

| stage | 0.1.6, 16 CPUs |
| --- | --- |
| 1 parse + bubbles | 1 min 23 s |
| 2 segment FASTA | 1 min 37 s |
| 3 jellyfish count | 3 min 37 s |
| 4 unique k-mers (5,900 bubbles/s) | 13 min 05 s |
| total | 20 min (0.1.5 single-threaded: 1 h 49 min) |

`--progress-every` prints `done/total`, bubbles/s and an ETA, which turns an
opaque timeout into an actionable one.

## Do not split the panel by scaffold

K-mer uniqueness is a genome-wide property of the assembly: a k-mer that looks
unique within one scaffold may be repeated on another. Running `build-index`
per scaffold would change which k-mers survive the uniqueness filter, so the
outputs would not be equivalent to a single run. The panel is processed whole.

## Memory on `savio4_htc`

Memory is derived by Slurm, not requested: `DefMemPerCPU=4000` MB, so a job
gets `cpus_per_task × 4 GB`. The profile gives this rule `cpus_per_task: 16`
→ **64 GB**. The peak comes from the stage-3 `jellyfish count` of the ~2 Gbp
segment FASTA (~49 GB on the author's simulated panel, 43.8 GB observed here),
not from stage 4. Do not lower `cpus_per_task` to "match" the workers below 16:
fewer CPUs would mean a smaller allocation than the count needs.

## K-mer DB: count only the panel (`kmate_kmer_db`)

`kmate build-kmer-db --kmer-pa-prefix <prefix>` counts only the k-mers that
appear in the panel's `kmer_pa` matrices instead of every k-mer in the reads.
Counts are identical to a genome-wide count, but memory is bounded by the panel
rather than genome size × depth: ~24 GB → ~2 GB on the author's pools, and the
DB that `kmate run --kmer-db` mmaps shrinks accordingly.

Do **not** filter singletons with `--lower-count 2`. It zeroes real panel
k-mers seen exactly once, which biases a low-frequency haplotype downward
(kMate issue #15). The old genome-wide `jellyfish count --disk --lower-count 2`
path is gone; `build-kmer-db` sizes the hash from the panel k-mer count.

The DB depends on every `kmer_pa/<chrom>` matrix, so `kmate_kmer_db` sits
downstream of the whole checkpoint fan-out.
