# Methods

Draft methods section for the Leptosiphon parviflorus pool-seq project. One
subsection per workflow branch (target rule). Software versions come from
`workflow/envs/*.yaml`; parameters come from `config/config.yaml`.

## Read filtering and k-mer processing (`all`)

We converted the pool-seq CRAMs to FASTQ with samtools (1.24), trimmed adapters
and low-quality tails with fastp (1.3.5; `--dedup --correction -u 40 -q 20
-l 31 --n_base_limit 5 --cut_tail --cut_tail_window_size 4
--cut_tail_mean_quality 20`), and counted 31-mers with KMC (3.2.4; `-k 31
-ci 10 -m 28 -sm`). We compared k-mer sets between pink (P) and white (W)
pools with kmc_tools, intersecting each group at a depth of 1,000,000 and
subtracting group-specific sets, and dumped the resulting k-mers to FASTA. We
mapped these k-mers to each haplotype assembly with BWA-MEM (0.7.19; `-k 31
-A 1 -B 100 -O 100 -E 100 -L 100 -T 31 -a`), sorted the alignments with
samtools (1.24), and merged the mapped intervals into BED tracks with bedtools
(2.31.1; `merge -d 1000`). We aligned the haplotype, outgroup and reference
assemblies to one another with minimap2 (2.31; `-f 0.02`).

## Protein-family assignment (`panther_all`)

We searched every predicted proteome against the PANTHER HMM library with
HMMER (3.4; `hmmsearch --cpu <threads> -E 1e-3 --domE 1e-8 --incE 1e-3
--incdomE 1e-8`) in batches of 3,000 sequences and merged the per-batch
`--tblout` and `--domtblout` tables into one family assignment per protein.

## Orthology inference (`orthofinder_all`)

We inferred orthogroups with OrthoFinder (3.1.5; `-t <threads> -a <threads>`)
from four proteomes: hap1 and hap2 (filtered to the primary transcript, `.t1`,
of each expressed gene), *Arabidopsis thaliana*, and the unfiltered *Linanthus
parryae* BRAKER annotation (40,395 `.t1` genes). We prefixed each species'
protein identifiers before inference so that identical numeric identifiers from
different annotations could not collide.

## Expression filtering (`featurecounts_all`)

We quantified RNA-seq support for the hap1 and hap2 annotations with
featureCounts (Subread 2.1.1; `-p -g Parent`) using six aligned libraries per
haplotype, retained genes with at least one assigned fragment, and wrote
filtered GFF3, protein and CDS tables for each haplotype. These expressed gene
sets define the hap1/hap2 working annotations used downstream.

## Degenerate-site classification (`degenotate_all`)

We classified every coding base by degeneracy with degenotate (1.3) using the
expressed GFF3 and the prefixed assembly for each haplotype, and split the
result into all-CDS, 0-fold and 4-fold site BED files.

## Graph genome mapping and pooled diversity (`vg_diversity_all`)

We built a variation graph from the hap2-versus-hap1 alignment with vg (1.73.0;
`vg construct`, `vg autoindex --workflow sr-giraffe -M 32G` after calling
variants from the minimap2 PAF with paftools.js `call -L 1000 -q 20`), mapped
each pool's reads with `vg giraffe -b fast`, and projected the alignments back
to the linear backbone with `vg surject`. We reordered the projected BAMs to
the backbone dictionary with Picard (3.4.0), computed per-site depth with
samtools mpileup (1.24; `-Q 20 -q 20`), and estimated diversity with grenedalf
(0.6.3; `diversity --window-type interval --window-interval-width 50000
--window-interval-stride 0 --window-average-policy valid-loci
--filter-sample-min-read-depth 5 --filter-sample-min-count 2
--filter-total-snp-min-count 2 --subsample-max-read-depth 500
--sam-min-map-qual 20 --sam-min-base-qual 20`), restricted to the 0-fold and
4-fold degenerate BEDs where a site class was required. We computed Hudson's
unbiased Fst between pools at the same windows and, for the superpool analysis,
merged pools 1, 3, 5 and 7 into a single sample with grenedalf's sample-group
merge table.

## Gene-tree dN/dS (`dnds_all`)

We aligned orthogroup protein sets with MAFFT (7.525; `linsi`), back-translated
the alignments to codons with pal2nal (14.1; `-nogap -output paml`), and
estimated synonymous and nonsynonymous rates with PAML (4.10.10; `yn00`).

## Repeat-robust mutation-rate estimation (`sourmash_all`)

We sketched each assembly with sourmash (`scripts sketch -k 31 --scaled 10000`,
using the standard sketch for one haplotype and the multiplicity sketch for the
other) and estimated the repeat-robust mutation rate with the
`r_pc` estimator from sourmash-plugin-repeat-robust-mutation-rate-estimators
(0.1.2).

## Demographic history (`msmc2_all`)

We inferred the population-size history of the assembly individual from its two
haplotypes. We treated every position where hap2 differs from the hap1 backbone
as a heterozygous site (biallelic SNPs only, `1/1` rewritten to `0/1`), and
built the input with `generate_multihetsep.py` from msmc-tools, running msmc2
(2.1.4; single diploid, `-I 0-1`; 30 time intervals, `-p
"1*2+25*1+1*2+1*3"`).

We ran two masks. The primary mask keeps every uppercase assembly base and
excludes five bases either side of each indel called in the hap2-versus-hap1
VCF, which removes only a small fraction of the 2.20 Gb assembly and keeps
intergenic sequence. The second mask restricts callable sites to the CDS of the
expressed hap1 annotation (87.5 Mb, in exon-sized blocks) and serves as a
labelled sensitivity analysis: exons sit under purifying and background
selection, and masking introns fragments the callable sequence, both of which
violate the assumption that callable sites are a neutral, representative sample
of the genome ([Schiffels & Durbin 2014](https://doi.org/10.1038/ng.3015);
[Schiffels & Wang 2020](https://doi.org/10.1007/978-1-0716-0199-0_7)). We report
the two curves side by side rather than presenting the exonic estimate as a
genome-wide history.

Because the most recent msmc2 intervals are strongly parameter dependent, and
because default settings can produce a spurious recent peak followed by a
collapse ([Hilgers et al. 2025](https://doi.org/10.1016/j.cub.2024.09.028)), the
workflow runs every mask under each parameter set listed in
`config["msmc2_psets"]` so that alternative splits of the first time window can
be compared before interpretation. Confidence intervals come from resampling
5 Mb blocks with `multihetsep_bootstrap.py` and rerunning msmc2 on each
replicate. We note that phasing and switch errors distort coalescent-based
histories ([Terhorst et al. 2017](https://doi.org/10.1038/ng.3748)), and that
repeat masking itself shifts inferred effective sizes in a species- and
repeat-class-dependent way ([Patil 2021](https://doi.org/10.1038/s41437-021-00443-8));
the hap1 assembly is hard-masked, so repeats are absent from the callable mask
by construction rather than by an additional masking step.

## Structural variation (`svim_all`)

We chunked both assemblies into 200 Mb windows with seqkit (2.13.0), aligned
hap2 chunks to hap1 chunks with minimap2 (2.31; `-x asm10`), sorted with
samtools (1.24; `-m 1G`), and called deletions, insertions and inversions with
svim-asm (1.0.3; `haploid --types DEL,INS,INV --reference_gap_tolerance
2000000 --max_sv_size 25000000`).

## Outgroup annotation (`braker_all`)

We annotated *Linanthus parryae* with BRAKER3 (v3.1.1 container), combining
RNA-seq evidence from five SRA runs (trimmed with fastp 1.3.5 and aligned with
HISAT2 2.2.1) with Viridiplantae OrthoDB v12 protein evidence, and rebuilt the
AUGUSTUS configuration from container defaults at the start of every run so
that retries could not inherit previously trained parameters.

## Allele-frequency estimation (`freqk_all`)

We estimated per-site allele frequencies in the pink and white pools from the
k-mer counts with freqk (0.23.3; `-k 31 --min-qual 30`) using the
paftools-derived variant sites, and indexed the resulting per-pool call tables.

## Whole-genome alignment of a candidate region (`anchorwave_pair_all`)

We aligned one scaffold pair (hap1 scaffold 25 against hap2 scaffold 2) with
AnchorWave (1.3.1), generating the backbone CDS with `anchorwave gff2seq` and
the exon–intron alignments from minimap2 (2.31; `-x splice -k 12 -p 0.4
-N 20`).

## VIGS k-mer uniqueness (`vigs_all`)

We counted the 19-mers of each VIGS target transcript with KMC (3.2.4; `-k 19
-ci 1 -m 8`) and mapped them back to the whole transcriptome with BWA-MEM
(0.7.19; `-a -T 19 -k 19`), reporting every alignment. We also extracted
maximal exact matches of each target against the transcriptome with MUMmer
(4.0.1; `-maxmatch -l 19 -b -n -c`), which we use to define stretches of
target-unique k-mers.

## Collinearity (`mcscanx_all`)

We searched the concatenated proteomes against themselves with BLASTP
(2.16.0; `-evalue 1e-5 -max_target_seqs 15`) and ran MCScanX (1.0.0) on the
combined GFF and BLAST tables to call collinear blocks among hap1, hap2 and
*L. parryae*.

## Haplotype-mixture allele frequencies (`kmate_all`)

We estimated haplotype mixture proportions for the pink pools with kMate
(0.1.2; `--min-ac 1`, 31-mers over per-scaffold units), building each pool's
k-mer database with jellyfish (2.3.1; `-s 8G --disk --lower-count 2`) from the
same filtered panel VCF used by freqk, with indels retained.

## CDS-density windows (`cds_windows_all`)

We generated fixed, non-overlapping windows across every scaffold with bedtools
(2.31.1; `makewindows`) at 50 kb, 100 kb and 500 kb and computed the number of
merged CDS bases per window with `bedtools coverage`, giving the CDS-density
covariate used in the linked-selection analysis. For the same windows we also
computed the GC percentage over non-N bases from `hap1.fasta` (`genome_gc_all`,
output `results/genome_windows/gc_windows_w{wlen}.tsv`).

## Linkage disequilibrium (`ldx_all`)

We estimated short-range linkage disequilibrium per pool and scaffold with LDx
(the implementation of Feder et al. 2012; `-m 0.1 -i 11 -l 500 -q 20`), using
per-pool minimum and maximum site depths scaled from the mean depth of that
pool's grenedalf frequency table (floor 10, divisor 8, maximum 2x the mean).

## Annotation completeness (`busco_all`)

We assessed annotation completeness with BUSCO (6.1.0; protein mode, lineage
eudicotyledons_odb12.2) on the primary transcript of every predicted gene, and,
for the ceiling, in genome mode on the assembly.

## Sequence tube maps (`vg_tubemap_all`)

We rendered sequence tube maps for configured regions with vg (1.73.0;
`vg construct -a -R <region>`, `vg index -x`, `vg viz`) from the
hap2-versus-hap1 alignment.

## McDonald–Kreitman tests (`mk_all`)

The original in-repo branch counted polymorphism from grenedalf allele
frequencies (depth >= 10, alternative count >= 3) with synonymous versus
nonsynonymous classification by translating the observed allele, and divergence
from codon alignments of 1:1 orthologs (MAFFT 7.525, pal2nal 14.1, PAML 4.10.10
`codeml`). This branch is being replaced by the standalone `snake-mk` module,
which recomputes orthology, CDS extraction, codon alignment and Dn/Ds from the
same inputs; the methods text for that module should be written from its
`config/config.yaml` once the migration lands.
