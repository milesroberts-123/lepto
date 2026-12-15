# kMate: haplotype-mixture allele-frequency estimates for the P-group
# pools (see config kmate_groups). Alignment-free: pooled reads are
# counted as k-mers and an EM fits the hap1/hap2 founder mixture per
# unit (config kmate_unit, default chromosome), which is projected to
# per-variant allele frequencies through the panel's founder x variant
# matrix. The panel comes from freqk's norm.vcf.gz — the same filtered
# VCF freqk indexes but WITHOUT the '-v snps' cut, so indels stay in —
# with an all-reference hap1 backbone column appended and hap2
# haploidized. kmate-only targets therefore schedule the whole vg+freqk
# chain whenever the norm.vcf.gz temp is missing (same accepted coupling
# as freqk; run vg_diversity_all first). The 2-founder panel requires
# kmate_min_ac 1: the default --min-ac 2 empties the k-mer matrix (the
# production filter also drops ac==1 private k-mers, so with F=2 the
# keep window is exactly ac==1; verified e2e). kMate enforces one
# --chroms value per 'kmate run' invocation (--var-pa-prefix is
# per-chromosome), so runs are one job PER CHROM and a final concat
# rule assembles the per-pool TSV. Pool k-mers are counted once per
# sample into a temporary jellyfish DB (kmate_kmer_db), which is
# deleted after the concat (pool 1 is 456 GB of fastq; see
# kmate_kmer_db for the --disk/hash-size design). The wiki warns that
# shared-filesystem DB reads are slow at scale — acceptable at 4 pools.

import os
import glob
from snakemake.exceptions import WorkflowError


def kmate_exclusion_input(wildcards):
    # Same W-pool exclusion as freqk_filter_vcf: mirrors
    # freqk_exclusion_input so the exclusion chain follows the
    # freqk_use_exclusion_filter toggle (no cost while it is off).
    if config["freqk_use_exclusion_filter"]:
        return "results/freqk/{variant}_vs_{backbone}/polymorphic_exclusion.bed"
    return []


def kmate_exclusion_stage(wildcards, input):
    # Keyed off the resolved input, not config; built by concatenation
    # so no format placeholders survive into the shell.
    if input.excl:
        return "| bcftools view -T ^{}".format(input.excl)
    return ""


rule kmate_panel_vcf:
    # Panel VCF: freqk's filtered VCF kept biallelic and QUAL-filtered
    # but WITHOUT the -v snps cut (kMate also gets indels), haploidized
    # and given the backbone as an all-reference founder column. awk
    # rewrites every record to two haploid GT columns: hap1=0
    # (all-reference backbone founder) and hap2=1 (variant founder,
    # carried at every record by construction). A minimal VCF header is
    # emitted because the reheadered source header is not preserved;
    # bgzip+tabix are required by the kmate builders.
    #
    # kmate build-index assumes records never share reference bases:
    # bubble allele paths fetch ref_fasta.fetch(chrom, v.end, next.start)
    # and pysam raises on inverted intervals. The paf-derived VCF has
    # 1,831 same-POS insertion+deletion pairs among 10.5 M records
    # (2026-10-22 panel scan), so the second awk drops any record whose
    # POS precedes the previous kept record's exclusive REF end
    # (keep-first), and also POS <= k-1 records whose left-flank fetch
    # would go negative (one scaffold-head record existed). Dropping
    # ~0.02% of records leaves the panel AFs statistically untouched.
    input:
        vcf="results/vg/{variant}_vs_{backbone}.vcf.gz",
        tbi="results/vg/{variant}_vs_{backbone}.vcf.gz.tbi",
        excl=kmate_exclusion_input
    output:
        panel="results/kmate/{variant}_vs_{backbone}/panel.vcf.gz",
        tbi="results/kmate/{variant}_vs_{backbone}/panel.vcf.gz.tbi"
    conda: "../envs/bcftools.yaml"
    benchmark:
        "benchmarks/kmate/kmate_panel_vcf_{variant}_vs_{backbone}.bench"
    params:
        min_qual=config["freqk_min_qual"],
        excl_stage=kmate_exclusion_stage,
        k=config["kmate_k"]
    shell:
        """
        mkdir -p $(dirname {output.panel})
        bcftools norm -m -any {input.vcf} {params.excl_stage} \\
            | bcftools view -i 'QUAL>={params.min_qual}' -m2 -M2 \\
            | awk -F '\\t' -v OFS='\\t' \\
                'BEGIN{{print "##fileformat=VCFv4.2";
                        print "##FILTER=<ID=PASS,Description=\\"All filters passed\\">";
                        print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\\"Genotype\\">";
                        print "#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\thap1\\thap2"}} \\
                 !/^#/ {{print $1,$2,".",$4,$5,$6,".",".","GT",0,1}}' \\
            | awk -F '\\t' -v km={params.k} \\
                '/^#/ {{print; next}} \\
                 !/^#/ && $1 != pc {{pc = $1; pe = 0}} \\
                 !/^#/ {{p = $2 + 0; if (p <= km - 1) next; if (p < pe) next; print; pe = p + length($4)}}' \\
            | bgzip -c > {output.panel}
        tabix -p vcf {output.panel}
        """


def kmate_chroms_from_checkpoint(checkpoint_output):
    # Checkpoint re-expansion: the chrom list is only known after
    # build_index has run, so downstream consumers re-evaluate against
    # whatever kmers.tsv.gz files the checkpoint produced.
    base = os.path.dirname(str(checkpoint_output))
    # kmate names the tables <out>_<chrom>_kmers.tsv.gz, and --out ends in
    # "index/panel", so the prefix must come off before the value is used as
    # the {chrom} wildcard: downstream asks for index/panel_{chrom}_... and
    # passes {chrom} straight to `kmate run --chroms`, both of which want the
    # bare FASTA scaffold name.
    kmers = sorted(glob.glob(os.path.join(base, "index", "panel_*_kmers.tsv.gz")))
    chroms = [os.path.basename(p)[len("panel_"):-len("_kmers.tsv.gz")]
              for p in kmers]
    if not chroms:
        raise WorkflowError(
            "kmate_build_index produced no *_kmers.tsv.gz under "
            + os.path.join(base, "index"))
    return chroms


checkpoint kmate_build_index:
    input:
        vcf="results/kmate/{variant}_vs_{backbone}/panel.vcf.gz",
        tbi="results/kmate/{variant}_vs_{backbone}/panel.vcf.gz.tbi",
        fasta="results/vg/{backbone}_prefixed.fasta",
        fai="results/vg/{backbone}_prefixed.fasta.fai"
    output:
        directory("results/kmate/{variant}_vs_{backbone}/index")
    conda: "../envs/kmate.yaml"
    benchmark:
        "benchmarks/kmate/kmate_build_index_{variant}_vs_{backbone}.bench"
    params:
        k=config["kmate_k"],
        workers=config["kmate_workers"]
    shell:
        """
        # --tmp-dir keeps the jellyfish hash on node-local disk; it is queried
        # through an mmap, so on Lustre the random reads stall for hours.
        # --workers splits stage 4 (unique k-mer selection) across processes,
        # one bulk jellyfish query per chunk; output is independent of it.
        # The TSVs are written under SLURM_TMPDIR and copied back only at the
        # end: writing them straight into the declared directory lost the
        # directory mid-run (snakemake restores/stores directory outputs around
        # the job), which killed every worker with FileNotFoundError on its
        # .tsv.gz.partial file.
        T=${{SLURM_TMPDIR:-/tmp}}
        rm -rf $T/kmate_out && mkdir -p $T/kmate_out
        kmate build-index \\
            --vcf {input.vcf} \\
            --ref {input.fasta} \\
            --out $T/kmate_out/panel \\
            -k {params.k} \\
            --tmp-dir $T/kmate_index \\
            --workers {params.workers} \\
            --jellyfish-threads {threads} \\
            --progress-every 100000 \\
            --haploid
        mkdir -p {output}
        cp $T/kmate_out/panel_*_kmers.tsv.gz {output}/
        """


def kmate_kmer_pa_chroms(wildcards):
    chk = checkpoints.kmate_build_index.get(
        variant=wildcards.variant, backbone=wildcards.backbone)
    return kmate_chroms_from_checkpoint(chk.output[0])


rule kmate_build_kmer_pa:
    input:
        kmers="results/kmate/{variant}_vs_{backbone}/index/panel_{chrom}_kmers.tsv.gz",
        vcf="results/kmate/{variant}_vs_{backbone}/panel.vcf.gz",
        tbi="results/kmate/{variant}_vs_{backbone}/panel.vcf.gz.tbi",
        fasta="results/vg/{backbone}_prefixed.fasta",
        fai="results/vg/{backbone}_prefixed.fasta.fai"
    output:
        matrix="results/kmate/{variant}_vs_{backbone}/kmer_pa/kmer_pa_{chrom}.kmer_pa.npz",
        meta="results/kmate/{variant}_vs_{backbone}/kmer_pa/kmer_pa_{chrom}.meta.npz"
    conda: "../envs/kmate.yaml"
    benchmark:
        "benchmarks/kmate/kmate_build_kmer_pa_{variant}_vs_{backbone}_{chrom}.bench"
    params:
        min_ac=config["kmate_min_ac"],
        invariant_margin=config["kmate_invariant_margin"]
    shell:
        """
        kmate build-kmer-pa \\
            --kmers {input.kmers} \\
            --vcf {input.vcf} \\
            --ref {input.fasta} \\
            --chrom {wildcards.chrom} \\
            --out $(dirname {output.matrix})/kmer_pa_{wildcards.chrom} \\
            --treat-missing-as-n \\
            --filter-production \\
            --min-ac {params.min_ac} \\
            --invariant-margin {params.invariant_margin}
        """


rule kmate_build_var_pa:
    input:
        vcf="results/kmate/{variant}_vs_{backbone}/panel.vcf.gz"
    output:
        var_pa="results/kmate/{variant}_vs_{backbone}/var_pa/var_pa_{chrom}.var_pa.npz",
        called="results/kmate/{variant}_vs_{backbone}/var_pa/var_pa_{chrom}.var_called.npz",
        meta="results/kmate/{variant}_vs_{backbone}/var_pa/var_pa_{chrom}.meta.npz"
    conda: "../envs/kmate.yaml"
    benchmark:
        "benchmarks/kmate/kmate_build_var_pa_{variant}_vs_{backbone}_{chrom}.bench"
    shell:
        """
        kmate build-var-pa \\
            --vcf {input.vcf} \\
            --chrom {wildcards.chrom} \\
            --out $(dirname {output.var_pa})/var_pa_{wildcards.chrom}
        """


def kmate_kmer_pa_for_db(wildcards):
    """Panel k-mer matrices the read DB must be restricted to."""
    chk = checkpoints.kmate_build_index.get(
        variant=wildcards.variant, backbone=wildcards.backbone)
    chroms = kmate_chroms_from_checkpoint(chk.output[0])
    return expand(
        "results/kmate/{variant}_vs_{backbone}/kmer_pa/kmer_pa_{chrom}.kmer_pa.npz",
        variant=wildcards.variant, backbone=wildcards.backbone, chrom=chroms)


rule kmate_kmer_db:
    # Counts only the panel's k-mers (kmate 0.1.6 --kmer-pa-prefix): identical
    # counts to a genome-wide jellyfish count, but memory is bounded by the
    # panel rather than genome size x depth (24 GB -> 2 GB on the author's
    # pools). Singleton k-mers must NOT be filtered here: --lower-count 2
    # zeroes real panel k-mers seen exactly once and biases a low-frequency
    # haplotype downward (kMate issue #15).
    input:
        reads="results/fastp/{ID}.fastq",
        kmer_pa=kmate_kmer_pa_for_db
    output:
        temp("results/kmate/{variant}_vs_{backbone}/kmerdb/{ID}.jf")
    conda: "../envs/kmate.yaml"
    benchmark:
        "benchmarks/kmate/kmate_kmer_db_{variant}_vs_{backbone}_{ID}.bench"
    params:
        prefix="results/kmate/{variant}_vs_{backbone}/kmer_pa/kmer_pa_"
    shell:
        """
        kmate build-kmer-db \\
            --reads {input.reads} \\
            --out {output} \\
            --threads {threads} \\
            --kmer-pa-prefix {params.prefix}
        """


rule kmate_run:
    # One invocation per chromosome (kMate requires exactly one --chroms
    # value with --var-pa-prefix). Reads come via the prebuilt jellyfish
    # DB (count-once path, identical AFs to re-counting, verified e2e).
    input:
        kmer_pa="results/kmate/{variant}_vs_{backbone}/kmer_pa/kmer_pa_{chrom}.kmer_pa.npz",
        kmer_meta="results/kmate/{variant}_vs_{backbone}/kmer_pa/kmer_pa_{chrom}.meta.npz",
        var_pa="results/kmate/{variant}_vs_{backbone}/var_pa/var_pa_{chrom}.var_pa.npz",
        var_called="results/kmate/{variant}_vs_{backbone}/var_pa/var_pa_{chrom}.var_called.npz",
        var_meta="results/kmate/{variant}_vs_{backbone}/var_pa/var_pa_{chrom}.meta.npz",
        reads="results/fastp/{ID}.fastq",
        jf="results/kmate/{variant}_vs_{backbone}/kmerdb/{ID}.jf"
    output:
        tsv=temp("results/kmate/{variant}_vs_{backbone}/{ID}_{chrom}_af.tsv"),
        hnpz="results/kmate/{variant}_vs_{backbone}/{ID}_{chrom}_af.h_per_chrom.npz"
    conda: "../envs/kmate.yaml"
    benchmark:
        "benchmarks/kmate/kmate_run_{variant}_vs_{backbone}_{ID}_{chrom}.bench"
    params:
        kmer_prefix="results/kmate/{variant}_vs_{backbone}/kmer_pa/kmer_pa",
        var_prefix="results/kmate/{variant}_vs_{backbone}/var_pa/var_pa",
        unit=config["kmate_unit"],
        out_prefix="results/kmate/{variant}_vs_{backbone}/{ID}_{chrom}_af"
    shell:
        """
        kmate run \\
            --kmer-pa-prefix {params.kmer_prefix} \\
            --var-pa-prefix {params.var_prefix} \\
            --kmer-db {input.jf} \\
            --reads {input.reads} \\
            --sample {wildcards.ID} \\
            --out {params.out_prefix}.tsv \\
            --chroms {wildcards.chrom} \\
            --unit {params.unit}
        """


def kmate_concat_inputs(wildcards):
    # All per-chrom TSVs for this pool, re-expanded through the
    # checkpoint's chrom list; the jellyfish DB temp rides along so it
    # is deleted once every chrom run for the pool is done.
    chk = checkpoints.kmate_build_index.get(
        variant=wildcards.variant, backbone=wildcards.backbone)
    chroms = kmate_chroms_from_checkpoint(chk.output[0])
    return expand(
        "results/kmate/{variant}_vs_{backbone}/{ID}_{chrom}_af.tsv",
        variant=wildcards.variant,
        backbone=wildcards.backbone,
        ID=wildcards.ID,
        chrom=chroms)


rule kmate_concat:
    # Assemble the per-chrom frequency tables into the per-pool TSV
    # consumed by kmate_all; consumes the jellyfish DB temp so it is
    # deleted once all chrom runs for the pool are done.
    input:
        tsvs=kmate_concat_inputs,
        jf="results/kmate/{variant}_vs_{backbone}/kmerdb/{ID}.jf"
    output:
        "results/kmate/{variant}_vs_{backbone}/{ID}_af.tsv"
    benchmark:
        "benchmarks/kmate/kmate_concat_{variant}_vs_{backbone}_{ID}.bench"
    shell:
        """
        head -1 {input.tsvs[0]} > {output}
        for t in {input.tsvs}; do
            [ "$t" = "{input.tsvs[0]}" ] && continue
            tail -n +2 "$t" >> {output}
        done
        """


rule kmate_run_all:
    input:
        expand("results/kmate/{variant}_vs_{backbone}/{ID}_af.tsv",
               variant=[config["vg_ref_variant"]],
               backbone=[config["vg_ref_backbone"]],
               ID=p_sample_ids)
