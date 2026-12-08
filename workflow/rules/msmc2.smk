# MSMC2: pairwise sequentially Markovian coalescent analysis.
# Chain: backbone fasta + variant-vs-backbone VCF -> callable mask
#        -> per-contig generate_multihetsep -> msmc2, per mask x parameter set.
#
# Masks are listed in config["msmc2_masks"]:
#   callable - genome-wide: uppercase assembly bases minus a window around
#              indels. This is the primary analysis; MSMC assumes callable
#              sites are a neutral, representative sample of the genome.
#   cds      - CDS positions of the backbone's expressed annotation. Kept as a
#              labelled sensitivity analysis only: restricting to exons changes
#              both the selection regime and the segment structure.
# Parameter sets in config["msmc2_psets"] change how msmc2 splits its time
# windows; the recent-peak artefact of PSMC/MSMC2 is parameter dependent, so
# more than one set should be compared before interpreting recent dynamics.


rule msmc2_faidx:
    input:
        "results/vg/{backbone}_prefixed.fasta"
    output:
        "results/vg/{backbone}_prefixed.fasta.fai"
    conda: "../envs/bcftools.yaml"
    shell:
        "samtools faidx {input}"


rule msmc2_callable_mask:
    input:
        fasta="results/vg/{backbone}_prefixed.fasta",
        fai="results/vg/{backbone}_prefixed.fasta.fai",
        vcfgz="results/vg/{variant}_vs_{backbone}.vcf.gz",
        tbi="results/vg/{variant}_vs_{backbone}.vcf.gz.tbi",
    output:
        "results/msmc2/masks/callable/{variant}_vs_{backbone}.bed.gz"
    conda: "../envs/msmc2.yaml"
    params:
        pad=config["msmc2_indel_pad"],
    shell:
        """
        mkdir -p results/msmc2/masks/callable
        python scripts/msmc2_callable_mask.py \\
            --fasta {input.fasta} \\
            --vcf {input.vcfgz} \\
            --indel-pad {params.pad} \\
            --out {output}
        """


rule msmc2_cds_mask:
    input:
        "results/degenotate/{backbone}/degeneracy-cds-sites.bed"
    output:
        "results/msmc2/masks/cds/{variant}_vs_{backbone}.bed.gz"
    conda: "../envs/msmc2.yaml"
    shell:
        """
        mkdir -p results/msmc2/masks/cds
        # degenotate writes one line per base; collapse to intervals once so
        # the per-contig mask subsetting does not re-read 87M lines 700 times
        zcat {input} \\
            | sort -k1,1 -k2,2n --parallel={threads} \\
            | bedtools merge -i - \\
            | gzip -c > {output}
        """


checkpoint msmc2_contigs:
    input:
        "results/vg/{backbone}_prefixed.fasta.fai"
    output:
        "results/msmc2/{backbone}_contigs.txt"
    shell:
        """
        mkdir -p results/msmc2
        cut -f1 {input} > {output}
        """


rule msmc2_filter_snps:
    input:
        vcfgz="results/vg/{variant}_vs_{backbone}.vcf.gz",
        tbi="results/vg/{variant}_vs_{backbone}.vcf.gz.tbi"
    output:
        temp("results/msmc2/vcf/{variant}_vs_{backbone}.snps.vcf.gz")
    conda: "../envs/bcftools.yaml"
    shell:
        """
        mkdir -p results/msmc2/vcf
        bcftools view -v snps -m2 -M2 {input.vcfgz} -Oz -o {output}
        """


rule msmc2_het_vcf:
    input:
        "results/msmc2/vcf/{variant}_vs_{backbone}.snps.vcf.gz"
    output:
        vcfgz=temp("results/msmc2/vcf/{variant}_vs_{backbone}.het.vcf.gz"),
        tbi=temp("results/msmc2/vcf/{variant}_vs_{backbone}.het.vcf.gz.tbi")
    conda: "../envs/bcftools.yaml"
    shell:
        """
        mkdir -p results/msmc2/vcf
        zcat {input} | sed 's:1/1:0/1:g' | bgzip -c > {output.vcfgz}
        tabix -p vcf {output.vcfgz}
        """


rule msmc2_subset_vcf:
    group: "msmc2_subset"
    input:
        vcfgz="results/msmc2/vcf/{variant}_vs_{backbone}.het.vcf.gz",
        tbi="results/msmc2/vcf/{variant}_vs_{backbone}.het.vcf.gz.tbi"
    output:
        temp("results/msmc2/vcf/{variant}_vs_{backbone}/{chrom}.vcf.gz")
    conda: "../envs/bcftools.yaml"
    shell:
        """
        mkdir -p results/msmc2/vcf/{wildcards.variant}_vs_{wildcards.backbone}
        bcftools view -r {wildcards.chrom} {input.vcfgz} -Oz -o {output}
        """


rule msmc2_subset_mask:
    group: "msmc2_subset"
    input:
        "results/msmc2/masks/{mask}/{variant}_vs_{backbone}.bed.gz"
    output:
        temp("results/msmc2/masks/{mask}/{variant}_vs_{backbone}/{chrom}.bed.gz")
    conda: "../envs/bcftools.yaml"
    shell:
        """
        mkdir -p results/msmc2/masks/{wildcards.mask}/{wildcards.variant}_vs_{wildcards.backbone}
        zcat {input} | awk -v c={wildcards.chrom} '$1==c' | bgzip -c > {output}
        """


rule msmc2_generate:
    group: "msmc2_subset"
    input:
        vcf="results/msmc2/vcf/{variant}_vs_{backbone}/{chrom}.vcf.gz",
        mask="results/msmc2/masks/{mask}/{variant}_vs_{backbone}/{chrom}.bed.gz"
    output:
        "results/msmc2/{mask}/{variant}_vs_{backbone}/{chrom}.multihetsep.txt"
    conda: "../envs/msmc2.yaml"
    params:
        script=config["msmc2_generate_multihetsep"]
    shell:
        """
        mkdir -p results/msmc2/{wildcards.mask}/{wildcards.variant}_vs_{wildcards.backbone}
        python {params.script} --chr {wildcards.chrom} --mask {input.mask} {input.vcf} > {output}
        """


def msmc2_inputs(wildcards):
    """Return per-chromosome multihetsep files listed in the contig checkpoint."""
    contigs = checkpoints.msmc2_contigs.get(backbone=wildcards.backbone).output[0]
    with open(contigs) as f:
        chroms = [line.strip() for line in f if line.strip()]
    return expand(
        "results/msmc2/{mask}/{variant}_vs_{backbone}/{chrom}.multihetsep.txt",
        mask=wildcards.mask,
        variant=wildcards.variant,
        backbone=wildcards.backbone,
        chrom=chroms,
    )


rule msmc2_run:
    input:
        msmc2_inputs
    output:
        "results/msmc2/{mask}/{pset}/{variant}_vs_{backbone}/msmc2.final.txt"
    params:
        binary=config["msmc2_binary"],
        p=lambda wildcards: config["msmc2_psets"][wildcards.pset],
        prefix=lambda wildcards: (
            f"results/msmc2/{wildcards.mask}/{wildcards.pset}/"
            f"{wildcards.variant}_vs_{wildcards.backbone}/msmc2")
    shell:
        """
        mkdir -p results/msmc2/{wildcards.mask}/{wildcards.pset}/{wildcards.variant}_vs_{wildcards.backbone}
        inputs=""
        for f in {input}; do
            if [ -s "$f" ]; then inputs="$inputs $f"; fi
        done
        {params.binary} -I 0-1 -t {threads} -p {params.p} -o {params.prefix} $inputs
        """


rule msmc2_bootstrap:
    input:
        msmc2_inputs
    output:
        "results/msmc2/bootstrap/{mask}/{pset}/{variant}_vs_{backbone}/msmc2.bootstrap.txt"
    params:
        binary=config["msmc2_binary"],
        bootstrap=config["msmc2_bootstrap"],
        reps=config["msmc2_bootstrap_reps"],
        p=lambda wildcards: config["msmc2_psets"][wildcards.pset],
        prefix=lambda wildcards: (
            f"results/msmc2/bootstrap/{wildcards.mask}/{wildcards.pset}/"
            f"{wildcards.variant}_vs_{wildcards.backbone}/reps")
    shell:
        """
        mkdir -p results/msmc2/bootstrap/{wildcards.mask}/{wildcards.pset}/{wildcards.variant}_vs_{wildcards.backbone}
        inputs=""
        for f in {input}; do
            if [ -s "$f" ]; then inputs="$inputs $f"; fi
        done
        python {params.bootstrap} -n {params.reps} {params.prefix} $inputs
        : > {output}
        for d in {params.prefix}_*/; do
            rep=$(basename "$d")
            {params.binary} -I 0-1 -t {threads} -p {params.p} -o "$d/msmc2" "$d"/*multihetsep*.txt
            awk -v r="$rep" 'NR>1 {{print r"\\t"$0}}' "$d/msmc2.final.txt" >> {output}
        done
        """
