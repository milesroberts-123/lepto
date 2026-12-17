# Graph-genome construction and diversity analysis: build a pangenome
# graph from two haplotypes, map pool-seq reads with vg giraffe, and
# compute diversity/Fst with grenedalf over degenerate-site masks.


grenedalf_depth_bin = config["grenedalf_depth_bin"]


def count_vcf_contigs(vcfgz):
    """Return the number of contigs in a tabix-indexed VCF."""
    import subprocess
    result = subprocess.run(["tabix", "-l", vcfgz], capture_output=True, text=True)
    return len(result.stdout.strip().split("\n"))


rule add_prefix:
    input:
        lambda wildcards: config["bwa_refs"][wildcards.reference]
    output:
        "results/vg/{reference}_prefixed.fasta"
    conda: "../envs/featurecounts.yaml"
    shell:
        """
        seqkit replace -p '^' -r '{wildcards.reference}_' {input} > {output}
        """

rule create_sequence_dict:
    input:
        "results/vg/{backbone}_prefixed.fasta"
    output:
        "results/vg/{backbone}_prefixed.dict"
    conda: "../envs/bcftools.yaml"
    shell:
        "samtools dict {input} > {output}"


rule minimap2_asm_paf:
    input:
        backbone="results/vg/{backbone}_prefixed.fasta",
        variant="results/vg/{variant}_prefixed.fasta"
    output:
        "results/vg/{variant}_vs_{backbone}.paf"
    conda: "../envs/minimap2.yaml"
    shell:
        "minimap2 -t {threads} -c --eqx -x asm10 -f 0.02 --cs {input.backbone} {input.variant} > {output}"


rule paftools_call_vcf:
    input:
        paf="results/vg/{variant}_vs_{backbone}.paf",
        backbone="results/vg/{backbone}_prefixed.fasta"
    output:
        "results/vg/{variant}_vs_{backbone}.vcf"
    conda: "../envs/minimap2.yaml"
    params:
        L=config["paftools_call_L"],
        q=config["paftools_call_q"]
    shell:
        "sort -k6,6 -k8,8n {input.paf} | paftools.js call -f {input.backbone} -L {params.L} -q {params.q} -s {wildcards.variant} - > {output}"


rule bgzip_tabix_vcf:
    input:
        "results/vg/{variant}_vs_{backbone}.vcf"
    output:
        vcfgz="results/vg/{variant}_vs_{backbone}.vcf.gz",
        tbi="results/vg/{variant}_vs_{backbone}.vcf.gz.tbi"
    conda: "../envs/bcftools.yaml"
    shell:
        "bgzip -c {input} > {output.vcfgz} && tabix -p vcf {output.vcfgz}"


rule vg_autoindex:
    input:
        backbone="results/vg/{backbone}_prefixed.fasta",
        vcfgz="results/vg/{variant}_vs_{backbone}.vcf.gz",
        tbi="results/vg/{variant}_vs_{backbone}.vcf.gz.tbi"
    output:
        gbz="results/vg/{variant}_{backbone}_giraffe.giraffe.gbz",
        min="results/vg/{variant}_{backbone}_giraffe.shortread.withzip.min",
        dist="results/vg/{variant}_{backbone}_giraffe.dist",
        zip="results/vg/{variant}_{backbone}_giraffe.shortread.zipcodes"
    threads: lambda wildcards, input: count_vcf_contigs(input.vcfgz)
    conda: "../envs/vg.yaml"
    params:
        prefix=lambda wildcards: f"results/vg/{wildcards.variant}_{wildcards.backbone}_giraffe"
    shell:
        """
        # Split VCF by contig and use local scratch for temp files to speed up indexing.
        # Passing one VCF per contig lets vg autoindex parallelize across contigs,
        # and --tmp-dir on local storage avoids network filesystem overhead.
        LOCAL_TMP=/tmp/$USER/vgtmp
        mkdir -p "$LOCAL_TMP/vcf_split"
        trap "rm -rf $LOCAL_TMP" EXIT

        tabix -l {input.vcfgz} | while read contig; do
            tabix -h {input.vcfgz} "$contig" | bgzip > "$LOCAL_TMP/vcf_split/$contig.vcf.gz"
            tabix -p vcf "$LOCAL_TMP/vcf_split/$contig.vcf.gz"
        done

        vg autoindex --workflow sr-giraffe \
            -r {input.backbone} \
            $(for f in "$LOCAL_TMP/vcf_split"/*.vcf.gz; do echo -v "$f"; done) \
            -p {params.prefix} \
            -t {threads} \
            -M {resources.max_mem} \
            --tmp-dir "$LOCAL_TMP"

        # make indices read only so that vg giraffe isn't slow
        chmod 444 {params.prefix}.giraffe.gbz {params.prefix}.shortread.withzip.min {params.prefix}.dist {params.prefix}.shortread.zipcodes
        """


rule vg_giraffe:
    input:
        gbz="results/vg/{variant}_{backbone}_giraffe.giraffe.gbz",
        min="results/vg/{variant}_{backbone}_giraffe.shortread.withzip.min",
        dist="results/vg/{variant}_{backbone}_giraffe.dist",
        zip="results/vg/{variant}_{backbone}_giraffe.shortread.zipcodes",
        fastq="results/fastp/{ID}.fastq"
    output:
        temp("results/vg/{variant}_vs_{backbone}/{ID}/mapped.gam")
    conda: "../envs/vg.yaml"
    shell:
        "vg giraffe -Z {input.gbz} -m {input.min} -d {input.dist} -z {input.zip} -f {input.fastq} -b fast -t {threads} -p -o gam > {output}"


rule vg_surject:
    input:
        gam="results/vg/{variant}_vs_{backbone}/{ID}/mapped.gam",
        gbz="results/vg/{variant}_{backbone}_giraffe.giraffe.gbz"
    output:
        temp("results/vg/{variant}_vs_{backbone}/{ID}/mapped.bam")
    conda: "../envs/vg.yaml"
    shell:
        "vg surject -x {input.gbz} -b -t {threads} {input.gam} > {output}"


rule samtools_sort_vg:
    input:
        "results/vg/{variant}_vs_{backbone}/{ID}/mapped.bam"
    output:
        bam=temp("results/vg/{variant}_vs_{backbone}/{ID}/mapped.sorted.bam"),
    conda: "../envs/bcftools.yaml"
    shell:
        "samtools sort -m 2G -@ {threads} -o {output.bam} {input}"

rule samtools_index_vg:
    input:
        "results/vg/{variant}_vs_{backbone}/{ID}/mapped.sorted.bam"
    output:
        bai=temp("results/vg/{variant}_vs_{backbone}/{ID}/mapped.sorted.bam.bai")
    conda: "../envs/bcftools.yaml"
    shell:
        "samtools index {input}"

rule picard_reorder_sam:
    input:
        bam="results/vg/{variant}_vs_{backbone}/{ID}/mapped.sorted.bam",
        bai="results/vg/{variant}_vs_{backbone}/{ID}/mapped.sorted.bam.bai",
        dict="results/vg/{backbone}_prefixed.dict"
    output:
        "results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam"
    conda: "../envs/picard.yaml"
    shell:
        "picard ReorderSam INPUT={input.bam} OUTPUT={output} SEQUENCE_DICTIONARY={input.dict} ALLOW_CONTIG_LENGTH_DISCORDANCE=false ALLOW_INCOMPLETE_DICT_CONCORDANCE=false"


rule samtools_index_reordered:
    input:
        "results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam"
    output:
        "results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai"
    conda: "../envs/bcftools.yaml"
    shell:
        "samtools index {input}"

rule samtools_idxstats:
    input:
        bam="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam",
        bai="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai"
    output:
        "results/vg/{variant}_vs_{backbone}/{ID}/idxstats.txt"
    conda: "../envs/bcftools.yaml"
    shell:
        "samtools idxstats {input.bam} > {output}"

rule samtools_mpileup:
    input:
        bam="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam",
        bai="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai",
        ref="results/vg/{backbone}_prefixed.fasta"
    output:
        "results/vg/{variant}_vs_{backbone}/{ID}/{ID}.mpileup"
    conda: "../envs/bcftools.yaml"
    params:
        Q=config["samtools_mpileup_Q"],
        q=config["samtools_mpileup_q"]
    shell:
        "samtools mpileup -r hap1_scaffold_25 -f {input.ref} -Q {params.Q} -q {params.q} {input.bam} > {output}"

rule grenedalf_diversity_interval:
    input:
        bam="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam",
        bai="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai",
        bed="results/degenotate/{backbone}/degeneracy-{site}-sites.bed",
        dict="results/vg/{backbone}_prefixed.dict",
        pool_sizes="pool_sizes.csv"
    output:
        div="results/vg/{variant}_vs_{backbone}/{ID}/diversity/{site}/grenedalf_results_interval_w{wlen}_s{sstep}_diversity.csv",
    conda: "../envs/grenedalf.yaml"
    params:
        filter_sample_min_read_depth=config["grenedalf_filter_sample_min_read_depth"],
        window_average_policy=config["grenedalf_window_average_policy"],
        filter_sample_min_count=config["grenedalf_filter_sample_min_count"],
        filter_total_snp_min_count=config["grenedalf_filter_total_snp_min_count"],
        min_map_qual=config["grenedalf_min_map_qual"],
        min_base_qual=config["grenedalf_min_base_qual"],
        subsample_max_read_depth=config["grenedalf_subsample_max_read_depth"]
    shell:
        """
        grenedalf diversity --window-type interval \\
            --window-interval-width {wildcards.wlen} \\
            --window-interval-stride {wildcards.sstep} \\
            --pool-sizes {input.pool_sizes} \\
            --filter-sample-min-read-depth {params.filter_sample_min_read_depth} \\
            --filter-sample-min-count {params.filter_sample_min_count} \\
            --filter-total-snp-min-count {params.filter_total_snp_min_count} \\
            --subsample-max-read-depth {params.subsample_max_read_depth} \\
            --window-average-policy {params.window_average_policy} \\
            --filter-region-bed {input.bed} \\
            --reference-genome-dict {input.dict} \\
            --out-dir $(dirname {output.div}) \\
            --file-prefix grenedalf_results_interval_w{wildcards.wlen}_s{wildcards.sstep}_ \\
            --sam-min-map-qual {params.min_map_qual} \\
            --sam-min-base-qual {params.min_base_qual} \\
            --allow-file-overwriting \\
            --threads {threads} \\
            --sam-path {input.bam}
        """

rule gene_intervals_bed:
    # One BED interval per expressed gene: the .t1 mRNA feature from the
    # prefixed expressed GFF3 (the GFF has no gene rows; mRNA Parent is the
    # gene). BED is 0-based half-open; column 4 carries the gene name with
    # the .t1 suffix stripped, matching the t1 representative convention
    # used by OrthoFinder/MCScanX/MK.
    input:
        gff="results/featurecounts/{backbone}_expressed_prefixed.gff3"
    output:
        "results/featurecounts/{backbone}_expressed_t1_gene_intervals.bed"
    shell:
        """
        awk -F'\\t' -v OFS='\\t' '
            $1 !~ /^#/ && $3 == "mRNA" {{
                match($9, /ID=([^;]+)/, id)
                if (id[1] ~ /\\.t1$/) {{
                    g = id[1]; sub(/\\.t1$/, "", g)
                    print $1, $4 - 1, $5, g
                }}
            }}' {input.gff} | sort -k1,1 -k2,2n > {output}
        """


rule grenedalf_diversity_genes:
    # Per-gene theta_pi over the same degenerate-site filters and numerical
    # filters as grenedalf_diversity_interval, using gene intervals
    # (--window-type regions) instead of fixed windows. grenedalf reports
    # chrom,start,end (1-based inclusive) and ignores the BED name column;
    # join back to the BED on chrom, start = bed_start + 1, end to attach
    # the gene name.
    input:
        bam="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam",
        bai="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai",
        bed="results/degenotate/{backbone}/degeneracy-{site}-sites.bed",
        genes="results/featurecounts/{backbone}_expressed_t1_gene_intervals.bed",
        dict="results/vg/{backbone}_prefixed.dict",
        pool_sizes="pool_sizes.csv"
    output:
        div="results/vg/{variant}_vs_{backbone}/{ID}/diversity/{site}/grenedalf_results_genes_diversity.csv",
    conda: "../envs/grenedalf.yaml"
    params:
        filter_sample_min_read_depth=config["grenedalf_filter_sample_min_read_depth"],
        window_average_policy=config["grenedalf_window_average_policy"],
        filter_sample_min_count=config["grenedalf_filter_sample_min_count"],
        filter_total_snp_min_count=config["grenedalf_filter_total_snp_min_count"],
        min_map_qual=config["grenedalf_min_map_qual"],
        min_base_qual=config["grenedalf_min_base_qual"],
        subsample_max_read_depth=config["grenedalf_subsample_max_read_depth"]
    shell:
        """
        grenedalf diversity --window-type regions \\
            --window-region-bed {input.genes} \\
            --pool-sizes {input.pool_sizes} \\
            --filter-sample-min-read-depth {params.filter_sample_min_read_depth} \\
            --filter-sample-min-count {params.filter_sample_min_count} \\
            --filter-total-snp-min-count {params.filter_total_snp_min_count} \\
            --subsample-max-read-depth {params.subsample_max_read_depth} \\
            --window-average-policy {params.window_average_policy} \\
            --filter-region-bed {input.bed} \\
            --reference-genome-dict {input.dict} \\
            --out-dir $(dirname {output.div}) \\
            --file-prefix grenedalf_results_genes_ \\
            --sam-min-map-qual {params.min_map_qual} \\
            --sam-min-base-qual {params.min_base_qual} \\
            --allow-file-overwriting \\
            --threads {threads} \\
            --sam-path {input.bam}
        """

rule grenedalf_diversity_interval_pooled:
    # Several pools merged into one sample (grenedalf
    # --sample-group-merge-table): base counts are summed per position,
    input:
        bam=lambda wc: expand(
            "results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam",
            variant=wc.variant,
            backbone=wc.backbone,
            ID=pooled_ids),
        bai=lambda wc: expand(
            "results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai",
            variant=wc.variant,
            backbone=wc.backbone,
            ID=pooled_ids),
        bed="results/degenotate/{backbone}/degeneracy-{site}-sites.bed",
        dict="results/vg/{backbone}_prefixed.dict",
        pool_sizes="pool_sizes.csv"
    output:
        div="results/vg/{variant}_vs_{backbone}/diversity_pooled/{pool}/{site}/grenedalf_results_pooled_w{wlen}_s{sstep}_diversity.csv",
    conda: "../envs/grenedalf.yaml"
    params:
        members_str=",".join(pooled_ids),
        multi_file_locus_set=config["grenedalf_pooled_multi_file_locus_set"],
        filter_sample_min_read_depth=config["grenedalf_filter_sample_min_read_depth"]*8,
        window_average_policy=config["grenedalf_window_average_policy"],
        filter_sample_min_count=config["grenedalf_filter_sample_min_count"],
        filter_total_snp_min_count=config["grenedalf_filter_total_snp_min_count"],
        min_map_qual=config["grenedalf_min_map_qual"],
        min_base_qual=config["grenedalf_min_base_qual"],
    shell:
        """
        # merge table: member sample names -> merged sample tag
        printf '%s,{wildcards.pool}\\n' $(echo {params.members_str} | tr ',' ' ') \\
            > results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}/{wildcards.pool}_merge_table.csv
        # pool sizes: recompute as the sum of the member pools
        awk -F, -v tag={wildcards.pool} -v members={params.members_str} 'BEGIN {{n = split(members, m, ","); for (i = 1; i <= n; i++) want[m[i]] = 1}} want[$1] {{s += $2}} END {{print tag "," s}}' \\
            {input.pool_sizes} \\
            > results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}/{wildcards.pool}_pool_sizes.csv
        grenedalf diversity --window-type interval \\
            --window-interval-width {wildcards.wlen} \\
            --window-interval-stride {wildcards.sstep} \\
            --pool-sizes results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}/{wildcards.pool}_pool_sizes.csv \\
            --sample-group-merge-table results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}/{wildcards.pool}_merge_table.csv \\
            --multi-file-locus-set {params.multi_file_locus_set} \\
            --filter-sample-min-read-depth {params.filter_sample_min_read_depth} \\
            --filter-sample-min-count {params.filter_sample_min_count} \\
            --filter-total-snp-min-count {params.filter_total_snp_min_count} \\
            --window-average-policy {params.window_average_policy} \\
            --filter-region-bed {input.bed} \\
            --reference-genome-dict {input.dict} \\
            --out-dir $(dirname {output.div}) \\
            --file-prefix grenedalf_results_{wildcards.pool}_w{wildcards.wlen}_s{wildcards.sstep}_ \\
            --sam-min-map-qual {params.min_map_qual} \\
            --sam-min-base-qual {params.min_base_qual} \\
            --allow-file-overwriting \\
            --threads {threads} \\
            --sam-path {input.bam}
        """

rule grenedalf_diversity_genes_pooled:
    # Pooled-pink gene-window diversity: same merged-sample setup as
    # grenedalf_diversity_interval_pooled, with --window-type regions over
    # the .t1 gene intervals. Helper files use gene-specific names so this
    # rule and the interval-pooled rule cannot race writing the same merge
    # table / pool-size files when run in parallel.
    input:
        bam=lambda wc: expand(
            "results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam",
            variant=wc.variant,
            backbone=wc.backbone,
            ID=pooled_ids),
        bai=lambda wc: expand(
            "results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai",
            variant=wc.variant,
            backbone=wc.backbone,
            ID=pooled_ids),
        bed="results/degenotate/{backbone}/degeneracy-{site}-sites.bed",
        genes="results/featurecounts/{backbone}_expressed_t1_gene_intervals.bed",
        dict="results/vg/{backbone}_prefixed.dict",
        pool_sizes="pool_sizes.csv"
    output:
        div="results/vg/{variant}_vs_{backbone}/diversity_pooled/{pool}/{site}/grenedalf_results_genes_pooled_diversity.csv",
    conda: "../envs/grenedalf.yaml"
    params:
        members_str=",".join(pooled_ids),
        multi_file_locus_set=config["grenedalf_pooled_multi_file_locus_set"],
        filter_sample_min_read_depth=config["grenedalf_filter_sample_min_read_depth"]*8,
        window_average_policy=config["grenedalf_window_average_policy"],
        filter_sample_min_count=config["grenedalf_filter_sample_min_count"],
        filter_total_snp_min_count=config["grenedalf_filter_total_snp_min_count"],
        min_map_qual=config["grenedalf_min_map_qual"],
        min_base_qual=config["grenedalf_min_base_qual"],
    shell:
        """
        mkdir -p results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}
        # merge table: member sample names -> merged sample tag
        printf '%s,{wildcards.pool}\\n' $(echo {params.members_str} | tr ',' ' ') \\
            > results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}/{wildcards.pool}_genes_merge_table.csv
        # pool sizes: recompute as the sum of the member pools
        awk -F, -v tag={wildcards.pool} -v members={params.members_str} 'BEGIN {{n = split(members, m, ","); for (i = 1; i <= n; i++) want[m[i]] = 1}} want[$1] {{s += $2}} END {{print tag "," s}}' \\
            {input.pool_sizes} \\
            > results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}/{wildcards.pool}_genes_pool_sizes.csv
        grenedalf diversity --window-type regions \\
            --window-region-bed {input.genes} \\
            --pool-sizes results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}/{wildcards.pool}_genes_pool_sizes.csv \\
            --sample-group-merge-table results/vg/{wildcards.variant}_vs_{wildcards.backbone}/diversity_pooled/{wildcards.pool}/{wildcards.pool}_genes_merge_table.csv \\
            --multi-file-locus-set {params.multi_file_locus_set} \\
            --filter-sample-min-read-depth {params.filter_sample_min_read_depth} \\
            --filter-sample-min-count {params.filter_sample_min_count} \\
            --filter-total-snp-min-count {params.filter_total_snp_min_count} \\
            --window-average-policy {params.window_average_policy} \\
            --filter-region-bed {input.bed} \\
            --reference-genome-dict {input.dict} \\
            --out-dir $(dirname {output.div}) \\
            --file-prefix grenedalf_results_genes_{wildcards.pool}_ \\
            --sam-min-map-qual {params.min_map_qual} \\
            --sam-min-base-qual {params.min_base_qual} \\
            --allow-file-overwriting \\
            --threads {threads} \\
            --sam-path {input.bam}
        """

rule grenedalf_diversity_genome:
    input:
        bam="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam",
        bai="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai",
        bed="results/degenotate/{backbone}/degeneracy-{site}-sites.bed",
        dict="results/vg/{backbone}_prefixed.dict",
        pool_sizes="pool_sizes.csv"
    output:
        div="results/vg/{variant}_vs_{backbone}/{ID}/diversity/{site}/grenedalf_results_genome_diversity.csv",
    conda: "../envs/grenedalf.yaml"
    params:
        window_width=config["grenedalf_window_width"],
        filter_sample_min_read_depth=config["grenedalf_filter_sample_min_read_depth"],
        window_average_policy=config["grenedalf_window_average_policy"],
        filter_sample_min_count=config["grenedalf_filter_sample_min_count"],
        filter_total_snp_min_count=config["grenedalf_filter_total_snp_min_count"],
        min_map_qual=config["grenedalf_min_map_qual"],
        min_base_qual=config["grenedalf_min_base_qual"]
    shell:
        """
        grenedalf diversity --window-type genome \\
            --pool-sizes {input.pool_sizes} \\
            --filter-sample-min-count {params.filter_sample_min_count} \\
            --filter-total-snp-min-count {params.filter_total_snp_min_count} \\
            --filter-sample-min-read-depth {params.filter_sample_min_read_depth} \\
            --window-average-policy {params.window_average_policy} \\
            --filter-region-bed {input.bed} \\
            --reference-genome-dict {input.dict} \\
            --out-dir $(dirname {output.div}) \\
            --file-prefix grenedalf_results_genome_ \\
            --sam-min-map-qual {params.min_map_qual} \\
            --sam-min-base-qual {params.min_base_qual} \\
            --allow-file-overwriting \\
            --threads {threads} \\
            --sam-path {input.bam}
        """


rule grenedalf_frequency:
    input:
        bam="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam",
        bai="results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai",
        bed="results/degenotate/{backbone}/degeneracy-cds-sites.bed",
        fasta="results/vg/{backbone}_prefixed.fasta"
    output:
        "results/vg/{variant}_vs_{backbone}/{ID}/grenedalf_results_frequency.csv",
    conda: "../envs/grenedalf.yaml"
    params:
        filter_sample_min_read_depth=config["grenedalf_filter_sample_min_read_depth"],
        filter_sample_min_count=config["grenedalf_filter_sample_min_count"],
        filter_total_snp_min_count=config["grenedalf_filter_total_snp_min_count"],
        min_map_qual=config["grenedalf_min_map_qual"],
        min_base_qual=config["grenedalf_min_base_qual"]
    shell:
        """
        grenedalf frequency \\
            --write-sample-counts \\
            --write-sample-read-depth \\
            --write-sample-alt-freq \\
            --write-invariants \\
            --filter-region-bed {input.bed} \\
            --reference-genome-fasta {input.fasta} \\
            --out-dir $(dirname {output.fst}) \\
            --file-prefix grenedalf_results_ \\
            --sam-min-map-qual {params.min_map_qual} \\
            --sam-min-base-qual {params.min_base_qual} \\
            --allow-file-overwriting \\
            --threads {threads} \\
            --sam-path {input.bam}
        """


rule grenedalf_depth_bins:
    # Per-bin read depth from the per-site frequency table, one file per
    # pool. One streaming pass over the genome-wide CSV (it has a row per
    # dictionary site because of --write-invariants), so window-level depth
    # never needs another pass: any window size that is a multiple of the bin
    # width is rebuilt from the bins. Depth is post-filter, i.e. the same
    # base/map-quality thresholds that produced theta_pi, which is what makes
    # it the right covariate for the CDS-density / diversity confound.
    # The bin width is baked into the filename (grenedalf naming lesson) and
    # deliberately NOT a wildcard: a global {bin} would collide with other
    # rules' naming.
    input:
        csv="results/vg/{variant}_vs_{backbone}/{ID}/grenedalf_results_frequency.csv"
    output:
        f"results/vg/{{variant}}_vs_{{backbone}}/{{ID}}/depth_bins_{grenedalf_depth_bin}bp.tsv"
    params:
        bin=grenedalf_depth_bin
    shell:
        """
        bash ./scripts/grenedalf_window_depth.sh {input.csv} {output} {params.bin}
        """


rule grenedalf_frequency_filter:
    input: "results/vg/{variant}_vs_{backbone}/{ID}/grenedalf_results_frequency.csv"
    output: "results/vg/{variant}_vs_{backbone}/{ID}/grenedalf_results_frequency_filtered.csv"
    shell: 
        """
        awk -F, '$1 == "hap1_scaffold_25" && $2 > 10960000 && $2 < 12050000 && $8 > 0.02 && $7 >= 10 && $6 > 1' {input} > {output}
        """ 


rule grenedalf_fst_interval:
    input:
        bam=expand("results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam", variant=[config["vg_ref_variant"]], backbone=[config["vg_ref_backbone"]], ID=sample_ids),
        bai=expand("results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai", variant=[config["vg_ref_variant"]], backbone=[config["vg_ref_backbone"]], ID=sample_ids),
        bed="results/degenotate/{backbone}/degeneracy-{site}-sites.bed",
        dict="results/vg/{backbone}_prefixed.dict",
        pool_sizes="pool_sizes.csv"
    output:
        fst="results/vg/{variant}_vs_{backbone}/fst/{site}/grenedalf_results_interval_w{wlen}_s{sstep}_fst.csv",
    conda: "../envs/grenedalf.yaml"
    params:
        filter_sample_min_read_depth=config["grenedalf_filter_sample_min_read_depth"],
        window_average_policy=config["grenedalf_window_average_policy"],
        filter_sample_min_count=config["grenedalf_filter_sample_min_count"],
        filter_total_snp_min_count=config["grenedalf_filter_total_snp_min_count"],
        min_map_qual=config["grenedalf_min_map_qual"],
        min_base_qual=config["grenedalf_min_base_qual"],
        method=config["grenedalf_fst_method"],
        subsample_max_read_depth=config["grenedalf_subsample_max_read_depth"]
    shell:
        """
        grenedalf fst --window-type interval \\
            --window-interval-width {wildcards.wlen} \\
            --window-interval-stride {wildcards.sstep} \\
            --pool-sizes {input.pool_sizes} \\
            --filter-region-bed {input.bed} \\
            --filter-sample-min-read-depth {params.filter_sample_min_read_depth} \\
            --filter-total-snp-min-count {params.filter_total_snp_min_count} \\
            --window-average-policy {params.window_average_policy} \\
            --reference-genome-dict {input.dict} \\
            --out-dir results/vg/{wildcards.variant}_vs_{wildcards.backbone}/fst/{wildcards.site}/ \\
            --file-prefix grenedalf_results_interval_w{wildcards.wlen}_s{wildcards.sstep}_ \\
            --sam-min-map-qual {params.min_map_qual} \\
            --sam-min-base-qual {params.min_base_qual} \\
            --method {params.method} \\
            --allow-file-overwriting \\
            --write-pi-tables \\
            --threads {threads} \\
            --sam-path {input.bam}
        """

rule grenedalf_fst_genome:
    input:
        bam=expand("results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam", variant=[config["vg_ref_variant"]], backbone=[config["vg_ref_backbone"]], ID=sample_ids),
        bai=expand("results/vg/{variant}_vs_{backbone}/{ID}/{ID}.bam.bai", variant=[config["vg_ref_variant"]], backbone=[config["vg_ref_backbone"]], ID=sample_ids),
        dict="results/vg/{backbone}_prefixed.dict",
        bed="results/degenotate/{backbone}/degeneracy-{site}-sites.bed",
        pool_sizes="pool_sizes.csv"
    output:
        fst="results/vg/{variant}_vs_{backbone}/fst/{site}/grenedalf_results_genome_fst.csv",
    conda: "../envs/grenedalf.yaml"
    params:
        filter_sample_min_read_depth=config["grenedalf_filter_sample_min_read_depth"],
        window_average_policy=config["grenedalf_window_average_policy"],
        filter_total_snp_min_count=config["grenedalf_filter_sample_min_count"],
        min_map_qual=config["grenedalf_min_map_qual"],
        min_base_qual=config["grenedalf_min_base_qual"],
        method=config["grenedalf_fst_method"]
    shell:
        """
        grenedalf fst --window-type genome \\
            --pool-sizes {input.pool_sizes} \\
            --filter-sample-min-read-depth {params.filter_sample_min_read_depth} \\
            --filter-total-snp-min-count {params.filter_total_snp_min_count} \\
            --window-average-policy {params.window_average_policy} \\
            --filter-region-bed {input.bed} \\
            --reference-genome-dict {input.dict} \\
            --out-dir results/vg/{wildcards.variant}_vs_{wildcards.backbone}/fst/{wildcards.site}/ \\
            --file-prefix grenedalf_results_genome_ \\
            --sam-min-map-qual {params.min_map_qual} \\
            --sam-min-base-qual {params.min_base_qual} \\
            --method {params.method} \\
            --allow-file-overwriting \\
            --write-pi-tables \\
            --threads {threads} \\
            --sam-path {input.bam}
        """

