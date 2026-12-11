# VIGS target design: map the targets' k-mers back to the whole
# transcriptome (config["vigs_transcriptome_fasta"], guidelines doc:
# reject any target containing a >=19-21 nt contiguous match with a
# non-target transcript, either orientation). Three rules: isolate the
# chosen target records, count their distinct k-mers with KMC, then
# map those k-mers back with bwa mem and stop at the coordinate-sorted,
# indexed BAM. Downstream analysis (which k-mers only hit the chosen
# targets, stretch assembly) happens outside the workflow.


# The target list drives both the filename label and the rule parameters.
# Build the label from the list elements, not str(list): str(["a"]) gives
# "['a']", which never matches the names expand() produces in vigs_all.
vigs_targets = config["VIGS_TARGET_TRANSCRIPTS"]
vigs_label = "_".join(str(t) for t in vigs_targets)


rule vigs_target:
    # Isolate the chosen target records by exact record ID (seqkit grep
    # matches whole IDs, not substrings). Fails loudly if the target
    # list is empty, has duplicates, or contains IDs absent from the
    # transcriptome fasta.
    input:
        config["vigs_transcriptome_fasta"]
    output:
        target=ensure("results/vigs/target_{target}.fasta", non_empty=True)
    log:
        "logs/vigs/target_{target}.log"
    conda: "../envs/vigs.yaml"
    shell:
        """
        mkdir -p results/vigs logs/vigs
        seqkit grep -n -p "{wildcards.target}" {input} > {output.target} 2> {log}
        """

rule vigs_mummer:
    # Maximal exact matches between the target transcript and the whole
    # transcriptome. One row per shared stretch instead of one row per
    # (k-mer, hit), which is both far smaller and strictly more informative:
    # the VIGS criterion (a >= vigs_k contiguous match with a non-target
    # transcript) is exactly a maximal match of length >= vigs_k. The
    # per-stretch bookkeeping lives in the notebook, which reads this tsv.
    input:
        trans=config["vigs_transcriptome_fasta"],
        target="results/vigs/target_{target}.fasta"
    output:
        "results/vigs/mummer_" + str(config["vigs_k"]) + "_{target}.tsv"
    conda: "../envs/vigs.yaml"
    params:
        k=config["vigs_k"]
    shell:
        """
        # -maxmatch: every maximal match, not just unique ones (-mum would
        #     hide the repeats that disqualify a target)
        # -b: both strands  -n: ACGT only (ignore N in soft-masked CDS)
        # -c: report reverse-strand hits with forward-reference query coords
        mummer -maxmatch -l {params.k} -b -n -c -threads {threads} {input.trans} {input.target} > {output}
        """
