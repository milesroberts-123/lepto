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
        # NOTE: no -threads. It is not in mummer's option list and some 4.0.x
        # builds reject it outright ("illegal option"); mummer is single-threaded.
        mummer -maxmatch -l {params.k} -b -n -c {input.trans} {input.target} > {output}
        """

rule vigs_stretches:
    # Clean stretches of the target: k-mer starts not covered by any match to a
    # transcript outside the target's own gene, collapsed into runs. 1-based
    # inclusive coordinates, ready for `seqkit subseq -r`.
    input:
        tsv="results/vigs/mummer_{k}_{target}.tsv",
    output:
        tsv="results/vigs/stretches_{k}_{target}.tsv",
    conda: "../envs/r_base.yaml",
    params:
        k=config["vigs_k"],
        min_len=config["vigs_min_stretch_len"],
        exclude=",".join(config.get("vigs_exclude_off_targets", [])),
    script:
        "../scripts/vigs_stretches.R"


rule vigs_extract:
    # One job per target: cut every clean stretch out of the target CDS.
    # -R appends the coordinates to the record ID; the manifest supplies them.
    input:
        stretches="results/vigs/stretches_{k}_{target}.tsv",
        target="results/vigs/target_{target}.fasta",
    output:
        directory("results/vigs/extracted_{k}_{target}"),
    conda: "../envs/vigs.yaml",
    shell:
        """
        mkdir -p {output}
        tail -n +2 {input.stretches} | while IFS=$'\t' read -r t s e len n; do
            [ -z "$t" ] && continue
            seqkit subseq -R -r "${{s}}:${{e}}" {input.target} > {output}/${{t}}_${{s}}_${{e}}.fasta
        done
        """


rule vigs_verify:
    # One mummer call per target with all of its windows as query files: the
    # suffix tree over the transcriptome takes ~100 s to build, so batching
    # pays that once instead of once per window. Empty window sets are allowed
    # (header-only manifest) and simply produce an empty table.
    input:
        windows="results/vigs/extracted_{k}_{target}",
        trans=config["vigs_transcriptome_fasta"],
    output:
        "results/vigs/mummer_stretches_{k}_{target}.tsv",
    conda: "../envs/vigs.yaml",
    params:
        k=config["vigs_k"],
    shell:
        """
        shopt -s nullglob
        files=({input.windows}/*.fasta)
        if [ ${{#files[@]}} -eq 0 ]; then
            echo "no clean stretches for {wildcards.target}: nothing to verify" >&2
            : > {output}
        else
            mummer -maxmatch -l {params.k} -b -n -c {input.trans} "${{files[@]}}" > {output}
        fi
        """


rule vigs_stats:
    input:
        windows="results/vigs/extracted_{k}_{target}",
    output:
        "results/vigs/stats_{k}_{target}.txt",
    conda: "../envs/vigs.yaml",
    shell:
        """
        shopt -s nullglob
        files=({input.windows}/*.fasta)
        if [ ${{#files[@]}} -eq 0 ]; then : > {output}
        else seqkit stats --all "${{files[@]}}" > {output}
        fi
        """



rule vigs_structure:
    # Folding of each candidate window (single strand, as RNAfold sees it).
    # mfe_per_nt is the length-normalised stability: very negative values mean a
    # tightly folded insert that may resist Dicer processing. This is a
    # comparative filter across windows, not a pass/fail threshold.
    input:
        windows="results/vigs/extracted_{k}_{target}",
    output:
        tsv="results/vigs/structure_{k}_{target}.tsv",
    conda: "../envs/viennarna.yaml",
    shell:
        """
        printf 'window\tlen\tmfe\tmfe_per_nt\tens_free_energy\tens_diversity\tmfe_freq\n' > {output}
        for f in {input.windows}/*.fasta; do
            [ -e "$f" ] || continue
            RNAfold -p --noPS < "$f" > "${{f}}.fold" 2>/dev/null
            awk -v w="$(basename "$f" .fasta)" '
                /^>/ {{ next }}
                /^[ACGTUacgtu]+$/ {{ len += length($0); next }}
                /\( *-?[0-9.]+ *\)$/ {{ s = $0; sub(/.*\( */, "", s); sub(/ *\).*/, "", s); mfe = s; next }}
                /\[ *-?[0-9.]+ *\]$/ {{ s = $0; sub(/.*\[ */, "", s); sub(/ *\].*/, "", s); ens = s; next }}
                /frequency of mfe structure/ {{
                    s = $0
                    sub(/.*ensemble /, "", s)
                    split(s, a, ";")
                    freq = a[1] + 0
                    sub(/.*diversity /, "", a[2])
                    div = a[2] + 0
                    next
                }}
                END {{
                    if (len == 0) next
                    printf "%s\t%d\t%.2f\t%.4f\t%.2f\t%.2f\t%.3f\n", w, len, mfe, mfe/len, ens, div, freq
                }}' "${{f}}.fold" >> {output}
            rm -f "${{f}}.fold"
        done
        """


rule vigs_homopolymer:
    # Runs of >= 5 identical bases in each window. seqkit locate is
    # case-sensitive, hence -i: BRAKER CDS carries soft-masked lowercase.
    # The surrounding double quotes are required: seqkit parses -p as CSV and
    # would split the pattern on the comma inside {5,} without them.
    input:
        windows="results/vigs/extracted_{k}_{target}",
    output:
        "results/vigs/homopolymer_{k}_{target}.tsv",
    conda: "../envs/vigs.yaml",
    shell:
        """
        shopt -s nullglob
        files=({input.windows}/*.fasta)
        if [ ${{#files[@]}} -eq 0 ]; then : > {output}
        else seqkit locate -i -r -p '"A{{5,}}|C{{5,}}|G{{5,}}|T{{5,}}"' "${{files[@]}}" > {output}
        fi
        """
