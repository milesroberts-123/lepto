# MSMC2 bootstrap: resample multihetsep chunks, run one msmc2 per replicate,
# and collect the replicates into a long table for confidence bands.
#
# Kept in its own rule file so edits here do not change the code hash of
# msmc2_run / msmc2_callable_mask in msmc2.smk and force a 40-minute rerun.

import os
import re


checkpoint msmc2_bootstrap_resample:
    input:
        msmc2_inputs
    output:
        directory("results/msmc2/bootstrap/{mask}/{pset}/{variant}_vs_{backbone}/reps")
    conda: "../envs/msmc2.yaml"
    params:
        bootstrap=config["msmc2_bootstrap"],
        reps=config["msmc2_bootstrap_reps"],
        prefix=lambda wildcards: (
            f"results/msmc2/bootstrap/{wildcards.mask}/{wildcards.pset}/"
            f"{wildcards.variant}_vs_{wildcards.backbone}/reps/rep")
    shell:
        """
        set -euo pipefail
        # no replicates requested is a configuration error, not an empty result
        if [ "{params.reps}" -lt 1 ]; then
            echo "msmc2_bootstrap_reps is {params.reps}; set it to >= 1 in config/config.yaml" >&2
            exit 1
        fi
        mkdir -p {output}
        inputs=""
        for f in {input}; do
            if [ -s "$f" ]; then inputs="$inputs $f"; fi
        done
        python {params.bootstrap} -n {params.reps} {params.prefix} $inputs
        """


def msmc2_bootstrap_reps(wildcards):
    """List the per-replicate msmc2 results written under the checkpoint.

    os.listdir rather than glob_wildcards: glob matches recursively into the
    replicate directories and yields paths instead of bare replicate numbers.
    """
    reps_dir = checkpoints.msmc2_bootstrap_resample.get(**wildcards).output[0]
    # the checkpoint output keeps the resampling job in the DAG even before the
    # replicate directories exist; without it a missing directory would make
    # this function raise at DAG-build time
    deps = [reps_dir]
    if os.path.isdir(reps_dir):
        reps = sorted(
            (m.group(1) for m in (re.fullmatch(r"rep_(\d+)", n)
                                  for n in os.listdir(reps_dir)) if m),
            key=int,
        )
        deps += expand(
            "results/msmc2/bootstrap/{mask}/{pset}/{variant}_vs_{backbone}"
            "/reps/rep_{rep}/msmc2.final.txt",
            mask=wildcards.mask,
            pset=wildcards.pset,
            variant=wildcards.variant,
            backbone=wildcards.backbone,
            rep=reps,
        )
    return deps


rule msmc2_bootstrap_rep:
    # one msmc2 run per resampled replicate; each replicate is its own job, so
    # Slurm schedules them independently instead of serialising inside one task
    input:
        "results/msmc2/bootstrap/{mask}/{pset}/{variant}_vs_{backbone}/reps/rep_{rep}/bootstrap_multihetsep.chr1.txt"
    output:
        "results/msmc2/bootstrap/{mask}/{pset}/{variant}_vs_{backbone}/reps/rep_{rep}/msmc2.final.txt"
    conda: "../envs/msmc2.yaml"
    params:
        binary=config["msmc2_binary"],
        p=lambda wildcards: config["msmc2_psets"][wildcards.pset],
        prefix=lambda wildcards: (
            f"results/msmc2/bootstrap/{wildcards.mask}/{wildcards.pset}/"
            f"{wildcards.variant}_vs_{wildcards.backbone}/reps/rep_{wildcards.rep}/msmc2")
    shell:
        """
        set -euo pipefail
        # a bootstrap chunk with no heterozygous site is written as an empty
        # file, and msmc2 aborts on an empty input; skip those, as msmc2_run does
        inputs=""
        for f in results/msmc2/bootstrap/{wildcards.mask}/{wildcards.pset}/{wildcards.variant}_vs_{wildcards.backbone}/reps/rep_{wildcards.rep}/bootstrap_multihetsep.chr*.txt; do
            if [ -s "$f" ]; then inputs="$inputs $f"; fi
        done
        if [ -z "$inputs" ]; then
            echo "no non-empty bootstrap multihetsep for replicate {wildcards.rep}" >&2
            exit 1
        fi
        {params.binary} -I 0-1 -t {threads} -p "{params.p}" -o {params.prefix} $inputs
        """


rule msmc2_bootstrap_collect:
    input:
        msmc2_bootstrap_reps
    output:
        "results/msmc2/bootstrap/{mask}/{pset}/{variant}_vs_{backbone}/msmc2.bootstrap.txt"
    conda: "../envs/bedtools.yaml"
    shell:
        """
        set -euo pipefail
        : > {output}.tmp
        for f in {input}; do
            rep=$(basename "$(dirname "$f")")
            awk -v r="$rep" 'NR>1 {{print r"\\t"$0}}' "$f" >> {output}.tmp
        done
        mv {output}.tmp {output}
        """
