configfile: "workflow/config/model_config.yaml"

import os

# ------------------------------------------------------------------------------
# GATK4 Model Builder Workflow
# ------------------------------------------------------------------------------

def load_samples(file_path):
    if not os.path.exists(file_path):
        return []
    with open(file_path, 'r') as f:
        return [line.strip() for line in f if line.strip()]

MODEL_SAMPLES = load_samples(config.get("model_sample_list", "workflow/config/model_samples.txt"))

rule all:
    input:
        "results/gatk/model/model_built.done"

# ------------------------------------------------------------------------------
# Preprocessing (Identical logic to main workflow)
# ------------------------------------------------------------------------------

rule preprocess_intervals:
    input:
        ref = config["reference_fasta"],
        targets = config["targets_bed"],
        blacklist = config["blacklist_bed"]
    output:
        interval_list = "results/gatk/intervals/preprocessed.interval_list"
    log:
        "logs/gatk/model/preprocess_intervals.log"
    singularity:
        config["gatk_container"]
    resources:
        mem_mb = 4000
    shell:
        """
        gatk PreprocessIntervals \
            -R {input.ref} \
            -L {input.targets} \
            -XL {input.blacklist} \
            --bin-length 0 \
            --interval-merging-rule OVERLAPPING_ONLY \
            -O {output.interval_list} \
            > {log} 2>&1
        """

rule annotate_intervals:
    input:
        intervals = "results/gatk/intervals/preprocessed.interval_list",
        ref = config["reference_fasta"]
    output:
        annotated_intervals = "results/gatk/intervals/annotated.tsv"
    log:
        "logs/gatk/model/annotate_intervals.log"
    singularity:
        config["gatk_container"]
    resources:
        mem_mb = 4000
    shell:
        """
        gatk AnnotateIntervals \
            -R {input.ref} \
            -L {input.intervals} \
            --interval-merging-rule OVERLAPPING_ONLY \
            -O {output.annotated_intervals} \
            > {log} 2>&1
        """

rule collect_read_counts:
    input:
        cram = lambda wildcards: config["cram_path_pattern"].format(sample=wildcards.sample),
        cram_index = lambda wildcards: config["cram_path_pattern"].format(sample=wildcards.sample) + ".crai",
        intervals = "results/gatk/intervals/preprocessed.interval_list",
        ref = config["reference_fasta"]
    output:
        counts = "results/gatk/counts/{sample}.hdf5"
    log:
        "logs/gatk/model/collect_read_counts/{sample}.log"
    singularity:
        config["gatk_container"]
    resources:
        mem_mb = 8000,
        time = "04:00:00"
    shell:
        """
        gatk CollectReadCounts \
            -I {input.cram} \
            -L {input.intervals} \
            --interval-merging-rule OVERLAPPING_ONLY \
            -R {input.ref} \
            --format HDF5 \
            -O {output.counts} \
            > {log} 2>&1
        """

# ------------------------------------------------------------------------------
# Model Building
# ------------------------------------------------------------------------------

rule cnv_cohort_model:
    input:
        counts = expand("results/gatk/counts/{sample}.hdf5", sample=MODEL_SAMPLES),
        annotated_intervals = "results/gatk/intervals/annotated.tsv"
    output:
        model_dir = directory("results/gatk/model"),
        done_marker = touch("results/gatk/model/model_built.done")
    log:
        "logs/gatk/model/cnv_cohort_model.log"
    singularity:
        config["gatk_container"]
    resources:
        mem_mb = 16000,
        time = "12:00:00"
    params:
        inputs = lambda wildcards, input: " -I ".join(input.counts),
        prefix = "cnv_cohort"
    shell:
        """
        gatk GermlineCNVCaller \
            --run-mode COHORT \
            -L {input.annotated_intervals} \
            -I {params.inputs} \
            --output-dir {output.model_dir} \
            --output-prefix {params.prefix} \
            > {log} 2>&1
        """
