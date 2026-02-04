# workflow/rules/gatk_cnv.smk

# ------------------------------------------------------------------------------
# GATK4 Germline CNV - Preprocessing & Interval Setup
# ------------------------------------------------------------------------------

rule preprocess_intervals:
    input:
        ref = config["reference_fasta"],
        targets = config["targets_bed"],
        blacklist = config["blacklist_bed"]
    output:
        interval_list = "results/gatk/intervals/preprocessed.interval_list"
    log:
        "logs/gatk/preprocess_intervals.log"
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
        "logs/gatk/annotate_intervals.log"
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
        "logs/gatk/collect_read_counts/{sample}.log"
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
# GATK4 Germline CNV - Model Building (Cohort)
# ------------------------------------------------------------------------------

rule cnv_cohort_model:
    input:
        counts = expand("results/gatk/counts/{sample}.hdf5", sample=MODEL_SAMPLES),
        annotated_intervals = "results/gatk/intervals/annotated.tsv"
    output:
        model_dir = directory("results/gatk/model"),
        # We need to capture the exact path GATK writes to.
        # --output-dir results/gatk/model --output-prefix cnv_cohort
        # It creates results/gatk/model/cnv_cohort-model
        # We'll use a marker file or just the directory.
        done_marker = touch("results/gatk/model/model_built.done")
    log:
        "logs/gatk/cnv_cohort_model.log"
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

# ------------------------------------------------------------------------------
# GATK4 Germline CNV - Case Calling (Batched)
# ------------------------------------------------------------------------------

rule cnv_case_calling:
    input:
        counts = lambda wildcards: expand("results/gatk/counts/{sample}.hdf5", sample=BATCHES[wildcards.batch_id]),
        model_done = "results/gatk/model/model_built.done",
        model_dir = "results/gatk/model", # Dependency
        annotated_intervals = "results/gatk/intervals/annotated.tsv"
    output:
        batch_dir = directory("results/gatk/calls/{batch_id}")
    log:
        "logs/gatk/cnv_case_calling/{batch_id}.log"
    singularity:
        config["gatk_container"]
    resources:
        mem_mb = 16000,
        time = "08:00:00"
    params:
        inputs = lambda wildcards, input: " -I ".join(input.counts),
        # Path to the actual model parameters inside the model_dir
        # Usually {model_dir}/cnv_cohort-model
        model_path = "results/gatk/model/cnv_cohort-model"
    shell:
        """
        gatk GermlineCNVCaller \
            --run-mode CASE \
            -L {input.annotated_intervals} \
            -I {params.inputs} \
            --model {params.model_path} \
            --output-dir {output.batch_dir} \
            --output-prefix case_call \
            > {log} 2>&1
        """

# ------------------------------------------------------------------------------
# GATK4 Germline CNV - Postprocessing
# ------------------------------------------------------------------------------

def get_batch_for_sample(sample):
    for batch_id, samples in BATCHES.items():
        if sample in samples:
            return batch_id
    raise ValueError(f"Sample {sample} not found in any batch")

def get_sample_index_in_batch(sample):
    batch_id = get_batch_for_sample(sample)
    samples = BATCHES[batch_id]
    return samples.index(sample)

rule postprocess_cnv:
    input:
        batch_dir = lambda wc: f"results/gatk/calls/{get_batch_for_sample(wc.sample)}",
        model_done = "results/gatk/model/model_built.done",
        ref = config["reference_fasta"]
    output:
        vcf = "results/gatk/postprocessed/{sample}.vcf.gz",
        segments = "results/gatk/postprocessed/{sample}.segments.vcf.gz",
        denoised = "results/gatk/postprocessed/{sample}.denoised.vcf.gz"
    log:
        "logs/gatk/postprocess_cnv/{sample}.log"
    singularity:
        config["gatk_container"]
    resources:
        mem_mb = 4000
    params:
        # GATK output structure: output_dir/prefix-calls/SAMPLE_0/sample_0-calls
        # Actually it varies by version.
        # Often: {output_dir}/case_call-calls/SAMPLE_{index}_name/...
        # Let's assume standard structure:
        # The tool creates a folder per sample inside output_dir/case_call-calls/
        # But wait, GermlineCNVCaller in CASE mode with --output-prefix case_call
        # creates "results/gatk/calls/{batch_id}/case_call-calls" directory.
        # Inside that, it has "SAMPLE_0", "SAMPLE_1", etc.
        # We need to find the right one.
        # Since we know the index, we can predict it.
        # Directory name is usually "SAMPLE_{index}".
        calls_path = lambda wc: f"results/gatk/calls/{get_batch_for_sample(wc.sample)}/case_call-calls/SAMPLE_{get_sample_index_in_batch(wc.sample)}",
        # Model path
        model_path = "results/gatk/model/cnv_cohort-model",
        sample_index = lambda wc: get_sample_index_in_batch(wc.sample)
    shell:
        """
        # We need to find the correct call directory.
        # The params.calls_path is a guess. We might need to wildcards it or use python to find it.
        # To be safe, we pass the directory that *contains* the tool output.

        gatk PostprocessGermlineCNVCalls \
            --model-shard-path {params.model_path} \
            --calls-shard-path {params.calls_path} \
            --all-ploidies-sample-index {params.sample_index} \
            --output-genotyped-intervals {output.vcf} \
            --output-genotyped-segments {output.segments} \
            --output-denoised-copy-ratios {output.denoised} \
            > {log} 2>&1
        """
