# workflow/rules/cnvkit.smk

# ------------------------------------------------------------------------------
# CNVkit Workflow
# ------------------------------------------------------------------------------

rule cnvkit_prepare_targets:
    input:
        targets = config["targets_bed"],
        # blacklist = config["blacklist_bed"] # CNVkit uses access file usually
    output:
        targets_cnn = "results/cnvkit/ref/targets.cnn"
    log:
        "logs/cnvkit/prepare_targets.log"
    singularity:
        config["cnvkit_container"]
    shell:
        "cnvkit.py target {input.targets} --split -o {output.targets_cnn} > {log} 2>&1"

rule cnvkit_prepare_antitargets:
    input:
        targets_cnn = "results/cnvkit/ref/targets.cnn"
    output:
        antitargets_cnn = "results/cnvkit/ref/antitargets.cnn"
    log:
        "logs/cnvkit/prepare_antitargets.log"
    singularity:
        config["cnvkit_container"]
    shell:
        "cnvkit.py antitarget {input.targets_cnn} -o {output.antitargets_cnn} > {log} 2>&1"

rule cnvkit_coverage:
    input:
        cram = lambda wildcards: config["cram_path_pattern"].format(sample=wildcards.sample),
        cram_index = lambda wildcards: config["cram_path_pattern"].format(sample=wildcards.sample) + ".crai",
        targets_cnn = "results/cnvkit/ref/targets.cnn",
        antitargets_cnn = "results/cnvkit/ref/antitargets.cnn",
        ref = config["reference_fasta"]
    output:
        target_cov = "results/cnvkit/coverage/{sample}.targetcoverage.cnn",
        antitarget_cov = "results/cnvkit/coverage/{sample}.antitargetcoverage.cnn"
    log:
        "logs/cnvkit/coverage/{sample}.log"
    singularity:
        config["cnvkit_container"]
    resources:
        mem_mb = 8000,
        time = "02:00:00"
    shell:
        """
        cnvkit.py coverage {input.cram} {input.targets_cnn} -o {output.target_cov} > {log} 2>&1
        cnvkit.py coverage {input.cram} {input.antitargets_cnn} -o {output.antitarget_cov} >> {log} 2>&1
        """

rule cnvkit_reference:
    input:
        target_covs = expand("results/cnvkit/coverage/{sample}.targetcoverage.cnn", sample=MODEL_SAMPLES),
        antitarget_covs = expand("results/cnvkit/coverage/{sample}.antitargetcoverage.cnn", sample=MODEL_SAMPLES),
        ref = config["reference_fasta"]
    output:
        reference = "results/cnvkit/ref/reference.cnn"
    log:
        "logs/cnvkit/reference.log"
    singularity:
        config["cnvkit_container"]
    resources:
        mem_mb = 16000
    shell:
        """
        cnvkit.py reference \
            {input.target_covs} {input.antitarget_covs} \
            -f {input.ref} \
            -o {output.reference} \
            > {log} 2>&1
        """

rule cnvkit_process_sample:
    input:
        target_cov = "results/cnvkit/coverage/{sample}.targetcoverage.cnn",
        antitarget_cov = "results/cnvkit/coverage/{sample}.antitargetcoverage.cnn",
        reference = "results/cnvkit/ref/reference.cnn"
    output:
        cnr = "results/cnvkit/calls/{sample}.cnr",
        cns = "results/cnvkit/calls/{sample}.cns",
        call_cns = "results/cnvkit/calls/{sample}.call.cns",
        vcf = "results/cnvkit/calls/{sample}.vcf"
    log:
        "logs/cnvkit/process_sample/{sample}.log"
    singularity:
        config["cnvkit_container"]
    resources:
        mem_mb = 8000
    shell:
        """
        # Fix
        cnvkit.py fix {input.target_cov} {input.antitarget_cov} {input.reference} -o {output.cnr} > {log} 2>&1

        # Segment
        cnvkit.py segment {output.cnr} -o {output.cns} >> {log} 2>&1

        # Call
        cnvkit.py call {output.cns} -o {output.call_cns} >> {log} 2>&1

        # Export VCF
        cnvkit.py export vcf {output.call_cns} -o {output.vcf} >> {log} 2>&1
        """
