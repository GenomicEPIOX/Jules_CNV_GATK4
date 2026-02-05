# Scalable GATK4 Germline CNV & CNVkit Workflow

This Snakemake workflow is designed to process **50,000 Exome-seq CRAM files** for Germline CNV calling. It supports:
1.  **GATK4 GermlineCNVCaller** (Model Building + Batched Case Calling).
2.  **CNVkit** (Alternative).

It is optimized for **Slurm** clusters and **Singularity** containers.

## 1. Directory Structure

```
workflow/
├── config/
│   ├── config.yaml          # Main configuration for Case Calling
│   ├── model_config.yaml    # Configuration for Model Building
│   ├── samples.txt          # List of all Sample IDs
│   └── model_samples.txt    # List of 100 IDs for Model Building
├── rules/
│   ├── gatk_cnv.smk         # GATK specific rules
│   └── cnvkit.smk           # CNVkit specific rules
├── Model_Builder.smk        # Script to build the GATK Model
├── run_slurm.sh             # Slurm submission script
└── Snakefile                # Main workflow entry point
```

## 2. Setup

### Configuration
Edit `workflow/config/config.yaml` for the main workflow:
*   **Paths:** Set `cram_path_pattern`, `reference_fasta`, `targets_bed`, `blacklist_bed`.
*   **Model Path:** Set `gatk_model_path` to the location of your pre-trained model (see below).

Edit `workflow/config/model_config.yaml` for the model builder:
*   Ensure paths match your data.

### Input Lists
1.  **`workflow/config/samples.txt`**: Add all 50,000 Sample IDs (one per line).
2.  **`workflow/config/model_samples.txt`**: Select 100 representative samples for model training.

## 3. Workflow Logic & Execution

The process is split into two phases to allow flexible resource management and reuse of the model.

### Phase 1: GATK Model Building
Run the `Model_Builder.smk` workflow first. This uses the ~100 samples in `model_samples.txt` to train the PCA model.

```bash
snakemake -s workflow/Model_Builder.smk --use-singularity --jobs 20
```

*Output:* The model will be created at `results/gatk/model/cnv_cohort-model`.

### Phase 2: Mass Processing (Case Calling)
Once the model is built:
1.  Update `workflow/config/config.yaml` and set `gatk_model_path` to the absolute path of the model directory (e.g., `/abs/path/to/results/gatk/model/cnv_cohort-model`).
2.  Run the main workflow. This will split the 50,000 samples into batches (default 100) and process them using the static model.

```bash
# Submit to Slurm
sbatch workflow/run_slurm.sh
```

**Workflow Steps:**
1.  **Preprocessing:** All samples undergo `CollectReadCounts`.
2.  **Case Calling:** Batches of 100 are processed by `GermlineCNVCaller` in **CASE** mode.
3.  **Post-processing:** VCFs are generated for each sample.

### CNVkit Strategy (Alternative)
If using CNVkit (`workflow_tool: "cnvkit"`), the workflow is self-contained in the main `Snakefile`. It will build a reference from the model samples and process the rest.

## 4. Execution on Slurm
The workflow is configured to limit concurrency to **100 jobs** (`--jobs 100`) to respect cluster limits.
Edit `workflow/run_slurm.sh` to match your partition/account.

## 5. Filtering & Best Practices (Crucial)

To get the "very best" CNV calls, filtering is essential. Raw output contains many False Positives.

### GATK4 Filtering
*   **QS (Quality Score):** This is the Phred-scaled probability that the call is correct.
    *   **Recommendation:** Filter calls with `QS < 30` (or `QS < 20` for higher sensitivity).
    *   *Command:* `bcftools filter -i 'QS >= 30' input.vcf.gz`
*   **Number of Bins / Size:** Exome data is noisy at single-exon resolution.
    *   **Recommendation:** Filter events spanning fewer than 3 bins (targets) unless QS is very high.
*   **Frequency:** Check the frequency of the CNV in your cohort. If it appears in >10% of samples (and isn't a known polymorphism), it might be a systematic artifact.

### CNVkit Filtering
*   **Log2 Ratio:**
    *   **Deletions:** typically `log2 < -0.4` (heterozygous) or `< -1.0` (homozygous).
    *   **Duplications:** `log2 > 0.3`.
*   **Weight / Probes:** Trust calls covered by multiple probes (targets).

### Model Selection
*   **The 100 Samples:** Ensure these samples are **sex-balanced** if calling on X/Y.
*   **Batch Effects:** If your 50,000 samples come from different sequencing batches/centers, try to include representatives from each in the model.

## 6. Output
*   **GATK:** `results/gatk/postprocessed/{sample}.vcf.gz`
*   **CNVkit:** `results/cnvkit/calls/{sample}.vcf`
