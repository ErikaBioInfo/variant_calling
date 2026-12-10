# variant_calling

[![CI](https://github.com/ErikaBioInfo/variant_calling/actions/workflows/ci.yml/badge.svg)](https://github.com/ErikaBioInfo/variant_calling/actions/workflows/ci.yml)

A Nextflow (DSL2) pipeline for calling SNPs and short indels from paired-end Illumina reads, with built-in validation against a truth set.

The pipeline performs:
- Read trimming and quality control (fastp)
- Alignment to a reference genome (BWA-MEM), with mate tags added for duplicate marking
- Duplicate marking and alignment statistics (samtools)
- Variant calling and normalisation: multi-allelic records split, indels left-aligned (bcftools mpileup, call and norm)
- Soft filtering on quality and depth, so filtered calls stay in the VCF with a reason
- Optional comparison with a truth VCF: precision, recall and F1, overall and for SNPs and indels
- A MultiQC report and a record of every software version used

Every tool runs from a pinned container (Docker or Singularity) or conda environment, and the repository includes unit tests, module tests and an end-to-end test that run on every push.

```mermaid
flowchart LR
    A[FASTQ pairs] --> B[fastp]
    B --> C[BWA-MEM + fixmate + sort]
    R[Reference FASTA] --> I[BWA index / faidx]
    I --> C
    C --> D[samtools markdup]
    D --> E[bcftools mpileup / call / norm]
    E --> F[bcftools soft filters]
    F --> G[bcftools stats]
    F --> V[Compare with truth VCF]
    T[Truth VCF, optional] --> V
    B --> M[MultiQC]
    D --> M
    G --> M
```

---

## Quick start

Run the test dataset (a few minutes on a laptop):

```bash
nextflow run main.nf -profile test,docker        # or test,singularity / test,conda
```

Run your own data:

```bash
nextflow run main.nf \
    -profile singularity \
    --input samplesheet.csv \
    --fasta reference.fasta \
    --outdir results
```

On an HPC cluster with SLURM, add the `slurm` profile (`-profile slurm,singularity`) or adapt [`run_nf.slurm`](run_nf.slurm).

For software requirements, the samplesheet format and all parameters, see **[`docs/quickstart.md`](docs/quickstart.md)**.

---

## Samplesheet

```csv
sample,fastq_1,fastq_2,truth_vcf
sampleA,reads/sampleA_R1.fastq.gz,reads/sampleA_R2.fastq.gz,truth/sampleA.truth.vcf
sampleB,reads/sampleB_R1.fastq.gz,reads/sampleB_R2.fastq.gz,
```

`truth_vcf` is optional. Relative paths are read from the folder that holds the samplesheet.

---

## Validation and testing

The test profile uses simulated data with a known answer. [`scripts/make_test_data.py`](scripts/make_test_data.py) takes the SARS-CoV-2 reference, inserts 15 SNPs and 6 indels per sample, simulates 40x paired-end reads with sequencing errors and writes the inserted variants to a truth VCF. The test run sets `--min_recall 0.95 --min_precision 0.95`, so the pipeline fails if it does not recover the variants it should.

Current result on the test data: 21 of 21 variants recovered in each sample, with no false positives (precision, recall and F1 = 1.0 for SNPs and indels).

| Level | Tool | What is tested |
|---|---|---|
| Python unit tests | pytest | VCF parsing, variant matching, metrics, thresholds, indel left-alignment in the simulator |
| Module tests | nf-test | fastp output, BWA-MEM read groups and mate tags, bcftools calls against the truth set, validation counts and failure on low recall |
| Subworkflow tests | nf-test | Samplesheet parsing, relative paths, clear errors for missing columns and duplicated samples |
| Pipeline tests | nf-test | Full run on the test data, expected outputs, failure when validation thresholds are not met |

Run them locally:

```bash
pytest tests/python
nf-test test --profile docker
```

GitHub Actions runs the Python tests, `nextflow lint` and all nf-test tests with Docker on every push and pull request ([`.github/workflows/ci.yml`](.github/workflows/ci.yml)).

---

## Repository structure

```text
.
├── main.nf                  # Entry point: checks parameters and starts the workflow
├── workflows/               # Main workflow, connects the modules
├── subworkflows/            # Samplesheet reading and validation
├── modules/                 # One process per tool, each with its own nf-test tests
├── bin/                     # compare_variants.py, added to PATH by Nextflow
├── conf/                    # Resources, containers, conda packages, test profile
├── assets/                  # MultiQC configuration
├── scripts/                 # Test data simulator
├── tests/                   # Test data, pytest and pipeline-level nf-test tests
├── docs/                    # Quick start, workflow details and outputs
├── nextflow.config          # Parameters and profiles
└── nf-test.config
```

---

## Main outputs

- Filtered variants: `results/variants/<sample>/<sample>.filtered.vcf.gz`
- Validation metrics: `results/validation/<sample>/<sample>.metrics.json`
- QC report: `results/multiqc/multiqc_report.html`
- Software versions: `results/pipeline_info/software_versions.yml`

Full description: **[`docs/outputs.md`](docs/outputs.md)**

---

## Author

Erika Sastre, bioinformatician. GitHub: [ErikaBioInfo](https://github.com/ErikaBioInfo)
