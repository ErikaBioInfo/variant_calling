# Quick start

## 1. Software requirements

- Nextflow 24.10 or later, with Java 17 or later
- One of the following to provide the tools:
  - Docker (`-profile docker`)
  - Singularity or Apptainer (`-profile singularity`), the usual choice on HPC
  - Conda or Mamba (`-profile conda`)

Containers and conda packages are pinned in [`conf/modules.config`](../conf/modules.config). You do not need to install fastp, BWA, samtools, bcftools or MultiQC yourself.

To run the tests you also need [nf-test](https://www.nf-test.com) and Python with pytest. [`environment.yml`](../environment.yml) creates one conda environment with everything:

```bash
conda env create -f environment.yml
conda activate variant_calling
```

## 2. Check the installation with the test data

```bash
nextflow run main.nf -profile test,singularity
```

The run should finish in a few minutes and write `results/validation/sampleA/sampleA.metrics.json` with recall and precision of 1.0.

## 3. Prepare your samplesheet

A CSV file with one row per sample:

| Column | Required | Description |
|---|---|---|
| `sample` | yes | Sample name: letters, numbers, `.`, `_` and `-` only. Must be unique. |
| `fastq_1` | yes | Read 1 FASTQ (gzipped) |
| `fastq_2` | yes | Read 2 FASTQ (gzipped) |
| `truth_vcf` | no | Truth VCF for this sample. If given, the calls are compared with it. |

Paths can be absolute or relative to the folder that holds the samplesheet.

## 4. Run

```bash
nextflow run main.nf \
    -profile singularity \
    --input samplesheet.csv \
    --fasta reference.fasta \
    --outdir results
```

Add `-resume` to restart a run from the last completed step.

On a SLURM cluster, use `-profile slurm,singularity`. Set the partition with the `SLURM_PARTITION` environment variable, or edit [`run_nf.slurm`](../run_nf.slurm) and submit it with `sbatch run_nf.slurm`.

## 5. Parameters

| Parameter | Default | Description |
|---|---|---|
| `--input` | required | Samplesheet CSV |
| `--fasta` | required | Reference genome FASTA |
| `--outdir` | `results` | Output folder |
| `--ploidy` | `2` | Use `1` for haploid genomes such as bacteria or viruses |
| `--fastp_min_qual` | `20` | Phred score for a base to count as qualified (fastp) |
| `--fastp_min_length` | `50` | Reads shorter than this after trimming are removed |
| `--min_mapq` | `20` | Minimum mapping quality used by bcftools mpileup |
| `--min_baseq` | `20` | Minimum base quality used by bcftools mpileup |
| `--max_depth` | `1000` | Maximum reads per position read by bcftools mpileup |
| `--min_qual` | `30` | Calls with QUAL below this are marked `LowQual` |
| `--min_depth` | `10` | Calls with depth below this are marked `LowDepth` |
| `--min_recall` | none | If set, the run fails when a sample's recall against its truth VCF is lower |
| `--min_precision` | none | If set, the run fails when a sample's precision against its truth VCF is lower |

## 6. Resources

Default CPUs, memory and time per process are in [`conf/base.config`](../conf/base.config). Tasks that run out of memory are retried up to two times with more memory. To change the defaults, write your own config file and pass it with `-c my.config`, for example:

```groovy
process {
    withName: 'BWA_MEM' {
        cpus   = 16
        memory = 32.GB
    }
}
```
