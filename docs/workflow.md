# Workflow details

This page explains what each step does and why it is set up that way.

## 1. Reference preparation

`SAMTOOLS_FAIDX` and `BWA_INDEX` run once per reference and are shared by all samples.

## 2. Read trimming: `FASTP`

Removes adapters (detected automatically for paired-end data) and low-quality bases, and drops reads shorter than `--fastp_min_length`. Read pairs are kept in sync, so R1 and R2 always have the same reads.

## 3. Alignment: `BWA_MEM`

Reads are aligned with BWA-MEM and a read group (`ID` and `SM` = sample name) is added, which variant callers use to name the sample. The output is piped through:

1. `samtools collate`: groups reads by name
2. `samtools fixmate -m`: adds mate score and mate CIGAR tags, which `samtools markdup` needs
3. `samtools sort`: sorts by coordinate

Doing this in one pipe avoids writing large intermediate files.

## 4. Duplicate marking: `SAMTOOLS_MARKDUP`

PCR and optical duplicates are marked, not removed, so they can still be inspected. `bcftools mpileup` skips them by default. The step also writes `flagstat` and `stats` reports for MultiQC.

## 5. Variant calling: `BCFTOOLS_CALL`

`bcftools mpileup` piles up reads with mapping and base quality filters, `bcftools call -m` calls SNPs and indels with the multiallelic model, and `bcftools norm` splits multi-allelic records and left-aligns indels. Normalisation matters for comparison: an indel in a repeat can be written at several positions, and left-alignment picks one.

Set `--ploidy 1` for haploid genomes.

## 6. Filtering: `BCFTOOLS_FILTER`

Soft filters mark calls that fail the quality (`--min_qual`) or depth (`--min_depth`) thresholds instead of removing them. This keeps the evidence for every call in one file, and the thresholds can be changed later without calling variants again.

## 7. Statistics: `BCFTOOLS_STATS`

Statistics for PASS calls only: counts by type, transitions and transversions, indel lengths, quality and depth distributions.

## 8. Validation: `COMPARE_VARIANTS`

For samples with a `truth_vcf`, [`bin/compare_variants.py`](../bin/compare_variants.py) compares the PASS calls with the truth set and reports precision, recall and F1, overall and separately for SNPs and indels. With `--min_recall` or `--min_precision`, the task fails when a sample falls below the threshold, so a run cannot finish quietly with poor results.

## 9. Report: `MULTIQC`

Combines the fastp, samtools and bcftools reports into one HTML page.

## Reproducibility

- Each process runs in a pinned container or conda environment (see [`conf/modules.config`](../conf/modules.config)).
- Each process records the version of the tools it ran, collected in `pipeline_info/software_versions.yml`.
- Nextflow writes a resource report, timeline and trace for every run in `pipeline_info/`.
- The test data are generated with a fixed random seed, so `scripts/make_test_data.py` always gives identical files.
