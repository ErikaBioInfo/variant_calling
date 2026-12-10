# Outputs

All outputs are written to `--outdir` (default `results/`).

```text
results/
├── fastp/<sample>/
│   ├── <sample>.fastp.html          # read QC report
│   └── <sample>.fastp.json
├── alignment/<sample>/
│   ├── <sample>.markdup.bam         # aligned reads, duplicates marked
│   ├── <sample>.markdup.bam.bai
│   ├── <sample>.markdup.stats.txt   # duplicate counts
│   ├── <sample>.flagstat.txt
│   └── <sample>.samtools_stats.txt
├── variants/<sample>/
│   ├── <sample>.raw.vcf.gz          # all calls, normalised, before filtering
│   ├── <sample>.raw.vcf.gz.tbi
│   ├── <sample>.filtered.vcf.gz     # same calls with the FILTER column set
│   ├── <sample>.filtered.vcf.gz.tbi
│   └── <sample>.bcftools_stats.txt  # statistics for PASS calls
├── validation/<sample>/             # only for samples with a truth_vcf
│   ├── <sample>.metrics.json
│   └── <sample>.discordant.tsv
├── multiqc/
│   ├── multiqc_report.html
│   └── multiqc_report_data/
└── pipeline_info/
    ├── software_versions.yml
    ├── report.html                  # Nextflow resource report
    ├── timeline.html
    └── trace.tsv
```

## Variants

`<sample>.filtered.vcf.gz` keeps every call. The FILTER column says whether it passed:

| FILTER | Meaning |
|---|---|
| `PASS` | Passed all filters |
| `LowQual` | QUAL below `--min_qual` |
| `LowDepth` | Read depth below `--min_depth` |
| `LowQual;LowDepth` | Both |

To keep only the passing calls:

```bash
bcftools view -f PASS sampleA.filtered.vcf.gz -Oz -o sampleA.pass.vcf.gz
```

Multi-allelic sites are split into one line per ALT allele, and indels are left-aligned against the reference (`bcftools norm`), so the same variant is always written the same way.

## Validation

`<sample>.metrics.json` compares the PASS calls with the truth VCF. A call counts as a true positive only if CHROM, POS, REF and ALT all match.

```json
{
  "sample": "sampleA",
  "all":   {"tp": 21, "fp": 0, "fn": 0, "precision": 1.0, "recall": 1.0, "f1": 1.0},
  "snp":   {"tp": 15, "fp": 0, "fn": 0, "precision": 1.0, "recall": 1.0, "f1": 1.0},
  "indel": {"tp": 6,  "fp": 0, "fn": 0, "precision": 1.0, "recall": 1.0, "f1": 1.0}
}
```

`<sample>.discordant.tsv` lists every false positive (`FP`) and false negative (`FN`), which is the place to start when a sample's metrics are low.
