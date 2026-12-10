# Tests

## Test data

`tests/data` holds a small simulated dataset:

- `reference/sarscov2.fasta`: SARS-CoV-2 genome (MT192765.1, 29.8 kb), from the [nf-core test datasets](https://github.com/nf-core/test-datasets)
- `reads/`: 40x paired-end 150 bp reads for two samples
- `truth/`: the 21 variants (15 SNPs, 6 indels) inserted in each sample
- `samplesheet.csv`: samplesheet for the test profile
- `vcf/`: small hand-written VCFs for the `COMPARE_VARIANTS` module test

The reads and truth VCFs were made with:

```bash
python scripts/make_test_data.py \
    --reference tests/data/reference/sarscov2.fasta \
    --outdir tests/data --seed 42
```

The seed is fixed, so running it again gives identical files.

## Running the tests

```bash
# Python unit tests
pytest tests/python

# Module, subworkflow and pipeline tests (choose docker, singularity or conda)
nf-test test --profile docker

# Only one module
nf-test test modules/bcftools_call/tests/main.nf.test --profile docker
```

Test files:

- `tests/python/`: pytest tests for `bin/compare_variants.py` and `scripts/make_test_data.py`
- `modules/*/tests/main.nf.test`: one nf-test file per module
- `tests/subworkflows/`: samplesheet parsing and error messages
- `tests/pipeline/`: full pipeline runs
