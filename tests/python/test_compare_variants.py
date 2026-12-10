"""Unit tests for bin/compare_variants.py"""

import gzip
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
import compare_variants as cv  # noqa: E402

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=1000>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def write_vcf(path, records, gz=False):
    body = HEADER + "".join(
        f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\t{filt}\t.\tGT\t1\n" for pos, ref, alt, filt in records
    )
    if gz:
        with gzip.open(path, "wt") as handle:
            handle.write(body)
    else:
        path.write_text(body)
    return path


def test_parse_vcf_reads_plain_and_gzipped(tmp_path):
    records = [(10, "A", "G", "PASS"), (20, "AT", "A", "PASS")]
    plain = write_vcf(tmp_path / "a.vcf", records)
    gzipped = write_vcf(tmp_path / "a.vcf.gz", records, gz=True)
    expected = {("chr1", 10, "A", "G"), ("chr1", 20, "AT", "A")}
    assert cv.parse_vcf(plain) == expected
    assert cv.parse_vcf(gzipped) == expected


def test_parse_vcf_skips_filtered_records_only_when_asked(tmp_path):
    vcf = write_vcf(tmp_path / "a.vcf", [(10, "A", "G", "PASS"), (30, "C", "T", "LowQual"), (40, "G", "A", ".")])
    assert cv.parse_vcf(vcf, pass_only=True) == {("chr1", 10, "A", "G"), ("chr1", 40, "G", "A")}
    assert len(cv.parse_vcf(vcf, pass_only=False)) == 3


def test_parse_vcf_splits_multiallelic_and_ignores_star(tmp_path):
    vcf = write_vcf(tmp_path / "a.vcf", [(10, "A", "G,T,*", "PASS")])
    assert cv.parse_vcf(vcf) == {("chr1", 10, "A", "G"), ("chr1", 10, "A", "T")}


def test_parse_vcf_rejects_malformed_lines(tmp_path):
    bad = tmp_path / "bad.vcf"
    bad.write_text(HEADER + "chr1\t10\t.\tA\n")
    with pytest.raises(ValueError):
        cv.parse_vcf(bad)


def test_compare_counts_by_type():
    truth = {("chr1", 10, "A", "G"), ("chr1", 20, "AT", "A"), ("chr1", 30, "C", "T")}
    calls = {("chr1", 10, "A", "G"), ("chr1", 20, "AT", "A"), ("chr1", 50, "G", "GC")}
    metrics, discordant = cv.compare(truth, calls)

    assert metrics["all"] == {"tp": 2, "fp": 1, "fn": 1, "precision": 0.6667, "recall": 0.6667, "f1": 0.6667}
    assert metrics["snp"]["tp"] == 1 and metrics["snp"]["fn"] == 1 and metrics["snp"]["fp"] == 0
    assert metrics["indel"]["tp"] == 1 and metrics["indel"]["fp"] == 1 and metrics["indel"]["fn"] == 0
    assert discordant == [("FP", "chr1", 50, "G", "GC"), ("FN", "chr1", 30, "C", "T")]


def test_compare_with_no_calls_gives_no_precision():
    metrics, _ = cv.compare({("chr1", 10, "A", "G")}, set())
    assert metrics["all"]["precision"] is None
    assert metrics["all"]["recall"] == 0.0
    assert metrics["all"]["f1"] is None


def test_check_thresholds():
    metrics = {"all": {"precision": 0.9, "recall": 0.8}}
    assert cv.check_thresholds(metrics) == []
    assert cv.check_thresholds(metrics, min_recall=0.8, min_precision=0.9) == []
    failures = cv.check_thresholds(metrics, min_recall=0.95, min_precision=0.95)
    assert len(failures) == 2


def test_main_writes_outputs_and_sets_exit_code(tmp_path):
    truth = write_vcf(tmp_path / "truth.vcf", [(10, "A", "G", "."), (30, "C", "T", ".")])
    calls = write_vcf(tmp_path / "calls.vcf.gz", [(10, "A", "G", "PASS"), (30, "C", "T", "LowQual")], gz=True)
    prefix = tmp_path / "S1"

    code = cv.main(["--truth", str(truth), "--calls", str(calls), "--sample", "S1",
                    "--prefix", str(prefix), "--min-recall", "0.9"])
    assert code == 1

    metrics = json.loads((tmp_path / "S1.metrics.json").read_text())
    assert metrics["sample"] == "S1"
    assert metrics["all"]["tp"] == 1 and metrics["all"]["fn"] == 1

    discordant = (tmp_path / "S1.discordant.tsv").read_text().splitlines()
    assert discordant[0] == "status\tchrom\tpos\tref\talt"
    assert discordant[1:] == ["FN\tchr1\t30\tC\tT"]

    code = cv.main(["--truth", str(truth), "--calls", str(calls), "--sample", "S1", "--prefix", str(prefix)])
    assert code == 0
