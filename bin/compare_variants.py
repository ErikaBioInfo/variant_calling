#!/usr/bin/env python3
"""Compare a VCF of variant calls against a truth VCF.

Variants are matched on (CHROM, POS, REF, ALT) after splitting multi-allelic
records. Both files are expected to be normalised (left-aligned, as done by
bcftools norm). Only records with FILTER = PASS or "." are counted in the calls.

Outputs:
    <prefix>.metrics.json   counts, precision, recall and F1, overall and by type
    <prefix>.discordant.tsv false positives and false negatives

Exits with status 1 if --min-recall or --min-precision is given and not met.
"""

import argparse
import gzip
import json
import sys
from pathlib import Path


def open_vcf(path):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def parse_vcf(path, pass_only=True):
    """Return a set of (chrom, pos, ref, alt) tuples from a VCF file."""
    variants = set()
    with open_vcf(path) as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                raise ValueError(f"Malformed VCF line in {path}: {line[:60]}")
            chrom, pos, _id, ref, alts, _qual, filt = fields[:7]
            if pass_only and filt not in ("PASS", "."):
                continue
            for alt in alts.split(","):
                if alt in (".", "*"):
                    continue
                variants.add((chrom, int(pos), ref.upper(), alt.upper()))
    return variants


def variant_type(variant):
    _chrom, _pos, ref, alt = variant
    if len(ref) == 1 and len(alt) == 1:
        return "snp"
    return "indel"


def safe_ratio(num, den):
    return round(num / den, 4) if den else None


def summarise(tp, fp, fn):
    precision = safe_ratio(tp, tp + fp)
    recall = safe_ratio(tp, tp + fn)
    if precision and recall:
        f1 = round(2 * precision * recall / (precision + recall), 4)
    else:
        f1 = None
    return {"tp": tp, "fp": fp, "fn": fn, "precision": precision, "recall": recall, "f1": f1}


def compare(truth, calls):
    """Compare two variant sets. Returns metrics and the discordant variants."""
    tp_set = truth & calls
    fp_set = calls - truth
    fn_set = truth - calls
    metrics = {"all": summarise(len(tp_set), len(fp_set), len(fn_set))}
    for vtype in ("snp", "indel"):
        metrics[vtype] = summarise(
            sum(variant_type(v) == vtype for v in tp_set),
            sum(variant_type(v) == vtype for v in fp_set),
            sum(variant_type(v) == vtype for v in fn_set),
        )
    discordant = [("FP",) + v for v in sorted(fp_set)] + [("FN",) + v for v in sorted(fn_set)]
    return metrics, discordant


def check_thresholds(metrics, min_recall=None, min_precision=None):
    """Return a list of messages for thresholds that are not met."""
    failures = []
    overall = metrics["all"]
    if min_recall is not None and (overall["recall"] or 0) < min_recall:
        failures.append(f"recall {overall['recall']} is below the minimum {min_recall}")
    if min_precision is not None and (overall["precision"] or 0) < min_precision:
        failures.append(f"precision {overall['precision']} is below the minimum {min_precision}")
    return failures


def main(argv=None):
    parser = argparse.ArgumentParser(description="Compare variant calls with a truth set")
    parser.add_argument("--truth", required=True, help="Truth VCF (plain or gzipped)")
    parser.add_argument("--calls", required=True, help="Called VCF (plain or gzipped)")
    parser.add_argument("--sample", required=True, help="Sample name written to the output")
    parser.add_argument("--prefix", required=True, help="Prefix for output files")
    parser.add_argument("--min-recall", type=float, default=None)
    parser.add_argument("--min-precision", type=float, default=None)
    args = parser.parse_args(argv)

    truth = parse_vcf(args.truth, pass_only=False)
    calls = parse_vcf(args.calls, pass_only=True)
    metrics, discordant = compare(truth, calls)
    metrics = {"sample": args.sample, **metrics}

    Path(f"{args.prefix}.metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    with open(f"{args.prefix}.discordant.tsv", "w") as out:
        out.write("status\tchrom\tpos\tref\talt\n")
        for row in discordant:
            out.write("\t".join(map(str, row)) + "\n")

    failures = check_thresholds(metrics, args.min_recall, args.min_precision)
    for message in failures:
        print(f"[{args.sample}] {message}", file=sys.stderr)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
