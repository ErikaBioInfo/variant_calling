#!/usr/bin/env python3
"""Simulate paired-end Illumina-like reads with known variants.

Used to build the small test dataset in tests/data. Each sample gets a set of
SNPs and short indels inserted into the reference, reads are sampled from the
mutated genome, and the inserted variants are written to a truth VCF. The
pipeline output can then be compared against this truth set.

Example:
    python scripts/make_test_data.py \
        --reference tests/data/reference/sarscov2.fasta \
        --outdir tests/data --samples sampleA sampleB --seed 42
"""

import argparse
import gzip
import random
from pathlib import Path

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def read_fasta(path):
    """Return (name, sequence) for a single-record FASTA file."""
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    raise ValueError("Expected a single-record FASTA")
                name = line[1:].split()[0]
            elif line:
                chunks.append(line.upper())
    return name, "".join(chunks)


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def left_align(ref_seq, pos, ref, alt):
    """Left-align and trim an indel, as bcftools norm does. pos is 1-based."""
    while len(ref) > 0 and len(alt) > 0 and ref[-1] == alt[-1]:
        if pos == 1 and min(len(ref), len(alt)) == 1:
            break  # cannot shift past the first base of the sequence
        ref, alt = ref[:-1], alt[:-1]
        if len(ref) == 0 or len(alt) == 0:
            pos -= 1
            base = ref_seq[pos - 1]
            ref, alt = base + ref, base + alt
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        pos += 1
    return pos, ref, alt


def pick_variants(ref_seq, rng, n_snps, n_ins, n_del, margin=400, spacing=150):
    """Choose non-overlapping variant positions and build REF/ALT alleles."""
    kinds = ["snp"] * n_snps + ["ins"] * n_ins + ["del"] * n_del
    rng.shuffle(kinds)
    used, variants = [], []
    for kind in kinds:
        for _ in range(1000):
            pos = rng.randint(margin, len(ref_seq) - margin)
            if all(abs(pos - u) > spacing for u in used):
                break
        else:
            raise RuntimeError("Could not place variant, reduce the number of variants")
        base = ref_seq[pos - 1]
        if kind == "snp":
            alt = rng.choice([b for b in "ACGT" if b != base])
            var = (pos, base, alt)
        elif kind == "ins":
            ins = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 6)))
            var = left_align(ref_seq, pos, base, base + ins)
        else:
            length = rng.randint(1, 6)
            var = left_align(ref_seq, pos, ref_seq[pos - 1:pos + length], base)
        used.append(pos)
        variants.append(var)
    return sorted(variants)


def apply_variants(ref_seq, variants):
    """Return the mutated genome. Variants must be sorted and non-overlapping."""
    out, last = [], 0
    for pos, ref, alt in variants:
        start = pos - 1
        out.append(ref_seq[last:start])
        out.append(alt)
        last = start + len(ref)
    out.append(ref_seq[last:])
    return "".join(out)


def add_errors(seq, rng, rate):
    bases = list(seq)
    for i in range(len(bases)):
        if rng.random() < rate:
            bases[i] = rng.choice([b for b in "ACGT" if b != bases[i]])
    return "".join(bases)


def simulate_reads(genome, rng, coverage, read_len, insert_mean, insert_sd, error_rate):
    n_pairs = int(len(genome) * coverage / (2 * read_len))
    for i in range(n_pairs):
        insert = max(read_len, int(rng.gauss(insert_mean, insert_sd)))
        start = rng.randint(0, len(genome) - insert)
        fragment = genome[start:start + insert]
        if rng.random() < 0.5:
            fragment = revcomp(fragment)
        r1 = add_errors(fragment[:read_len], rng, error_rate)
        r2 = add_errors(revcomp(fragment)[:read_len], rng, error_rate)
        yield i, r1, r2


def write_vcf(path, chrom, length, sample, variants):
    with open(path, "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID={chrom},length={length}>\n")
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n")
        for pos, ref, alt in variants:
            out.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t1\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reference", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--samples", nargs="+", default=["sampleA", "sampleB"])
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--coverage", type=float, default=40)
    parser.add_argument("--read-len", type=int, default=150)
    parser.add_argument("--error-rate", type=float, default=0.002)
    parser.add_argument("--snps", type=int, default=15)
    parser.add_argument("--insertions", type=int, default=3)
    parser.add_argument("--deletions", type=int, default=3)
    args = parser.parse_args()

    chrom, ref_seq = read_fasta(args.reference)
    outdir = Path(args.outdir)
    (outdir / "reads").mkdir(parents=True, exist_ok=True)
    (outdir / "truth").mkdir(parents=True, exist_ok=True)

    rng = random.Random(args.seed)
    rows = ["sample,fastq_1,fastq_2,truth_vcf"]
    for sample in args.samples:
        variants = pick_variants(ref_seq, rng, args.snps, args.insertions, args.deletions)
        genome = apply_variants(ref_seq, variants)
        write_vcf(outdir / "truth" / f"{sample}.truth.vcf", chrom, len(ref_seq), sample, variants)

        fq1 = outdir / "reads" / f"{sample}_R1.fastq.gz"
        fq2 = outdir / "reads" / f"{sample}_R2.fastq.gz"
        # mtime=0 keeps the gzip output identical between runs
        with gzip.GzipFile(fq1, "wb", mtime=0) as h1, gzip.GzipFile(fq2, "wb", mtime=0) as h2:
            for i, r1, r2 in simulate_reads(genome, rng, args.coverage, args.read_len, 350, 30, args.error_rate):
                qual = "I" * args.read_len
                h1.write(f"@{sample}_{i}/1\n{r1}\n+\n{qual}\n".encode())
                h2.write(f"@{sample}_{i}/2\n{r2}\n+\n{qual}\n".encode())
        rows.append(f"{sample},reads/{fq1.name},reads/{fq2.name},truth/{sample}.truth.vcf")
        print(f"{sample}: {len(variants)} variants written")

    (outdir / "samplesheet.csv").write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
