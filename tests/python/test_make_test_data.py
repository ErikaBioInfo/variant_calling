"""Unit tests for scripts/make_test_data.py"""

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import make_test_data as mtd  # noqa: E402


def test_left_align_moves_deletion_to_start_of_repeat():
    #          1234567
    ref_seq = "GCAAAAT"
    # Deleting one A at position 5 (anchor A at 5) is the same as deleting it after the C at 2
    assert mtd.left_align(ref_seq, 5, "AA", "A") == (2, "CA", "C")


def test_left_align_stops_at_start_of_sequence():
    assert mtd.left_align("AAAAAA", 4, "AA", "A") == (1, "AA", "A")


def test_left_align_keeps_snp_unchanged():
    assert mtd.left_align("ACGT", 2, "C", "T") == (2, "C", "T")


def test_apply_variants_builds_expected_genome():
    ref_seq = "AAAACCCCGGGGTTTT"
    variants = [(2, "A", "G"), (6, "CC", "C"), (12, "G", "GAT")]
    assert mtd.apply_variants(ref_seq, variants) == "AGAACCCGGGGATTTTT"


def test_pick_variants_are_sorted_and_spaced():
    rng = random.Random(1)
    seq_rng = random.Random(2)
    ref_seq = "".join(seq_rng.choice("ACGT") for _ in range(10000))
    variants = mtd.pick_variants(ref_seq, rng, n_snps=10, n_ins=3, n_del=3)
    positions = [v[0] for v in variants]
    assert positions == sorted(positions)
    assert len(variants) == 16
    for pos, ref, _alt in variants:
        assert ref_seq[pos - 1:pos - 1 + len(ref)] == ref


def test_revcomp():
    assert mtd.revcomp("ACGTN") == "NACGT"
