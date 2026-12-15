#!/usr/bin/env python3
"""Focused tests for aligned genotype metrics and interpretation."""

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from assign_chikv_genotype import assign, compare_sequences  # noqa: E402


class AlignmentTests(unittest.TestCase):
    def test_identical(self):
        m = compare_sequences("ACGTACGT", "ACGTACGT")
        self.assertEqual((m["compared_bases"], m["mismatches"], m["gaps"]), (8, 0, 0))
        self.assertEqual(m["identity"], 1)

    def test_substitution(self):
        m = compare_sequences("ACGTTCGT", "ACGTACGT")
        self.assertEqual((m["mismatches"], m["compared_bases"]), (1, 8))

    def test_insertion_and_deletion(self):
        for query, reference in (("ACGTTACGT", "ACGTACGT"), ("ACGTACGT", "ACGTTACGT")):
            with self.subTest(query=query):
                m = compare_sequences(query, reference)
                self.assertEqual(m["gaps"], 1)
                self.assertEqual(m["mismatches"], 0)
                self.assertEqual(m["compared_bases"], 8)

    def test_terminal_difference(self):
        m = compare_sequences("TTACGTACGTGG", "ACGTACGT")
        self.assertEqual((m["compared_bases"], m["mismatches"], m["gaps"]), (8, 0, 0))

    def test_ambiguity_and_incomplete_consensus(self):
        m = compare_sequences("ACNNACGT", "ACGTACGT")
        self.assertEqual(m["ambiguous_bases"], 2)
        self.assertEqual(m["compared_bases"], 6)
        self.assertAlmostEqual(m["comparable_fraction"], 0.75)

    def test_no_comparable_bases(self):
        self.assertIsNone(compare_sequences("NNNN", "ACGT"))
        self.assertEqual(assign("s", "NNNN", [("r|genotype=ECSA", "ACGT")])["status"], "failed")

    def test_masked_region_cannot_count_as_comparable(self):
        m = compare_sequences("ACGT" + "N" * 1000 + "TGCA", "ACGT" + "C" * 1000 + "TGCA")
        self.assertEqual(m["compared_bases"], 8)
        self.assertEqual(m["ambiguous_bases"], 1000)
        self.assertLess(m["comparable_fraction"], 0.01)

    def test_distinct_genotype_tie_and_source(self):
        refs = [
            ("v|genotype=Asian|lineage=vaccine_line|source=vaccine", "ACGT"),
            ("w|genotype=ECSA|lineage=wild_line|source=wild", "ACGT"),
        ]
        row = assign("s", "ACGT", refs)
        self.assertEqual(row["status"], "ambiguous")
        self.assertEqual(row["identity_margin"], "0.000000")
        self.assertEqual(row["source"], "unknown")
        self.assertEqual(row["lineage"], "unassigned")
        self.assertEqual(row["nearest_reference_source"], "vaccine")


if __name__ == "__main__":
    unittest.main()
