"""strand_audit.py: denominators, unknown-strand fractions, collisions, before/after."""
import os
import unittest

from _fixtures import strand_fixture, tmpdir, write_junction_bed

import helpers
import sample_analysis as sa
import strand_audit as audit


def run_audit(rows):
    d = tmpdir(); t = strand_fixture(d)
    coords = helpers.extract_pair_coordinates(os.path.join(d, "mane.gtf"))
    coords.to_csv(os.path.join(d, "coords.bed"), sep="\t", index=False)
    helpers.extract_pair_seqs([os.path.join(d, "coords.bed"), os.path.join(d, "genome.fa"),
                               os.path.join(d, "sites.csv")])
    em = os.path.join(d, "em")
    write_junction_bed(os.path.join(em, "filtered.out.junctions.bed"), rows(t))
    sa.extract_pair_seqs([os.path.join(em, "filtered.out.junctions.bed"), os.path.join(d, "genome.fa"),
                          os.path.join(em, "filtered_splice_pair_seqs.txt")], 100)
    out = audit.audit([("em", em)], os.path.join(d, "sites.csv"), 100, os.path.join(d, "a.tsv"))
    return {(r[1], r[2], r[3]): (r[5], r[6]) for r in out}


class TestStrandAudit(unittest.TestCase):
    def test_unknown_strand_fractions_use_separate_denominators(self):
        got = run_audit(lambda t: [(*t["plus"][:3], 150, "."), (*t["minus"][:3], 450, "-"),
                                   ("chrT", 100, 150, 50, ".")])  # below threshold
        self.assertEqual(got[("all_records", "all", "junctions_with_unknown_strand_record")], (2, 3))
        self.assertEqual(got[("all_records", "all", "read_support_unknown_strand")], (200, 650))
        self.assertEqual(got[("analysis_set", "all", "junctions_with_unknown_strand_record")], (1, 2))
        self.assertEqual(got[("analysis_set", "all", "read_support_unknown_strand")], (150, 600))

    def test_match_types_and_before_after(self):
        got = run_audit(lambda t: [(*t["plus"][:3], 150, "."), (*t["minus"][:3], 150, "-")])
        nc = "non_canonical_mane"
        self.assertEqual(got[("analysis_set", nc, "coordinate_matches")], (2, 2))
        self.assertEqual(got[("analysis_set", nc, "match_strand_confirmed")], (1, 2))
        self.assertEqual(got[("analysis_set", nc, "match_unknown_strand")], (1, 2))
        self.assertEqual(got[("analysis_set", nc, "coordinate_matches_minus_strand_mane")], (1, 2))
        # pre-fix: minus bounds wrong, '.' read as minus -> neither matched
        self.assertEqual(got[("analysis_set", nc, "legacy_coordinate_matches")], (0, 2))
        self.assertEqual(got[("analysis_set", nc, "change_coordinate_matches")], (2, ""))
        self.assertEqual(got[("analysis_set", nc, "change_strand_confirmed")], (1, ""))

    def test_legacy_plus_strand_match_retained(self):
        got = run_audit(lambda t: [(*t["plus"][:3], 150, "+")])
        nc = "non_canonical_mane"
        self.assertEqual(got[("analysis_set", nc, "legacy_coordinate_matches")], (1, 2))
        self.assertEqual(got[("analysis_set", nc, "legacy_matches_retained_after_fix")], (1, 1))

    def test_strand_state_collision_counted(self):
        got = run_audit(lambda t: [(*t["plus"][:3], 150, "+"), (*t["plus"][:3], 120, ".")])
        self.assertEqual(got[("analysis_set", "all", "junctions_strand_states_+,.")], (1, 1))
        self.assertEqual(got[("analysis_set", "all", "junctions_multiple_strand_states")], (1, 1))
        nc = "non_canonical_mane"
        self.assertEqual(got[("analysis_set", nc, "match_strand_confirmed")], (1, 1))
        self.assertEqual(got[("analysis_set", nc, "coordinate_matches_involving_unknown_strand")], (1, 1))
        self.assertEqual(got[("analysis_set", nc, "read_support_at_matches_unknown_strand")], (120, 270))


if __name__ == "__main__":
    unittest.main()
