"""Ground truth for strand handling in MANE extraction, junction classification and
MANE validation (S.1 / S.2, fixed 2026-11-03 with owner approval).

Coordinates: 0-based half-open [intron_start0, intron_end) = TieCov junction BED.
Strand states '+', '-' and '.' (TieCov: no HISAT2 XS tag) are kept distinct;
matching to MANE is structural on (chrom, start, end), and the match type records
whether the observed strand confirms the MANE strand.
"""
import os
import unittest

import matplotlib
matplotlib.use("Agg")

from _fixtures import strand_fixture, tmpdir, write_junction_bed

import helpers
import mane_validated_junction as mv
import sample_analysis as sa


def run_validation(d, junction_rows):
    """MANE extraction -> sample_analysis seq extraction -> MANE validation.
    Returns {(chrom, start, end): row} reported as MANE-matched non-canonical."""
    coords = helpers.extract_pair_coordinates(os.path.join(d, "mane.gtf"))
    coords.to_csv(os.path.join(d, "coords.bed"), sep="\t", index=False)
    helpers.extract_pair_seqs([os.path.join(d, "coords.bed"), os.path.join(d, "genome.fa"),
                               os.path.join(d, "sites.csv")])
    em = os.path.join(d, "em")
    write_junction_bed(os.path.join(em, "filtered.out.junctions.bed"), junction_rows)
    sa.extract_pair_seqs([os.path.join(em, "filtered.out.junctions.bed"),
                          os.path.join(d, "genome.fa"),
                          os.path.join(em, "filtered_splice_pair_seqs.txt")], 100)
    os.makedirs(os.path.join(d, "fig"), exist_ok=True)
    mv.process_splice_junction_data(em, os.path.join(d, "sites.csv"), os.path.join(d, "fig"))
    import pandas as pd
    out = pd.read_csv(os.path.join(em, "conserved_non_canonical.csv"), sep="\t")
    return {(r.chrom, int(r.start), int(r.end)): r for r in out.itertuples()}


class TestMANEExtraction(unittest.TestCase):
    def test_mane_dinucleotides_both_strands(self):
        d = tmpdir(); strand_fixture(d)
        coords = helpers.extract_pair_coordinates(os.path.join(d, "mane.gtf"))
        coords.to_csv(os.path.join(d, "c.bed"), sep="\t", index=False)
        helpers.extract_pair_seqs([os.path.join(d, "c.bed"), os.path.join(d, "genome.fa"),
                                   os.path.join(d, "s.csv")])
        rows = [l.split("\t") for l in open(os.path.join(d, "s.csv")).read().splitlines()[1:]]
        self.assertEqual(sorted((r[1], r[2], r[3]) for r in rows),
                         [("+", "GG", "AG"), ("-", "GG", "AG")])


class TestJunctionClassification(unittest.TestCase):
    def test_tiecov_bed_convention_plus_and_minus(self):
        d = tmpdir(); t = strand_fixture(d)
        bed = os.path.join(d, "j.bed")
        write_junction_bed(bed, [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 150, "-")])
        sa.extract_pair_seqs([bed, os.path.join(d, "genome.fa"), os.path.join(d, "o.txt")], 100)
        rows = [l.split("\t")[1:4] for l in open(os.path.join(d, "o.txt")).read().splitlines()[1:]]
        self.assertEqual(rows, [["+", "GG", "AG"], ["-", "GG", "AG"]])

    def _classify(self, rows):
        d = tmpdir(); t = strand_fixture(d)
        bed = os.path.join(d, "j.bed")
        write_junction_bed(bed, rows(t))
        out = os.path.join(d, "o.txt")
        sa.extract_pair_seqs([bed, os.path.join(d, "genome.fa"), out], 100)
        import pandas as pd
        return pd.read_csv(out, sep="\t"), out

    def test_dot_strand_gets_no_single_motif(self):
        """Regression for S.2: TieCov writes '.' when HISAT2 set no XS tag; such
        records used to be reverse-complemented as if minus strand (GG-AG -> CT-CC)."""
        df, _ = self._classify(lambda t: [(*t["plus"][:3], 150, ".")])
        r = df.iloc[0]
        self.assertEqual((r.strand, r.donor, r.acceptor), (".", ".", "."))

    def test_dot_strand_keeps_both_orientation_candidates(self):
        df, _ = self._classify(lambda t: [(*t["plus"][:3], 150, "."), (*t["minus"][:3], 150, ".")])
        plus, minus = df.iloc[0], df.iloc[1]
        self.assertEqual(plus.motif_if_plus, "GG-AG")    # true motif: + orientation
        self.assertEqual(minus.motif_if_minus, "GG-AG")  # true motif: - orientation
        self.assertEqual(plus.motif_if_minus, "CT-CC")
        self.assertEqual(minus.motif_if_plus, "CT-CC")

    def test_three_strand_states_preserved(self):
        df, _ = self._classify(lambda t: [(*t["plus"][:3], 150, "+"), (*t["plus"][:3], 150, "."),
                                          (*t["minus"][:3], 150, "-")])
        self.assertEqual(list(df.strand), ["+", ".", "-"])
        self.assertEqual(list(df.donor + "-" + df.acceptor), ["GG-AG", ".-.", "GG-AG"])
        self.assertEqual(list(df.motif_if_plus), ["GG-AG", "GG-AG", "CT-CC"])
        self.assertEqual(list(df.motif_if_minus), ["CT-CC", "CT-CC", "GG-AG"])

    def test_unexpected_strand_value_fails(self):
        with self.assertRaises(ValueError):
            self._classify(lambda t: [(*t["plus"][:3], 150, "?")])

    def test_motif_frequencies_exclude_unknown_strand(self):
        _, out = self._classify(lambda t: [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 300, ".")])
        res = sa.data_processing(out)
        self.assertEqual(list(res["donor-acceptor"]), ["GG-AG"])
        self.assertEqual(int(res["count"].sum()), 150)


class TestMANEValidation(unittest.TestCase):
    def test_plus_strand_validated(self):
        d = tmpdir(); t = strand_fixture(d)
        got = run_validation(d, [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 150, "-")])
        self.assertIn(t["plus"][:3], got)

    def test_minus_strand_validated(self):
        """Regression for S.1: mane_validated_junction.py used start=acceptor_end,
        end=donor_start for '-' strand (2 bp inside the intron on both sides), so a
        minus-strand MANE junction never matched the RNA-seq junction."""
        d = tmpdir(); t = strand_fixture(d)
        got = run_validation(d, [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 150, "-")])
        self.assertIn(t["minus"][:3], got)

    def test_both_strands_strand_confirmed(self):
        d = tmpdir(); t = strand_fixture(d)
        got = run_validation(d, [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 150, "-")])
        self.assertEqual({k: r.match_type for k, r in got.items()},
                         {t["plus"][:3]: "strand_confirmed", t["minus"][:3]: "strand_confirmed"})

    def test_unknown_strand_matches_by_coordinates_on_both_strands(self):
        """Regression for S.2: a '.' record used to get the minus-orientation motif, so
        + strand MANE junctions could not be matched. Matching is now structural and
        the match is labelled unknown_strand (not strand evidence)."""
        d = tmpdir(); t = strand_fixture(d)
        got = run_validation(d, [(*t["plus"][:3], 150, "."), (*t["minus"][:3], 150, ".")])
        self.assertEqual({k: r.match_type for k, r in got.items()},
                         {t["plus"][:3]: "unknown_strand", t["minus"][:3]: "unknown_strand"})
        # motif reported is the MANE annotation motif, never an observed-strand guess
        self.assertEqual({r._4 for r in got.values()}, {"GG-AG"})  # _4 = "donor-acceptor"

    def test_coordinate_match_independent_of_observed_strand_label(self):
        d = tmpdir(); t = strand_fixture(d)
        want = {"+": ("strand_confirmed", "strand_conflict"),
                "-": ("strand_conflict", "strand_confirmed"),
                ".": ("unknown_strand", "unknown_strand")}
        for label, (mt_plus, mt_minus) in want.items():
            got = run_validation(d, [(*t["plus"][:3], 150, label), (*t["minus"][:3], 150, label)])
            self.assertEqual(set(got), {t["plus"][:3], t["minus"][:3]}, label)
            self.assertEqual((got[t["plus"][:3]].match_type, got[t["minus"][:3]].match_type),
                             (mt_plus, mt_minus), label)

    def test_strand_state_collision_counts(self):
        d = tmpdir(); t = strand_fixture(d)
        got = run_validation(d, [(*t["plus"][:3], 150, "+"), (*t["plus"][:3], 120, ".")])
        r = got[t["plus"][:3]]
        self.assertEqual((r.match_type, r.observed_strands, r.count, r.count_same_strand,
                          r.count_unknown_strand, r.count_opposite_strand),
                         ("strand_confirmed", "+,.", 270, 150, 120, 0))

    def test_no_junctions_gives_empty_table(self):
        d = tmpdir(); strand_fixture(d)
        self.assertEqual(run_validation(d, []), {})

    def test_mane_intron_bounds_equal_tiecov_convention_both_strands(self):
        """MANE intron bounds must equal the ground-truth [intron_start0, intron_end)
        on both strands, i.e. exactly the TieCov junction-BED coordinates."""
        import pandas as pd
        d = tmpdir(); t = strand_fixture(d)
        run_validation(d, [])
        sites = pd.read_csv(os.path.join(d, "sites.csv"), sep="\t")
        got = {(r.chrom, int(r.start), int(r.end), r.strand)
               for r in mv.mane_intron_table(os.path.join(d, "sites.csv")).itertuples()}
        self.assertEqual(got, {t["plus"], t["minus"]})
        self.assertEqual(len(sites), 2)

    def test_mane_intron_bounds_do_not_depend_on_strand_label(self):
        d = tmpdir(); t = strand_fixture(d)
        run_validation(d, [])
        p = os.path.join(d, "sites.csv")
        want = [(r.start, r.end) for r in mv.mane_intron_table(p).itertuples()]
        rows = open(p).read().splitlines()
        flipped = [rows[0]] + [r.replace("\t+\t", "\tX\t").replace("\t-\t", "\t+\t")
                                .replace("\tX\t", "\t-\t") for r in rows[1:]]
        open(p, "w").write("\n".join(flipped) + "\n")
        got = [(r.start, r.end) for r in mv.mane_intron_table(p).itertuples()]
        self.assertEqual(sorted(mv.mane_intron_table(p)["strand"]), ["+", "-"])
        self.assertEqual(got, want)


if __name__ == "__main__":
    unittest.main()
