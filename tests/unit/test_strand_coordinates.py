"""Ground truth for strand handling in MANE extraction, junction classification and
MANE validation (S.1 / S.2, fixed 2026-11-03 with owner approval).

Coordinates: 0-based half-open [intron_start0, intron_end) = TieCov junction BED.
Junction identity is structural, (chrom, start, end); read support is summed over
TieCov XS records ('+', '-', '.') before the threshold. Matching to MANE ignores XS;
MANE strand (GTF column 7) defines the motif; xs_agrees_with_mane is QC only.
"""
import os
import unittest

import matplotlib
matplotlib.use("Agg")

from _fixtures import mane_sites, strand_fixture, tmpdir, write_junction_bed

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
    mv.process_splice_junction_data(os.path.join(em, "filtered_splice_pair_seqs.txt"),
                                    os.path.join(d, "sites.csv"),
                                    os.path.join(em, "conserved_non_canonical.csv"),
                                    os.path.join(d, "fig", "conserved.png"), mv.TITLE["ref"])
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

    def test_xs_states_preserved_per_junction(self):
        df, _ = self._classify(lambda t: [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 150, "-"),
                                          ("chrT", 100, 150, 150, ".")])
        self.assertEqual(list(df.strand), ["+", "-", "."])
        self.assertEqual(list(df.xs_strands), ["+", "-", "."])
        self.assertEqual(list(df.donor + "-" + df.acceptor)[:2], ["GG-AG", "GG-AG"])
        self.assertEqual(list(df.motif_if_plus)[:2], ["GG-AG", "CT-CC"])
        self.assertEqual(list(df.motif_if_minus)[:2], ["CT-CC", "GG-AG"])

    def test_unexpected_strand_value_fails(self):
        with self.assertRaises(ValueError):
            self._classify(lambda t: [(*t["plus"][:3], 150, "?")])

    def test_motif_frequencies_exclude_unknown_strand(self):
        _, out = self._classify(lambda t: [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 300, ".")])
        res = sa.data_processing(out)
        self.assertEqual(list(res["donor-acceptor"]), ["GG-AG"])
        self.assertEqual(int(res["count"].sum()), 150)


class TestMotifOrientation(unittest.TestCase):
    """S.8: junctions at MANE intron coordinates are oriented by the MANE transcript
    strand (GTF column 7), whatever their XS states; other junctions by XS when it
    has a consensus, otherwise orientation 'unknown' (no motif)."""
    def classify(self, rows, d=None):
        import pandas as pd
        d = d or tmpdir()
        t = strand_fixture(d)
        mane = sa.mane_strands(mane_sites(d))
        bed, out = os.path.join(d, "j.bed"), os.path.join(d, "o.txt")
        write_junction_bed(bed, rows(t))
        sa.extract_pair_seqs([bed, os.path.join(d, "genome.fa"), out], 100, mane)
        df = pd.read_csv(out, sep="\t")
        df["motif"] = df.donor + "-" + df.acceptor
        return df, out

    def test_minus_mane_junction_with_unknown_xs_gets_transcript_motif(self):
        df, _ = self.classify(lambda t: [(*t["minus"][:3], 150, ".")])
        r = df.iloc[0]
        self.assertEqual((r.strand, r.motif, r.orientation, r.xs_strand), ("-", "GG-AG", "mane", "."))

    def test_mane_strand_wins_over_disagreeing_xs(self):
        df, _ = self.classify(lambda t: [(*t["plus"][:3], 150, "-")])
        r = df.iloc[0]
        self.assertEqual((r.strand, r.motif, r.orientation, r.xs_strand), ("+", "GG-AG", "mane", "-"))

    def test_mixed_xs_states_one_row_summed(self):
        df, _ = self.classify(lambda t: [(*t["minus"][:3], 40, "+"), (*t["minus"][:3], 40, "-"),
                                         (*t["minus"][:3], 40, ".")])
        self.assertEqual(len(df), 1)
        r = df.iloc[0]
        self.assertEqual((r["count"], r.strand, r.motif, r.orientation, r.xs_strand, r.xs_strands),
                         (120, "-", "GG-AG", "mane", ".", "+,-,."))

    def test_non_mane_junction_uses_xs_or_stays_unknown(self):
        df, _ = self.classify(lambda t: [("chrT", 100, 150, 150, "+"), ("chrT", 300, 350, 150, ".")])
        self.assertEqual(list(df.orientation), ["xs", "unknown"])
        self.assertEqual(list(df.strand), ["+", "."])
        self.assertEqual(df.iloc[1].motif, ".-.")

    def test_ref_and_no_ref_orientation_consistent(self):
        """Same MANE junctions with XS (ref-like) or without (no-ref-like)."""
        ref, _ = self.classify(lambda t: [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 150, "-")])
        nor, _ = self.classify(lambda t: [(*t["plus"][:3], 150, "."), (*t["minus"][:3], 150, ".")])
        cols = ["strand", "motif", "orientation", "count"]
        self.assertEqual(ref[cols].values.tolist(), nor[cols].values.tolist())

    def test_motif_frequencies_count_mane_junctions_without_xs_once(self):
        _, out = self.classify(lambda t: [(*t["plus"][:3], 60, "+"), (*t["plus"][:3], 60, "."),
                                          (*t["minus"][:3], 150, "."), ("chrT", 300, 350, 500, ".")])
        res = sa.data_processing(out)
        self.assertEqual(res[["donor-acceptor", "count"]].values.tolist(), [["GG-AG", 270]])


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

    def test_xs_agreement_is_reported_not_required(self):
        d = tmpdir(); t = strand_fixture(d)
        got = run_validation(d, [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 150, "-")])
        self.assertEqual({k: bool(r.xs_agrees_with_mane) for k, r in got.items()},
                         {t["plus"][:3]: True, t["minus"][:3]: True})

    def test_unknown_xs_matches_by_coordinates_on_both_strands(self):
        """Regression for S.2: a '.' record used to get the minus-orientation motif, so
        + strand MANE junctions could not be matched. Matching is structural; the
        MANE strand and motif are reported, never an XS-derived guess."""
        d = tmpdir(); t = strand_fixture(d)
        got = run_validation(d, [(*t["plus"][:3], 150, "."), (*t["minus"][:3], 150, ".")])
        self.assertEqual(set(got), {t["plus"][:3], t["minus"][:3]})
        self.assertEqual({(r.strand, r._4, r.xs_strand, bool(r.xs_agrees_with_mane))
                          for r in got.values()},                         # _4 = "donor-acceptor"
                         {("+", "GG-AG", ".", False), ("-", "GG-AG", ".", False)})

    def test_coordinate_match_independent_of_xs_label(self):
        """+, - and . records all match the same structural MANE intron."""
        d = tmpdir(); t = strand_fixture(d)
        want = {"+": (True, False), "-": (False, True), ".": (False, False)}
        for label, (agree_plus, agree_minus) in want.items():
            got = run_validation(d, [(*t["plus"][:3], 150, label), (*t["minus"][:3], 150, label)])
            self.assertEqual(set(got), {t["plus"][:3], t["minus"][:3]}, label)
            self.assertEqual((got[t["plus"][:3]].strand, got[t["minus"][:3]].strand), ("+", "-"))
            self.assertEqual((bool(got[t["plus"][:3]].xs_agrees_with_mane),
                              bool(got[t["minus"][:3]].xs_agrees_with_mane)),
                             (agree_plus, agree_minus), label)

    def test_split_xs_records_summed_before_threshold(self):
        """60 (+) + 50 (.) reads: neither record reaches 100, the junction does."""
        d = tmpdir(); t = strand_fixture(d)
        got = run_validation(d, [(*t["plus"][:3], 60, "+"), (*t["plus"][:3], 50, "."),
                                 (*t["minus"][:3], 60, "-"), (*t["minus"][:3], 30, ".")])
        self.assertEqual(set(got), {t["plus"][:3]})          # minus total 90 < 100
        r = got[t["plus"][:3]]
        self.assertEqual((r.count, r.xs_strand, r.xs_strands, bool(r.xs_agrees_with_mane)),
                         (110, "+", "+,.", True))

    def test_shared_mane_coordinates(self):
        """Same coordinates in two MANE transcripts: one row, transcripts joined.
        Same coordinates annotated on both strands: no strand is chosen, the motif is
        undefined, and the junction is left out of the non-canonical set."""
        d = tmpdir(); t = strand_fixture(d)
        with open(os.path.join(d, "mane.gtf"), "a") as fh:
            for tid, st, s_, e_ in [("TP2", "+", 11, 30), ("TP2", "+", 61, 80),
                                    ("TM2", "+", 201, 220), ("TM2", "+", 251, 270)]:
                fh.write(f'chrT\tT\texon\t{s_}\t{e_}\t.\t{st}\t.\tgene_id "G{tid}"; '
                         f'transcript_id "{tid}"; tag "MANE_Select";\n')
        got = run_validation(d, [(*t["plus"][:3], 150, "+"), (*t["minus"][:3], 150, ".")])
        self.assertEqual(set(got), {t["plus"][:3]})
        self.assertEqual(sorted(got[t["plus"][:3]].transcript_id.split(",")), ["TP", "TP2"])
        mj = mv.mane_junction_table(mv.mane_intron_table(os.path.join(d, "sites.csv")))
        amb = mj[(mj.start == t["minus"][1]) & (mj.end == t["minus"][2])].iloc[0]
        self.assertEqual((amb.strand, amb["donor-acceptor"]), ("+,-", mv.AMBIGUOUS))
        self.assertEqual(len(mj), 2)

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
