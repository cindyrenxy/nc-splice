"""Ground truth for strand handling in MANE extraction, junction classification and
MANE validation.

Tests named test_current_* pin the CURRENT (historical) behaviour so it cannot change
silently. Tests marked @expectedFailure encode the biologically correct behaviour;
they are expected to fail until the project owner approves a fix (see
DEVELOPMENT_PLAN.md task H.9). If one of them starts passing, unittest reports an
"unexpected success" and the run fails — forcing a review.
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
    Returns set of (chrom, start, end) reported as MANE-validated non-canonical."""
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
    return {(r.chrom, int(r.start), int(r.end)) for r in out.itertuples()}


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

    def test_current_dot_strand_treated_as_minus(self):
        """HISAT2 omits XS for non-canonical junctions without annotation; TieCov then
        writes strand '.', which sample_analysis treats as minus strand."""
        d = tmpdir(); t = strand_fixture(d)
        bed = os.path.join(d, "j.bed")
        write_junction_bed(bed, [(*t["plus"][:3], 150, ".")])
        sa.extract_pair_seqs([bed, os.path.join(d, "genome.fa"), os.path.join(d, "o.txt")], 100)
        row = open(os.path.join(d, "o.txt")).read().splitlines()[1].split("\t")
        self.assertEqual((row[2], row[3]), ("CT", "CC"))  # rc-swapped GG-AG

    @unittest.expectedFailure
    def test_correct_dot_strand_plus_junction_keeps_true_motif(self):
        d = tmpdir(); t = strand_fixture(d)
        bed = os.path.join(d, "j.bed")
        write_junction_bed(bed, [(*t["plus"][:3], 150, ".")])
        sa.extract_pair_seqs([bed, os.path.join(d, "genome.fa"), os.path.join(d, "o.txt")], 100)
        row = open(os.path.join(d, "o.txt")).read().splitlines()[1].split("\t")
        self.assertEqual((row[2], row[3]), ("GG", "AG"))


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
