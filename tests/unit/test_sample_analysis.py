"""Threshold boundary, configurable threshold, cache correctness, empty inputs."""
import os
import time
import unittest

from _fixtures import mane_sites, strand_fixture, tmpdir, write_junction_bed

import sample_analysis as sa


def seq_counts(path):
    return [int(l.split("\t")[4]) for l in open(path).read().splitlines()[1:]]


class TestThreshold(unittest.TestCase):
    def setUp(self):
        self.d = tmpdir(); t = strand_fixture(self.d)
        self.bed = os.path.join(self.d, "j.bed")
        # three distinct structural junctions (records of one junction would be summed)
        write_junction_bed(self.bed, [("chrT", 100, 150, 99, "+"), ("chrT", 160, 210, 100, "+"),
                                      ("chrT", 300, 350, 101, "+")])
        self.out = os.path.join(self.d, "o.txt")

    def test_default_threshold_is_inclusive_100(self):
        sa.extract_pair_seqs([self.bed, os.path.join(self.d, "genome.fa"), self.out], 100)
        self.assertEqual(seq_counts(self.out), [100, 101])

    def test_threshold_is_configurable(self):
        sa.extract_pair_seqs([self.bed, os.path.join(self.d, "genome.fa"), self.out], 101)
        self.assertEqual(seq_counts(self.out), [101])


class TestAggregation(unittest.TestCase):
    """Read support is summed over TieCov XS records of one structural junction
    before the threshold (one read belongs to exactly one XS record)."""
    def run_rows(self, rows, threshold=100):
        d = tmpdir(); strand_fixture(d)
        bed, out = os.path.join(d, "j.bed"), os.path.join(d, "o.txt")
        write_junction_bed(bed, rows)
        sa.extract_pair_seqs([bed, os.path.join(d, "genome.fa"), out], threshold)
        import pandas as pd
        return pd.read_csv(out, sep="\t")

    def test_split_records_below_threshold_pass_when_summed(self):
        df = self.run_rows([("chrT", 30, 60, 60, "+"), ("chrT", 30, 60, 50, ".")])
        self.assertEqual(len(df), 1)
        r = df.iloc[0]
        self.assertEqual((r["count"], r.strand, r.xs_strands, r.donor + "-" + r.acceptor),
                         (110, "+", "+,.", "GG-AG"))
        self.assertIn("JUNC00000001,JUNC00000002", r.attribute)

    def test_summed_support_below_threshold_dropped(self):
        df = self.run_rows([("chrT", 30, 60, 60, "+"), ("chrT", 30, 60, 39, ".")])
        self.assertTrue(df.empty)

    def test_all_three_xs_states_summed(self):
        df = self.run_rows([("chrT", 220, 250, 40, "+"), ("chrT", 220, 250, 40, "-"),
                            ("chrT", 220, 250, 40, ".")])
        r = df.iloc[0]
        # '+' and '-' both present: no XS consensus, no single motif
        self.assertEqual((r["count"], r.strand, r.xs_strands, r.donor), (120, ".", "+,-,.", "."))
        self.assertEqual((r.motif_if_plus, r.motif_if_minus), ("CT-CC", "GG-AG"))

    def test_distinct_junctions_not_combined(self):
        df = self.run_rows([("chrT", 30, 60, 60, "+"), ("chrT", 30, 61, 60, "+"),
                            ("chrT", 29, 60, 60, ".")])
        self.assertTrue(df.empty)


def make_mode_dirs(d, rows):
    """One junction dir per alignment mode x style; returns {name: (bed, dir)}."""
    t = strand_fixture(d)
    dirs = {}
    for m in ["rd", "re", "nd", "ne"]:
        jdir = os.path.join(d, m)
        bed = os.path.join(jdir, "filtered.out.junctions.bed")
        write_junction_bed(bed, rows(t))
        dirs[m] = (bed, jdir)
    with open(os.path.join(d, "mane.csv"), "w") as fh:
        fh.write("donor-acceptor\tcount\tfreq\nGG-AG\t2\t100\n")
    return dirs


class TestCache(unittest.TestCase):
    def test_regenerates_when_seqs_deleted(self):
        """Regression: Snakemake deletes declared *_seqs.txt before a rerun; the old
        cache check (analysis CSV only) then skipped regenerating them."""
        d = tmpdir()
        bed, jdir = make_mode_dirs(d, lambda t: [(*t["plus"][:3], 150, "+")])["re"]
        g = os.path.join(d, "genome.fa")
        sa.read_analysis_result(bed, jdir, g, 100)
        os.remove(os.path.join(jdir, "filtered_splice_pair_seqs.txt"))
        sa.read_analysis_result(bed, jdir, g, 100)
        self.assertTrue(os.path.exists(os.path.join(jdir, "filtered_splice_pair_seqs.txt")))

    def test_regenerates_when_junction_bed_newer(self):
        d = tmpdir()
        bed, jdir = make_mode_dirs(d, lambda t: [(*t["plus"][:3], 150, "+")])["rd"]
        g = os.path.join(d, "genome.fa")
        first = sa.read_analysis_result(bed, jdir, g, 100)
        time.sleep(1.1)
        t = strand_fixture(d)
        write_junction_bed(bed, [(*t["plus"][:3], 300, "+")])
        second = sa.read_analysis_result(bed, jdir, g, 100)
        self.assertEqual(int(first["count"].sum()), 150)
        self.assertEqual(int(second["count"].sum()), 300)

    def test_uses_cache_when_current(self):
        d = tmpdir()
        bed, jdir = make_mode_dirs(d, lambda t: [(*t["plus"][:3], 150, "+")])["rd"]
        g = os.path.join(d, "genome.fa")
        sa.read_analysis_result(bed, jdir, g, 100)
        seqs = os.path.join(jdir, "filtered_splice_pair_seqs.txt")
        m1 = os.path.getmtime(seqs)
        time.sleep(1.1)
        sa.read_analysis_result(bed, jdir, g, 100)
        self.assertEqual(os.path.getmtime(seqs), m1)

    def test_regenerates_seqs_in_old_format(self):
        """A seqs file written before S.2 (no motif candidate columns) is not reused."""
        d = tmpdir()
        bed, jdir = make_mode_dirs(d, lambda t: [(*t["plus"][:3], 150, "+")])["re"]
        g = os.path.join(d, "genome.fa")
        sa.read_analysis_result(bed, jdir, g, 100)
        seqs = os.path.join(jdir, "filtered_splice_pair_seqs.txt")
        rows = open(seqs).read().splitlines()
        old = ["\t".join(r.split("\t")[:6]) for r in rows]
        open(seqs, "w").write("\n".join(old) + "\n")
        sa.read_analysis_result(bed, jdir, g, 100)
        self.assertEqual(open(seqs).readline(), sa.SEQS_HEADER)

    def test_regenerates_when_mane_sites_newer(self):
        d = tmpdir()
        bed, jdir = make_mode_dirs(d, lambda t: [(*t["plus"][:3], 150, ".")])["rd"]
        g, sites = os.path.join(d, "genome.fa"), mane_sites(d)
        seqs = os.path.join(jdir, "filtered_splice_pair_seqs.txt")
        sa.read_analysis_result(bed, jdir, g, 100, sites)
        m1 = os.path.getmtime(seqs)
        time.sleep(1.1)
        os.utime(sites)
        sa.read_analysis_result(bed, jdir, g, 100, sites)
        self.assertGreater(os.path.getmtime(seqs), m1)


def run_main(d, bed, outdir, mode, style, fig_prefix):
    import sys
    argv = sys.argv
    try:
        sys.argv = ["sample_analysis.py", "--junctions", bed, "--outdir", outdir,
                    "--genome", os.path.join(d, "genome.fa"),
                    "--mane-analysis", os.path.join(d, "mane.csv"),
                    "--mane-sites", mane_sites(d),
                    "--heatmap", os.path.join(d, "fig", f"{fig_prefix}_heatmap.png"),
                    "--barplot", os.path.join(d, "fig", f"{fig_prefix}_barplot.png"),
                    "--alignment-mode", mode, "--style", style]
        sa.main()
    finally:
        sys.argv = argv


class TestSingleMode(unittest.TestCase):
    def test_main_with_no_junctions_writes_both_figures(self):
        d = tmpdir()
        bed, jdir = make_mode_dirs(d, lambda t: [])["ne"]
        run_main(d, bed, jdir, "no_ref", "edge_matching", "ne")
        self.assertEqual(sorted(os.listdir(os.path.join(d, "fig"))), ["ne_barplot.png", "ne_heatmap.png"])

    def test_one_mode_runs_without_the_other(self):
        """no_ref analysis needs only its own junction BED: no ref directory exists."""
        d = tmpdir(); t = strand_fixture(d)
        open(os.path.join(d, "mane.csv"), "w").write("donor-acceptor\tcount\tfreq\nGG-AG\t2\t100\n")
        bed = os.path.join(d, "only_no_ref", "filtered.out.junctions.bed")
        write_junction_bed(bed, [(*t["plus"][:3], 150, ".")])
        out = os.path.join(d, "elsewhere")
        run_main(d, bed, out, "no_ref", "default", "nd")
        self.assertEqual(sorted(os.listdir(out)), ["filtered_splice_pair_analysis.csv",
                                                   "filtered_splice_pair_selected.csv",
                                                   "filtered_splice_pair_seqs.txt"])
        self.assertEqual(seq_counts(os.path.join(out, "filtered_splice_pair_seqs.txt")), [150])

    def test_alignment_mode_and_style_are_labels_only(self):
        """The same junction BED gives byte-identical tables whatever the mode/style label."""
        d = tmpdir()
        dirs = make_mode_dirs(d, lambda t: [(*t["plus"][:3], 150, "."), (*t["minus"][:3], 120, "-")])
        bed = dirs["rd"][0]
        outs = {}
        for mode, style in [("ref", "default"), ("no_ref", "edge_matching")]:
            outs[mode] = os.path.join(d, f"out_{mode}")
            run_main(d, bed, outs[mode], mode, style, mode)
        for f in ("filtered_splice_pair_seqs.txt", "filtered_splice_pair_analysis.csv",
                  "filtered_splice_pair_selected.csv"):
            self.assertEqual(open(os.path.join(outs["ref"], f)).read(),
                             open(os.path.join(outs["no_ref"], f)).read(), f)


if __name__ == "__main__":
    unittest.main()
