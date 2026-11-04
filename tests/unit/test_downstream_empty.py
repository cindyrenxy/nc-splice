"""Empty-input handling for flanking, MANE plots and conservation plots, plus the
flanking-window definition (50 bp each side; biological parameter)."""
import os
import unittest

from _fixtures import tmpdir

import flank_conserved_junction as fl
import mane_non_canonical_type_distribution as mnc
import plot_conservation as pc

HEADER = ("chrom\tstart\tend\tdonor-acceptor\tstrand\ttranscript_id\tmatch_type\tobserved_strands\t"
          "count\tcount_same_strand\tcount_unknown_strand\tcount_opposite_strand\n")


class TestFlank(unittest.TestCase):
    def test_empty_csv_gives_empty_bed(self):
        d = tmpdir()
        open(os.path.join(d, "c.csv"), "w").write(HEADER)
        fl.flank(os.path.join(d, "c.csv"), os.path.join(d, "out", "j.bed"), 50)
        self.assertEqual(os.path.getsize(os.path.join(d, "out", "j.bed")), 0)

    def test_windows_are_plus_minus_flank(self):
        d = tmpdir()
        open(os.path.join(d, "c.csv"), "w").write(HEADER + "chr1\t1000\t2000\tGA-AG\t+\tT\tstrand_confirmed\t+\t140\t140\t0\t0\n"
                                                           "chr2\t30\t90\tGA-AG\t+\tT\tunknown_strand\t.\t140\t0\t140\t0\n")
        fl.flank(os.path.join(d, "c.csv"), os.path.join(d, "j.bed"), 50)
        self.assertEqual(open(os.path.join(d, "j.bed")).read().splitlines(), [
            "chr1\t950\t1050\tjunction1_start", "chr1\t1950\t2050\tjunction1_end",
            "chr2\t0\t80\tjunction2_start", "chr2\t40\t140\tjunction2_end"])


class TestPlots(unittest.TestCase):
    def test_conservation_plot_with_empty_blast_output(self):
        d = tmpdir()
        for sp in ("chimp", "mouse"):
            open(os.path.join(d, f"{sp}_blast_results.tsv"), "w").close()
        os.makedirs(os.path.join(d, "fig"))
        pc.plot_conservation_multi_species(d, os.path.join(d, "fig"), 1e-40, 1e-10)
        self.assertEqual(sorted(os.listdir(os.path.join(d, "fig"))), ["chimp_eval.png", "mouse_eval.png"])

    def test_conservation_plot_with_hits(self):
        d = tmpdir(); os.makedirs(os.path.join(d, "fig"))
        hit = "junction1_start::chr1:950-1050\tpt_chr1\t99.0\t100\t1\t0\t1\t100\t951\t1050\t1e-48\t180\n"
        open(os.path.join(d, "chimp_blast_results.tsv"), "w").write(hit)
        open(os.path.join(d, "mouse_blast_results.tsv"), "w").close()
        sel = pc.data_processing(os.path.join(d, "chimp_blast_results.tsv"))
        self.assertEqual(list(sel["type"]), ["donor"])
        pc.plot_conservation_multi_species(d, os.path.join(d, "fig"), 1e-40, 1e-10)
        self.assertEqual(len(os.listdir(os.path.join(d, "fig"))), 2)

    def test_non_canonical_distribution_empty(self):
        import pandas as pd
        d = tmpdir()
        open(os.path.join(d, "filtered_splice_pair_seqs.txt"), "w").write(
            "chrom\tstrand\tdonor\tacceptor\tcount\tattribute\n")
        fig = mnc.extract_validated_junctions(pd.Series(["GA-AG"]), d)
        fig.savefig(os.path.join(d, "x.png"))
        self.assertTrue(os.path.getsize(os.path.join(d, "x.png")) > 0)


if __name__ == "__main__":
    unittest.main()
