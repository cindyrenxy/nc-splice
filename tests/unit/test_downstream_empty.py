"""Empty-input handling for flanking, MANE plots and conservation plots, plus the
flanking-window definition (50 bp each side; biological parameter)."""
import os
import unittest

from _fixtures import tmpdir

import flank_conserved_junction as fl
import mane_non_canonical_type_distribution as mnc
import plot_conservation as pc

HEADER = ("chrom\tstart\tend\tdonor-acceptor\tstrand\ttranscript_id\tcount\t"
          "xs_strand\txs_strands\txs_agrees_with_mane\n")


class TestFlank(unittest.TestCase):
    def test_empty_csv_gives_empty_bed(self):
        d = tmpdir()
        open(os.path.join(d, "c.csv"), "w").write(HEADER)
        fl.flank(os.path.join(d, "c.csv"), os.path.join(d, "out", "j.bed"), 50)
        self.assertEqual(os.path.getsize(os.path.join(d, "out", "j.bed")), 0)

    def test_windows_are_plus_minus_flank(self):
        d = tmpdir()
        open(os.path.join(d, "c.csv"), "w").write(HEADER + "chr1\t1000\t2000\tGA-AG\t+\tT\t140\t+\t+\tTrue\n"
                                                           "chr2\t30\t90\tGA-AG\t+\tT\t140\t.\t.\tFalse\n")
        fl.flank(os.path.join(d, "c.csv"), os.path.join(d, "j.bed"), 50)
        self.assertEqual(open(os.path.join(d, "j.bed")).read().splitlines(), [
            "chr1\t950\t1050\tjunction1_start", "chr1\t1950\t2050\tjunction1_end",
            "chr2\t0\t80\tjunction2_start", "chr2\t40\t140\tjunction2_end"])


def junction_table(d, strands=("+",)):
    """conserved_non_canonical.csv with one row per junction (row N = junctionN)."""
    rows = "".join(f"chr1\t{1000 * i}\t{1000 * i + 500}\tGA-AG\t{s}\tT\t140\t.\t.\tFalse\n"
                   for i, s in enumerate(strands, 1))
    open(os.path.join(d, "conserved_non_canonical.csv"), "w").write(HEADER + rows)
    return os.path.join(d, "conserved_non_canonical.csv")


def conservation_plot(d):
    """plot_conservation for one mode: explicit BLAST tables in, figure paths out."""
    pc.plot_conservation_multi_species(
        os.path.join(d, "chimp_blast_results.tsv"), os.path.join(d, "mouse_blast_results.tsv"),
        junction_table(d), os.path.join(d, "fig", "chimp_eval.png"),
        os.path.join(d, "fig", "mouse_eval.png"), pc.SUBTITLE["ref"], 1e-40, 1e-10)


class TestPlots(unittest.TestCase):
    def test_conservation_plot_with_empty_blast_output(self):
        d = tmpdir()
        for sp in ("chimp", "mouse"):
            open(os.path.join(d, f"{sp}_blast_results.tsv"), "w").close()
        conservation_plot(d)
        self.assertEqual(sorted(os.listdir(os.path.join(d, "fig"))), ["chimp_eval.png", "mouse_eval.png"])

    def test_conservation_plot_with_hits(self):
        d = tmpdir()
        hit = "junction1_start::chr1:950-1050\tpt_chr1\t99.0\t100\t1\t0\t1\t100\t951\t1050\t1e-48\t180\n"
        open(os.path.join(d, "chimp_blast_results.tsv"), "w").write(hit)
        open(os.path.join(d, "mouse_blast_results.tsv"), "w").close()
        sel = pc.data_processing(os.path.join(d, "chimp_blast_results.tsv"),
                                 pc.junction_strands(junction_table(d)))
        self.assertEqual(list(sel["type"]), ["donor"])
        conservation_plot(d)
        self.assertEqual(len(os.listdir(os.path.join(d, "fig"))), 2)

    def test_site_type_follows_strand(self):
        """Intron start is the donor on + and the acceptor on -; end the reverse."""
        d = tmpdir()
        open(os.path.join(d, "chimp_blast_results.tsv"), "w").write("".join(
            f"junction{n}_{side}::chr1:1-100\tpt_chr1\t99.0\t100\t1\t0\t1\t100\t1\t100\t{e}\t180\n"
            for n, side, e in [(1, "start", "1e-48"), (1, "end", "2e-47"),
                               (2, "start", "3e-46"), (2, "end", "4e-45")]))
        sel = pc.data_processing(os.path.join(d, "chimp_blast_results.tsv"),
                                 pc.junction_strands(junction_table(d, ("+", "-"))))
        self.assertEqual(list(zip(sel["junction_num"], sel["type"])), [
            (1, "donor"), (1, "acceptor"), (2, "acceptor"), (2, "donor")])
        for got, want in zip(sel["evalue"], [1e-48, 2e-47, 3e-46, 4e-45]):
            self.assertAlmostEqual(got / want, 1.0, places=12)   # E-values unchanged

    def test_site_type_without_strand_is_an_error(self):
        d = tmpdir()
        open(os.path.join(d, "chimp_blast_results.tsv"), "w").write(
            "junction1_start::chr1:1-100\tpt_chr1\t99.0\t100\t1\t0\t1\t100\t1\t100\t1e-48\t180\n")
        with self.assertRaises(ValueError):
            pc.data_processing(os.path.join(d, "chimp_blast_results.tsv"),
                               pc.junction_strands(junction_table(d, (".",))))

    def test_non_canonical_distribution_empty(self):
        import pandas as pd
        d = tmpdir()
        open(os.path.join(d, "filtered_splice_pair_seqs.txt"), "w").write(
            "chrom\tstrand\tdonor\tacceptor\tcount\tattribute\n")
        fig = mnc.extract_validated_junctions(pd.Series(["GA-AG"]),
                                              os.path.join(d, "filtered_splice_pair_seqs.txt"),
                                              mnc.TITLE["no_ref"])
        fig.savefig(os.path.join(d, "x.png"))
        self.assertTrue(os.path.getsize(os.path.join(d, "x.png")) > 0)


if __name__ == "__main__":
    unittest.main()
