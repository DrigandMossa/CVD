"""Regression tests for problems found in the December audit.

Each test failed before its fix.
"""
import contextlib
import io
import os
import tempfile
import unittest

from cvd.cli import main
from cvd.cnv.analysis import analyze_aneuploidy
from cvd.cnv.segments import norm_chrom, parse_segments
from cvd.design.builder import build_design
from cvd.export.files import write_outputs
from cvd.model import Config

HEAD = "chrom\tstart\tend\tlog2\n"


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        status = main(argv)
    return status, out.getvalue(), err.getvalue()


class SegmentFiles(unittest.TestCase):
    def test_nan_and_infinite_values_are_skipped_not_turned_into_arm_calls(self):
        text = HEAD + "chr1\t1\t248000000\tnan\nchr2\t1\t242000000\tinf\nchr3\t1\t198000000\t-0.6\n"
        segs, vt, notes, _ = parse_segments(text)
        self.assertEqual([s.chrom for s in segs], ["3"])
        self.assertTrue(any("2 row(s) could not be read" in n for n in notes))
        r = analyze_aneuploidy(segs, "hg38", vt, None, False, 0.2, -0.2, "", notes)
        for arm in r.arms:
            self.assertFalse(arm.mean_lr != arm.mean_lr, "NaN reached arm %s" % arm.arm)   # NaN != NaN

    def test_a_file_of_only_nan_values_is_refused(self):
        with self.assertRaises(ValueError):
            parse_segments(HEAD + "chr1\t1\t100\tnan\n")

    def test_odd_unicode_digits_in_a_chromosome_name_do_not_crash(self):
        self.assertIsNone(norm_chrom("²"))
        self.assertIsNone(norm_chrom("chr٣"))
        self.assertEqual(norm_chrom("chr7"), "7")
        self.assertEqual(norm_chrom("23"), "X")

    def test_overlapping_segments_are_reported(self):
        text = HEAD + "chr1\t1\t200000000\t0.5\nchr1\t100000000\t248000000\t0.5\n"
        _, _, notes, _ = parse_segments(text)
        self.assertTrue(any("overlap" in n for n in notes))

    def test_clean_files_get_no_overlap_note(self):
        text = HEAD + "chr1\t1\t100000000\t0.5\nchr1\t100000001\t248000000\t0.5\n"
        _, _, notes, _ = parse_segments(text)
        self.assertFalse(any("overlap" in n for n in notes))


class SeqArgument(unittest.TestCase):
    def test_a_mistyped_file_name_is_an_error_not_a_junk_sequence(self):
        status, _, err = run(["--seq", "/no/such/file.fasta", "--out", tempfile.mkdtemp()])
        self.assertEqual(status, 2)
        self.assertIn("not an existing file", err)

    def test_a_real_sequence_still_works(self):
        status, out, _ = run(["--seq", "ATGGCTAAAGGT", "--out", tempfile.mkdtemp()])
        self.assertEqual(status, 0)
        self.assertIn("12 bp", out)

    def test_fasta_text_with_a_header_still_works(self):
        status, _, _ = run(["--seq", ">my gene\nATGGCTAAAGGT\n", "--out", tempfile.mkdtemp()])
        self.assertEqual(status, 0)

    def test_a_file_still_works(self):
        d = tempfile.mkdtemp()
        path = os.path.join(d, "g.fasta")
        with open(path, "w") as fh:
            fh.write(">g\nATGGCTAAAGGT\n")
        status, out, _ = run(["--seq", path, "--out", d])
        self.assertEqual(status, 0)
        self.assertIn("12 bp", out)


class Exports(unittest.TestCase):
    def test_a_very_long_name_still_writes_files(self):
        d = tempfile.mkdtemp()
        paths = write_outputs(build_design(Config(name="x" * 400)), d)
        self.assertEqual(len(paths), 4)
        for p in paths:
            self.assertTrue(os.path.getsize(p) > 0)
            self.assertLessEqual(len(os.path.basename(p)), 110)

    def test_dots_only_name_does_not_make_a_hidden_or_parent_file(self):
        d = tempfile.mkdtemp()
        for p in write_outputs(build_design(Config(name="..")), d):
            self.assertEqual(os.path.dirname(p), d)
            self.assertFalse(os.path.basename(p).startswith("."))

    def test_path_like_names_stay_inside_the_folder(self):
        d = tempfile.mkdtemp()
        for p in write_outputs(build_design(Config(name="../../evil")), d):
            self.assertEqual(os.path.dirname(os.path.abspath(p)), os.path.abspath(d))


class ExportOptions(unittest.TestCase):
    def test_export_options_alone_writes_every_option(self):
        d = tempfile.mkdtemp()
        status, out, _ = run(["--export-options", "--out", d])
        self.assertEqual(status, 0)
        folders = sorted(f for f in os.listdir(d) if f.startswith("option"))
        self.assertEqual(len(folders), 6)
        self.assertTrue(any(f.endswith("_vector_options.txt") for f in os.listdir(d)))


if __name__ == "__main__":
    unittest.main()
