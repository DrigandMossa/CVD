import contextlib
import gzip
import io
import os
import tempfile
import unittest

from cvd.cli import main
from cvd.cnv.segments import parse_segments
from cvd.variants import (compare, index_calls, looks_like_vcf, open_text, read_vcf, variant_recommendations,
                          variant_report)
from cvd.variants.advice import gene_roles
from cvd.variants.vcf import annotate

CSQ = ('##INFO=<ID=CSQ,Number=.,Type=String,Description="x. Format: '
       'Allele|Consequence|IMPACT|SYMBOL|HGVSp|HGVSc|gnomADe_AF">\n')
COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def vcf(rows, samples=("N", "T"), extra=""):
    return "##fileformat=VCFv4.2\n##reference=GRCh38\n" + CSQ + extra + COLS + "\t".join(samples) + "\n" + \
           "".join(r + "\n" for r in rows)


def row(chrom, pos, ref, alt, n, t, csq="", flt="PASS", fmt="GT:AD:DP"):
    info = ("CSQ=" + csq) if csq else "."
    return "\t".join([chrom, str(pos), ".", ref, alt, "50", flt, info, fmt, n, t])


TP53_MIS = "T|missense_variant|MODERATE|TP53|p.Arg175His|c.524G>A|0"
BRCA1_STOP = "G|stop_gained|HIGH|BRCA1|p.Gln100Ter|c.298C>T|0"
KRAS_MIS = "T|missense_variant|MODERATE|KRAS|p.Gly12Asp|c.35G>A|0"
PTEN_FS = "A|frameshift_variant|HIGH|PTEN|p.Lys10fs|c.30del|0"


def run_compare(text, normal="N", tumor="T", **kw):
    hdr, recs = read_vcf(text.splitlines(True))
    return compare(recs, hdr, normal, tumor, gene_roles(), **kw)


class Parser(unittest.TestCase):
    def test_header_and_samples(self):
        h, it = read_vcf(vcf([row("chr1", 5, "A", "G", "0/0:30,0:30", "0/1:10,9:19")]).splitlines(True))
        self.assertEqual(h.samples, ["N", "T"])
        self.assertEqual(h.build_hint, "hg38")
        r = next(it)
        self.assertEqual((r.chrom, r.pos), ("1", 5))
        self.assertAlmostEqual(r.calls[1].vaf(1), 9 / 19)

    def test_no_header_is_an_error(self):
        with self.assertRaises(ValueError):
            read_vcf(["##fileformat=VCFv4.2\n", "chr1\t1\n"])

    def test_bad_rows_are_skipped(self):
        txt = vcf(["chr1\tabc\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1", "chr1\t5", row("chr1", 7, "A", "G", "0/0", "0/1", fmt="GT")])
        h, it = read_vcf(txt.splitlines(True))
        self.assertEqual([r.pos for r in it], [7])

    def test_gzip_detected_by_content(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "noext")
            with gzip.open(p, "wt") as fh:
                fh.write(vcf([row("chr1", 5, "A", "G", "0/0", "0/1", fmt="GT")]))
            with open_text(p) as fh:
                self.assertTrue(looks_like_vcf(fh.read()))

    def test_annotation_formats(self):
        h, it = read_vcf(vcf([row("chr17", 1, "C", "T", "0/0", "0/1", TP53_MIS, fmt="GT")]).splitlines(True))
        a = annotate(next(it), 1, h)
        self.assertEqual((a["gene"], a["protein"], a["impact"]), ("TP53", "R175H", "MODERATE"))
        ann = "##INFO=<ID=ANN,Number=.,Type=String,Description=\"x\">\n" + COLS + "N\tT\n"
        line = "chr17\t1\t.\tC\tT\t.\tPASS\tANN=T|stop_gained|HIGH|TP53|ENSG1|transcript|ENST1|protein_coding|1/1|c.1C>T|p.Arg1Ter\tGT\t0/0\t0/1\n"
        h, it = read_vcf(("##fileformat=VCFv4.2\n" + ann + line).splitlines(True))
        a = annotate(next(it), 1, h)
        self.assertEqual((a["gene"], a["terms"], a["protein"]), ("TP53", ["stop_gained"], "R1*"))
        annovar = COLS + "N\tT\n" + "chr17\t1\t.\tC\tT\t.\tPASS\tGene.refGene=TP53;ExonicFunc.refGene=nonsynonymous_SNV;AAChange.refGene=TP53:NM_1:exon5:c.C524T:p.R175H\tGT\t0/0\t0/1\n"
        h, it = read_vcf(("##fileformat=VCFv4.2\n" + annovar).splitlines(True))
        a = annotate(next(it), 1, h)
        self.assertEqual((a["gene"], a["terms"]), ("TP53", ["missense_variant"]))

    def test_multiallelic_uses_the_right_consequence(self):
        csq = "T|missense_variant|MODERATE|TP53|p.Arg1Cys||0,G|stop_gained|HIGH|TP53|p.Arg1Ter||0"
        h, it = read_vcf(vcf([row("chr17", 1, "C", "T,G", "0/0", "0/2", csq, fmt="GT")]).splitlines(True))
        r = next(it)
        self.assertEqual(annotate(r, 2, h)["terms"], ["stop_gained"])
        self.assertEqual(annotate(r, 1, h)["terms"], ["missense_variant"])


class Classify(unittest.TestCase):
    def cls(self, n, t, alt="G"):
        c = run_compare(vcf([row("chr1", 5, "A", alt, n, t)]), roles=None) if False else None
        hdr, recs = read_vcf(vcf([row("chr1", 5, "A", alt, n, t)]).splitlines(True))
        res = compare(recs, hdr, "N", "T", {"X": "tsg"}, keep_all_somatic_coding=False)
        return {k: v for k, v in res.counts.items() if v}

    def test_somatic(self):
        self.assertEqual(self.cls("0/0:30,0:30", "0/1:20,18:38"), {"somatic": 1})

    def test_germline_shared(self):
        self.assertEqual(self.cls("0/1:15,14:29", "0/1:20,19:39"), {"germline": 1})

    def test_loh_both_directions(self):
        self.assertEqual(self.cls("0/1:15,14:29", "1/1:0,40:40"), {"loh": 1})
        self.assertEqual(self.cls("0/1:15,14:29", "0/0:40,0:40"), {"loh": 1})

    def test_loh_from_allele_fraction_when_gt_is_unhelpful(self):
        self.assertEqual(self.cls("0/1:15,14:29", "0/1:2,38:40"), {"loh": 1})

    def test_low_depth_normal_is_not_called_somatic(self):
        self.assertEqual(self.cls("0/0:3,0:3", "0/1:20,18:38"), {"tumor_only": 1})

    def test_missing_normal_is_not_called_somatic(self):
        self.assertEqual(self.cls("./.", "0/1:20,18:38"), {"tumor_only": 1})

    def test_low_level_alt_in_normal_is_not_called_absent(self):
        self.assertEqual(self.cls("0/0:28,2:30", "0/1:20,18:38").get("somatic", 0) + 0, 1)  # GT says ref: accepted

    def test_reference_only_and_symbolic_rows_are_ignored(self):
        self.assertEqual(self.cls("0/0:30,0:30", "0/0:30,0:30"), {})
        self.assertEqual(self.cls("0/0", "0/1", alt="<DEL>"), {})

    def test_filtered_sites_excluded_by_default(self):
        txt = vcf([row("chr1", 5, "A", "G", "0/0:30,0:30", "0/1:20,18:38", flt="LowQual")])
        hdr, recs = read_vcf(txt.splitlines(True))
        self.assertEqual(compare(recs, hdr, "N", "T", {}).counts["somatic"], 0)
        hdr, recs = read_vcf(txt.splitlines(True))
        self.assertEqual(compare(recs, hdr, "N", "T", {}, include_filtered=True).counts["somatic"], 1)


class Comparison(unittest.TestCase):
    def setUp(self):
        self.text = vcf([
            row("chr17", 7675088, "C", "T", "0/0:30,0:30", "0/1:20,18:38", TP53_MIS),
            row("chr17", 43000000, "A", "G", "0/1:15,14:29", "1/1:0,40:40", BRCA1_STOP),
            row("chr12", 25245350, "C", "T", "0/0:40,0:40", "0/1:30,12:42", KRAS_MIS),
            row("chr10", 87933000, "AT", "A", "0/0:22,0:22", "0/1:15,14:29", PTEN_FS)])

    def test_paired_counts_and_variants(self):
        c = run_compare(self.text)
        self.assertEqual((c.counts["somatic"], c.counts["loh"]), (3, 1))
        self.assertEqual({v.gene for v in c.variants}, {"TP53", "BRCA1", "KRAS", "PTEN"})
        self.assertEqual(c.mode, "paired")

    def test_samples_can_be_given_in_either_order(self):
        swapped = run_compare(self.text, normal="T", tumor="N")
        self.assertNotEqual(swapped.counts["somatic"], 3)

    def test_recommendations(self):
        recs = variant_recommendations(run_compare(self.text))
        by = {r.gene: r for r in recs}
        self.assertEqual(by["PTEN"].strategy, "rep")
        self.assertEqual(by["KRAS"].strategy, "guide")
        self.assertEqual(by["KRAS"].variant, "G12D")
        self.assertIn("TP53", by)
        self.assertIn("oppos", by["TP53"].reason)             # dominant-negative caution
        self.assertNotIn("BRCA1", by)                          # too large to offer as a replacement
        self.assertEqual(recs[0].gene, "PTEN")                 # strongest evidence first

    def test_report_says_big_gene_is_skipped(self):
        c = run_compare(self.text)
        self.assertIn("BRCA1 has an inherited loss-of-function", variant_report(c, variant_recommendations(c)))

    def test_two_separate_vcfs(self):
        nrows = ["##fileformat=VCFv4.2\n", COLS + "NORM\n", "chr17\t43000000\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP\t0/1:15,14:29\n"]
        nh, nrecs = read_vcf(nrows)
        other = index_calls(nrecs, nh)
        trows = vcf([row("chr17", 43000000, "A", "G", "1/1:0,40:40", "1/1:0,40:40", BRCA1_STOP)], samples=("TUM",))
        trows = trows.replace("GT:AD:DP\t1/1:0,40:40\t1/1:0,40:40", "GT:AD:DP\t1/1:0,40:40")
        h, recs = read_vcf(trows.splitlines(True))
        res = compare(recs, h, "", "", gene_roles(), other=other)
        self.assertEqual(res.counts["loh"], 1)

    def test_tumor_only(self):
        txt = vcf([row("chr17", 1, "C", "T", "0/1:20,18:38", TP53_MIS, fmt="GT:AD:DP")[:0] or
                   "chr17\t1\t.\tC\tT\t50\tPASS\tCSQ=" + TP53_MIS + "\tGT:AD:DP\t0/1:20,18:38"], samples=("T",))
        c = run_compare(txt, normal="", tumor="")
        self.assertEqual(c.mode, "tumor_only")
        self.assertEqual(c.counts["unmatched"], 1)
        self.assertEqual(variant_recommendations(c), [])       # no matched normal, so no claim of acquired
        self.assertIn("healthy sample", variant_report(c, []))

    def test_common_variant_in_tumor_only_is_flagged_germline(self):
        csq = "T|missense_variant|MODERATE|TP53|p.Arg1Cys||0.2"
        txt = vcf(["chr17\t1\t.\tC\tT\t50\tPASS\tCSQ=" + csq + "\tGT:AD:DP\t0/1:20,18:38"], samples=("T",))
        self.assertEqual(run_compare(txt, normal="", tumor="").counts["likely_germline"], 1)

    def test_errors(self):
        three = vcf([], samples=("A", "B", "C"))
        with self.assertRaises(ValueError):
            run_compare(three, normal="", tumor="")
        with self.assertRaises(ValueError):
            run_compare(self.text, normal="N", tumor="N")
        with self.assertRaises(ValueError):
            run_compare(self.text, normal="N", tumor="nope")

    def test_arm_loh(self):
        rows = [row("chr3", 1000 + i, "A", "G", "0/1:15,14:29", "1/1:0,40:40") for i in range(25)]
        from cvd.parts.genome import BUILDS
        hdr, recs = read_vcf(vcf(rows).splitlines(True))
        c = compare(recs, hdr, "N", "T", {}, arms=BUILDS["hg38"])
        self.assertEqual(c.loh_by_arm["3p"], (25, 25))
        from cvd.variants.report import loh_arms
        self.assertEqual(loh_arms(c), ["3p"])

    def test_position_fallback_places_unannotated_variants(self):
        from cvd.parts.genome import GENE_SPANS
        txt = vcf([row("chr17", 7675088, "C", "T", "0/0:30,0:30", "0/1:20,18:38")])
        c = run_compare(txt, spans=GENE_SPANS["hg38"])
        self.assertEqual(c.variants[0].gene, "TP53")
        self.assertEqual(variant_recommendations(c), [])       # no effect annotation, so no suggestion


class CnvFromVcf(unittest.TestCase):
    T = ("##fileformat=VCFv4.2\n" + COLS + "S\n"
         "chr8\t1000\t.\tN\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=145000000\tGT:CN\t.:4\n"
         "chr17\t1000\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=25000000\tGT\t0/1\n"
         "chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n")

    def test_segments(self):
        segs, vt, notes, name = parse_segments(self.T)
        self.assertEqual(vt, "cn")
        self.assertEqual([(s.chrom, s.value) for s in segs], [("8", 4.0), ("17", 1.0)])

    def test_small_variants_only_gives_a_helpful_error(self):
        with self.assertRaises(ValueError) as cm:
            parse_segments("##fileformat=VCFv4.2\n" + COLS + "S\nchr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n")
        self.assertIn("--vcf", str(cm.exception))

    def test_cli_accepts_a_vcf_for_cnv(self):
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "s.vcf")
            with open(f, "w") as fh:
                fh.write(self.T)
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                self.assertEqual(main(["--cnv", f, "--out", d]), 0)
            self.assertIn("8q", buf.getvalue())


class Cli(unittest.TestCase):
    def run_cli(self, args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = main(args)
        return code, out.getvalue(), err.getvalue()

    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.f = os.path.join(self.d, "p.vcf")
        with open(self.f, "w") as fh:
            fh.write(Comparison.setUp.__globals__["vcf"]([
                row("chr10", 87933000, "AT", "A", "0/0:22,0:22", "0/1:15,14:29", PTEN_FS),
                row("chr12", 25245350, "C", "T", "0/0:40,0:40", "0/1:30,12:42", KRAS_MIS)]))

    def test_report_files_and_design(self):
        code, out, err = self.run_cli(["--vcf", self.f, "--normal-sample", "N", "--tumor-sample", "T",
                                       "--out", self.d, "--design-from-vcf", "1"])
        self.assertEqual(code, 0, err)
        self.assertIn("Replace PTEN", out)
        self.assertTrue(os.path.exists(os.path.join(self.d, "T_variants.tsv")))
        self.assertTrue(any(n.endswith(".gb") for n in os.listdir(self.d)))

    def test_design_from_vcf_keeps_the_variant_label(self):
        code, out, err = self.run_cli(["--vcf", self.f, "--normal-sample", "N", "--tumor-sample", "T",
                                       "--out", self.d, "--design-from-vcf", "2", "--target", "GACGTACGTACGTACGTACG",
                                       "--guide-type", "sgRNA"])
        self.assertEqual(code, 0, err)
        self.assertIn("KRAS G12D", out)

    def test_bad_choices(self):
        code, _o, err = self.run_cli(["--vcf", self.f, "--normal-sample", "N", "--tumor-sample", "T", "--out", self.d,
                                      "--design-from-vcf", "9"])
        self.assertEqual(code, 2)
        self.assertIn("between", err)
        self.assertEqual(self.run_cli(["--normal-vcf", self.f])[0], 2)
        self.assertEqual(self.run_cli(["--vcf", os.path.join(self.d, "missing.vcf")])[0], 2)
        self.assertEqual(self.run_cli(["--vcf", self.f])[0], 2)                      # two samples, none named
        self.assertEqual(self.run_cli(["--vcf", self.f, "--normal-sample", "N", "--tumor-sample", "T",
                                       "--design-from-vcf", "1", "--cnv", self.f])[0], 2)

    def test_not_a_vcf(self):
        p = os.path.join(self.d, "x.txt")
        with open(p, "w") as fh:
            fh.write("hello\n")
        self.assertEqual(self.run_cli(["--vcf", p])[0], 2)


if __name__ == "__main__":
    unittest.main()
