import unittest

from cvd.cnv.analysis import analyze_aneuploidy
from cvd.cnv.patterns import find_focal_amplifications, find_rearrangement_clusters
from cvd.model import Config, Segment
from cvd.design.builder import build_design
from cvd.parts.cautions import strategy_cautions
from cvd.ranking.engine import rank_vector_options
from cvd.ranking.durability import durability_points


def segs(rows):
    out = []
    for c, s, e, v in rows:
        out.append((c, s, e, v))
    return out


class Cautions(unittest.TestCase):
    def texts(self, strat, gene, vector="aav"):
        return " ".join(t for _l, t in strategy_cautions(strat, gene, vector))

    def test_rep_warns_about_ptm(self):
        t = self.texts("rep", "TP53")
        self.assertIn("does not by itself restore its function", t)
        self.assertIn("phosphorylation", t)

    def test_sui_names_cell_not_dying(self):
        t = self.texts("sui", "HSV-TK")
        self.assertIn("not die", t.lower().replace("does not", "not"))

    def test_flag_names_inhibitory_ligands(self):
        t = self.texts("flag", "ULBP2")
        for w in ("CLEC2D", "ADAM"):
            self.assertIn(w, t)

    def test_lenti_has_integration_note(self):
        self.assertIn("integrat", self.texts("rep", "TP53", "lenti").lower())

    def test_builder_includes_cautions(self):
        d = build_design(Config(strategy="sui", gene="HSV-TK", vector="lenti"))
        self.assertTrue(any("integrat" in m[1].lower() for m in d.messages))


class Evidence(unittest.TestCase):
    def test_slamf7_not_listed_as_inhibitory(self):
        from cvd.parts.genome import INHIBITORY_ARM_NOTES
        from cvd.parts.cautions import INHIBITORY_LIGANDS
        self.assertNotIn("SLAMF7", INHIBITORY_LIGANDS)
        for arm, kind, what, _why in INHIBITORY_ARM_NOTES:
            self.assertNotIn("SLAMF7", what)

    def test_positions_match_read_values(self):
        from cvd.parts.genome import FOCAL_ONCOGENES
        self.assertEqual(FOCAL_ONCOGENES["MYC"][1]["hg38"], 127_735_434)
        self.assertEqual(FOCAL_ONCOGENES["EGFR"][1]["hg19"], 55_086_710)
        self.assertEqual(FOCAL_ONCOGENES["MYCN"][1]["hg38"], 15_940_550)

    def test_no_shedding_cuts_both_ways(self):
        from cvd.parts.cautions import FLAG_GENERAL
        self.assertNotIn("cuts both ways", FLAG_GENERAL)


class Durability(unittest.TestCase):
    def test_six_criteria_sum_to_100(self):
        res = rank_vector_options(Config(strategy="rep", gene="TP53"))
        self.assertEqual([s.maximum for s in res.options[0].scores].__len__(), 6)
        self.assertEqual(sum(s.maximum for s in res.options[0].scores), 100)
        self.assertIn("durability", [s.key for s in res.options[0].scores])

    def test_suicide_loses_more_than_replacement(self):
        a = durability_points("sui", "lenti", "EF1a", "ex vivo")[0]
        b = durability_points("rep", "lenti", "EF1a", "ex vivo", "RB1")[0]
        self.assertLess(a, b)

    def test_aav_dilution_costs_ex_vivo(self):
        self.assertLess(durability_points("rep", "aav", "EF1a", "ex vivo")[0],
                        durability_points("rep", "lenti", "EF1a", "ex vivo")[0])

    def test_bounds(self):
        for st in ("rep", "sui", "cyt", "flag", "car", "guide", "model"):
            for v in ("aav", "lenti"):
                p = durability_points(st, v, "Survivin", "in vivo", "TP53")[0]
                self.assertTrue(0 <= p <= 10)


class Patterns(unittest.TestCase):
    def test_find_clusters(self):
        lr = lambda v: v
        rows = [Segment("5", 100 * i, 100 * i + 100, 0.6 if i % 2 else -0.6) for i in range(14)]
        got = find_rearrangement_clusters({"5": rows}, lr, 0.2, -0.2, 10)
        self.assertEqual(len(got), 1)
        self.assertEqual(got[0].chrom, "5")

    def test_calm_chromosome_not_flagged(self):
        got = find_rearrangement_clusters({"5": [Segment("5", 0, 100, 0.0), Segment("5", 100, 200, 0.5)]}, lambda v: v, 0.2, -0.2, 10)
        self.assertEqual(got, [])


if __name__ == "__main__":
    unittest.main()


class EndToEnd(unittest.TestCase):
    def test_cli_reports_focal_and_cluster(self):
        import io, os, tempfile, contextlib
        from cvd.cli import main
        rows = ["chrom\tstart\tend\tvalue"]
        rows += ["2\t1\t15000000\t0.02", "2\t15000000\t17500000\t3.0", "2\t17500000\t93000000\t0.02"]
        pos = 1
        for i in range(24):
            n = pos + 4_000_000
            rows.append("5\t%d\t%d\t%.2f" % (pos, n, 0.6 if i % 2 else -0.6)); pos = n
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "t.seg")
            with open(f, "w") as fh:
                fh.write("\n".join(rows) + "\n")
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                main(["--cnv", f, "--build", "hg38", "--out", d])
            out = buf.getvalue()
        self.assertIn("Focal high-level amplifications", out)
        self.assertIn("MYCN", out)
        self.assertIn("chromothripsis-like", out)
        self.assertIn("Knock down amplified MYCN", out)

    def test_focal_threshold_flag(self):
        from cvd.cli.args import build_parser
        a = build_parser().parse_args(["--amp-threshold", "2", "--focal-mb", "5", "--min-switches", "4"])
        self.assertEqual((a.amp_threshold, a.focal_mb, a.min_switches), (2.0, 5.0, 4))
