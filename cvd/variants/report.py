"""Text and file output for the healthy-versus-tumor comparison."""

import os
from typing import List

from ..model import Recommendation
from .advice import _describe, gene_evidence, gene_roles, skipped_large
from .compare import GERMLINE, LOH, SOMATIC, TUMOR_ONLY, UNMATCHED, COMMON, Comparison

ARM_LOH_MIN_SITES = 20
ARM_LOH_FRACTION = 0.8


def loh_arms(comp: Comparison) -> List[str]:
    """Arms where most inherited heterozygous sites became homozygous in the tumor."""
    return sorted((a for a, (n, k) in comp.loh_by_arm.items() if n >= ARM_LOH_MIN_SITES and k / n >= ARM_LOH_FRACTION),
                  key=lambda a: (int(a[:-1]) if a[:-1].isdigit() else 99, a[-1]))


def variant_report(comp: Comparison, recs: List[Recommendation]) -> str:
    c = comp.counts
    lines = ["Variant comparison (VCF)"]
    if comp.mode == "paired":
        lines.append("  Healthy sample: %s | tumor sample: %s%s" % (
            comp.normal, comp.tumor, " | build %s" % comp.build if comp.build else ""))
        lines.append("  %s sites read. Acquired in the tumor: %s. Inherited: %s (heterozygosity lost in the tumor at %s). "
                     "Tumor-only, healthy sample not confident: %s." % (
                         format(comp.n_records, ","), format(c["somatic"], ","), format(c["germline"] + c["loh"], ","),
                         format(c["loh"], ","), format(c["tumor_only"], ",")))
    else:
        lines.append("  Tumor sample: %s (no healthy sample)" % (comp.tumor or "unnamed"))
        lines.append("  %s sites read. Marked somatic by the file: %s. Common in the population: %s. Unmatched: %s." % (
            format(comp.n_records, ","), format(c["somatic"], ","), format(c["likely_germline"], ","),
            format(c["unmatched"], ",")))
    for n in comp.notes:
        lines.append("  Note: " + n)
    if comp.n_unannotated:
        lines.append("  %s variant(s) had no gene annotation and no known gene covers them. Annotate the VCF with SnpEff, "
                     "VEP or ANNOVAR to place them." % format(comp.n_unannotated, ","))
    ev = gene_evidence(comp)
    if ev:
        lines.append("\nCancer genes with variants")
        for gene, e in sorted(ev.items(), key=lambda kv: (-kv[1]["score"], kv[0])):
            tag = "tumor suppressor" if e["role"] == "tsg" else "oncogene"
            lines.append("  %s (%s): %s" % (gene, tag, e["why"]))
            for v in e["variants"][:4]:
                lines.append("      chr%s:%d  %s" % (v.chrom, v.pos, _describe(v)))
    else:
        lines.append("\nNo variant in the tool's cancer genes has a known effect that calls for a design.")
    big = skipped_large(comp)
    for gene, why in big:
        lines.append("  %s has %s, but its coding sequence is too large to offer as a replacement." % (gene, why))
    arms = loh_arms(comp)
    if arms:
        lines.append("\nLost heterozygosity (inherited variants that became homozygous in the tumor)")
        lines.append("  Arms: %s. Most sites that are heterozygous in the healthy sample are not in the tumor. "
                     "With copy-number data, an arm that lost heterozygosity without losing copies is copy-neutral LOH." %
                     ", ".join(arms))
    noeffect = [v for v in comp.variants if v.gene in gene_roles() and not v.terms and v.cls in (SOMATIC, LOH)]
    if noeffect:
        lines.append("\nVariants inside cancer genes with no effect annotation (effect unknown, so no suggestion)")
        for v in noeffect[:10]:
            lines.append("  %s chr%s:%d  %s, %s" % (v.gene, v.chrom, v.pos, v.label,
                                                  "acquired" if v.cls == SOMATIC else "inherited, heterozygosity lost"))
        lines.append("  Annotate the VCF with SnpEff, VEP or ANNOVAR to learn their effect.")
    others = [v for v in comp.of(SOMATIC) if v.gene not in ev and v.terms]
    if others:
        lines.append("\nOther acquired protein-changing variants: %d (first 10 shown)" % len(others))
        for v in others[:10]:
            lines.append("  %s chr%s:%d  %s" % (v.gene or "?", v.chrom, v.pos, _describe(v)))
    if recs:
        lines.append("\nSuggested vectors from the variants")
        for i, r in enumerate(recs, 1):
            lines.append("  %d. %s (%s): %s" % (i, r.title, r.strategy, r.reason))
        lines.append("  Build one with --design-from-vcf N.")
    lines.append("\nLimits: results depend on the variant caller and its filters. Low tumor purity, low depth and "
                 "copy-number changes all hide or distort allele fractions. Every call needs confirming before a "
                 "design is trusted.")
    return "\n".join(lines)


def variants_tsv(comp: Comparison) -> str:
    cols = ["chrom", "pos", "ref", "alt", "class", "gene", "role", "effect", "impact", "protein", "cdna",
            "healthy_gt", "tumor_gt", "healthy_vaf", "tumor_vaf", "healthy_dp", "tumor_dp", "filter", "clinvar"]
    rows = ["\t".join(cols)]

    def f(x):
        return "" if x is None else ("%.3f" % x if isinstance(x, float) else str(x))
    for v in comp.variants:
        rows.append("\t".join(f(x) for x in (v.chrom, v.pos, v.ref, v.alt, v.cls, v.gene, v.role, ",".join(v.terms or ()),
                                             v.impact, v.protein, v.cdna, v.n_gt, v.t_gt, v.n_vaf, v.t_vaf, v.n_dp,
                                             v.t_dp, v.filter, v.clnsig)))
    return "\n".join(rows) + "\n"


def write_variant_files(comp: Comparison, recs: List[Recommendation], outdir: str, stem: str) -> List[str]:
    os.makedirs(outdir, exist_ok=True)
    safe = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in stem)[:100] or "sample"
    paths = []
    for name, text in (("%s_variants.txt" % safe, variant_report(comp, recs) + "\n"),
                       ("%s_variants.tsv" % safe, variants_tsv(comp))):
        p = os.path.join(outdir, name)
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        paths.append(p)
    return paths
