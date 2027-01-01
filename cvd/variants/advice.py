"""Turn the healthy-versus-tumor comparison into vector suggestions."""

from typing import Dict, List, Tuple

from ..model import Recommendation
from ..parts.genes import GENES
from ..parts.genome import ARM_GENES
from ..parts.strategies import STRATEGIES
from .compare import GERMLINE, LOH, SOMATIC, Comparison, Variant

MAX_REPLACE_BP = 3000           # same size limit the arm-based suggestions use


def gene_roles() -> Dict[str, str]:
    return {g: role for g, (_arm, role) in ARM_GENES.items()}


def _describe(v: Variant) -> str:
    bits = [v.label]
    if v.terms:
        bits.append(v.terms[0].replace("_", " "))
    kind = {SOMATIC: "acquired", LOH: "inherited, heterozygosity lost in the tumor", GERMLINE: "inherited"}.get(v.cls, v.cls)
    bits.append(kind)
    if v.t_vaf is not None:
        bits.append("tumor allele fraction %.0f%%" % (100 * v.t_vaf))
    return ", ".join(bits)


def gene_evidence(comp: Comparison) -> Dict[str, Dict[str, object]]:
    """Per gene of interest: the variants, a strength score and a plain statement."""
    by: Dict[str, List[Variant]] = {}
    for v in comp.variants:
        if v.gene in ARM_GENES:
            by.setdefault(v.gene, []).append(v)
    out: Dict[str, Dict[str, object]] = {}
    for gene, vs in by.items():
        role = ARM_GENES[gene][1]
        loh = [v for v in vs if v.cls == LOH]
        soma = [v for v in vs if v.cls == SOMATIC]
        germ = [v for v in vs if v.cls in (GERMLINE, LOH)]
        score, why = 0, ""
        if role == "tsg":
            lof_s = [v for v in soma if v.lof]
            lof_g = [v for v in germ if v.lof]
            mis = [v for v in soma if v.missense]
            if lof_s and loh:
                score, why = 4, "an acquired loss-of-function variant plus lost heterozygosity in the gene, so both copies look hit"
            elif lof_g and loh:
                score, why = 4, "an inherited loss-of-function variant with lost heterozygosity in the tumor, so the healthy copy looks lost"
            elif lof_s:
                score, why = 3, "an acquired loss-of-function variant"
            elif mis and loh:
                score, why = 3, "an acquired missense or in-frame variant plus lost heterozygosity in the gene"
            elif lof_g:
                score, why = 2, "an inherited loss-of-function variant, with no sign yet that the tumor lost the other copy"
            elif mis:
                score, why = 1, "an acquired missense or in-frame variant whose effect is not known from this file"
        else:
            mis = [v for v in soma if v.missense or v.lof]
            if mis:
                score, why = 2, "an acquired protein-changing variant"
        if score:
            out[gene] = {"role": role, "score": score, "why": why, "variants": vs}
    return out


def variant_recommendations(comp: Comparison) -> List[Recommendation]:
    """Suggestions from the variants. They follow the annotation in the file; this tool does not judge
    whether a variant is pathogenic."""
    ev = gene_evidence(comp)
    recs: List[Recommendation] = []
    ordered = sorted(ev.items(), key=lambda kv: (-kv[1]["score"], kv[0]))
    for gene, e in ordered:
        vs: List[Variant] = [v for v in e["variants"] if v.cls in (SOMATIC, LOH, GERMLINE)]
        main = sorted(vs, key=lambda v: (v.cls != SOMATIC, not v.lof))[0]
        listed = "; ".join(_describe(v) for v in vs[:4])
        if e["role"] == "tsg":
            size = GENES.get(gene, (0,))[0]
            if size > MAX_REPLACE_BP:
                continue
            extra = ""
            if any(v.missense for v in vs) and gene == "TP53":
                extra = (" Some TP53 missense variants work against the normal protein, so added wild-type TP53 "
                         "may be opposed by the mutant one.")
            recs.append(Recommendation(
                "rep", gene, STRATEGIES["rep"]["promoter"], "Replace %s" % gene,
                "In %s the tumor has %s (%s). Use the wild-type sequence.%s This tool reads the effect from the "
                "file's annotation and does not judge whether a variant is disease-causing, so confirm the "
                "variant and the tumor's dependence on %s." % (gene, e["why"], listed, extra, gene)))
        else:
            recs.append(Recommendation(
                "guide", gene, STRATEGIES["guide"]["promoter"],
                "Knock down %s%s" % (gene, " " + main.label if main.protein else ""),
                "In %s the tumor has %s (%s). Aim the guide at the mutant allele if the change allows it, or knock "
                "the gene down, and confirm that the tumor depends on %s. Paste the target sequence from your "
                "design tool." % (gene, e["why"], listed, gene),
                variant=main.protein))
    return recs


def skipped_large(comp: Comparison) -> List[Tuple[str, str]]:
    """Tumor suppressors with evidence of inactivation that are too large to offer as a replacement."""
    out = []
    for gene, e in gene_evidence(comp).items():
        if e["role"] == "tsg" and GENES.get(gene, (0,))[0] > MAX_REPLACE_BP:
            out.append((gene, str(e["why"])))
    return out
