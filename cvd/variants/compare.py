"""Compare a healthy sample with a tumor (or other affected) sample from the same patient.

Works on VCF records from one two-sample VCF, or from two one-sample VCFs. Nothing here is specific to
one program: the caller passes a table of gene roles and (optionally) gene coordinates.
"""

from typing import Callable, Dict, Iterable, List, Optional, Tuple

from .vcf import (INFRAME_TERMS, LOF_TERMS, MISSENSE_TERMS, Header, Record, annotate, pop_af)

# Defaults. Each can be changed by the caller.
MIN_DEPTH = 10            # reads needed in the healthy sample to call an allele absent
ALT_VAF = 0.05            # allele fraction from which an allele counts as present when the genotype is missing
REF_VAF = 0.02            # healthy-sample allele fraction below which the allele counts as absent
HOM_VAF = 0.85            # tumor allele fraction from which a germline het site counts as having lost one copy
COMMON_AF = 0.01          # population frequency from which an unmatched tumor variant is treated as germline

SOMATIC, GERMLINE, LOH, TUMOR_ONLY, UNMATCHED, COMMON = (
    "somatic", "germline", "loh", "tumor_only", "unmatched", "likely_germline")


class Variant:
    """One classified allele."""
    __slots__ = ("chrom", "pos", "ref", "alt", "cls", "gene", "terms", "impact", "protein", "cdna",
                 "n_gt", "t_gt", "n_vaf", "t_vaf", "n_dp", "t_dp", "filter", "role", "clnsig")

    def __init__(self, **kw):
        for k in self.__slots__:
            setattr(self, k, kw.get(k))

    @property
    def label(self) -> str:
        return self.protein or self.cdna or "%s>%s" % (self.ref[:12], self.alt[:12])

    @property
    def lof(self) -> bool:
        return bool(set(self.terms or ()) & LOF_TERMS)

    @property
    def missense(self) -> bool:
        return bool(set(self.terms or ()) & (MISSENSE_TERMS | INFRAME_TERMS))


class Comparison:
    def __init__(self):
        self.mode = "paired"                 # paired | tumor_only
        self.normal = ""
        self.tumor = ""
        self.counts: Dict[str, int] = {}
        self.n_records = 0
        self.n_unannotated = 0
        self.variants: List[Variant] = []    # variants in genes of interest, plus every somatic coding hit kept
        self.loh_by_arm: Dict[str, Tuple[int, int]] = {}
        self.notes: List[str] = []
        self.build = ""

    def of(self, cls: str) -> List[Variant]:
        return [v for v in self.variants if v.cls == cls]


def _present(call, alt: int) -> Optional[bool]:
    """Is alt allele number `alt` present in this call? None when the call says nothing."""
    if call is None:
        return None
    if call.alleles is not None and any(a is not None for a in call.alleles):
        return alt in call.alleles
    v = call.vaf(alt)
    if v is not None:
        return v >= ALT_VAF
    return None


def _absent(call, alt: int, min_depth: int) -> bool:
    """Confident that the allele is not in this sample."""
    if call is None:
        return False
    if call.alleles is not None and all(a == 0 for a in call.alleles if a is not None) \
            and any(a is not None for a in call.alleles):
        return call.dp is None or call.dp >= min_depth
    v = call.vaf(alt)
    return v is not None and v < REF_VAF and (call.dp is None or call.dp >= min_depth)


def _is_het(call, alt: int) -> bool:
    return bool(call and call.alleles and len(set(call.alleles)) > 1 and alt in call.alleles
                and 0 in call.alleles)


def _is_hom_alt(call, alt: int) -> bool:
    return bool(call and call.alleles and all(a == alt for a in call.alleles if a is not None)
                and any(a is not None for a in call.alleles))


def _is_hom_ref(call) -> bool:
    return bool(call and call.alleles and all(a == 0 for a in call.alleles if a is not None)
                and any(a is not None for a in call.alleles))


def classify_pair(n, t, alt: int, min_depth: int = MIN_DEPTH) -> str:
    """Class of one alt allele given the healthy call `n` and tumor call `t`."""
    n_has, t_has = _present(n, alt), _present(t, alt)
    if n_has:
        if _is_het(n, alt):
            lost_alt = _is_hom_ref(t) and (t.dp is None or t.dp >= min_depth)
            lost_ref = _is_hom_alt(t, alt)
            tv = t.vaf(alt) if t else None
            if tv is not None and t.dp is not None and t.dp >= min_depth:
                lost_alt = lost_alt or tv <= 1 - HOM_VAF
                lost_ref = lost_ref or tv >= HOM_VAF
            if lost_alt or lost_ref:
                return LOH
        return GERMLINE
    if t_has:
        if _absent(n, alt, min_depth):
            return SOMATIC
        return TUMOR_ONLY
    return ""


def arm_of(build_table: Dict[str, Tuple[int, int]], chrom: str, pos: int) -> Optional[str]:
    if chrom not in build_table:
        return None
    return chrom + ("p" if pos < build_table[chrom][1] else "q")


def compare(records: Iterable[Record], hdr: Header, normal: str = "", tumor: str = "",
            roles: Optional[Dict[str, str]] = None, spans: Optional[Dict[str, Tuple[str, int, int]]] = None,
            arms: Optional[Dict[str, Tuple[int, int]]] = None, include_filtered: bool = False,
            min_depth: int = MIN_DEPTH, keep_all_somatic_coding: bool = True,
            other: Optional[Dict[Tuple[str, int, str, str], object]] = None) -> Comparison:
    """Classify every allele. Keeps variants in genes named in `roles` and every somatic coding variant.

    `other` lets a second one-sample VCF supply the healthy sample: a dict from (chrom, pos, ref, alt)
    to the healthy Call (see `index_calls`).
    """
    roles = roles or {}
    res = Comparison()
    res.build = hdr.build_hint
    names = hdr.samples
    if other is not None:
        if len(names) != 1:
            raise ValueError("With a separate healthy VCF, the tumor VCF must hold exactly one sample.")
        res.tumor, res.normal, ti, ni = names[0], "(separate file)", 0, None
    else:
        if len(names) < 2:
            res.mode = "tumor_only"
            res.tumor = names[0] if names else ""
            ti, ni = 0, None
            if not names:
                raise ValueError("The VCF has no sample columns, so there are no genotypes to compare.")
        else:
            if not normal or not tumor:
                raise ValueError("The VCF holds %d samples (%s). Name the healthy and the tumor sample with "
                                 "--normal-sample and --tumor-sample." % (len(names), ", ".join(names[:6])))
            for nm in (normal, tumor):
                if nm not in names:
                    raise ValueError("Sample %r is not in the VCF. Samples: %s." % (nm, ", ".join(names[:6])))
            if normal == tumor:
                raise ValueError("The healthy and the tumor sample must be different samples.")
            res.normal, res.tumor, ni, ti = normal, tumor, names.index(normal), names.index(tumor)
    counts = {SOMATIC: 0, GERMLINE: 0, LOH: 0, TUMOR_ONLY: 0, UNMATCHED: 0, COMMON: 0}
    het_by_arm: Dict[str, List[int]] = {}
    spans = spans or {}
    by_chrom: Dict[str, List[Tuple[int, int, str]]] = {}
    for g, (c, a, b) in spans.items():
        by_chrom.setdefault(c, []).append((a, b, g))
    for rec in records:
        if not include_filtered and not rec.passed:
            continue
        res.n_records += 1
        t_call = rec.calls[ti] if len(rec.calls) > ti else None
        n_call_default = rec.calls[ni] if ni is not None and len(rec.calls) > ni else None
        for alt in range(1, len(rec.alts) + 1):
            if rec.is_symbolic(alt):
                continue
            n_call = other.get(rec.key(alt)) if other is not None else n_call_default
            if res.mode == "tumor_only":
                if not _present(t_call, alt):
                    continue
                af = pop_af(rec, alt, hdr)
                cls = SOMATIC if "SOMATIC" in rec.info else (COMMON if af is not None and af >= COMMON_AF else UNMATCHED)
            else:
                cls = classify_pair(n_call, t_call, alt, min_depth)
            if not cls:
                continue
            counts[cls] += 1
            if cls in (LOH, GERMLINE) and _is_het(n_call, alt) and arms:
                a = arm_of(arms, rec.chrom, rec.pos)
                if a:
                    h = het_by_arm.setdefault(a, [0, 0])
                    h[0] += 1
                    h[1] += 1 if cls == LOH else 0
            ann = annotate(rec, alt, hdr)
            gene = ann["gene"]
            if not gene and by_chrom.get(rec.chrom):
                for a0, b0, g in by_chrom[rec.chrom]:
                    if a0 <= rec.pos <= b0:
                        gene = g
                        break
            if not ann["gene"] and not gene:
                res.n_unannotated += 1
            coding = bool(set(ann["terms"]) & (LOF_TERMS | MISSENSE_TERMS | INFRAME_TERMS))
            want = gene in roles or (keep_all_somatic_coding and cls == SOMATIC and coding)
            if not want:
                continue
            res.variants.append(Variant(
                chrom=rec.chrom, pos=rec.pos, ref=rec.ref, alt=rec.alts[alt - 1], cls=cls, gene=gene,
                terms=ann["terms"], impact=ann["impact"], protein=ann["protein"], cdna=ann["cdna"],
                n_gt=n_call.gt_text() if n_call else ".", t_gt=t_call.gt_text() if t_call else ".",
                n_vaf=n_call.vaf(alt) if n_call else None, t_vaf=t_call.vaf(alt) if t_call else None,
                n_dp=n_call.dp if n_call else None, t_dp=t_call.dp if t_call else None,
                filter=rec.filter, role=roles.get(gene, ""),
                clnsig=(rec.info.get("CLNSIG") or "").split(",")[0].split("|")[0]))
    res.counts = counts
    res.loh_by_arm = {a: (h[0], h[1]) for a, h in het_by_arm.items()}
    if res.mode == "tumor_only":
        res.notes.append("Only one sample was found, so variants cannot be split into inherited and acquired. "
                         "Variants are labelled unmatched unless the file marks them SOMATIC or gives a common "
                         "population frequency. Add the healthy sample from the same patient for a real comparison.")
    return res


def index_calls(records: Iterable[Record], hdr: Header, sample: str = "", include_filtered: bool = True
                ) -> Dict[Tuple[str, int, str, str], object]:
    """Index a one-sample VCF by (chrom, pos, ref, alt) so it can serve as the healthy sample."""
    if len(hdr.samples) < 1:
        raise ValueError("The healthy VCF has no sample columns.")
    i = hdr.samples.index(sample) if sample else 0
    if sample and sample not in hdr.samples:
        raise ValueError("Sample %r is not in the healthy VCF." % sample)
    out = {}
    for rec in records:
        if not include_filtered and not rec.passed:
            continue
        if len(rec.calls) <= i:
            continue
        for alt in range(1, len(rec.alts) + 1):
            out[rec.key(alt)] = rec.calls[i]
    return out
