"""Read VCF files (plain or gzip) with the standard library only.

This module knows nothing about any one program. It turns VCF lines into records with genotypes,
depth and allele fractions per sample, and pulls a gene name, effect terms and a protein change out
of the annotation formats that tools commonly write (SnpEff ANN, VEP CSQ, ANNOVAR, dbSNP GENEINFO).
"""

import gzip
import io
import re
from typing import Dict, Iterable, Iterator, List, Optional, Tuple

IMPACT_RANK = {"HIGH": 3, "MODERATE": 2, "LOW": 1, "MODIFIER": 0}
LOF_TERMS = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant",
             "start_lost", "transcript_ablation", "exon_loss_variant", "splice_site_variant"}
MISSENSE_TERMS = {"missense_variant", "protein_altering_variant"}
INFRAME_TERMS = {"inframe_insertion", "inframe_deletion", "disruptive_inframe_insertion",
                 "disruptive_inframe_deletion", "conservative_inframe_insertion", "conservative_inframe_deletion"}
_SO_IMPACT = {"stop_gained": "HIGH", "frameshift_variant": "HIGH", "splice_donor_variant": "HIGH",
              "splice_acceptor_variant": "HIGH", "start_lost": "HIGH", "stop_lost": "HIGH",
              "transcript_ablation": "HIGH", "splice_site_variant": "HIGH", "missense_variant": "MODERATE",
              "protein_altering_variant": "MODERATE", "synonymous_variant": "LOW"}
for _t in INFRAME_TERMS:
    _SO_IMPACT[_t] = "MODERATE"
_ANNOVAR_TERMS = {"stopgain": "stop_gained", "stoploss": "stop_lost", "frameshift_deletion": "frameshift_variant",
                  "frameshift_insertion": "frameshift_variant", "frameshift_substitution": "frameshift_variant",
                  "frameshift deletion": "frameshift_variant", "frameshift insertion": "frameshift_variant",
                  "nonsynonymous_snv": "missense_variant", "nonsynonymous snv": "missense_variant",
                  "nonframeshift_deletion": "inframe_deletion", "nonframeshift_insertion": "inframe_insertion",
                  "nonframeshift deletion": "inframe_deletion", "nonframeshift insertion": "inframe_insertion",
                  "synonymous_snv": "synonymous_variant", "synonymous snv": "synonymous_variant",
                  "startloss": "start_lost", "splicing": "splice_site_variant"}
_POP_AF_KEYS = ("gnomAD_AF", "gnomADg_AF", "gnomADe_AF", "AF_popmax", "AF_gnomAD", "gnomAD_genome_ALL",
                "gnomAD_exome_ALL", "MAX_AF", "CAF_ALT", "dbSNP_AF", "1000G_AF", "ExAC_ALL")
_CHR = re.compile(r"^(?:chr)?(\d{1,2}|X|Y|M|MT)$", re.I)


def norm_chrom(name: str) -> str:
    m = _CHR.match(name.strip())
    if not m:
        return name.strip()
    c = m.group(1).upper()
    return "M" if c == "MT" else c


class Call:
    """One sample's call at one site."""
    __slots__ = ("alleles", "phased", "dp", "ad", "af", "fields")

    def __init__(self, alleles, phased, dp, ad, af, fields=None):
        self.alleles: Optional[List[Optional[int]]] = alleles      # None when no GT; None inside = missing allele
        self.phased = phased
        self.dp: Optional[int] = dp
        self.ad: Optional[List[int]] = ad
        self.af: Optional[List[float]] = af                        # FORMAT AF, per alt allele
        self.fields: Dict[str, str] = fields or {}                 # every FORMAT field, as text

    def vaf(self, alt: int) -> Optional[float]:
        """Fraction of reads for alt allele number `alt` (1 = first alt), from AD or FORMAT AF."""
        if self.ad and len(self.ad) > alt and sum(self.ad) > 0:
            return self.ad[alt] / float(sum(self.ad))
        if self.af and len(self.af) >= alt:
            return self.af[alt - 1]
        return None

    def gt_text(self) -> str:
        if self.alleles is None:
            return "."
        return ("|" if self.phased else "/").join("." if a is None else str(a) for a in self.alleles)


class Record:
    __slots__ = ("chrom", "pos", "ref", "alts", "qual", "filter", "info", "calls", "line_no")

    def __init__(self, chrom, pos, ref, alts, qual, flt, info, calls, line_no):
        self.chrom, self.pos, self.ref, self.alts = chrom, pos, ref, alts
        self.qual, self.filter, self.info, self.calls, self.line_no = qual, flt, info, calls, line_no

    @property
    def passed(self) -> bool:
        return self.filter in ("PASS", ".", "")

    def key(self, alt: int) -> Tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alts[alt - 1])

    def is_symbolic(self, alt: int) -> bool:
        a = self.alts[alt - 1]
        return a.startswith("<") or "[" in a or "]" in a or a == "*"


class Header:
    def __init__(self):
        self.samples: List[str] = []
        self.csq_fields: List[str] = []
        self.build_hint = ""
        self.has_ann = False


def _num(text: str) -> Optional[float]:
    try:
        v = float(text)
    except ValueError:
        return None
    return v if v == v and v not in (float("inf"), float("-inf")) else None


def _parse_info(text: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    if text in (".", ""):
        return out
    for part in text.split(";"):
        if not part:
            continue
        k, eq, v = part.partition("=")
        out[k] = v if eq else "1"
    return out


def _parse_call(fmt: List[str], field: str) -> Call:
    vals = field.split(":")
    d = {k: (vals[i] if i < len(vals) else ".") for i, k in enumerate(fmt)}
    alleles, phased = None, False
    gt = d.get("GT")
    if gt and gt != ".":
        phased = "|" in gt
        toks = re.split(r"[/|]", gt)
        alleles = [int(t) if t.isdigit() else None for t in toks]
    ad = None
    if d.get("AD", ".") not in (".", ""):
        try:
            ad = [int(float(x)) for x in d["AD"].split(",") if x not in (".", "")]
        except ValueError:
            ad = None
    dp = None
    if d.get("DP", ".") not in (".", ""):
        v = _num(d["DP"])
        dp = int(v) if v is not None else None
    if dp is None and ad:
        dp = sum(ad)
    af = None
    if d.get("AF", ".") not in (".", ""):
        xs = [_num(x) for x in d["AF"].split(",")]
        af = [x for x in xs if x is not None] or None
    return Call(alleles, phased, dp, ad, af, d)


def open_text(path: str) -> io.TextIOBase:
    """Open a VCF, plain or gzip (detected from the first bytes, not the name)."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace", newline=None)


def looks_like_vcf(text: str) -> bool:
    head = text.lstrip()[:200]
    return head.startswith("##fileformat=VCF") or head.startswith("#CHROM\tPOS")


def read_vcf(lines: Iterable[str]) -> Tuple[Header, Iterator[Record]]:
    """Read the header now and return (header, a generator of records). Records stream, so a large
    file is never held whole in memory by this function."""
    hdr = Header()
    it = iter(lines)
    for raw in it:
        line = raw.rstrip("\r\n")
        if line.startswith("##"):
            if line.startswith("##INFO=<ID=CSQ,"):
                m = re.search(r"Format:\s*([^\">]+)", line)
                if m:
                    hdr.csq_fields = m.group(1).strip().split("|")
            elif line.startswith("##INFO=<ID=ANN,"):
                hdr.has_ann = True
            elif line.startswith("##reference=") or line.startswith("##assembly="):
                low = line.lower()
                if "38" in low:
                    hdr.build_hint = "hg38"
                elif "37" in low or "hg19" in low:
                    hdr.build_hint = "hg19"
            elif line.startswith("##contig=") and not hdr.build_hint:
                m = re.search(r"ID=(?:chr)?1,length=(\d+)", line)
                if m:
                    hdr.build_hint = {"248956422": "hg38", "249250621": "hg19"}.get(m.group(1), "")
            continue
        if line.startswith("#CHROM") or line.startswith("#chrom"):
            cols = line.lstrip("#").split("\t")
            hdr.samples = cols[9:] if len(cols) > 9 else []
            break
    else:
        raise ValueError("This does not look like a VCF file: no #CHROM header line was found.")

    def gen() -> Iterator[Record]:
        n = 0
        for raw in it:
            n += 1
            line = raw.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            c = line.split("\t")
            if len(c) < 8:
                continue
            pos = _num(c[1])
            if pos is None:
                continue
            alts = [a for a in c[4].split(",") if a not in (".", "")]
            if not alts:
                continue
            fmt = c[8].split(":") if len(c) > 8 else []
            calls = [_parse_call(fmt, f) for f in c[9:]] if fmt else []
            yield Record(norm_chrom(c[0]), int(pos), c[3], alts, _num(c[5]), c[6], _parse_info(c[7]), calls, n)

    return hdr, gen()


# ----- annotation -----
def _best(entries: List[Tuple[str, List[str], str, str, str]]):
    """entries: (gene, terms, impact, hgvsp, hgvsc). Highest impact wins."""
    return max(entries, key=lambda e: (IMPACT_RANK.get(e[2], 0), bool(e[3]))) if entries else None


def _short_protein(p: str) -> str:
    """p.Arg175His -> R175H; leaves anything else alone."""
    p = p.split(":")[-1]
    if p.startswith("p."):
        p = p[2:]
    three = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
             "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
             "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}
    p = p.replace("%3D", "=")
    return re.sub(r"[A-Z][a-z]{2}", lambda m: three.get(m.group(0), m.group(0)), p)


def annotate(rec: Record, alt: int, hdr: Header) -> Dict[str, object]:
    """Gene, effect terms, impact and protein change for one alt allele, from whichever format is present.
    Returns an empty gene when the file carries no annotation."""
    allele = rec.alts[alt - 1]
    found = []
    ann = rec.info.get("ANN")
    if ann:
        for ent in ann.split(","):
            f = ent.split("|")
            if len(f) >= 4 and (f[0] == allele or len(rec.alts) == 1):
                found.append((f[3], [t for t in f[1].split("&")], f[2].upper(),
                              f[10] if len(f) > 10 else "", f[9] if len(f) > 9 else ""))
    csq = rec.info.get("CSQ")
    if csq and hdr.csq_fields:
        idx = {k: i for i, k in enumerate(hdr.csq_fields)}
        for ent in csq.split(","):
            f = ent.split("|")

            def g(name: str) -> str:
                i = idx.get(name)
                return f[i] if i is not None and i < len(f) else ""
            al = g("Allele")
            if al and len(rec.alts) > 1 and al in rec.alts and al != allele:
                continue                                  # another alt allele's consequence
            found.append((g("SYMBOL"), [t for t in g("Consequence").split("&") if t], g("IMPACT").upper(),
                          g("HGVSp"), g("HGVSc")))
    if not found:
        gene = rec.info.get("Gene.refGene") or rec.info.get("Gene_refGene") or ""
        if gene:
            func = (rec.info.get("ExonicFunc.refGene") or rec.info.get("ExonicFunc_refGene") or "").replace("_", " ").lower()
            func = func.replace(" ", "_") if func.replace(" ", "_") in _ANNOVAR_TERMS else func
            term = _ANNOVAR_TERMS.get(func, _ANNOVAR_TERMS.get(func.replace(" ", "_"), ""))
            region = (rec.info.get("Func.refGene") or rec.info.get("Func_refGene") or "").lower()
            if not term and "splicing" in region:
                term = "splice_site_variant"
            aac = rec.info.get("AAChange.refGene") or rec.info.get("AAChange_refGene") or ""
            prot = ""
            m = re.search(r"p\.([A-Za-z0-9_*=>]+)", aac)
            if m:
                prot = "p." + m.group(1)
            found.append((gene.split(";")[0].split(",")[0], [term] if term else [],
                          _SO_IMPACT.get(term, "MODIFIER"), prot, ""))
    if not found:
        gi = rec.info.get("GENEINFO") or rec.info.get("GENE") or rec.info.get("SYMBOL") or rec.info.get("Gene")
        if gi:
            found.append((gi.split("|")[0].split(":")[0].split(",")[0], [], "MODIFIER", "", ""))
    found = [e for e in found if e[0]]
    best = _best(found)
    if not best:
        return {"gene": "", "terms": [], "impact": "", "protein": "", "cdna": ""}
    gene, terms, impact, hgvsp, hgvsc = best
    if not impact:
        impact = max((_SO_IMPACT.get(t, "MODIFIER") for t in terms), key=lambda x: IMPACT_RANK[x], default="MODIFIER")
    return {"gene": gene, "terms": terms, "impact": impact, "protein": _short_protein(hgvsp) if hgvsp else "",
            "cdna": hgvsc.split(":")[-1] if hgvsc else ""}


def pop_af(rec: Record, alt: int, hdr: Header) -> Optional[float]:
    """Largest population allele frequency found in INFO (or the VEP CSQ field), or None."""
    best: Optional[float] = None
    for k in _POP_AF_KEYS:
        v = rec.info.get(k)
        if v:
            xs = [_num(x) for x in v.split(",")]
            x = xs[alt - 1] if len(xs) >= alt else (xs[0] if xs else None)
            if x is not None:
                best = x if best is None else max(best, x)
    csq = rec.info.get("CSQ")
    if csq and hdr.csq_fields:
        idx = [i for i, k in enumerate(hdr.csq_fields) if k in _POP_AF_KEYS]
        for ent in csq.split(","):
            f = ent.split("|")
            for i in idx:
                if i < len(f):
                    x = _num(f[i])
                    if x is not None:
                        best = x if best is None else max(best, x)
    return best
