"""Dataclasses shared across the designer and the CNV analysis."""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple


@dataclass
class Config:
    vector: str = "lenti"
    strategy: str = "rep"
    gene: str = ""
    variant: str = ""
    sequence: str = ""            # insert ORF / scFv (text, FASTA allowed)
    promoter: Optional[str] = None
    marker: Optional[str] = None
    link: str = "P2A"
    tag: str = "none"
    polya: Optional[str] = None
    resistance: str = "AmpR"
    wpre: Optional[bool] = None
    wpre_short: bool = False      # 247 bp WPRE3 instead of the 589 bp WPRE (saves space in AAV)
    kozak: bool = True
    hinge: str = "CD8a hinge/TM"
    costim: str = "4-1BB"
    guide_type: str = "shRNA"
    target: str = ""
    name: str = ""
    overrides: Dict[str, str] = field(default_factory=dict)
    basis: str = ""               # why this design was chosen; shown in the summary


@dataclass
class Feature:
    id: str
    name: str
    kind: str
    length: int
    seq: Optional[str] = None
    in_cassette: bool = False
    custom: bool = False
    start: int = 0
    end: int = 0


@dataclass
class Design:
    name: str
    vector: str
    strategy: str
    features: List[Feature]
    seq: str
    messages: List[Tuple[str, str]]   # (level, text); level: error / warn / info
    basis: str = ""

    @property
    def total(self) -> int:
        return len(self.seq)


@dataclass
class Segment:
    chrom: str
    start: int
    end: int
    value: float


@dataclass
class ArmResult:
    arm: str
    coverage: float      # fraction of the arm covered by input segments
    mean_lr: float       # mean log2 ratio relative to the baseline
    frac_gain: float
    frac_loss: float
    call: str            # gain, loss, neutral, partial, no data or not scored


@dataclass
class FocalAmplification:
    """A short, high-amplitude gain. Arm-level calling cannot represent one: it is too short to
    move the arm fraction, and several on one arm read as an ordinary arm gain."""
    chrom: str
    arm: str
    start: int
    end: int
    mean_lr: float            # mean log2 ratio relative to the baseline
    copies: Optional[float]   # estimated copy number, only when the input was copy number

    @property
    def span(self) -> int:
        return self.end - self.start


@dataclass
class ClusteredBreakpoints:
    """A chromosome whose covered segments break many times and oscillate between a few levels,
    the pattern chromothripsis leaves. A screen only: confirm with structural-variant data."""
    chrom: str
    breakpoints: int     # changes of state between adjacent covered segments
    oscillations: int    # reversals of direction among those changes
    levels: int          # distinct states seen on the chromosome
    span: int            # length covered by the oscillating stretch


@dataclass
class AneuploidyResult:
    sample: str
    build: str
    value_type: str
    baseline_desc: str
    arms: List[ArmResult]
    whole_chromosomes: List[str]
    gains: int
    losses: int
    fga: float           # percent of the covered autosomal genome that is gained or lost
    wgd_suspected: bool
    findings: List[Tuple[str, str]]
    notes: List[str]
    focal: List["FocalAmplification"] = field(default_factory=list)
    clustered: List["ClusteredBreakpoints"] = field(default_factory=list)

    @property
    def score(self) -> int:
        return self.gains + self.losses


@dataclass
class Recommendation:
    strategy: str
    gene: str
    promoter: Optional[str]
    title: str
    reason: str
