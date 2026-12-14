"""Patterns that arm-level calling cannot represent.

Arm calls ask whether most of an arm moved together.  Two common cancer patterns do not look like that:

* focal high-level amplification, often seen when an oncogene sits on circular extrachromosomal DNA (ecDNA)
  (Kim et al., Nat Genet 2020).  A short, very high segment barely moves its arm's average, so arm calls either miss
  it or fold it into an arm gain.
* a chromosome that shatters and is rejoined out of order (chromothripsis) gives many copy-number switches
  between two or three states on one chromosome.  The thresholds follow the idea of Korbel and Campbell (Cell 2013):
  roughly ten or more switches on a chromosome.

Both are screens from copy-number segments.  Neither can be confirmed without structural-variant or whole-genome data.
"""

from typing import Callable, Dict, List

from ..model import FocalAmp, RearrangementCluster, Segment
from ..parts.genome import FOCAL_NEAR, FOCAL_ONCOGENES

DEFAULT_AMP_LR = 1.5           # about 5.7 copies on a diploid baseline; Kim 2020 used >4 copies above ploidy
DEFAULT_FOCAL_MB = 10.0        # regions longer than this are arm-scale events, not focal
DEFAULT_MIN_SWITCHES = 10
MERGE_GAP = 1_000_000          # amplified segments closer than this are one amplicon


def find_focal_amplifications(by_chrom: Dict[str, List[Segment]], to_lr: Callable[[float], float], build: str,
                              base: float, amp: float = DEFAULT_AMP_LR,
                              max_mb: float = DEFAULT_FOCAL_MB) -> List[FocalAmp]:
    out: List[FocalAmp] = []
    for chrom, segs in by_chrom.items():
        hot = sorted((s for s in segs if to_lr(s.value) >= amp), key=lambda s: s.start)
        groups: List[List[Segment]] = []
        for s in hot:
            if groups and s.start - groups[-1][-1].end <= MERGE_GAP:
                groups[-1].append(s)
            else:
                groups.append([s])
        for g in groups:
            start, end = g[0].start, max(s.end for s in g)
            if end - start > max_mb * 1_000_000:
                continue
            lr = max(to_lr(s.value) for s in g)
            genes = [name for name, (c, pos) in FOCAL_ONCOGENES.items()
                     if c == chrom and start - FOCAL_NEAR <= pos[build] <= end + FOCAL_NEAR]
            out.append(FocalAmp(chrom, start, end, lr, base * 2 ** lr, genes))
    out.sort(key=lambda f: -f.lr)
    return out


def find_rearrangement_clusters(by_chrom: Dict[str, List[Segment]], to_lr: Callable[[float], float],
                                gain: float, loss: float,
                                min_switches: int = DEFAULT_MIN_SWITCHES) -> List[RearrangementCluster]:
    out: List[RearrangementCluster] = []
    for chrom, segs in by_chrom.items():
        states = []
        for s in sorted(segs, key=lambda x: x.start):
            r = to_lr(s.value)
            state = "gain" if r >= gain else ("loss" if r <= loss else "neutral")
            if not states or states[-1] != state:
                states.append(state)
        switches = len(states) - 1
        if switches >= min_switches:
            out.append(RearrangementCluster(chrom, switches, len(segs)))
    out.sort(key=lambda c: -c.switches)
    return out
