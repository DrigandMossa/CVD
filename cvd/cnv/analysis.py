"""Arm-level gain/loss calling, focal amplification, clustered breakpoints and the score.

Arm-level calling is one view of a genome and cannot represent two patterns that change what a
design should do, so each gets its own pass over the segments:

  focal amplification      a short, very high gain.  Too short to move an arm fraction, and
                           several on one arm read as an ordinary arm gain.
  clustered breakpoints    many breaks on one chromosome oscillating between a few levels,
                           the pattern chromothripsis leaves.  The 80/20 arm rule averages it away.
"""

import math
from typing import Dict, List, Optional, Tuple

from ..model import (AneuploidyResult, ArmResult, ClusteredBreakpoints, FocalAmplification,
                     Segment)
from ..parts.genome import (ACROCENTRIC_P, ARM_ORDER, AUTOSOMES, BUILDS, IMMUNE_ARM_NOTES,
                            N_SCORED_ARMS)
from ..seqops import pick
from .segments import weighted_median


# A focal amplification is short and high.  2.0 is about 8 copies against a diploid baseline,
# the amplitude range where extrachromosomal DNA and classic amplicons are reported.
FOCAL_LR = 2.0
FOCAL_MAX_SPAN = 3_000_000
FOCAL_JOIN_GAP = 1_000_000        # neighbouring high segments closer than this are one event

# Clustered breakpoints: how much breaking and oscillating counts as a pattern worth printing.
CLUSTER_MIN_BREAKPOINTS = 10
CLUSTER_MIN_OSCILLATIONS = 6
CLUSTER_MAX_LEVELS = 3


def aneuploidy_level(score: int) -> str:
    """Rough orientation bins only; compare with the distribution for your tumor type."""
    return "low" if score <= 2 else ("intermediate" if score <= 9 else "high")


def _arm_of(chrom: str, start: int, end: int, cen: int) -> str:
    """Which arm the midpoint of a span falls on."""
    return chrom + ("p" if (start + end) / 2 < cen else "q")


def find_focal_amplifications(by_chrom: Dict[str, List[Segment]], to_lr, dims: Dict[str, tuple],
                              value_type: str, base: float) -> List[FocalAmplification]:
    """Short, high-amplitude gains, merged where they sit next to each other."""
    found: List[FocalAmplification] = []
    for chrom, segs in by_chrom.items():
        cen = dims[chrom][1]
        runs: List[List[Segment]] = []
        for s in sorted(segs, key=lambda x: x.start):
            if to_lr(s.value) < FOCAL_LR:
                continue
            if runs and s.start - runs[-1][-1].end <= FOCAL_JOIN_GAP:
                runs[-1].append(s)
            else:
                runs.append([s])
        for run in runs:
            start, end = run[0].start, run[-1].end
            if end - start > FOCAL_MAX_SPAN:
                continue                      # long and high: the arm-level call already carries it
            covered = sum(x.end - x.start for x in run) or 1
            mean_lr = sum(to_lr(x.value) * (x.end - x.start) for x in run) / covered
            copies = (sum(x.value * (x.end - x.start) for x in run) / covered
                      if value_type == "cn" else None)
            found.append(FocalAmplification(chrom, _arm_of(chrom, start, end, cen), start, end,
                                            mean_lr, copies))
    return sorted(found, key=lambda f: (-f.mean_lr, f.chrom, f.start))


def find_clustered_breakpoints(by_chrom: Dict[str, List[Segment]], to_lr, gain: float,
                               loss: float) -> List[ClusteredBreakpoints]:
    """Chromosomes that break many times and oscillate between a few levels."""
    def state(value: float) -> int:
        r = to_lr(value)
        return 1 if r >= gain else (-1 if r <= loss else 0)

    found: List[ClusteredBreakpoints] = []
    for chrom, segs in by_chrom.items():
        ordered = sorted(segs, key=lambda x: x.start)
        if len(ordered) < CLUSTER_MIN_BREAKPOINTS + 1:
            continue
        states = [state(s.value) for s in ordered]
        changes: List[Tuple[int, int]] = []       # (index of the later segment, direction of change)
        for i in range(1, len(states)):
            if states[i] != states[i - 1]:
                changes.append((i, 1 if states[i] > states[i - 1] else -1))
        oscillations = sum(1 for a, b in zip(changes, changes[1:]) if a[1] != b[1])
        levels = len(set(states))
        if (len(changes) >= CLUSTER_MIN_BREAKPOINTS and oscillations >= CLUSTER_MIN_OSCILLATIONS
                and levels <= CLUSTER_MAX_LEVELS):
            first, last = changes[0][0] - 1, changes[-1][0]
            span = ordered[last].end - ordered[first].start
            found.append(ClusteredBreakpoints(chrom, len(changes), oscillations, levels, span))
    return sorted(found, key=lambda c: (-c.breakpoints, c.chrom))


def analyze_aneuploidy(segments: List[Segment], build: str = "hg38", value_type: str = "log2",
                       ploidy: Optional[float] = None, center: bool = True, gain: float = 0.2,
                       loss: float = -0.2, sample: str = "", notes: Optional[List[str]] = None) -> AneuploidyResult:
    """Call arm-level gains and losses and compute an aneuploidy score.

    An arm is called gained or lost when at least 80% of its covered length changes in one
    direction, and neutral when at most 20% does (the rule used by Taylor et al., Cancer Cell 2018).
    The score is the number of gained or lost arms among the 39 scorable autosomal arms.

    That rule averages over an arm, so two patterns it cannot express are looked for separately
    and reported in their own categories: focal amplification and clustered breakpoints.
    """
    build = pick(build, BUILDS, "genome build")
    value_type = pick(value_type, ["cn", "log2"], "value type")
    if not (gain > 0 > loss):
        raise ValueError("The gain threshold must be above 0 and the loss threshold below 0.")
    dims = BUILDS[build]
    notes = list(notes or [])
    by_chrom: Dict[str, List[Segment]] = {}
    for s in segments:
        if s.chrom in dims:
            a, b = max(0, s.start), min(dims[s.chrom][0], s.end)
            if b > a:
                by_chrom.setdefault(s.chrom, []).append(Segment(s.chrom, a, b, s.value))
    clipped = [s for segs in by_chrom.values() for s in segs]
    if not clipped:
        raise ValueError("No autosomal segments overlap the %s chromosomes. Check the genome build and chromosome names." % build)

    weights = [(s.value, s.end - s.start) for s in clipped]
    if value_type == "cn":
        base = (float(ploidy) if ploidy is not None
                else float(max(1, round(weighted_median(weights)))))
        if base <= 0:
            raise ValueError("Ploidy must be above 0.")
        desc = "baseline copy number %g (%s)" % (base, "given" if ploidy else "genome-wide median")

        def to_lr(v: float) -> float:
            return math.log2(max(v, 0.1) / base)
    else:
        centre = weighted_median(weights) if center else 0.0
        desc = "log2 ratios centred on %+.3f" % centre if center else "log2 ratios, not centred"

        def to_lr(v: float) -> float:
            return v - centre
        base = 2.0
        notes.append("Log2 ratios cannot show absolute ploidy, so whole-genome doubling cannot be called."
                     + (" The --ploidy value is only used with copy-number input." if ploidy else ""))

    arms: List[ArmResult] = []
    for arm in ARM_ORDER:
        chrom, side = arm[:-1], arm[-1]
        length, cen = dims[chrom]
        lo, hi = (0, cen) if side == "p" else (cen, length)
        cov = g = l = 0
        weighted = 0.0
        for s in by_chrom.get(chrom, []):
            ov = min(s.end, hi) - max(s.start, lo)
            if ov <= 0:
                continue
            r = to_lr(s.value)
            cov += ov
            weighted += r * ov
            if r >= gain:
                g += ov
            elif r <= loss:
                l += ov
        cov_eff = min(cov, hi - lo)
        fg, fl = (min(g / cov, 1.0), min(l / cov, 1.0)) if cov else (0.0, 0.0)
        coverage = cov_eff / (hi - lo)
        if arm in ACROCENTRIC_P:
            call = "not scored"
        elif coverage < 0.5:
            call = "no data"
        elif fg >= 0.8:
            call = "gain"
        elif fl >= 0.8:
            call = "loss"
        elif max(fg, fl) <= 0.2:
            call = "neutral"
        else:
            call = "partial"
        arms.append(ArmResult(arm, coverage, weighted / cov if cov else 0.0, fg, fl, call))

    by_arm = {a.arm: a for a in arms}
    whole = []
    for chrom in AUTOSOMES:
        if chrom + "p" in ACROCENTRIC_P:      # the p arm cannot be assessed, so the q-arm call stands alone
            continue
        sides = [by_arm[chrom + s].call for s in "pq"]
        for direction in ("gain", "loss"):
            if all(c == direction for c in sides):
                whole.append("%s %s" % (chrom, direction))
    gains = sum(a.call == "gain" for a in arms)
    losses = sum(a.call == "loss" for a in arms)
    covered = sum(s.end - s.start for s in clipped)
    altered = sum(s.end - s.start for s in clipped if to_lr(s.value) >= gain or to_lr(s.value) <= loss)
    calls = {a.arm: a.call for a in arms}
    findings = [("%s %s: %s" % (arm, direction, label), note)
                for arm, direction, label, note in IMMUNE_ARM_NOTES if calls.get(arm) == direction]
    with_data = sum(a.call not in ("no data", "not scored") for a in arms)
    if with_data < 20:
        notes.append("Only %d of the %d scorable arms had enough data, so the score is a lower bound."
                     % (with_data, N_SCORED_ARMS))
    if gains + losses < 3:
        notes.append("Few arm-level events were found. Check the baseline or ploidy before relying on the "
                     "aneuploidy-directed choices below.")

    focal = find_focal_amplifications(by_chrom, to_lr, dims, value_type, base)
    clustered = find_clustered_breakpoints(by_chrom, to_lr, gain, loss)
    if focal:
        notes.append("%d focal amplification(s) were found and are listed in their own section. They are not "
                     "counted in the aneuploidy score, which counts arms." % len(focal))
    if clustered:
        notes.append("Clustered breakpoints were found on chromosome %s. The 80/20 arm rule averages that pattern "
                     "away, so read the arm calls for those chromosomes with care."
                     % ", ".join(c.chrom for c in clustered))
    return AneuploidyResult(sample, build, value_type, desc, arms, whole, gains, losses,
                            100.0 * altered / covered, value_type == "cn" and base >= 3, findings, notes,
                            focal, clustered)
