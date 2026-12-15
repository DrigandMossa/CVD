"""Durability: will the design keep working as the tumor adapts?

The other criteria ask whether a design fits. This one asks how it is likely to fail over time. Points start at the
maximum and are taken off for each known way the therapy loses effect. The deductions are judgment-based rules, not
measured rates, and they rank the options against each other.
"""

from typing import Optional, Tuple

from ..parts.cautions import rep_ptm_dependent

# (points lost, short phrase, explanation) for the way each strategy usually stops working
ESCAPE = {
    "rep": (1, "tumor can silence or bypass", "Tumors can silence the added gene or bypass the pathway it restores."),
    "sui": (3, "cells resist dying", "A suicide gene only works if the cell can still die. Apoptosis resistance "
                                      "(for example through Akt survival signaling or anti-apoptotic proteins such as MCL-1) is the expected way this "
                                      "fails, and adaptive resistance can build up over repeated doses."),
    "cyt": (1, "immune adaptation", "Cytokine effects fade as the tumor adapts its immune environment."),
    "flag": (2, "ligands lost or shed", "Tumors escape by losing the flag, shedding it (ADAM10/17), or raising "
                                         "inhibitory ligands such as HLA class I or LLT1."),
    "car": (3, "antigen loss", "CAR T cells commonly fail through antigen loss or T-cell exhaustion."),
    "guide": (2, "target can mutate", "Tumors can escape a knockdown by mutating the target or switching to a "
                                       "parallel pathway."),
    "model": (0, "research use", "Research use: durability against therapy is not scored.")}


def durability_points(strategy: str, vector: str, promoter: Optional[str], setting: str,
                      gene: str = "") -> Tuple[int, str, str]:
    lost, notes = 0, []
    base = ESCAPE[strategy]
    extra = 1 if strategy == "rep" and rep_ptm_dependent(gene) else 0
    lost += base[0] + extra
    notes.append(base[2] + (" This suppressor depends on post-translational state, so re-expression may not "
                            "restore function." if extra else ""))
    if strategy == "model":
        return 10, base[2], "not scored"
    if promoter == "Survivin":
        lost += 2 if strategy in ("sui", "flag") else 1
        notes.append("A tumor-selective promoter is switched off when the tumor changes its transcription program, "
                     "which removes the gene.")
    if vector == "aav":
        d = 3 if setting == "ex vivo" else 2
        lost += d
        notes.append("AAV genomes are diluted as cells divide, so a growing tumor loses the gene over time.")
        if setting != "ex vivo":
            lost += 1
            notes.append("Pre-existing or induced anti-capsid immunity blocks repeat dosing.")
    else:
        lost += 1
        notes.append("Integrated genes can still be silenced by the host over time.")
    pts = max(0, 10 - lost)
    return pts, " ".join(notes), "%d of 10 kept" % pts
