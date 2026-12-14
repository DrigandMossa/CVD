"""Plain-language limitations for each strategy and vector: the ways a design most often fails even when it
is built correctly.  These are cautions, not predictions."""

from typing import List, Optional, Tuple

REP_GENERAL = ("Re-expressing a tumor suppressor does not by itself restore its function. Many suppressors are controlled "
               "after translation (phosphorylation, acetylation, ubiquitination, binding partners), and a transduced cell "
               "may not set that state correctly. Test function (target-gene activation, growth arrest, cell death), not "
               "only protein level.")

REP_PTM = {
    "TP53": "p53 activity is set by phosphorylation, acetylation and MDM2-driven ubiquitination. If MDM2 is amplified or "
            "the pathway is damaged, extra p53 can be degraded or inactive, and mutant p53 can interfere with the "
            "wild-type protein.",
    "RB1": "RB1 is switched off by CDK phosphorylation. Where cyclin D-CDK4/6 signaling is active, re-expressed RB1 may be "
           "phosphorylated and inactive.",
    "PTEN": "PTEN activity and stability depend on phosphorylation of its C-terminal tail and on ubiquitination.",
    "APC": "APC works inside the beta-catenin destruction complex, and its activity depends on phosphorylation and on "
           "partners such as AXIN.",
    "NF1": "Neurofibromin's Ras-GAP activity can be tuned by phosphorylation and by ubiquitin-mediated turnover.",
    "BRCA1": "BRCA1 is regulated by phosphorylation from DNA-damage kinases such as ATM and ATR, much of its central "
             "region is intrinsically disordered, and it works with partners such as BARD1. A missing partner or the "
             "wrong modification limits what extra protein can do.",
    "CDKN2A": "p16 works by inhibiting CDK4/6. If RB1 is also lost, re-expressed p16 has no target.",
    "CDKN1A": "p21 is regulated by phosphorylation and proteasomal turnover.",
    "VHL": "VHL acts as part of a ubiquitin ligase complex (with elongin B/C and CUL2), so extra VHL needs those partners.",
    "SMAD4": "SMAD4 acts together with receptor-activated SMADs that are phosphorylated by TGF-beta receptors. Without "
             "upstream signaling, extra SMAD4 may do little.",
    "STK11": "LKB1 (STK11) needs its partners STRAD and MO25 to be active.",
}

SUI_GENERAL = ("The expected failure is that the cell does not die, not that the vector fails to deliver. Resistance to "
               "apoptosis (for example survival signaling such as Akt, high anti-apoptotic BCL-2 family proteins such as MCL-1, "
               "or loss of caspase machinery) can leave transduced cells alive even when delivery is perfect. Test killing "
               "in your cells and plan a second kill mechanism.")

SUI_GENE = {
    "HSV-TK": "HSV-TK kills cells that are copying DNA, so slow or resting tumor cells can survive, and it relies on "
              "neighbor-to-neighbor spread of the toxic metabolite (the bystander effect).",
    "iCasp9": "iCasp9 acts late in the death pathway, so it bypasses much upstream resistance, but inhibitors of apoptosis "
              "such as XIAP can still blunt it.",
    "CD::UPRT": "CD::UPRT needs 5-fluorocytosine, so the tumor cells' sensitivity to 5-FU limits the effect.",
}

FLAG_GENERAL = ("Immune killing is a balance of activating and inhibitory signals. NKG2D ligands (ULBP, MICA, MICB) push "
                "toward killing, while inhibitory ligands push back: HLA class I (through KIR and NKG2A), LLT1/CLEC2D "
                "(through CD161), PVR (through TIGIT) and CD47 (for macrophages). 2B4 (CD244) with its ligand CD48 "
                "is activating on human NK cells but can turn inhibitory depending on receptor level and the SAP adaptor. "
                "SLAMF7 (CS1) mostly activates through its long form and is not treated as inhibitory here. "
                "Metalloproteases such as ADAM10 and ADAM17 shed MICA and MICB (ULBP2 is also cleaved; the exact enzyme "
                "varies), which lowers surface ligand and releases soluble ligand that can down-modulate NKG2D, so "
                "shedding generally works against the flag; blocking it is under study. Before relying on a ligand, check the tumor's inhibitory-ligand expression in your model.")

INHIBITORY_LIGANDS = "HLA-E, HLA-A/B/C, CLEC2D (LLT1), PVR (CD155), CD47, and CD48 (context-dependent)"

LENTI_INTEGRATION = ("Lentiviral vectors integrate, and integration is not random: it favors active, gene-dense regions and "
                     "transcription units, so the risk to plan for is insertional mutagenesis (switching on a nearby "
                     "proto-oncogene or disrupting a tumor suppressor). This design's self-inactivating (dU3) LTR lowers "
                     "read-through from the vector but does not choose where it lands. Keep the number of integrations per "
                     "cell low, avoid strong enhancers where you can, test for replication-competent lentivirus, and "
                     "measure integration sites and clonality for any cell product.")

AAV_INTEGRATION = ("AAV genomes mostly stay as episomes, but rare integration has been reported, often at sites of DNA "
                   "breaks. Long-term follow-up is advised for in vivo use.")


def strategy_cautions(strategy: str, gene: str, vector: str) -> List[Tuple[str, str]]:
    """(level, text) cautions for the strategy and vector of a design."""
    g = (gene or "").strip()
    key = next((k for k in REP_PTM if k.lower() == g.lower()), None)
    out: List[Tuple[str, str]] = []
    if strategy == "rep":
        out.append(("warn", REP_GENERAL + (" " + REP_PTM[key] if key else "")))
    elif strategy == "sui":
        gk = next((k for k in SUI_GENE if k.lower() == g.lower()), None)
        out.append(("warn", SUI_GENERAL + (" " + SUI_GENE[gk] if gk else "")))
    elif strategy == "flag":
        out.append(("warn", FLAG_GENERAL))
    if vector == "lenti":
        out.append(("info", LENTI_INTEGRATION))
    elif vector == "aav":
        out.append(("info", AAV_INTEGRATION))
    return out


def rep_ptm_dependent(gene: Optional[str]) -> bool:
    return bool(gene) and any(k.lower() == gene.strip().lower() for k in REP_PTM)
