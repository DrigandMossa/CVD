# Evidence check for the v1.3.0 cautions

Checked on 2026-12-14 against the sources named below. "Supported" means a source I read says it;
it does not mean the design rule built on it is validated.

| Claim in the program | Status | Source |
|---|---|---|
| Copy number alone cannot tell ecDNA from a chromosomal amplification | Supported | Kim et al., Nat Genet 2020 (PMC7484012): circular calls need breakpoint-graph structure; copy number is only the entry threshold (more than 4 copies above ploidy, at least 10 kb). The default `--amp-threshold` is now 1.5 (about 5.7 copies on a diploid baseline) to sit nearer that threshold. |
| Shedding of MICA, MICB (and cleaved ULBPs) by ADAM10/ADAM17 helps tumors evade NK cells | Supported | Frontiers Immunol 2020 (10.3389/fimmu.2020.00447); PMC6141707. Soluble ligand down-modulates NKG2D. |
| "Shedding cuts both ways" | **Not supported, reworded.** Sheddases have normal roles (e.g. ADAM17 releases TNF-alpha), but no source read says shedding of these ligands helps the flag. | PMC6141707 |
| LLT1 (CLEC2D) on tumor cells inhibits NK cells through CD161 | Supported, with a dual role reported in lung cancer | Cancers 2020, 12:1755 (PMC7409338) |
| 2B4 is inhibitory | Partly: activating in human NK cells, inhibitory depending on receptor level and SAP; mostly inhibitory in tumor-associated immune cells | PMC7409338 |
| CS1 (SLAMF7) is inhibitory | **Not supported, corrected.** The long form activates NK cells (elotuzumab targets it). It was removed from the inhibitory list. | PMC7409338 |
| Anti-VEGF adaptive resistance through CD5L | Supported, mostly ovarian cancer: hypoxia, PPARG, CD5L, CD36, PI3K/AKT in endothelium | Nat Commun 2023, 10.1038/s41467-023-36910-5 |
| p130Cas in anti-VEGF resistance | A separate paper exists ("Endothelial p130cas confers resistance to anti-angiogenesis therapy", PMC8860355); only its title was checked | |
| HTLV-1 p12, p8, p30, Tax as lentiviral integration risk | **Misattributed, reworded.** They are viral proteins; a vector does not carry them. The HTLV-1 paper read centers on HBZ and defective proviruses. What does carry over is that an integrated provirus can alter host chromatin and transcription nearby (eLife 2018, 10.7554/eLife.36245; title only). | PMC1900290 |
| Apoptosis resistance through PKC, Akt and S6K2 | Only partly checked. S6K2 regulating the anti-apoptotic protein MCL-1 has a paper (PMC5354308, title only); the PKC link was not found. The text now says "Akt survival signaling or MCL-1". | |
| iCasp9 and HSV-TK failing because cells do not die | General point supported by variability in iCasp9-induced death (PMC8748834, title only). | |
| BRCA1: 1,863 aa, ORF 5,592 bp, arm 17q (17q21.31), disordered central region, ATM/ATR phosphorylation, BARD1 partner | Supported (checked 2026-12-17). Residues about 170-1649 are predicted intrinsically disordered, and the exon 11 region is over half the protein. The warning that extra BRCA1 may not restore function is still a caution, not a measured result; one thesis abstract hypothesizes that phosphorylation lets the disordered region bind PALB2, and it was not used. | UniProt P38398; GeneCards; OriGene RefSeq NM_007294 datasheet; Savage 2015 FEBS J (10.1111/febs.13150); PMC7641968; PMC8763022 |
| TP53, APC and NF1 post-translational dependence | Not verified. The searches returned no usable text. The warnings are worded as cautions, not findings. | |

## Gene positions

Start positions in `cvd/parts/genome.py` (`FOCAL_ONCOGENES`) were read from GeneCards (GRCh38 and GRCh37 loci) on
2026-12-14, except MYCN: its hg38 start (chr2:15,940,550) was confirmed on GeneBe, and its hg19 start is
not confirmed online. Matching uses a window of 500 kb, so a few kb of difference does not change a result.
