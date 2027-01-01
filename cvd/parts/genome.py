"""Genome coordinates and the cancer-gene / immune annotations used by the CNV analysis."""


# (chromosome length, approximate centromere position) in bp. Centromere positions are
# approximate (within a few Mb). Arm calls need 80% of an arm, so this does not change them.
BUILDS = {
    "hg38": {"1": (248956422, 123400000), "2": (242193529, 93900000), "3": (198295559, 90900000),
             "4": (190214555, 50000000), "5": (181538259, 48800000), "6": (170805979, 59800000),
             "7": (159345973, 60100000), "8": (145138636, 45200000), "9": (138394717, 43000000),
             "10": (133797422, 39800000), "11": (135086622, 53400000), "12": (133275309, 35500000),
             "13": (114364328, 17700000), "14": (107043718, 17200000), "15": (101991189, 19000000),
             "16": (90338345, 36800000), "17": (83257441, 25100000), "18": (80373285, 18500000),
             "19": (58617616, 26200000), "20": (64444167, 28100000), "21": (46709983, 12000000),
             "22": (50818468, 15000000)},
    "hg19": {"1": (249250621, 125000000), "2": (243199373, 93300000), "3": (198022430, 91000000),
             "4": (191154276, 50400000), "5": (180915260, 48400000), "6": (171115067, 61000000),
             "7": (159138663, 59900000), "8": (146364022, 45600000), "9": (141213431, 49000000),
             "10": (135534747, 40200000), "11": (135006516, 53700000), "12": (133851895, 35800000),
             "13": (115169878, 17900000), "14": (107349540, 17600000), "15": (102531392, 19000000),
             "16": (90354753, 36600000), "17": (81195210, 24000000), "18": (78077248, 17200000),
             "19": (59128983, 26500000), "20": (63025520, 27500000), "21": (48129895, 13200000),
             "22": (51304566, 14700000)},
}
ACROCENTRIC_P = {"13p", "14p", "15p", "21p", "22p"}          # not scored (no usable p-arm sequence)
AUTOSOMES = [str(i) for i in range(1, 23)]
ARM_ORDER = [c + s for c in AUTOSOMES for s in "pq"]
N_SCORED_ARMS = len([a for a in ARM_ORDER if a not in ACROCENTRIC_P])   # 39

# well-known cancer genes by chromosome arm: tumor suppressors (tsg) and oncogenes (onc)
ARM_GENES = {"TP53": ("17p", "tsg"), "PTEN": ("10q", "tsg"), "RB1": ("13q", "tsg"), "CDKN2A": ("9p", "tsg"),
             "VHL": ("3p", "tsg"), "SMAD4": ("18q", "tsg"), "STK11": ("19p", "tsg"), "CDKN1A": ("6p", "tsg"),
             "BRCA1": ("17q", "tsg"), "APC": ("5q", "tsg"), "NF1": ("17q", "tsg"),
             "KRAS": ("12p", "onc"), "MYC": ("8q", "onc"), "BRAF": ("7q", "onc"), "EGFR": ("7p", "onc"),
             "PIK3CA": ("3q", "onc"), "CTNNB1": ("3p", "onc"), "BCL2": ("18q", "onc")}

# arm, direction of change, what lives there, why it matters for immune attack
IMMUNE_ARM_NOTES = [
    ("6p", "loss", "HLA class I region (6p21.3)",
     "Loss here can lower MHC-I and weaken CD8 T-cell recognition. A flag that does not need MHC-I is attractive."),
    ("15q", "loss", "B2M (15q21.1)",
     "B2M is needed for MHC-I on the cell surface. Its loss is a known route of resistance to checkpoint blockade."),
    ("6q", "loss", "ULBP genes (6q25)",
     "The ULBP genes encode NKG2D ligands, so loss lowers the cells' own ligands. A vector-supplied ligand can offset that."),
    ("9p", "loss", "type I interferon cluster with CDKN2A (9p21.3)",
     "Deletions that take the interferon cluster have been linked to immune evasion and checkpoint-blockade resistance."),
    ("9p", "gain", "CD274 (PD-L1) and JAK2 (9p24.1)",
     "Extra copies can raise PD-L1, a checkpoint signal that restrains T cells."),
    ("3q", "gain", "CD47 (3q13.12)",
     "CD47 is the don't-eat-me signal for macrophages. Extra copies may raise it."),
]


# arm-level log2 ratios for the synthetic example (all other arms are neutral)
EXAMPLE_ARM_VALUES = {"1q": 0.40, "3q": 0.50, "5p": 0.45, "6p": -0.45, "7p": 0.50, "7q": 0.50, "8q": 0.60,
                      "9p": -0.70, "10q": -0.50, "13q": -0.45, "15q": -0.50, "17p": -0.80, "18q": -0.60, "20q": 0.40}


# Oncogenes that are commonly amplified, with the start of the gene (approximate, in bp) on each build.
# A region is reported as covering one when it includes the locus or lies within FOCAL_NEAR bp of it.
FOCAL_NEAR = 500_000
# Gene start positions (GeneCards, Ensembl-based GRCh38 and GRCh37 loci, read 2026-12-14). MYCN hg19 is not
# confirmed online (hg38 was, via GeneBe); the window below is wide enough that the difference does not matter.
FOCAL_ONCOGENES = {
    "MYC": ("8", {"hg38": 127_735_434, "hg19": 128_747_680}),
    "MYCN": ("2", {"hg38": 15_940_550, "hg19": 16_080_659}),
    "EGFR": ("7", {"hg38": 55_018_820, "hg19": 55_086_710}),
    "ERBB2": ("17", {"hg38": 39_687_914, "hg19": 37_844_347}),
    "CCND1": ("11", {"hg38": 69_641_143, "hg19": 69_455_924}),
    "MDM2": ("12", {"hg38": 68_808_172, "hg19": 69_201_952}),
    "CDK4": ("12", {"hg38": 57_747_722, "hg19": 58_141_510}),
    "CDK6": ("7", {"hg38": 92_604_921, "hg19": 92_234_235}),
    "MET": ("7", {"hg38": 116_672_051, "hg19": 116_312_250}),
    "KRAS": ("12", {"hg38": 25_205_246, "hg19": 25_358_180}),
    "FGFR1": ("8", {"hg38": 38_400_215, "hg19": 38_268_661}),
    "CCNE1": ("19", {"hg38": 29_811_471, "hg19": 30_302_898}),
}

# Inhibitory or two-way ligands that can work against an NK-cell flag, by arm (a gained arm may raise them)
INHIBITORY_ARM_NOTES = [
    ("6p", "gain", "HLA class I genes (6p21.3)",
     "More HLA class I can raise inhibitory signals to NK cells through KIR and NKG2A, which works against an NKG2D "
     "ligand flag."),
    ("12p", "gain", "CLEC2D, the LLT1 gene (12p13.31)",
     "LLT1 binds CD161 on NK cells and can inhibit them."),
    ("19q", "gain", "PVR, CD155 (19q13.31)",
     "PVR binds TIGIT (inhibitory) as well as DNAM-1 (activating), so more PVR can tip NK and T cells either way."),
    ("1q", "gain", "CD48 (1q23)",
     "CD48 is the ligand for 2B4 (CD244). 2B4 is activating in human NK cells but can signal inhibition depending "
     "on its level and on the SAP adaptor, and in tumor-associated immune cells it is reported mostly inhibitory "
     "(Cancers 2020, 12:1755). SLAMF7 (CS1) is also on 1q but its long form activates NK cells, so it is not "
     "counted here."),
]


# Gene spans (chromosome, start, end) for the genes in ARM_GENES, used to place variants that carry no gene
# annotation. Read from GeneCards (GRCh38 "Unified Location" and the first GRCh37 location) on 2027-01-01.
# KRAS uses the gene-only span; the page's unified span also covers regulatory sequence.
GENE_SPANS = {
    "hg38": {"TP53": ("17", 7661779, 7687546), "PTEN": ("10", 87862638, 87971930), "RB1": ("13", 48303710, 48599436),
             "CDKN2A": ("9", 21967752, 21995324), "VHL": ("3", 10141764, 10153676),
             "SMAD4": ("18", 51028528, 51085045), "STK11": ("19", 1177558, 1228431),
             "CDKN1A": ("6", 36676441, 36688042), "BRCA1": ("17", 43044292, 43170327),
             "APC": ("5", 112707452, 112846239), "NF1": ("17", 31094927, 31382116),
             "KRAS": ("12", 25205246, 25250936), "MYC": ("8", 127735434, 127742951),
             "BRAF": ("7", 140713328, 140925199), "EGFR": ("7", 55018820, 55211628),
             "PIK3CA": ("3", 179148114, 179240093), "CTNNB1": ("3", 41194741, 41260096),
             "BCL2": ("18", 63123346, 63320215)},
    "hg19": {"TP53": ("17", 7571739, 7590808), "PTEN": ("10", 89623382, 89731687), "RB1": ("13", 48877887, 49056026),
             "CDKN2A": ("9", 21967751, 21995323), "VHL": ("3", 10183462, 10195351),
             "SMAD4": ("18", 48556583, 48611412), "STK11": ("19", 1205777, 1228430),
             "CDKN1A": ("6", 36644240, 36655109), "BRCA1": ("17", 41196312, 41277381),
             "APC": ("5", 112043195, 112181936), "NF1": ("17", 29421945, 29704695),
             "KRAS": ("12", 25358180, 25403863), "MYC": ("8", 128747680, 128755197),
             "BRAF": ("7", 140413128, 140624729), "EGFR": ("7", 55086710, 55279321),
             "PIK3CA": ("3", 178866145, 178957881), "CTNNB1": ("3", 41240996, 41281934),
             "BCL2": ("18", 60790579, 60987002)},
}
