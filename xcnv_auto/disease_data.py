"""Built-in curated X-linked disease-gene annotation table.

This is a *curated starter set* of well-established X-chromosome disease genes,
not an exhaustive OMIM dump. Each entry maps a gene symbol to its OMIM gene MIM,
the phenotype MIM(s), a disease name, and the mode of inheritance.

Provenance (see data/README.md):
- Carrier-screening-recommended X-linked genes: PMC8488021 (Table 6).
- Top X-linked disease genes from an EHR cohort: PMC11181165 (Table 1).
- Classic Mendelian X-linked genes verified against OMIM (omim.org).

The ``tier`` column marks curation confidence/priority:
  1 = carrier-screening or high-frequency, well-established (highest priority);
  2 = other established X-linked disease genes.

Fields: gene_symbol, gene_name, gene_mim, phenotype_mim, disease,
inheritance, cytoband, tier, source.

Inheritance codes: XLD (X-linked dominant), XLR (X-linked recessive),
XL (X-linked, unspecified).
"""

from typing import Dict, List, Tuple

# (gene_symbol, gene_name, gene_mim, phenotype_mim, disease, inheritance,
#  cytoband, tier, source)
_RAW: List[Tuple] = [
    # --- tier 1: carrier-screening / top, highest priority -----------------
    ("COL4A5", "Collagen type IV alpha 5", "303630", "301050",
     "Alport syndrome 1, X-linked", "XLD", "Xq22.3", 1, "OMIM"),
    ("DMD", "Dystrophin", "300377", "310200;300376",
     "Duchenne/Becker muscular dystrophy", "XLR", "Xp21.2", 1, "OMIM"),
    ("FMR1", "Fragile X messenger ribonucleoprotein 1", "309550", "300624",
     "Fragile X syndrome", "XLD", "Xq27.3", 1, "OMIM"),
    ("MECP2", "Methyl-CpG binding protein 2", "300005", "312750",
     "Rett syndrome", "XLD", "Xq28", 1, "OMIM"),
    ("F8", "Coagulation factor VIII", "300841", "306700",
     "Hemophilia A", "XLR", "Xq28", 1, "OMIM"),
    ("F9", "Coagulation factor IX", "300746", "306900",
     "Hemophilia B", "XLR", "Xq27.1", 1, "OMIM"),
    ("GLA", "Galactosidase alpha", "300644", "301500",
     "Fabry disease", "XLR", "Xq22.1", 1, "OMIM"),
    ("ABCD1", "ATP binding cassette subfamily D member 1", "300371", "300100",
     "Adrenoleukodystrophy", "XLR", "Xq28", 1, "OMIM"),
    ("PHEX", "Phosphate regulating endopeptidase homolog X-linked", "300550",
     "307800", "Hypophosphatemic rickets, X-linked dominant", "XLD", "Xp22.11", 1, "OMIM"),
    ("IKBKG", "Inhibitor of nuclear factor kappa B kinase regulatory subunit gamma",
     "300248", "308300;300291",
     "Incontinentia pigmenti / Ectodermal dysplasia with immunodeficiency",
     "XLD", "Xq28", 1, "OMIM"),
    ("CDKL5", "Cyclin dependent kinase like 5", "300203", "300672",
     "Developmental and epileptic encephalopathy 2 (CDKL5 deficiency)", "XLD", "Xp22.13", 1, "OMIM"),
    ("G6PD", "Glucose-6-phosphate dehydrogenase", "305900", "300908",
     "Glucose-6-phosphate dehydrogenase deficiency", "XLR", "Xq28", 1, "OMIM"),
    ("EMD", "Emerin", "300384", "310300",
     "Emery-Dreifuss muscular dystrophy 1, X-linked", "XLR", "Xq28", 1, "OMIM"),
    ("PDHA1", "Pyruvate dehydrogenase E1 subunit alpha 1", "300502", "312170",
     "Pyruvate dehydrogenase E1-alpha deficiency", "XLD", "Xp22.12", 1, "OMIM"),
    ("DDX3X", "DEAD-box helicase 3 X-linked", "300160", "300958",
     "Intellectual developmental disorder, X-linked syndromic, Snijders Blok type",
     "XLD", "Xp11.4", 1, "OMIM"),
    ("ATP7A", "ATPase copper transporting alpha", "300011", "309400",
     "Menkes disease", "XLR", "Xq21.1", 1, "OMIM"),
    ("MTM1", "Myotubularin 1", "300415", "310400",
     "Myotubular myopathy, X-linked", "XLR", "Xq28", 1, "OMIM"),
    ("NDP", "Norrin cystine knot growth factor", "300658", "310600",
     "Norrie disease", "XLR", "Xp11.3", 1, "OMIM"),
    ("WAS", "WASP actin nucleation promoting factor", "300392", "301000",
     "Wiskott-Aldrich syndrome", "XLR", "Xp11.23", 1, "OMIM"),
    ("IL2RG", "Interleukin 2 receptor subunit gamma", "308380", "300400",
     "Severe combined immunodeficiency, X-linked", "XLR", "Xq13.1", 1, "OMIM"),
    ("BTK", "Bruton tyrosine kinase", "300300", "300755",
     "Agammaglobulinemia, X-linked", "XLR", "Xq22.1", 1, "OMIM"),
    ("CYBB", "Cytochrome b-245 beta chain", "300481", "306400",
     "Chronic granulomatous disease, X-linked", "XLR", "Xp21.1", 1, "OMIM"),
    ("OCRL", "Inositol polyphosphate-5-phosphatase OCRL", "300535", "309000",
     "Lowe syndrome", "XLR", "Xq26.1", 1, "OMIM"),
    ("OTC", "Ornithine transcarbamylase", "300461", "311250",
     "Ornithine transcarbamylase deficiency", "XLR", "Xp11.4", 1, "OMIM"),
    ("NR0B1", "Nuclear receptor subfamily 0 group B member 1", "300473", "300200",
     "Adrenal hypoplasia, congenital", "XLR", "Xp21.2", 1, "OMIM"),
    # AR: two per-phenotype entries appended in the v0.4.1 block below
    # --- tier 2: other established X-linked disease genes ------------------
    ("IDS", "Iduronate 2-sulfatase", "300823", "309900",
     "Mucopolysaccharidosis II (Hunter syndrome)", "XLR", "Xq28", 2, "OMIM"),
    ("CHM", "CHM Rab escort protein", "300390", "303100",
     "Choroideremia", "XLR", "Xq21.2", 2, "OMIM"),
    ("GPC3", "Glypican 3", "300037", "312870",
     "Simpson-Golabi-Behmel syndrome", "XLR", "Xq26.2", 2, "OMIM"),
    ("HPRT1", "Hypoxanthine phosphoribosyltransferase 1", "308000", "300322",
     "Lesch-Nyhan syndrome", "XLR", "Xq26.2", 2, "OMIM"),
    ("DCX", "Doublecortin", "300121", "300067",
     "Lissencephaly, X-linked", "XLD", "Xq23", 2, "OMIM"),
    ("FLNA", "Filamin A", "300017", "300049;311300",
     "Periventricular nodular heterotopia / Otopalatodigital syndrome",
     "XLD", "Xq28", 2, "OMIM"),
    ("RPS6KA3", "Ribosomal protein S6 kinase A3", "300075", "303600",
     "Coffin-Lowry syndrome", "XLD", "Xp22.12", 2, "OMIM"),
    ("ATRX", "ATRX chromatin remodeler", "300032", "301040",
     "Alpha-thalassemia/mental retardation syndrome", "XLR", "Xq21.1", 2, "OMIM"),
    ("SLC9A6", "Solute carrier family 9 member A6", "300231", "300243",
     "Christianson syndrome", "XLR", "Xq26.3", 2, "OMIM"),
    ("SLC16A2", "Solute carrier family 16 member 2", "300095", "300523",
     "Allan-Herndon-Dudley syndrome", "XLR", "Xq13.2", 2, "OMIM"),
    ("SMS", "Spermine synthase", "300105", "309583",
     "Snyder-Robinson syndrome", "XLR", "Xp22.11", 2, "OMIM"),
    ("SMC1A", "Structural maintenance of chromosomes 1A", "300040", "300590",
     "Cornelia de Lange syndrome 2", "XLD", "Xp11.22", 2, "OMIM"),
    ("KDM5C", "Lysine demethylase 5C", "314690", "300534",
     "Claes-Jensen syndrome", "XLR", "Xp11.22", 2, "OMIM"),
    ("PQBP1", "Polyglutamine binding protein 1", "300463", "309500",
     "Renpenning syndrome", "XLR", "Xp11.23", 2, "OMIM"),
    ("UBE2A", "Ubiquitin conjugating enzyme E2 A", "312180", "300860",
     "UBE2A deficiency (X-linked intellectual disability)", "XLR", "Xq24", 2, "OMIM"),
    ("FGD1", "FYVE, RhoGEF and PH domain containing 1", "300546", "305400",
     "Aarskog-Scott syndrome", "XLR", "Xp11.22", 2, "OMIM"),
    ("MED12", "Mediator complex subunit 12", "300188", "305450",
     "Opitz-Kaveggia syndrome (FG syndrome)", "XLR", "Xq13.1", 2, "OMIM"),
    ("PHF6", "PHD finger protein 6", "300414", "301900",
     "Borjeson-Forssman-Lehmann syndrome", "XLR", "Xq26.2", 2, "OMIM"),
    ("NLGN4X", "Neuroligin 4 X-linked", "300427", "300495",
     "Autism susceptibility, X-linked 2", "XL", "Xp22.32", 2, "OMIM"),
    ("HUWE1", "HECT, UBA and WWE domain containing E3 ubiquitin protein ligase 1",
     "300697", "309590", "Intellectual disability, X-linked, Turner type",
     "XLR", "Xp11.22", 2, "OMIM"),
    ("CUL4B", "Cullin 4B", "300304", "300354",
     "Intellectual disability, X-linked syndromic 15 (Cabezas)", "XLR", "Xq24", 2, "OMIM"),
    ("AP1S2", "Adaptor related protein complex 1 subunit sigma 2", "300629", "304340",
     "Pettigrew syndrome", "XLR", "Xp22.2", 2, "OMIM"),
    ("L1CAM", "L1 cell adhesion molecule", "308840", "307000",
     "Hydrocephalus due to congenital stenosis of aqueduct of Sylvius",
     "XLR", "Xq28", 2, "OMIM"),
    ("MID1", "Midline 1", "300552", "300000",
     "Opitz GBBB syndrome, type I", "XLR", "Xp22.2", 2, "OMIM"),
    ("ARX", "Aristaless related homeobox", "300382", "308350",
     "Developmental and epileptic encephalopathy 1", "XLR", "Xp21.3", 2, "OMIM"),
    ("AFF2", "AF4/FMR2 family member 2", "300806", "309548",
     "Intellectual disability, X-linked, FRAXE", "XLR", "Xq28", 2, "OMIM"),
    ("PLP1", "Proteolipid protein 1", "300401", "312920;312080",
     "Spastic paraplegia 2 / Pelizaeus-Merzbacher disease", "XLR", "Xq22.2", 2, "OMIM"),
    ("RPGR", "Retinitis pigmentosa GTPase regulator", "312610", "300029",
     "Retinitis pigmentosa 3", "XLR", "Xp11.4", 2, "OMIM"),
    ("RS1", "Retinoschisin 1", "300839", "312700",
     "Retinoschisis 1, X-linked juvenile", "XLR", "Xp22.13", 2, "OMIM"),
    ("SLC6A8", "Solute carrier family 6 member 8", "300036", "300352",
     "Cerebral creatine deficiency syndrome 1", "XLR", "Xq28", 2, "OMIM"),
    ("SHOX", "Short stature homeobox", "312865", "127300",
     "Leri-Weill dyschondrosteosis (short stature)", "XLD", "Xp22.33 (PAR1)", 2, "OMIM"),
    ("ZC4H2", "Zinc finger C4H2-type containing", "300897", "314580",
     "Wieacker-Wolff syndrome", "XLR", "Xq11.2", 2, "OMIM"),
    ("ATP6AP2", "ATPase H+ transporting accessory protein 2", "300556", "300423",
     "Intellectual disability, X-linked, Hedera type", "XLR", "Xp11.4", 2, "OMIM"),
    # --- reproductive / endocrine / gonadal (v0.4.1; verified via NCBI Gene +
    #     MedGen OMIM concepts and omim.org entry pages, 2026-11-22) ---------
    ("AR", "Androgen receptor", "313700", "300068",
     "Androgen insensitivity / androgen resistance syndrome", "XLR", "Xq12", 1, "OMIM"),
    ("AR", "Androgen receptor", "313700", "313200",
     "Spinal and bulbar muscular atrophy, X-linked 1 (Kennedy disease)", "XLR", "Xq12", 2, "OMIM"),
    ("ANOS1", "Anosmin 1 (formerly KAL1)", "300836", "308700",
     "Hypogonadotropic hypogonadism 1 with or without anosmia (Kallmann syndrome 1)",
     "XLR", "Xp22.31", 1, "OMIM"),
    ("SOX3", "SRY-box transcription factor 3", "313430", "312000",
     "Hypopituitarism, X-linked (SOX3 duplication)", "XL", "Xq27.1", 2, "OMIM"),
    ("SOX3", "SRY-box transcription factor 3", "313430", "300123",
     "Intellectual developmental disorder, X-linked, with isolated growth hormone deficiency",
     "XLR", "Xq27.1", 2, "OMIM"),
    ("BMP15", "Bone morphogenetic protein 15", "300247", "300510",
     "Ovarian dysgenesis 2 / premature ovarian insufficiency 4", "XL", "Xp11.22", 2, "OMIM"),
    ("DIAPH2", "Diaphanous related formin 2", "300108", "300511",
     "Premature ovarian insufficiency 2A", "XL", "Xq21.33", 2, "OMIM"),
    ("POF1B", "POF1B actin binding protein", "300603", "300604",
     "Premature ovarian insufficiency 2B", "XL", "Xq21.1", 2, "OMIM"),
    ("FANCB", "FA complementation group B", "300515", "300514",
     "Fanconi anemia, complementation group B", "XLR", "Xp22.2", 2, "OMIM"),
]

_FIELDS = [
    "gene_symbol",
    "gene_name",
    "gene_mim",
    "phenotype_mim",
    "disease",
    "inheritance",
    "cytoband",
    "tier",
    "source",
    "theme",
]

# --- organ-system themes (v0.4.2) ------------------------------------------
# Theme codes are stable English identifiers; display labels are applied at the
# CLI/report layer. Assignment reflects the primary system involvement of the
# listed phenotype(s); multisystem genes are placed under their dominant or
# most clinically actionable system, and genuinely multisystem/ocular/skeletal
# entries fall back to "other".
THEME_ORDER = ["kidney", "neuro", "reproductive", "blood", "metabolic", "other"]
THEME_LABELS = {
    "kidney": "肾脏",
    "neuro": "神经",
    "reproductive": "生殖",
    "blood": "血液",
    "metabolic": "代谢",
    "other": "其他",
}

_THEMES: Dict[str, str] = {
    # kidney
    "COL4A5": "kidney", "PHEX": "kidney", "OCRL": "kidney",
    # neuro / neuromuscular / neurodevelopmental
    "DMD": "neuro", "FMR1": "neuro", "MECP2": "neuro", "CDKL5": "neuro",
    "EMD": "neuro", "DDX3X": "neuro", "MTM1": "neuro", "NDP": "neuro",
    "DCX": "neuro", "FLNA": "neuro", "RPS6KA3": "neuro", "ATRX": "neuro",
    "SLC9A6": "neuro", "SLC16A2": "neuro", "SMS": "neuro", "SMC1A": "neuro",
    "KDM5C": "neuro", "PQBP1": "neuro", "UBE2A": "neuro", "MED12": "neuro",
    "PHF6": "neuro", "NLGN4X": "neuro", "HUWE1": "neuro", "CUL4B": "neuro",
    "AP1S2": "neuro", "L1CAM": "neuro", "ARX": "neuro", "AFF2": "neuro",
    "PLP1": "neuro", "SLC6A8": "neuro", "ZC4H2": "neuro", "ATP6AP2": "neuro",
    # reproductive / endocrine / gonadal
    "NR0B1": "reproductive", "AR": "reproductive", "ANOS1": "reproductive",
    "SOX3": "reproductive", "BMP15": "reproductive", "DIAPH2": "reproductive",
    "POF1B": "reproductive",
    # blood / haematologic / immune
    "F8": "blood", "F9": "blood", "G6PD": "blood", "WAS": "blood",
    "IL2RG": "blood", "BTK": "blood", "CYBB": "blood", "FANCB": "blood",
    # metabolic
    "GLA": "metabolic", "ABCD1": "metabolic", "PDHA1": "metabolic",
    "ATP7A": "metabolic", "IDS": "metabolic", "HPRT1": "metabolic",
    "OTC": "metabolic",
    # other (multisystem / ocular / skeletal)
    "IKBKG": "other", "CHM": "other", "GPC3": "other", "FGD1": "other",
    "MID1": "other", "RPGR": "other", "RS1": "other", "SHOX": "other",
}


def theme_of(gene_symbol: str) -> str:
    """Return the organ-system theme for a gene; unmapped genes -> 'other'."""
    return _THEMES.get((gene_symbol or "").strip().upper(), "other")


# --- duplication (copy-number gain) mechanism (v0.4.3) ---------------------
# Only genes in which a copy-number GAIN is an established disease mechanism are
# listed; every other gene returns {}. This is a deliberately small, evidence-
# tagged set: a detected duplication in one of these genes is not merely a
# dosage change but the expected pathogenic mechanism, so reports highlight it.
GAIN_MECHANISM: Dict[str, Dict[str, str]] = {
    "SOX3": {
        "note": "SOX3 duplication causes X-linked panhypopituitarism (MIM 312000); "
                "loss-of-function causes XLID with isolated growth hormone deficiency (MIM 300123)",
        "evidence": "omim.org entry 313430/312000 (checked 2026-11-22)",
    },
    "MECP2": {
        "note": "MECP2 duplication syndrome (MIM 300260)",
        "evidence": "MedGen C1846058 / OMIM 300260 (checked 2026-11-22)",
    },
    "PLP1": {
        "note": "PLP1 duplication is the commonest cause of Pelizaeus-Merzbacher disease (MIM 312080)",
        "evidence": "OMIM 312080 (mechanism curated, not a separate MIM entry)",
    },
    "NR0B1": {
        "note": "NR0B1 (DAX1) duplication causes 46,XY sex reversal 2 (MIM 300018)",
        "evidence": "OMIM 300018 (mechanism curated)",
    },
    "ARX": {
        "note": "ARX gain-of-function duplication causes early-infantile epileptic encephalopathy "
                "(MIM 308350); loss-of-function causes lissencephaly with ambiguous genitalia (MIM 300215)",
        "evidence": "OMIM 308350/300215 (mechanism curated)",
    },
}


def gain_mechanism_of(gene_symbol: str) -> Dict[str, str]:
    """Return {'note','evidence'} when duplication is an established mechanism."""
    return GAIN_MECHANISM.get((gene_symbol or "").strip().upper(), {})


def load() -> List[Dict]:
    """Return the built-in X-linked disease-gene table as a list of dicts."""
    rows = [dict(zip(_FIELDS[:-1], row)) for row in _RAW]
    for r in rows:
        r["theme"] = theme_of(r["gene_symbol"])
        gain = gain_mechanism_of(r["gene_symbol"])
        r["cnv_gain_mechanism"] = "gain" if gain else ""
        r["gain_note"] = gain.get("note", "")
    return rows
