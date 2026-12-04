"""Gene -> disease annotation and priority scoring.

The annotation database maps a gene symbol to OMIM disease records. By default
the built-in curated X-linked table (``disease_data``) is used; an external TSV
can be supplied via ``--disease-db`` (same columns as the built-in table, or a
minimal ``gene_symbol,disease`` pair).

Priority is a function of whether the gene is present in the disease database
(known disease gene) and its curation tier: tier 1 -> "high", tier 2 -> "medium".
Genes absent from the database get priority "none".
"""

import csv
import os
from typing import Dict, List, Optional

from .disease_data import load as _load_builtin


class DiseaseAnnotation:
    """One gene-to-disease mapping."""

    __slots__ = (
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
        "cnv_gain_mechanism",
        "gain_note",
    )

    def __init__(self, **kw):
        for k in self.__slots__:
            setattr(self, k, kw.get(k))

    def as_dict(self) -> Dict:
        return {k: getattr(self, k) for k in self.__slots__}


class DiseaseDB:
    """A gene-symbol -> disease annotation index."""

    def __init__(self, annotations: List[DiseaseAnnotation]):
        self._index: Dict[str, List[DiseaseAnnotation]] = {}
        for a in annotations:
            g = (a.gene_symbol or "").strip().upper()
            if not g:
                continue
            self._index.setdefault(g, []).append(a)

    @classmethod
    def builtin(cls) -> "DiseaseDB":
        return cls([DiseaseAnnotation(**d) for d in _load_builtin()])

    @classmethod
    def from_tsv(cls, path: str) -> "DiseaseDB":
        """Load from a TSV with a header row.

        Recognized columns: gene_symbol, gene_name, gene_mim, phenotype_mim,
        disease, inheritance, cytoband, tier, source. A minimal file with only
        ``gene_symbol`` and ``disease`` columns is also accepted.
        """
        anns: List[DiseaseAnnotation] = []
        with open(path, "r", encoding="utf-8-sig") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                anns.append(DiseaseAnnotation(**{k: row.get(k) for k in DiseaseAnnotation.__slots__}))
        return cls(anns)

    def lookup(self, gene: str) -> List[DiseaseAnnotation]:
        g = (gene or "").strip().upper()
        return self._index.get(g, [])

    def has(self, gene: str) -> bool:
        return bool(self.lookup(gene))

    def priority(self, gene: str) -> str:
        anns = self.lookup(gene)
        if not anns:
            return "none"
        if any(a.tier == 1 or a.tier == "1" for a in anns):
            return "high"
        return "medium"

    def known_gene_symbols(self) -> set:
        return set(self._index.keys())

    def to_tsv(self, path: str) -> None:
        order = [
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
            "cnv_gain_mechanism",
            "gain_note",
        ]
        seen = set()
        with open(path, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(order)
            for anns in self._index.values():
                for a in anns:
                    key = (a.gene_symbol, a.phenotype_mim, a.disease)
                    if key in seen:
                        continue
                    seen.add(key)
                    w.writerow([getattr(a, k) or "" for k in order])

    def grouped_by_theme(self) -> "Dict[str, List[DiseaseAnnotation]]":
        """Group annotations by organ-system theme, preserving THEME_ORDER."""
        from .disease_data import THEME_ORDER
        groups: Dict[str, List[DiseaseAnnotation]] = {t: [] for t in THEME_ORDER}
        for anns in self._index.values():
            for a in anns:
                groups.setdefault(a.theme or "other", []).append(a)
        return groups


def format_disease_summary(anns: List[DiseaseAnnotation], max_items: int = 3) -> str:
    """Compact human-readable summary of annotations for one gene."""
    if not anns:
        return ""
    parts = []
    for a in anns[:max_items]:
        pheno = a.phenotype_mim or ""
        inh = f" ({a.inheritance})" if a.inheritance else ""
        parts.append(f"{a.disease}{inh}" + (f" [MIM:{pheno}]" if pheno else ""))
    out = "; ".join(parts)
    if len(anns) > max_items:
        out += f"; +{len(anns) - max_items} more"
    return out
