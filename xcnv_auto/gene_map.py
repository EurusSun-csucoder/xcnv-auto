"""Interval -> gene mapping via coordinate overlap.

A ``GeneMap`` maps a genomic interval (e.g. a captured exon/target or a CNV
locus) to the gene(s) whose annotated span overlaps it. This is used to backfill
gene symbols when a kit target BED has no gene column.

Span-based overlap is a *first-pass approximation*, with two subtleties:
(1) gene *spans* can genuinely overlap (nested or antisense genes), so a single
interval may map to several genes — each is reported separately; (2) the same
coordinate maps to different genes between GRCh37 and GRCh38 (e.g. X:107,850,000
is inside COL4A5 on hg19 but inside MID2 on hg38), so the interval BED and
``--genome-build`` must match. For precise exon-to-gene assignment, provide an
exon-level annotation (or a target BED that already carries a gene column).
"""

import csv
from dataclasses import dataclass
from typing import Dict, List, Optional

from .intervals import canonical_chrom, overlap_length


@dataclass
class GeneSpan:
    symbol: str
    chrom: str
    start: int  # 0-based half-open
    end: int
    strand: str = "+"
    biotype: str = ""
    gene_id: str = ""


def _resolve(headers: List[str], aliases: List[str]) -> Optional[int]:
    norm = [h.strip().lower() for h in headers]
    for a in aliases:
        k = a.strip().lower()
        if k in norm:
            return norm.index(k)
    return None


def _get(row: List[str], idx: Optional[int]) -> Optional[str]:
    if idx is None or idx >= len(row):
        return None
    v = row[idx]
    if v is None:
        return None
    v = v.strip()
    return v if v != "" else None


def _flip(start: int, end: int, coords: str) -> tuple:
    if coords == "1based":
        return start - 1, end
    return start, end


class GeneMap:
    def __init__(self, spans: List[GeneSpan]):
        self._by_chrom: Dict[str, List[GeneSpan]] = {}
        for s in spans:
            self._by_chrom.setdefault(canonical_chrom(s.chrom), []).append(s)

    @classmethod
    def from_tsv(cls, path: str, coords: str = "1based") -> "GeneMap":
        spans: List[GeneSpan] = []
        with open(path, "r", encoding="utf-8-sig") as fh:
            reader = csv.reader(fh, delimiter="\t")
            headers = None
            for row in reader:
                if not row or (row[0].lstrip().startswith("#")):
                    continue
                if headers is None:
                    headers = row
                    continue
                i_symbol = _resolve(headers, ["gene_symbol", "symbol", "gene", "hgnc_symbol", "external_gene_name"])
                i_chrom = _resolve(headers, ["chrom", "chromosome", "chromosome_name", "chr"])
                i_start = _resolve(headers, ["start", "start_position", "begin"])
                i_end = _resolve(headers, ["end", "end_position", "stop"])
                i_strand = _resolve(headers, ["strand"])
                i_bio = _resolve(headers, ["biotype", "gene_biotype"])
                i_id = _resolve(headers, ["gene_id", "ensembl_gene_id", "id"])

                symbol = _get(row, i_symbol)
                chrom = _get(row, i_chrom)
                start_s = _get(row, i_start)
                end_s = _get(row, i_end)
                if not chrom or start_s is None or end_s is None:
                    continue
                try:
                    start, end = int(start_s), int(end_s)
                except ValueError:
                    continue
                start, end = _flip(start, end, coords)
                gene_id = _get(row, i_id) or ""
                # Fall back to the Ensembl/other id when no HGNC symbol exists.
                spans.append(
                    GeneSpan(
                        symbol=symbol or gene_id or "",
                        chrom=chrom,
                        start=start,
                        end=end,
                        strand=(_get(row, i_strand) or "+"),
                        biotype=(_get(row, i_bio) or ""),
                        gene_id=gene_id,
                    )
                )
        return cls(spans)

    def overlapping(self, chrom: str, start: int, end: int, min_overlap: int = 1) -> List[GeneSpan]:
        cc = canonical_chrom(chrom)
        hits = []
        for g in self._by_chrom.get(cc, []):
            ov = overlap_length(start, end, g.start, g.end)
            if ov >= min_overlap:
                hits.append((ov, g))
        hits.sort(key=lambda t: -t[0])
        return [g for _, g in hits]

    def symbols(self, chrom: str, start: int, end: int, min_overlap: int = 1) -> List[str]:
        out = []
        for g in self.overlapping(chrom, start, end, min_overlap):
            if g.symbol and g.symbol not in out:
                out.append(g.symbol)
        return out

    def annotate_interval(self, chrom: str, start: int, end: int) -> str:
        """Return comma-joined overlapping gene symbols ("" if none)."""
        return ",".join(self.symbols(chrom, start, end))

    def __len__(self) -> int:
        return sum(len(v) for v in self._by_chrom.values())
