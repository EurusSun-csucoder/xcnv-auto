"""Fetch gene coordinates from Ensembl BioMart.

This is the *programmatic, real-data* source for the interval->gene map. It
queries Ensembl BioMart for all genes on a chromosome (or the whole genome) and
writes a TSV with columns:

    gene_symbol  chrom  start  end  strand  biotype  gene_id

Coordinates are 1-based inclusive (Ensembl convention). ``gene_symbol`` falls
back to the Ensembl gene stable id when no HGNC symbol is assigned.

GRCh38 uses https://www.ensembl.org; GRCh37 uses the archive
https://grch37.ensembl.org.
"""

import urllib.parse
import urllib.request
from typing import Dict, List

from .gene_map import GeneSpan

_MART = {
    "GRCH38": "https://www.ensembl.org/biomart/martservice/results",
    "HG38": "https://www.ensembl.org/biomart/martservice/results",
    "GRCH37": "https://grch37.ensembl.org/biomart/martservice/results",
    "HG19": "https://grch37.ensembl.org/biomart/martservice/results",
}


def _query_xml(chrom: str) -> str:
    chrom_filter = ""
    if chrom and chrom.lower() != "all":
        chrom_filter = f'<Filter name="chromosome_name" value="{chrom}"/>'
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">
  <Dataset name="hsapiens_gene_ensembl" interface="default">
    {chrom_filter}
    <Attribute name="hgnc_symbol"/>
    <Attribute name="chromosome_name"/>
    <Attribute name="start_position"/>
    <Attribute name="end_position"/>
    <Attribute name="strand"/>
    <Attribute name="gene_biotype"/>
    <Attribute name="ensembl_gene_id"/>
  </Dataset>
</Query>"""


def _header_index(headers: List[str], key: str) -> int:
    """Return the index of a BioMart column by a case-insensitive substring."""
    for i, h in enumerate(headers):
        hl = h.strip().lower()
        if key in hl:
            return i
    return -1


def _resolve_columns(headers: List[str]) -> Dict[str, int]:
    """Map semantic keys to BioMart column indices (robust to header wording)."""
    idx: Dict[str, int] = {}
    for key, needles in [
        ("symbol", ["hgnc symbol", "gene symbol", "symbol"]),
        ("chrom", ["chromosome"]),
        ("start", ["start"]),
        ("end", ["end"]),
        ("strand", ["strand"]),
        ("biotype", ["gene type", "biotype", "type"]),
        ("gene_id", ["stable id", "gene id", "ensembl", "id"]),
    ]:
        for n in needles:
            i = _header_index(headers, n)
            if i >= 0:
                idx[key] = i
                break
    return idx


def fetch_genes(chrom: str = "X", build: str = "GRCh38", timeout: int = 120) -> List[GeneSpan]:
    """Fetch genes for a chromosome (or "all") from Ensembl BioMart."""
    key = build.upper().replace("-", "").replace("_", "")
    mart = _MART.get(key)
    if mart is None:
        raise ValueError(f"Unsupported build {build!r}; use GRCh38 (hg38) or GRCh37 (hg19)")
    url = mart + "?query=" + urllib.parse.quote(_query_xml(chrom))
    req = urllib.request.Request(url, headers={"User-Agent": "xcnv-auto/0.2 (BioMart)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        text = r.read().decode("utf-8", "replace")

    lines = [ln.rstrip("\n") for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        return []
    headers = lines[0].split("\t")
    idx = _resolve_columns(headers)
    # Guarantee all seven semantic keys exist.
    for k in ("symbol", "chrom", "start", "end", "strand", "biotype", "gene_id"):
        idx.setdefault(k, -1)

    def _col(cols, key):
        i = idx[key]
        return cols[i].strip() if 0 <= i < len(cols) else ""

    spans: List[GeneSpan] = []
    for line in lines[1:]:
        cols = line.split("\t")
        chrom_s = _col(cols, "chrom")
        start_s = _col(cols, "start")
        end_s = _col(cols, "end")
        if not chrom_s or not start_s.isdigit() or not end_s.isdigit():
            continue
        symbol = _col(cols, "symbol")
        gene_id = _col(cols, "gene_id")
        strand_raw = _col(cols, "strand")
        strand = "+" if strand_raw in ("1", "+") else ("-" if strand_raw in ("-1", "-") else "+")
        spans.append(
            GeneSpan(
                symbol=symbol or gene_id or "",
                chrom=chrom_s,
                start=int(start_s) - 1,  # 1-based inclusive -> 0-based half-open
                end=int(end_s),
                strand=strand,
                biotype=_col(cols, "biotype"),
                gene_id=gene_id,
            )
        )
    return spans


def write_gene_annotation(spans: List[GeneSpan], path: str, coords: str = "1based") -> None:
    """Write fetched genes to a TSV usable by ``GeneMap.from_tsv``."""
    import csv
    import os

    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene_symbol", "chrom", "start", "end", "strand", "biotype", "gene_id"])
        for g in sorted(spans, key=lambda s: (s.chrom, s.start)):
            start, end = (g.start + 1, g.end) if coords == "1based" else (g.start, g.end)
            w.writerow([g.symbol, g.chrom, start, end, g.strand, g.biotype, g.gene_id])
