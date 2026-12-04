"""Interval utilities: chromosome normalization, region classification, overlap."""

from typing import List, Optional, Tuple

from .models import Interval
from .par_regions import par_regions_zero_based


def canonical_chrom(chrom: str) -> str:
    """Normalize a chromosome name to a canonical ``chrX``-style form.

    Examples:
        "X" -> "chrX", "chrX" -> "chrX", "CHR1" -> "chr1", "23" -> "chr23".
    """
    s = str(chrom).strip()
    if not s:
        return s
    s = s.upper()
    if s.startswith("CHR"):
        s = s[3:]
    return "chr" + s


def is_x(chrom: str) -> bool:
    return canonical_chrom(chrom) == "chrX"


def overlap_length(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start))


def reciprocal_overlap(
    a_start: int, a_end: int, b_start: int, b_end: int
) -> float:
    ov = overlap_length(a_start, a_end, b_start, b_end)
    if ov == 0:
        return 0.0
    return ov / float(min(a_end - a_start, b_end - b_start))


def _intersects_any_par(
    chrom: str, start: int, end: int, par: List[Tuple[str, int, int]]
) -> bool:
    c = canonical_chrom(chrom)
    for pchrom, ps, pe in par:
        if canonical_chrom(pchrom) == c and overlap_length(start, end, ps, pe) > 0:
            return True
    return False


def classify_region(
    chrom: str,
    start: int,
    end: int,
    par_regions: Optional[List[Tuple[str, int, int]]] = None,
) -> str:
    """Classify an interval as ``nonpar_x``, ``par``, or ``autosome``.

    ``par_regions`` must be 0-based half-open tuples (chrom, start, end).
    """
    c = canonical_chrom(chrom)
    if not is_x(c):
        return "autosome"
    if par_regions and _intersects_any_par(c, start, end, par_regions):
        return "par"
    return "nonpar_x"


def read_bed(
    path: str,
    genome_build: str = "GRCh37",
    zero_based: bool = True,
    name_col: Optional[int] = None,
    gene_col: Optional[int] = None,
) -> List[Interval]:
    """Read a BED file of canonical intervals (exons/targets).

    Default BED is 0-based half-open. Set ``zero_based=False`` for 1-based
    inclusive input. ``name_col`` and ``gene_col`` are optional extra columns
    (0-based column index within the line after chrom/start/end).
    """
    par = par_regions_zero_based(genome_build)
    intervals: List[Interval] = []
    with open(path, "r", encoding="utf-8") as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.rstrip("\n")
            if not line.strip() or line.lstrip().startswith(("#", "track", "browser")):
                continue
            cols = line.split("\t")
            if len(cols) < 3:
                raise ValueError(f"BED line {lineno} has <3 columns: {line!r}")
            chrom = cols[0]
            try:
                start = int(cols[1])
                end = int(cols[2])
            except ValueError as exc:
                raise ValueError(f"BED line {lineno} non-integer coordinate: {line!r}") from exc
            if not zero_based:
                start, end = start - 1, end  # 1-based inclusive -> 0-based half-open
            name = cols[name_col] if name_col is not None and len(cols) > name_col else None
            gene = cols[gene_col] if gene_col is not None and len(cols) > gene_col else None
            region = classify_region(chrom, start, end, par)
            intervals.append(
                Interval(
                    chrom=canonical_chrom(chrom),
                    start=start,
                    end=end,
                    name=name,
                    gene=gene,
                    region=region,
                )
            )
    return intervals


def map_call_to_exons(
    call_start: int,
    call_end: int,
    intervals: List[Interval],
    min_exon_overlap_fraction: float = 0.5,
    require_full_exon: bool = False,
) -> List[Interval]:
    """Return the exons/targets a call overlaps (on the same chromosome).

    A call is assigned to an exon if it covers at least
    ``min_exon_overlap_fraction`` of the exon's length (or fully covers it when
    ``require_full_exon`` is True).
    """
    matched: List[Interval] = []
    for iv in intervals:
        ov = overlap_length(call_start, call_end, iv.start, iv.end)
        if ov <= 0:
            continue
        exon_len = iv.end - iv.start
        if require_full_exon:
            ok = ov >= exon_len
        else:
            ok = (ov / float(exon_len)) >= min_exon_overlap_fraction
        if ok:
            matched.append(iv)
    return matched
