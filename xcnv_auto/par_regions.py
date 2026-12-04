"""Pseudo-autosomal region (PAR) coordinates.

Coordinates are 1-based inclusive, as reported by the Genome Reference
Consortium (GRC). The package converts them to 0-based half-open internally.

Sources:
- GRCh37/hg19: PAR1 chrX:60001-2699520; PAR2 chrX:154931044-155260560.
- GRCh38:      PAR1 chrX:10001-2781479; PAR2 chrX:155701383-156030895.
"""

from typing import List, Tuple

# (chrom, start_1based_inclusive, end_1based_inclusive)
GRCH37_PAR: List[Tuple[str, int, int]] = [
    ("chrX", 60001, 2699520),
    ("chrX", 154931044, 155260560),
]

GRCH38_PAR: List[Tuple[str, int, int]] = [
    ("chrX", 10001, 2781479),
    ("chrX", 155701383, 156030895),
]

_BUILDS = {
    "GRCH37": GRCH37_PAR,
    "GRCH38": GRCH38_PAR,
    "HG19": GRCH37_PAR,
    "HG38": GRCH38_PAR,
}


def get_par_regions(genome_build: str) -> List[Tuple[str, int, int]]:
    """Return PAR regions (1-based inclusive) for a genome build.

    Raises ValueError for unknown builds.
    """
    key = genome_build.upper().replace("-", "").replace("_", "")
    if key not in _BUILDS:
        raise ValueError(
            f"Unknown genome build {genome_build!r}; use GRCh37 (hg19) or GRCh38 (hg38)"
        )
    return _BUILDS[key]


def par_regions_zero_based(genome_build: str) -> List[Tuple[str, int, int]]:
    """Return PAR regions as 0-based half-open (start, end)."""
    return [(c, s - 1, e) for (c, s, e) in get_par_regions(genome_build)]
