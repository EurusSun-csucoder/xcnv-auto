"""Central configuration constants and defaults for xcnv-auto."""

from dataclasses import dataclass, field
from typing import List


@dataclass
class HarmonizeConfig:
    """Options controlling how calls are lifted to a common interval space."""

    # Minimum reciprocal overlap (0..1) required to consider two intervals the
    # "same" locus when no exon BED is supplied (union-mode fallback).
    min_reciprocal_overlap: float = 0.5

    # Minimum fraction (0..1) of an exon's length that a call must overlap for
    # the call to be assigned to that exon.
    min_exon_overlap_fraction: float = 0.5

    # When True, a call is assigned to an exon only if it fully covers it.
    require_full_exon: bool = False


@dataclass
class ConsensusConfig:
    """Options controlling family-level joint consensus calling."""

    # Require at least this many distinct callers to support a locus.
    min_callers: int = 1

    # When > 0, require the CNV to be observed in at least this many batches
    # among the batches that contain informative (detected) samples.
    min_batches: int = 0

    # Direction for the consensus (DUP / DEL). If "auto", infer from data.
    direction: str = "auto"

    # If True, add advisory segregation flags but never drop a locus.
    soft_segregation: bool = True


@dataclass
class AnalysisConfig:
    """Top-level configuration for a run."""

    # Reference build used for pseudo-autosomal region (PAR) annotation:
    # "GRCh37" (hg19) or "GRCh38".
    genome_build: str = "GRCh37"

    # Chromosome naming: whether chromosomes use a "chr" prefix in inputs.
    # "auto" normalizes both to a canonical form and compares case-insensitively.
    chrom_prefix: str = "auto"

    # Default coordinate convention for the generic TSV / BED inputs.
    # "0based" = BED-style [start, end); "1based" = 1-based inclusive [a, b].
    generic_coords: str = "0based"

    # Coordinate convention for CNVkit .cns / segment inputs.
    cnvkit_coords: str = "0based"

    # Coordinate convention for GATK gCNV and ExomeDepth/DECoN inputs.
    gcnv_coords: str = "1based"
    rtool_coords: str = "1based"

    # How log2 ratios on the X chromosome are interpreted when a caller does
    # not already provide an absolute copy number:
    #   "self"                 -> ratio is relative to the sample's own sex
    #                             baseline (CN = baseline(sex) * 2^log2);
    #                             typical of matched-panel callers (ExomeDepth).
    #   "diploid_female"       -> log2 0 means 2 copies, male NOT corrected.
    #   "haploid_male"         -> log2 0 means 1 copy (male reference).
    #   "diploid_sexcorrected" -> caller doubled male X to diploid (CNVkit).
    x_log2_mode: str = "self"

    harmonize: HarmonizeConfig = field(default_factory=HarmonizeConfig)
    consensus: ConsensusConfig = field(default_factory=ConsensusConfig)

    def log2_mode_for(self, caller: str) -> str:
        """Return the log2 interpretation mode for a given caller.

        CNVkit reports X-chromosome log2 ratios after doubling male X coverage
        to a diploid baseline, so it always uses "diploid_sexcorrected";
        other callers use the user-configurable ``x_log2_mode``.
        """
        if caller.lower() == "cnvkit":
            return "diploid_sexcorrected"
        return self.x_log2_mode


# Canonical caller identifiers recognized by the CLI.
KNOWN_CALLERS: List[str] = ["gcnv", "cnvkit", "exomedepth", "decon", "generic"]
