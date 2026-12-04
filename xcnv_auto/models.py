"""Core data models used throughout xcnv-auto."""

from dataclasses import dataclass, field
from typing import Dict, List, Optional


@dataclass
class Sample:
    """A single individual in the study."""

    sample_id: str
    family_id: str
    sex: str  # "M" or "F"
    batch: str
    kit: str = ""  # capture kit / library-preparation identifier (optional)
    father_id: str = "0"
    mother_id: str = "0"
    affected: bool = False
    role: str = "member"  # proband | parent | sibling | relative | member

    @property
    def is_founder(self) -> bool:
        return self.father_id in ("0", ".", "") and self.mother_id in ("0", ".", "")


@dataclass
class Interval:
    """A canonical genomic interval (exon / target)."""

    chrom: str  # canonical, e.g. "chrX"
    start: int  # 0-based half-open
    end: int
    name: Optional[str] = None  # exon / target id
    gene: Optional[str] = None
    region: str = "unknown"  # nonpar_x | par | autosome


@dataclass
class Call:
    """A single CNV call reported by one caller for one sample.

    Coordinates are stored as 0-based half-open.
    """

    sample_id: str
    chrom: str
    start: int
    end: int
    caller: str
    batch: Optional[str] = None
    cn: Optional[int] = None  # absolute copy number, if known
    log2: Optional[float] = None  # log2 ratio, if that is all the caller gives
    call_type: Optional[str] = None  # "DUP" or "DEL"
    score: Optional[float] = None
    exons: List[str] = field(default_factory=list)
    source: Optional[str] = None


@dataclass
class HarmonizedCall:
    """A Call resolved to absolute copy number and a biological state."""

    sample_id: str
    interval_key: str
    chrom: str
    start: int
    end: int
    caller: str
    batch: str
    sex: str
    region: str
    abs_cn: Optional[int]
    state: str  # normal | hemizygous_gain | heterozygous_gain | dup | del | ...
    direction: Optional[str]  # "DUP" | "DEL" | None
    score: Optional[float] = None
    exons: List[str] = field(default_factory=list)
    gene: Optional[str] = None
    source: Optional[str] = None


@dataclass
class ConsensusRecord:
    """A joint family-level consensus call at one locus."""

    family_id: str
    chrom: str = ""
    start: int = 0
    end: int = 0
    exons: List[str] = field(default_factory=list)
    gene: Optional[str] = None
    region: str = "unknown"
    direction: Optional[str] = None  # DUP | DEL
    # sample_id -> biological state (hemizygous_gain, heterozygous_gain, ...,
    # "normal", or "no_call")
    sample_states: Dict[str, str] = field(default_factory=dict)
    # sample_id -> absolute copy number (int or None)
    sample_cn: Dict[str, Optional[int]] = field(default_factory=dict)
    callers_detecting: List[str] = field(default_factory=list)
    batches_detecting: List[str] = field(default_factory=list)
    n_callers: int = 0
    n_batches: int = 0
    supported: bool = False
    flags: List[str] = field(default_factory=list)
    evidence: str = ""
