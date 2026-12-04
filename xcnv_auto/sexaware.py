"""Sex-aware absolute copy-number interpretation for the X chromosome."""

from typing import Optional

# ---------------------------------------------------------------------------
# Baseline copy number
# ---------------------------------------------------------------------------


def parse_sex(sex: str) -> str:
    s = str(sex).strip().upper()
    if s in ("M", "MALE", "1", "XY"):
        return "M"
    if s in ("F", "FEMALE", "2", "XX"):
        return "F"
    raise ValueError(f"Unrecognized sex value {sex!r}; use M/F")


def baseline_cn(region: str, sex: str) -> int:
    """Expected copy number of a region given sex.

    non-PAR X: male 1, female 2. PAR and autosomes: 2.
    """
    if region == "nonpar_x":
        return 1 if sex == "M" else 2
    return 2


# ---------------------------------------------------------------------------
# Absolute copy number from log2 ratio
# ---------------------------------------------------------------------------


def log2_to_cn(
    log2: float,
    region: str,
    sex: str,
    x_log2_mode: str = "self",
) -> int:
    """Convert a log2 ratio to an integer absolute copy number.

    For autosomes and PAR, ``cn = round(2 * 2 ** log2)``.

    For non-PAR X the interpretation depends on ``x_log2_mode`` (how the caller
    references ``log2 == 0``):

    - "self": ratio is relative to the sample's own sex baseline, so
      ``cn = baseline(sex) * 2 ** log2`` (male baseline 1, female 2).
    - "diploid_female": log2 0 == 2 copies and male was NOT corrected, so
      ``cn = 2 * 2 ** log2`` for both sexes.
    - "haploid_male": log2 0 == 1 copy (male reference), so
      ``cn = 1 * 2 ** log2`` for both sexes.
    - "diploid_sexcorrected": the caller doubled male X to a diploid baseline
      (CNVkit default), so ``cn = 2 ** log2`` for males and ``2 * 2 ** log2``
      for females.
    """
    if region != "nonpar_x":
        return int(round(2 * (2 ** log2)))

    if x_log2_mode == "self":
        baseline = 1 if sex == "M" else 2
        return int(round(baseline * (2 ** log2)))
    if x_log2_mode == "diploid_sexcorrected":
        if sex == "M":
            return int(round(2 ** log2))
        return int(round(2 * (2 ** log2)))
    if x_log2_mode == "haploid_male":
        return int(round(1 * (2 ** log2)))
    # "diploid_female" (default fallback)
    return int(round(2 * (2 ** log2)))


# ---------------------------------------------------------------------------
# Biological state classification
# ---------------------------------------------------------------------------

# States that represent a copy-number gain (duplication).
_GAIN_STATES = {
    "hemizygous_gain",
    "heterozygous_gain",
    "dup",
    "gain",
    "homozygous_gain",
}

# States that represent a copy-number loss (deletion).
_LOSS_STATES = {
    "hemizygous_loss",
    "heterozygous_loss",
    "del",
    "homdel",
    "homozygous_loss",
}


def classify_absolute_cn(region: str, sex: str, cn: Optional[int]) -> str:
    """Map an absolute copy number to a biological state string."""
    if cn is None:
        return "unknown"
    if cn < 0:
        return "ambiguous"
    if region == "nonpar_x":
        if sex == "M":
            if cn == 1:
                return "normal"
            if cn == 2:
                return "hemizygous_gain"
            if cn >= 3:
                return "gain"
            if cn == 0:
                return "hemizygous_loss"
            return "ambiguous"
        # female
        if cn == 2:
            return "normal"
        if cn == 3:
            return "heterozygous_gain"
        if cn >= 4:
            return "gain"
        if cn == 1:
            return "heterozygous_loss"
        if cn == 0:
            return "homozygous_loss"
        return "ambiguous"
    # autosome or PAR
    if cn == 2:
        return "normal"
    if cn == 3:
        return "dup"
    if cn >= 4:
        return "gain"
    if cn == 1:
        return "del"
    if cn == 0:
        return "homdel"
    return "ambiguous"


def expected_cn_for_call_type(region: str, sex: str, call_type: str) -> Optional[int]:
    """Return the absolute CN implied by a DUP/DEL call type."""
    ct = str(call_type).upper()
    if region == "nonpar_x":
        if ct in ("DUP", "DUPLICATION", "GAIN", "3"):
            return 2 if sex == "M" else 3
        if ct in ("DEL", "DELETION", "LOSS", "1"):
            return 0 if sex == "M" else 1
    else:
        if ct in ("DUP", "DUPLICATION", "GAIN", "3"):
            return 3
        if ct in ("DEL", "DELETION", "LOSS", "1"):
            return 1
    return None


def state_direction(state: str) -> Optional[str]:
    """Map a state to a direction ("DUP"/"DEL") or None for neutral."""
    if state in _GAIN_STATES:
        return "DUP"
    if state in _LOSS_STATES:
        return "DEL"
    return None


def is_gain_state(state: str) -> bool:
    return state in _GAIN_STATES


def is_loss_state(state: str) -> bool:
    return state in _LOSS_STATES


def describe_state(region: str, sex: str, state: str) -> str:
    """Human-readable one-line description of a biological state."""
    if state == "normal":
        return "normal copy number"
    if state == "hemizygous_gain":
        return "hemizygous gain (male non-PAR X, CN=2)"
    if state == "heterozygous_gain":
        return "heterozygous gain (female non-PAR X, CN=3)"
    if state == "gain":
        return f"multi-copy gain ({'male' if sex == 'M' else 'female'}, X or autosome)"
    if state == "dup":
        return "heterozygous duplication (autosome/PAR, CN=3)"
    if state == "del":
        return "heterozygous deletion (autosome/PAR, CN=1)"
    if state == "hemizygous_loss":
        return "hemizygous loss (male non-PAR X, CN=0)"
    if state == "heterozygous_loss":
        return "heterozygous loss (female non-PAR X, CN=1)"
    if state == "homozygous_loss":
        return "homozygous loss (CN=0)"
    if state == "homdel":
        return "homozygous deletion (autosome/PAR, CN=0)"
    if state == "unknown":
        return "copy number unknown"
    return state
