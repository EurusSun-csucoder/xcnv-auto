"""Family / pedigree helpers and X-linked segregation checks."""

from typing import Dict, List, Optional

from .models import Sample
from .sexaware import is_gain_state, is_loss_state


def build_families(samples: List[Sample]) -> Dict[str, List[Sample]]:
    """Group samples by family_id."""
    fams: Dict[str, List[Sample]] = {}
    for s in samples:
        fams.setdefault(s.family_id, []).append(s)
    return fams


def sample_is_carrier(state: Optional[str], direction: str) -> bool:
    """True if the state indicates the sample carries the given direction."""
    if not state:
        return False
    if direction == "DUP":
        return is_gain_state(state)
    if direction == "DEL":
        return is_loss_state(state)
    return False


def check_x_segregation(
    family: List[Sample],
    sample_states: Dict[str, str],
    direction: str,
) -> List[str]:
    """Return advisory X-linked segregation flags (never hard-filters here).

    ``sample_states`` maps sample_id -> biological state.
    """
    flags: List[str] = []
    by_id = {s.sample_id: s for s in family}
    proband = next((s for s in family if s.role == "proband"), None)

    # father -> son transmission is impossible for X-linked loci.
    for s in family:
        if s.sex == "M" and sample_is_carrier(sample_states.get(s.sample_id), direction):
            father = by_id.get(s.father_id)
            if father and father.sex == "M" and sample_is_carrier(
                sample_states.get(father.sample_id), direction
            ):
                flags.append("father_to_son_transmission_inconsistent")

    if proband is None:
        return flags

    pstate = sample_states.get(proband.sample_id)
    if not sample_is_carrier(pstate, direction):
        flags.append("proband_not_carrier")
        return flags

    if proband.sex == "M":
        mother = by_id.get(proband.mother_id)
        if mother and not sample_is_carrier(sample_states.get(mother.sample_id), direction):
            # Not necessarily an error: the variant may be de novo.
            flags.append("no_maternal_carrier_de_novo_possible")
    else:  # female proband
        father = by_id.get(proband.father_id)
        if father and not sample_is_carrier(sample_states.get(father.sample_id), direction):
            flags.append("no_paternal_carrier_de_novo_possible")
    return flags
