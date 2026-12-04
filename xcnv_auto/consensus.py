"""Cross-caller, cross-batch, cross-family joint consensus calling."""

from typing import Dict, List, Optional, Tuple

from .config import AnalysisConfig
from .family import build_families, check_x_segregation
from .intervals import reciprocal_overlap
from .models import ConsensusRecord, HarmonizedCall, Sample
from .sexaware import expected_cn_for_call_type, is_gain_state, is_loss_state


def cluster_loci(
    calls: List[HarmonizedCall], min_reciprocal_overlap: float
) -> List[List[HarmonizedCall]]:
    """Cluster harmonized calls into loci by chromosome and reciprocal overlap."""
    by_chrom: Dict[str, List[HarmonizedCall]] = {}
    for c in calls:
        by_chrom.setdefault(c.chrom, []).append(c)

    loci: List[List[HarmonizedCall]] = []
    for chrom, cs in by_chrom.items():
        ordered = sorted(cs, key=lambda c: (c.start, c.end))
        clusters: List[List[HarmonizedCall]] = []
        for c in ordered:
            placed = False
            for cl in clusters:
                s = min(x.start for x in cl)
                e = max(x.end for x in cl)
                if reciprocal_overlap(c.start, c.end, s, e) >= min_reciprocal_overlap:
                    cl.append(c)
                    placed = True
                    break
            if not placed:
                clusters.append([c])
        loci.extend(clusters)
    return loci


def _pick_direction(calls: List[HarmonizedCall], config: AnalysisConfig) -> Tuple[Optional[str], bool]:
    """Choose the consensus direction for a set of calls.

    Returns ``(direction, conflicted)``.
    """
    if config.consensus.direction in ("DUP", "DEL"):
        return config.consensus.direction, False

    n_dup = sum(1 for c in calls if c.direction == "DUP")
    n_del = sum(1 for c in calls if c.direction == "DEL")
    if n_dup > n_del:
        return "DUP", n_del > 0
    if n_del > n_dup:
        return "DEL", n_dup > 0
    return None, (n_dup > 0 and n_del > 0)


def _best_call_for_sample(
    calls: List[HarmonizedCall], sample_id: str, direction: str
) -> Optional[HarmonizedCall]:
    cands = [c for c in calls if c.sample_id == sample_id and c.direction == direction]
    if not cands:
        return None
    # Prefer a call with a clear gain/loss state and an absolute CN.
    cands = sorted(cands, key=lambda c: (c.abs_cn is None, c.score is None))
    return cands[0]


def build_record(
    family_id: str,
    locus_calls: List[HarmonizedCall],
    family_members: List[Sample],
    config: AnalysisConfig,
) -> ConsensusRecord:
    direction, conflicted = _pick_direction(locus_calls, config)

    rec = ConsensusRecord(family_id=family_id, direction=direction)
    if locus_calls:
        rec.chrom = locus_calls[0].chrom
        rec.start = min(c.start for c in locus_calls)
        rec.end = max(c.end for c in locus_calls)
        rec.region = locus_calls[0].region
        exon_names: List[str] = []
        for c in locus_calls:
            for e in c.exons:
                if e and e not in exon_names:
                    exon_names.append(e)
        rec.exons = sorted(exon_names)
        genes: List[str] = []
        for c in locus_calls:
            for g in (c.gene or "").split(","):
                g = g.strip()
                if g and g not in genes:
                    genes.append(g)
        rec.gene = ",".join(sorted(genes)) if genes else None

    if conflicted:
        rec.flags.append("direction_conflict")

    direction_calls = [c for c in locus_calls if c.direction == direction] if direction else []

    for member in family_members:
        best = _best_call_for_sample(direction_calls, member.sample_id, direction) if direction else None
        if best is not None:
            rec.sample_states[member.sample_id] = best.state
            rec.sample_cn[member.sample_id] = best.abs_cn
        else:
            rec.sample_states[member.sample_id] = "no_call"
            rec.sample_cn[member.sample_id] = None

    rec.callers_detecting = sorted({c.caller for c in direction_calls})
    rec.batches_detecting = sorted({c.batch for c in direction_calls if c.batch})
    rec.n_callers = len(rec.callers_detecting)
    rec.n_batches = len(rec.batches_detecting)

    # --- sex-appropriateness flags (non-PAR X only) -----------------------
    if direction and rec.region == "nonpar_x":
        for member in family_members:
            cn = rec.sample_cn.get(member.sample_id)
            if cn is None:
                continue
            expected = expected_cn_for_call_type("nonpar_x", member.sex, direction)
            if expected is not None and cn != expected:
                rec.flags.append(
                    f"unexpected_cn_for_sex:{member.sample_id}(cn={cn})"
                )

    # --- segregation flags (advisory) ------------------------------------
    if direction and config.consensus.soft_segregation:
        rec.flags.extend(check_x_segregation(family_members, rec.sample_states, direction))

    # --- capture-kit consistency (same kit is required for valid cross-batch
    # --- harmonization of a family) ---------------------------------------
    kits = sorted({m.kit for m in family_members if m.kit})
    if len(kits) > 1:
        rec.flags.append("mixed_kit_within_family")

    # --- support determination -------------------------------------------
    proband = next((m for m in family_members if m.role == "proband"), None)
    proband_detected = False
    if proband is not None and direction:
        st = rec.sample_states.get(proband.sample_id)
        proband_detected = (direction == "DUP" and is_gain_state(st)) or (
            direction == "DEL" and is_loss_state(st)
        )
    if proband is None:
        rec.flags.append("no_proband_identified")

    if config.consensus.min_batches > 0 and rec.n_batches < config.consensus.min_batches:
        rec.flags.append("below_min_batches")

    rec.supported = bool(
        direction
        and proband_detected
        and rec.n_callers >= config.consensus.min_callers
    )

    # --- evidence string --------------------------------------------------
    sample_parts = []
    for m in family_members:
        st = rec.sample_states.get(m.sample_id, "no_call")
        cn = rec.sample_cn.get(m.sample_id, "?")
        sample_parts.append(f"{m.sample_id}({m.sex})={st}/CN{cn}")
    rec.evidence = "; ".join(sample_parts) + (
        f" | callers={','.join(rec.callers_detecting)} | batches={','.join(rec.batches_detecting)}"
    )
    return rec


def run_consensus(
    harmonized_calls: List[HarmonizedCall],
    samples: List[Sample],
    config: AnalysisConfig,
) -> List[ConsensusRecord]:
    """Produce one consensus record per (locus, family) pair."""
    by_id = {s.sample_id: s for s in samples}
    families = build_families(samples)

    loci = cluster_loci(harmonized_calls, config.harmonize.min_reciprocal_overlap)

    records: List[ConsensusRecord] = []
    for locus in loci:
        by_family: Dict[str, List[HarmonizedCall]] = {}
        for c in locus:
            fam = by_id.get(c.sample_id).family_id if c.sample_id in by_id else "UNKNOWN"
            by_family.setdefault(fam, []).append(c)

        for fam_id, fam_calls in by_family.items():
            members = families.get(fam_id, [])
            if not members:
                # Unknown family: derive members from the samples present.
                members = [by_id[c.sample_id] for c in fam_calls if c.sample_id in by_id]
            records.append(build_record(fam_id, fam_calls, members, config))

    return records
