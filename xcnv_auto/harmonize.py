"""Harmonize raw calls to absolute copy number and a common interval space."""

from typing import Dict, List, Optional, Tuple

from .config import AnalysisConfig
from .intervals import canonical_chrom, classify_region, map_call_to_exons
from .models import Call, HarmonizedCall, Interval, Sample
from .par_regions import par_regions_zero_based
from .sexaware import (
    classify_absolute_cn,
    expected_cn_for_call_type,
    log2_to_cn,
    state_direction,
)


def _exon_key(chrom: str, exons: List[Interval]) -> str:
    if not exons:
        return ""
    names = sorted(iv.name if iv.name else f"{iv.start}-{iv.end}" for iv in exons)
    return f"{chrom}:{','.join(names)}"


def harmonize(
    calls: List[Call],
    samples_by_id: Dict[str, Sample],
    config: AnalysisConfig,
    exons: Optional[List[Interval]] = None,
) -> Tuple[List[HarmonizedCall], List[str]]:
    """Resolve raw calls to absolute CN + biological state.

    Returns ``(harmonized_calls, warnings)``.
    """
    par = par_regions_zero_based(config.genome_build)
    # Index exons by chromosome for fast lookup.
    exons_by_chrom: Dict[str, List[Interval]] = {}
    if exons:
        for iv in exons:
            exons_by_chrom.setdefault(iv.chrom, []).append(iv)

    out: List[HarmonizedCall] = []
    warnings: List[str] = []
    for call in calls:
        sample = samples_by_id.get(call.sample_id)
        if sample is None:
            warnings.append(
                f"Call sample {call.sample_id!r} not found in sample sheet; skipped "
                f"(caller={call.caller}, {call.chrom}:{call.start}-{call.end})."
            )
            continue

        region = classify_region(call.chrom, call.start, call.end, par)

        # --- absolute copy number -------------------------------------------
        abs_cn: Optional[int] = None
        if call.cn is not None:
            abs_cn = call.cn
        elif call.log2 is not None:
            abs_cn = log2_to_cn(call.log2, region, sample.sex, config.log2_mode_for(call.caller))
        elif call.call_type is not None:
            abs_cn = expected_cn_for_call_type(region, sample.sex, call.call_type)

        state = classify_absolute_cn(region, sample.sex, abs_cn)

        # If a call_type was supplied but we could not derive an absolute CN,
        # fall back to the explicit DUP/DEL direction for downstream grouping.
        # When an absolute CN IS known, the CN-derived state takes precedence
        # (a caller's "type" label must not override a measured copy number).
        direction = state_direction(state)
        if direction is None and abs_cn is None and call.call_type is not None:
            direction = call.call_type

        # --- exon mapping ---------------------------------------------------
        matched: List[Interval] = []
        if exons:
            chrom_ivs = exons_by_chrom.get(canonical_chrom(call.chrom), [])
            matched = map_call_to_exons(
                call.start,
                call.end,
                chrom_ivs,
                min_exon_overlap_fraction=config.harmonize.min_exon_overlap_fraction,
                require_full_exon=config.harmonize.require_full_exon,
            )

        if matched:
            span_start = min(iv.start for iv in matched)
            span_end = max(iv.end for iv in matched)
            key = _exon_key(canonical_chrom(call.chrom), matched)
            exon_names = [iv.name for iv in matched if iv.name]
            # An interval may have been backfilled with a comma-joined gene list
            # (overlapping/nested genes); split and dedupe so each gene appears
            # exactly once and separately.
            _genes = sorted({g.strip() for iv in matched if iv.gene for g in iv.gene.split(",") if g.strip()})
            gene = ",".join(_genes) if _genes else None
        else:
            span_start, span_end = call.start, call.end
            key = f"{canonical_chrom(call.chrom)}:{call.start}-{call.end}"
            exon_names = list(call.exons)
            gene = None

        out.append(
            HarmonizedCall(
                sample_id=call.sample_id,
                interval_key=key,
                chrom=canonical_chrom(call.chrom),
                start=span_start,
                end=span_end,
                caller=call.caller,
                batch=sample.batch if call.batch is None else call.batch,
                sex=sample.sex,
                region=region,
                abs_cn=abs_cn,
                state=state,
                direction=direction,
                score=call.score,
                exons=exon_names,
                gene=gene,
                source=call.source,
            )
        )
    return out, warnings
