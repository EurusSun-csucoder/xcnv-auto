"""Benchmark evaluation engine (v0.4.4).

Compares caller call-sets (and the xcnv-auto consensus of those sets) against a
truth set of CNV intervals, computing interval-level TP / FP / FN,
precision / recall / F1 and direction concordance. Designed for the software
paper benchmark (see docs/benchmark_plan.md).

Truth format (TSV, 1-based inclusive):
    CONTIG  START  END  CALL_TYPE        (header row; aliases: chrom/chromosome,
                                              start/end, type/direction/call_type)

Each --calls file uses the generic call TSV already supported elsewhere:
    SAMPLE  CONTIG  START  END  [COPY_NUMBER]  [CALL_TYPE]
Only CONTIG/START/END (+ CALL_TYPE when present) are required here; direction
falls back to the type column and defaults to unknown (which never matches).
"""

import csv
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .intervals import canonical_chrom


@dataclass
class TruthRecord:
    chrom: str
    start: int
    end: int
    call_type: str  # DUP | DEL


@dataclass
class EvalCall:
    chrom: str
    start: int
    end: int
    call_type: str = ""


def _norm_type(raw: str) -> str:
    t = (raw or "").strip().upper()
    if t in ("DUP", "DUPLICATION", "GAIN", "COPY_NUMBER_GAIN", "CN2_PLUS"):
        return "DUP"
    if t in ("DEL", "DELETION", "LOSS", "COPY_NUMBER_LOSS"):
        return "DEL"
    return ""


def read_truth(path: str) -> List[TruthRecord]:
    out: List[TruthRecord] = []
    with open(path, "r", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            keys = {k.strip().lower(): (v or "").strip() for k, v in row.items() if k}
            chrom = keys.get("contig") or keys.get("chrom") or keys.get("chromosome")
            start = keys.get("start")
            end = keys.get("end")
            ctype = keys.get("call_type") or keys.get("type") or keys.get("direction")
            if not (chrom and start and end):
                continue
            t = _norm_type(ctype)
            if not t:
                continue
            out.append(TruthRecord(canonical_chrom(chrom), int(start), int(end), t))
    return out


def read_calls_simple(path: str) -> List[EvalCall]:
    out: List[EvalCall] = []
    with open(path, "r", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            keys = {k.strip().lower(): (v or "").strip() for k, v in row.items() if k}
            chrom = keys.get("contig") or keys.get("chrom") or keys.get("chromosome")
            start, end = keys.get("start"), keys.get("end")
            if not (chrom and start and end):
                continue
            out.append(
                EvalCall(
                    canonical_chrom(chrom),
                    int(start),
                    int(end),
                    _norm_type(keys.get("call_type") or keys.get("type") or keys.get("direction")),
                )
            )
    return out


def _reciprocal(a_start: int, a_end: int, b_start: int, b_end: int) -> float:
    ov = min(a_end, b_end) - max(a_start, b_start)
    if ov <= 0:
        return 0.0
    la, lb = a_end - a_start, b_end - b_start
    if la <= 0 or lb <= 0:
        return 0.0
    return min(ov / la, ov / lb)


def _match(call: EvalCall, truth: List[TruthRecord], min_reciprocal: float) -> Tuple[bool, bool]:
    """Return (any_overlap_same_type, direction_concordant_when_overlapping)."""
    hit = False
    concordant = False
    for t in truth:
        if t.chrom != call.chrom:
            continue
        if _reciprocal(call.start, call.end, t.start, t.end) >= min_reciprocal:
            hit = True
            if call.call_type and call.call_type == t.call_type:
                concordant = True
    return hit, concordant


def evaluate_callset(
    truth: List[TruthRecord], calls: List[EvalCall], min_reciprocal: float = 0.5
) -> Dict[str, object]:
    tp = fp = fn = 0
    dir_hits = 0
    for call in calls:
        hit, concordant = _match(call, truth, min_reciprocal)
        if concordant:
            tp += 1
            dir_hits += 1
        elif hit:
            # overlaps truth but wrong direction: false positive, and the
            # corresponding truth interval is not claimed
            fp += 1
        else:
            fp += 1
    for t in truth:
        covered = any(
            c.chrom == t.chrom and c.call_type == t.call_type
            and _reciprocal(c.start, c.end, t.start, t.end) >= min_reciprocal
            for c in calls
        )
        if not covered:
            fn += 1
    precision = tp / (tp + fp) if (tp + fp) else 0.0
    recall = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0.0
    dir_conc = dir_hits / (tp + fp) if (tp + fp) else 0.0
    return {
        "n_calls": len(calls),
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "precision": round(precision, 4),
        "recall": round(recall, 4),
        "f1": round(f1, 4),
        "direction_concordance": round(dir_conc, 4),
    }


def _consensus_sets(
    by_caller: Dict[str, List[EvalCall]], min_callers: int = 2, min_reciprocal: float = 0.5
) -> List[EvalCall]:
    """Cluster identical-direction overlapping calls across callers; keep
    clusters supported by at least ``min_callers`` distinct callers."""
    all_calls = [(name, c) for name, cs in by_caller.items() for c in cs]
    clusters: List[Dict] = []
    for name, c in all_calls:
        placed = False
        for cl in clusters:
            lead = cl["lead"]
            if lead.call_type == c.call_type and lead.chrom == c.chrom and _reciprocal(
                lead.start, lead.end, c.start, c.end
            ) >= min_reciprocal:
                cl["members"].append((name, c))
                placed = True
                break
        if not placed:
            clusters.append({"lead": c, "members": [(name, c)]})
    out = []
    for cl in clusters:
        names = {n for n, _ in cl["members"]}
        if len(names) >= min_callers:
            out.append(cl["lead"])
    return out


def compare_callsets(
    truth: List[TruthRecord],
    by_caller: Dict[str, List[EvalCall]],
    min_callers: int = 2,
    min_reciprocal: float = 0.5,
) -> Tuple[List[Dict[str, object]], List[str]]:
    """Evaluate every caller set and the consensus set. Returns (rows, warnings)."""
    rows: List[Dict[str, object]] = []
    warnings: List[str] = []
    for name, calls in by_caller.items():
        m = evaluate_callset(truth, calls, min_reciprocal)
        m["callset"] = name
        rows.append(m)
    if len(by_caller) >= 2 and min_callers > 1:
        cons = _consensus_sets(by_caller, min_callers, min_reciprocal)
        m = evaluate_callset(truth, cons, min_reciprocal)
        m["callset"] = f"consensus(min_callers={min_callers})"
        rows.append(m)
    elif min_callers > 1:
        warnings.append("fewer than two caller sets supplied; consensus row skipped")
    return rows, warnings


def write_results(rows: List[Dict[str, object]], path: str) -> None:
    header = [
        "callset", "n_calls", "tp", "fp", "fn", "precision", "recall", "f1",
        "direction_concordance",
    ]
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow([r.get(k, "") for k in header])
