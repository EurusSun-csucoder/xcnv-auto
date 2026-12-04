"""Exhaustive gene-level CNV scan for the X chromosome (v0.3.0).

``consensus`` reports only the loci where a CNV was actually called. The scan is
the complement: it reports **every gene** in the supplied target/exon BED — for
both deletions and duplications — including genes with no CNV. This makes the
"auto-compare all X-chromosome gene exons" goal concrete, and surfaces known
OMIM/HPO disease genes with their disease annotation and priority, sorted so
that disease genes (and affected genes) come first.
"""

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .intervals import overlap_length
from .models import HarmonizedCall, Interval, Sample


@dataclass
class GeneScanRecord:
    gene: str
    chrom: str
    start: int
    end: int
    n_exons: int = 0
    n_exons_dup: int = 0
    n_exons_del: int = 0
    any_dup: bool = False
    any_del: bool = False
    samples_dup: List[str] = field(default_factory=list)
    samples_del: List[str] = field(default_factory=list)
    region: str = "unknown"
    known_disease_gene: str = "0"
    omim_disease: str = ""
    inheritance: str = ""
    priority: str = "none"
    gain_pathogenic: str = ""   # "gain" when duplication is an established mechanism
    gain_note: str = ""


def _index_calls(harmonized: List[HarmonizedCall]) -> Dict:
    idx: Dict = {}
    for c in harmonized:
        idx.setdefault((c.sample_id, c.chrom), []).append(c)
    return idx


def run_gene_scan(
    exons: List[Interval],
    harmonized: List[HarmonizedCall],
    samples: List[Sample],
    db=None,
) -> List[GeneScanRecord]:
    """Scan every gene in ``exons`` for deletions and duplications."""
    from .annotate import format_disease_summary

    call_idx = _index_calls(harmonized)
    sample_ids = [s.sample_id for s in samples]

    # Group exons by gene (an interval may map to multiple overlapping genes).
    genes: Dict[str, dict] = {}
    for iv in exons:
        names = [g.strip() for g in (iv.gene or "").split(",") if g.strip()]
        if not names:
            continue
        for g in names:
            rec = genes.setdefault(
                g,
                {"intervals": [], "chrom": iv.chrom, "start": iv.start, "end": iv.end, "region": iv.region},
            )
            rec["intervals"].append(iv)
            rec["start"] = min(rec["start"], iv.start)
            rec["end"] = max(rec["end"], iv.end)

    records: List[GeneScanRecord] = []
    for gene, info in genes.items():
        n_dup = 0
        n_del = 0
        samples_dup: set = set()
        samples_del: set = set()
        for iv in info["intervals"]:
            exon_dup = False
            exon_del = False
            for sid in sample_ids:
                for c in call_idx.get((sid, iv.chrom), []):
                    if overlap_length(c.start, c.end, iv.start, iv.end) <= 0:
                        continue
                    if c.direction == "DUP":
                        exon_dup = True
                        samples_dup.add(sid)
                    elif c.direction == "DEL":
                        exon_del = True
                        samples_del.add(sid)
            if exon_dup:
                n_dup += 1
            if exon_del:
                n_del += 1

        rec = GeneScanRecord(
            gene=gene,
            chrom=info["chrom"],
            start=info["start"],
            end=info["end"],
            n_exons=len(info["intervals"]),
            n_exons_dup=n_dup,
            n_exons_del=n_del,
            any_dup=n_dup > 0,
            any_del=n_del > 0,
            samples_dup=sorted(samples_dup),
            samples_del=sorted(samples_del),
            region=info["region"],
        )
        if db is not None:
            anns = db.lookup(gene)
            rec.known_disease_gene = "1" if anns else "0"
            rec.omim_disease = format_disease_summary(anns)
            rec.inheritance = ";".join(sorted({a.inheritance for a in anns if a.inheritance}))
            rec.priority = db.priority(gene)
        # duplication-pathogenic flag is independent of the disease DB used
        from .disease_data import gain_mechanism_of
        _gain = gain_mechanism_of(gene)
        if _gain:
            rec.gain_pathogenic = "gain"
            rec.gain_note = _gain.get("note", "")
        records.append(rec)

    order = {"high": 0, "medium": 1, "none": 2}
    records.sort(key=lambda r: (order.get(r.priority, 2), not (r.any_dup or r.any_del), r.gene))
    return records


def build_exon_status_matrix(
    exons: List[Interval],
    harmonized: List[HarmonizedCall],
    samples: List[Sample],
) -> Tuple[List[dict], List[str]]:
    """Return (rows, sample_ids): one row per exon, with per-sample DUP/DEL state."""
    call_idx = _index_calls(harmonized)
    sample_ids = [s.sample_id for s in samples]
    rows: List[dict] = []
    for iv in exons:
        row = {
            "exon": iv.name or f"{iv.chrom}:{iv.start}-{iv.end}",
            "chrom": iv.chrom,
            "start": iv.start,
            "end": iv.end,
            "gene": iv.gene or "",
        }
        for sid in sample_ids:
            state = ""
            for c in call_idx.get((sid, iv.chrom), []):
                if overlap_length(c.start, c.end, iv.start, iv.end) <= 0:
                    continue
                if c.direction == "DUP":
                    state = "DUP"
                elif c.direction == "DEL" and state != "DUP":
                    state = "DEL"
            row[sid] = state
        rows.append(row)
    return rows, sample_ids


def scan_summary(records: List[GeneScanRecord]) -> Dict:
    n_dup = sum(1 for r in records if r.any_dup)
    n_del = sum(1 for r in records if r.any_del)
    n_known = sum(1 for r in records if r.known_disease_gene == "1")
    n_known_hit = sum(1 for r in records if r.known_disease_gene == "1" and (r.any_dup or r.any_del))
    return {
        "n_genes": len(records),
        "n_dup_genes": n_dup,
        "n_del_genes": n_del,
        "n_known_disease_genes": n_known,
        "n_known_disease_genes_with_cnv": n_known_hit,
    }


# ---------------------------------------------------------------------------
# Grouped (per-family / per-batch) summaries (v0.4.0)
# ---------------------------------------------------------------------------


def _gene_info(exons: List[Interval]) -> Dict:
    """gene -> {chrom, start, end, n_exons, region} (union span across exons)."""
    info: Dict[str, dict] = {}
    for iv in exons:
        for g in (iv.gene or "").split(","):
            g = g.strip()
            if not g:
                continue
            rec = info.setdefault(
                g,
                {"chrom": iv.chrom, "start": iv.start, "end": iv.end, "n_exons": 0, "region": iv.region},
            )
            rec["start"] = min(rec["start"], iv.start)
            rec["end"] = max(rec["end"], iv.end)
            rec["n_exons"] += 1
    return info


def _gene_sample_directions(
    exons: List[Interval],
    harmonized: List[HarmonizedCall],
    samples: List[Sample],
) -> Dict:
    """gene -> {sample_id: set(directions)} for samples carrying a CNV."""
    call_idx = _index_calls(harmonized)
    sids = [s.sample_id for s in samples]
    result: Dict[str, dict] = {}
    for iv in exons:
        for g in (iv.gene or "").split(","):
            g = g.strip()
            if not g:
                continue
            per = result.setdefault(g, {})
            for sid in sids:
                for c in call_idx.get((sid, iv.chrom), []):
                    if overlap_length(c.start, c.end, iv.start, iv.end) <= 0:
                        continue
                    if c.direction in ("DUP", "DEL"):
                        per.setdefault(sid, set()).add(c.direction)
    return result


def _make_hit(gene: str, info: Dict, direction: str, samples: List[str], db) -> dict:
    from .annotate import format_disease_summary

    gi = info.get(gene, {})
    hit = {
        "gene": gene,
        "chrom": gi.get("chrom", ""),
        "start": gi.get("start", ""),
        "end": gi.get("end", ""),
        "direction": direction,
        "samples": ",".join(sorted(samples)),
        "n_samples": len(samples),
        "known_disease_gene": "0",
        "omim_disease": "",
        "inheritance": "",
        "priority": "none",
    }
    if db is not None:
        anns = db.lookup(gene)
        hit["known_disease_gene"] = "1" if anns else "0"
        hit["omim_disease"] = format_disease_summary(anns)
        hit["inheritance"] = ";".join(sorted({a.inheritance for a in anns if a.inheritance}))
        hit["priority"] = db.priority(gene)
    return hit


def group_hits_by_family(exons, harmonized, samples, db=None) -> List[dict]:
    """One row per (family, gene, direction) where a CNV was found."""
    info = _gene_info(exons)
    gs = _gene_sample_directions(exons, harmonized, samples)
    fam_of = {s.sample_id: s.family_id for s in samples}
    hits: List[dict] = []
    for gene, per in gs.items():
        fam_dirs: Dict[str, set] = {}
        for sid, dirs in per.items():
            fam_dirs.setdefault(fam_of.get(sid, "UNKNOWN"), set()).update(dirs)
        for f in sorted(fam_dirs):
            for direction in sorted(fam_dirs[f]):
                carriers = sorted(
                    sid for sid, d in per.items()
                    if direction in d and fam_of.get(sid, "UNKNOWN") == f
                )
                h = _make_hit(gene, info, direction, carriers, db)
                h["family_id"] = f
                hits.append(h)
    return hits


def group_hits_by_batch(exons, harmonized, samples, db=None) -> List[dict]:
    """One row per (batch, gene, direction) where a CNV was found."""
    info = _gene_info(exons)
    gs = _gene_sample_directions(exons, harmonized, samples)
    batch_of = {s.sample_id: s.batch for s in samples}
    hits: List[dict] = []
    for gene, per in gs.items():
        batch_dirs: Dict[str, set] = {}
        for sid, dirs in per.items():
            batch_dirs.setdefault(batch_of.get(sid, "UNKNOWN"), set()).update(dirs)
        for b in sorted(batch_dirs):
            for direction in sorted(batch_dirs[b]):
                carriers = sorted(
                    sid for sid, d in per.items()
                    if direction in d and batch_of.get(sid, "UNKNOWN") == b
                )
                h = _make_hit(gene, info, direction, carriers, db)
                h["batch"] = b
                hits.append(h)
    return hits
