"""Writers for harmonized calls, consensus records, and summaries."""

import csv
import json
import os
from typing import Dict, List, Optional

from .models import Call, ConsensusRecord, HarmonizedCall

_HARM_HEADER = [
    "sample_id",
    "caller",
    "batch",
    "chrom",
    "start",
    "end",
    "region",
    "sex",
    "abs_cn",
    "state",
    "direction",
    "score",
    "exons",
    "gene",
    "interval_key",
    "source",
]

_CANON_HEADER = [
    "sample_id",
    "caller",
    "batch",
    "chrom",
    "start",
    "end",
    "cn",
    "log2",
    "call_type",
    "score",
    "exons",
    "source",
]

_CONS_HEADER = [
    "family_id",
    "chrom",
    "start",
    "end",
    "region",
    "direction",
    "gene",
    "known_disease_gene",
    "omim_disease",
    "inheritance",
    "priority",
    "exons",
    "supported",
    "n_callers",
    "callers",
    "n_batches",
    "batches",
    "sample_states",
    "sample_cn",
    "flags",
    "evidence",
]


def _write_tsv(path: str, header: List[str], rows: List[List[object]]) -> None:
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for r in rows:
            w.writerow(["" if v is None else v for v in r])


def write_canonical(calls: List[Call], path: str) -> None:
    rows = []
    for c in calls:
        rows.append(
            [
                c.sample_id,
                c.caller,
                c.batch,
                c.chrom,
                c.start,
                c.end,
                c.cn,
                ("" if c.log2 is None else f"{c.log2:.4f}"),
                c.call_type,
                c.score,
                ",".join(c.exons),
                c.source,
            ]
        )
    _write_tsv(path, _CANON_HEADER, rows)


def write_harmonized(calls: List[HarmonizedCall], path: str) -> None:
    rows = []
    for c in calls:
        rows.append(
            [
                c.sample_id,
                c.caller,
                c.batch,
                c.chrom,
                c.start,
                c.end,
                c.region,
                c.sex,
                c.abs_cn,
                c.state,
                c.direction,
                ("" if c.score is None else f"{c.score:.4f}"),
                ",".join(c.exons),
                c.gene,
                c.interval_key,
                c.source,
            ]
        )
    _write_tsv(path, _HARM_HEADER, rows)


def write_consensus(records: List[ConsensusRecord], path: str, db=None) -> None:
    """Write consensus records; if ``db`` (a DiseaseDB) is given, annotate genes."""
    from .annotate import format_disease_summary

    rows = []
    for r in records:
        gene = r.gene or ""
        genes = [g.strip() for g in gene.split(",") if g.strip()]
        anns = [a for g in genes for a in db.lookup(g)] if db is not None else []
        known = "1" if anns else "0"
        disease = (
            "; ".join(f"{g}: {format_disease_summary(db.lookup(g))}" for g in genes if db.lookup(g))
            if db is not None and genes
            else ""
        )
        inheritance = ";".join(sorted({a.inheritance for a in anns if a.inheritance}))
        if db is not None and genes:
            prios = [db.priority(g) for g in genes]
            priority = "high" if "high" in prios else ("medium" if "medium" in prios else "none")
        else:
            priority = ""
        rows.append(
            [
                r.family_id,
                r.chrom,
                r.start,
                r.end,
                r.region,
                r.direction,
                gene,
                known,
                disease,
                inheritance,
                priority,
                ",".join(r.exons),
                "1" if r.supported else "0",
                r.n_callers,
                ",".join(r.callers_detecting),
                r.n_batches,
                ",".join(r.batches_detecting),
                ";".join(f"{k}={v}" for k, v in sorted(r.sample_states.items())),
                ";".join(f"{k}={v}" for k, v in sorted(r.sample_cn.items())),
                ";".join(r.flags),
                r.evidence,
            ]
        )
    _write_tsv(path, _CONS_HEADER, rows)


def write_disease_annotations(records: List[ConsensusRecord], db, path: str) -> None:
    """Write one row per (gene, disease) for genes flagged in consensus records."""
    header = [
        "gene_symbol",
        "known_disease_gene",
        "priority",
        "gene_mim",
        "phenotype_mim",
        "disease",
        "inheritance",
        "cytoband",
        "source",
    ]
    seen = set()
    rows = []
    for r in records:
        genes = [g.strip() for g in (r.gene or "").split(",") if g.strip()]
        for gene in genes:
            if gene.upper() in seen:
                continue
            seen.add(gene.upper())
            anns = db.lookup(gene)
            if not anns:
                rows.append([gene, "0", "none", "", "", "", "", "", ""])
                continue
            for a in anns:
                rows.append(
                    [
                        a.gene_symbol or gene,
                        "1",
                        db.priority(gene),
                        a.gene_mim or "",
                        a.phenotype_mim or "",
                        a.disease or "",
                        a.inheritance or "",
                        a.cytoband or "",
                        a.source or "",
                    ]
                )
    _write_tsv(path, header, rows)


_GENE_SCAN_HEADER = [
    "gene",
    "chrom",
    "start",
    "end",
    "region",
    "n_exons",
    "n_exons_dup",
    "n_exons_del",
    "any_dup",
    "any_del",
    "samples_dup",
    "samples_del",
    "known_disease_gene",
    "omim_disease",
    "inheritance",
    "priority",
    "gain_pathogenic",
    "gain_note",
]


def write_gene_scan(records, path: str) -> None:
    """Write the exhaustive per-gene scan (one row per gene in the BED)."""
    rows = []
    for r in records:
        rows.append(
            [
                r.gene,
                r.chrom,
                r.start,
                r.end,
                r.region,
                r.n_exons,
                r.n_exons_dup,
                r.n_exons_del,
                "1" if r.any_dup else "0",
                "1" if r.any_del else "0",
                ",".join(r.samples_dup),
                ",".join(r.samples_del),
                r.known_disease_gene,
                r.omim_disease,
                r.inheritance,
                r.priority,
                r.gain_pathogenic,
                r.gain_note,
            ]
        )
    _write_tsv(path, _GENE_SCAN_HEADER, rows)


def write_exon_status(rows: List[dict], sample_ids: List[str], path: str) -> None:
    """Write the exon x sample CNV-status matrix."""
    header = ["exon", "chrom", "start", "end", "gene"] + list(sample_ids)
    out = []
    for r in rows:
        out.append([r.get(k, "") for k in header])
    _write_tsv(path, header, out)


_HIT_HEADER = [
    "gene",
    "chrom",
    "start",
    "end",
    "direction",
    "samples",
    "n_samples",
    "known_disease_gene",
    "omim_disease",
    "inheritance",
    "priority",
]


def write_hit_summary(rows: List[dict], key_column: str, path: str) -> None:
    """Write grouped (per-family / per-batch) CNV hits."""
    header = [key_column] + _HIT_HEADER
    out = []
    for r in rows:
        out.append([r.get(k, "") for k in header])
    _write_tsv(path, header, out)


def write_consensus_bed(records: List[ConsensusRecord], path: str) -> None:
    """Write supported consensus calls as a 0-based half-open BED."""
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        for r in records:
            fh.write(
                "\t".join(
                    [
                        r.chrom,
                        str(r.start),
                        str(r.end),
                        r.family_id,
                        r.direction or ".",
                        "SUPPORTED" if r.supported else "UNSUPPORTED",
                        r.region,
                        r.gene or ".",
                        ",".join(r.exons) or ".",
                    ]
                )
                + "\n"
            )


def build_summary(
    records: List[ConsensusRecord],
    harmonized: List[HarmonizedCall],
    canonical: List[Call],
    warnings: List[str],
) -> Dict:
    supported = [r for r in records if r.supported]
    dup = [r for r in records if r.direction == "DUP"]
    dele = [r for r in records if r.direction == "DEL"]
    return {
        "n_input_calls": len(canonical),
        "n_harmonized_calls": len(harmonized),
        "n_consensus_records": len(records),
        "n_supported": len(supported),
        "n_dup": len(dup),
        "n_del": len(dele),
        "n_warnings": len(warnings),
        "warnings": warnings,
    }


def write_summary_json(summary: Dict, path: str) -> None:
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2)


def write_summary_txt(summary: Dict, path: str) -> None:
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    lines = [
        "xcnv-auto summary",
        "=" * 40,
        f"input calls        : {summary['n_input_calls']}",
        f"harmonized calls   : {summary['n_harmonized_calls']}",
        f"consensus records  : {summary['n_consensus_records']}",
        f"supported          : {summary['n_supported']}",
        f"duplications       : {summary['n_dup']}",
        f"deletions          : {summary['n_del']}",
        f"warnings           : {summary['n_warnings']}",
    ]
    if summary["warnings"]:
        lines.append("")
        lines.append("warnings:")
        for w in summary["warnings"]:
            lines.append(f"  - {w}")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
