"""Command-line interface for xcnv-auto."""

import argparse
import csv
import os
import sys
from typing import List, Optional, Tuple

from .config import AnalysisConfig, HarmonizeConfig, ConsensusConfig
from .consensus import run_consensus
from .harmonize import harmonize
from .intervals import read_bed
from .io_parsers import parse_calls, parse_sample_sheet
from .annotate import DiseaseDB
from .fetch_genes import fetch_genes, write_gene_annotation
from .gene_map import GeneMap
from .evaluate import compare_callsets, read_calls_simple, read_truth, write_results
from .models import Call, Interval, Sample
from .scan import (
    build_exon_status_matrix,
    group_hits_by_batch,
    group_hits_by_family,
    run_gene_scan,
    scan_summary,
)
from .html_report import render_report
from .report import (
    build_summary,
    write_canonical,
    write_consensus,
    write_consensus_bed,
    write_disease_annotations,
    write_exon_status,
    write_gene_scan,
    write_harmonized,
    write_hit_summary,
    write_summary_json,
    write_summary_txt,
)
from .version import __version__


def _parse_manifest(path: str) -> List[dict]:
    """Parse a manifest TSV (caller, path, sample_id, batch).

    Relative ``path`` values are resolved against the manifest's directory.
    """
    base = os.path.dirname(os.path.abspath(path))
    entries = []
    with open(path, "r", encoding="utf-8-sig") as fh:
        headers = None
        for raw in fh:
            line = raw.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            cols = line.split("\t")
            if headers is None:
                headers = [h.strip().lower() for h in cols]
                continue
            row = dict(zip(headers, [c.strip() for c in cols]))
            if "caller" not in row or "path" not in row:
                raise ValueError("Manifest requires 'caller' and 'path' columns.")
            if not row.get("path"):
                continue
            p = row["path"]
            if not os.path.isabs(p):
                p = os.path.join(base, p)
            entries.append(
                {
                    "caller": row["caller"],
                    "path": p,
                    "sample_id": row.get("sample_id") or None,
                    "batch": row.get("batch") or None,
                }
            )
    return entries


def _split_call_path(pathpart: str) -> List[str]:
    """Split ``PATH[:SAMPLE[:BATCH]]`` without breaking a Windows drive letter."""
    # A leading "C:" / "D:" drive colon must not be treated as a separator.
    if len(pathpart) >= 2 and pathpart[1] == ":" and pathpart[0].isalpha():
        head = pathpart[:2]
        parts = pathpart[2:].split(":")
        parts[0] = head + parts[0]
        return parts
    return pathpart.split(":")


def _parse_call_specs(specs: Optional[List[str]]) -> List[dict]:
    """Parse ``--call CALLER=PATH[:SAMPLE[:BATCH]]`` convenience specs."""
    entries = []
    for spec in specs or []:
        if "=" not in spec:
            raise ValueError(f"--call expects CALLER=PATH, got {spec!r}")
        caller, pathpart = spec.split("=", 1)
        parts = _split_call_path(pathpart)
        path = parts[0]
        sample_id = parts[1] if len(parts) > 1 and parts[1] else None
        batch = parts[2] if len(parts) > 2 and parts[2] else None
        entries.append(
            {"caller": caller.strip(), "path": path, "sample_id": sample_id, "batch": batch}
        )
    return entries


def _build_config(args) -> AnalysisConfig:
    return AnalysisConfig(
        genome_build=args.genome_build,
        generic_coords=args.generic_coords,
        cnvkit_coords=args.cnvkit_coords,
        gcnv_coords=args.gcnv_coords,
        rtool_coords=args.rtool_coords,
        x_log2_mode=args.x_log2_mode,
        harmonize=HarmonizeConfig(
            min_reciprocal_overlap=getattr(args, "min_overlap", 0.5),
            min_exon_overlap_fraction=getattr(args, "min_exon_overlap", 0.5),
            require_full_exon=getattr(args, "require_full_exon", False),
        ),
        consensus=ConsensusConfig(
            min_callers=getattr(args, "min_callers", 1),
            min_batches=getattr(args, "min_batches", 0),
            direction=getattr(args, "direction", "auto"),
            soft_segregation=not getattr(args, "no_segregation", False),
        ),
    )


def _coords_for(caller: str, config: AnalysisConfig) -> str:
    c = caller.lower()
    if c == "gcnv":
        return config.gcnv_coords
    if c == "cnvkit":
        return config.cnvkit_coords
    if c in ("exomedepth", "decon"):
        return config.rtool_coords
    return config.generic_coords


def _load(
    args,
) -> Tuple[List[Call], List[Sample], Optional[List[Interval]], AnalysisConfig]:
    config = _build_config(args)
    samples = parse_sample_sheet(args.samples)

    entries = []
    if args.manifest:
        entries += _parse_manifest(args.manifest)
    entries += _parse_call_specs(args.call)

    if not entries:
        raise ValueError("No CNV inputs supplied (use --manifest and/or --call).")

    exons = read_bed(
        args.exons,
        genome_build=config.genome_build,
        zero_based=(args.exons_coords == "0based"),
        name_col=args.exons_name_col,
        gene_col=args.exons_gene_col,
    ) if args.exons else None

    # Interval -> gene backfill when the exon BED has no gene column.
    ga_path = getattr(args, "gene_annotation", None) or _default_gene_annotation(config.genome_build)
    if exons and any(iv.gene is None for iv in exons) and ga_path and os.path.exists(ga_path):
        gm = GeneMap.from_tsv(ga_path, coords="1based")
        for iv in exons:
            if not iv.gene:
                syms = gm.symbols(iv.chrom, iv.start, iv.end)
                if syms:
                    iv.gene = ",".join(syms)

    # Map sample_id -> batch from the sample sheet for batch fallback.
    batch_by_sample = {s.sample_id: s.batch for s in samples}

    calls: List[Call] = []
    for e in entries:
        caller = e["caller"].lower()
        batch = e["batch"] or None
        parsed = parse_calls(
            caller,
            e["path"],
            coords=_coords_for(caller, config),
            sample_id=e["sample_id"],
            batch=batch,
            exons=exons,
        )
        for c in parsed:
            if c.batch is None:
                c.batch = batch_by_sample.get(c.sample_id)
            calls.append(c)

    return calls, samples, exons, config


def _add_common_input_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--samples", required=True, help="Sample sheet TSV (sample_id, family_id, sex, batch, ...)")
    p.add_argument("--exons", help="Optional canonical exon/target BED for harmonization.")
    p.add_argument("--gene-annotation", default=None, help="Gene-coordinate TSV for interval->gene backfill (defaults to the bundled X-chromosome table matching --genome-build).")
    p.add_argument("--exons-coords", default="0based", choices=["0based", "1based"], help="Coordinate convention of the exon BED (default 0based).")
    p.add_argument("--exons-name-col", type=int, default=3, help="0-based column index of exon name in BED (default 3).")
    p.add_argument("--exons-gene-col", type=int, default=None, help="0-based column index of gene in BED (optional).")
    p.add_argument("--manifest", help="Manifest TSV listing caller inputs (caller, path, sample_id, batch).")
    p.add_argument("--call", action="append", help="Convenience: CALLER=PATH[:SAMPLE[:BATCH]] (repeatable).")
    p.add_argument("--genome-build", default="GRCh37", choices=["GRCh37", "GRCh38"], help="Reference build for PAR annotation.")
    p.add_argument("--generic-coords", default="0based", choices=["0based", "1based"])
    p.add_argument("--cnvkit-coords", default="0based", choices=["0based", "1based"])
    p.add_argument("--gcnv-coords", default="1based", choices=["0based", "1based"])
    p.add_argument("--rtool-coords", default="1based", choices=["0based", "1based"])
    p.add_argument("--x-log2-mode", default="self", choices=["self", "diploid_female", "haploid_male", "diploid_sexcorrected"], help="How X-chromosome log2 ratios are referenced (CNVkit is always diploid_sexcorrected).")


def _add_analysis_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--min-overlap", type=float, default=0.5, help="Min reciprocal overlap to merge loci (default 0.5).")
    p.add_argument("--min-exon-overlap", type=float, default=0.5, help="Min fraction of an exon covered to assign a call (default 0.5).")
    p.add_argument("--require-full-exon", action="store_true", help="Require a call to fully cover an exon to assign it.")
    p.add_argument("--min-callers", type=int, default=1, help="Min distinct callers to support a locus (default 1).")
    p.add_argument("--min-batches", type=int, default=0, help="Min batches to support a locus (0 disables).")
    p.add_argument("--direction", default="auto", choices=["auto", "DUP", "DEL"], help="Consensus direction.")
    p.add_argument("--no-segregation", action="store_true", help="Disable advisory X-linked segregation flags.")
    p.add_argument("--disease-db", default=None, help="Path to a custom disease-gene TSV (defaults to the built-in curated X-linked table).")


def _load_db(args):
    """Load the disease annotation database (custom TSV or built-in)."""
    if getattr(args, "disease_db", None):
        return DiseaseDB.from_tsv(args.disease_db)
    return DiseaseDB.builtin()


def _default_gene_annotation(build: str) -> str:
    """Path to the bundled X-chromosome gene-coordinate table for a build."""
    key = build.upper().replace("-", "").replace("_", "")
    fn = "x_genes_grch38.tsv" if key in ("GRCH38", "HG38") else "x_genes_grch37.tsv"
    return os.path.join(os.path.dirname(__file__), "data", fn)


def _cmd_run(args) -> int:
    calls, samples, exons, config = _load(args)
    os.makedirs(args.out, exist_ok=True)

    harmonized, warnings = harmonize(calls, {s.sample_id: s for s in samples}, config, exons)
    records = run_consensus(harmonized, samples, config)
    db = _load_db(args)

    write_canonical(calls, os.path.join(args.out, "calls_canonical.tsv"))
    write_harmonized(harmonized, os.path.join(args.out, "calls_harmonized.tsv"))
    write_consensus(records, os.path.join(args.out, "consensus.tsv"), db)
    write_consensus_bed(records, os.path.join(args.out, "consensus.bed"))
    write_disease_annotations(records, db, os.path.join(args.out, "disease_annotations.tsv"))

    summary = build_summary(records, harmonized, calls, warnings)

    if exons:
        scan_records = run_gene_scan(exons, harmonized, samples, db)
        write_gene_scan(scan_records, os.path.join(args.out, "gene_scan.tsv"))
        matrix, sample_ids = build_exon_status_matrix(exons, harmonized, samples)
        write_exon_status(matrix, sample_ids, os.path.join(args.out, "exon_status.tsv"))
        write_hit_summary(
            group_hits_by_family(exons, harmonized, samples, db),
            "family_id", os.path.join(args.out, "family_summary.tsv"),
        )
        write_hit_summary(
            group_hits_by_batch(exons, harmonized, samples, db),
            "batch", os.path.join(args.out, "batch_summary.tsv"),
        )
        ss = scan_summary(scan_records)
        render_report(scan_records, records, db, summary, ss, os.path.join(args.out, "report.html"))

    write_summary_json(summary, os.path.join(args.out, "summary.json"))
    write_summary_txt(summary, os.path.join(args.out, "summary.txt"))

    print(f"xcnv-auto run complete -> {args.out}")
    print(f"  input calls={summary['n_input_calls']}, harmonized={summary['n_harmonized_calls']}, "
          f"consensus={summary['n_consensus_records']}, supported={summary['n_supported']}")
    if exons:
        print(f"  gene scan={ss['n_genes']} genes (DUP={ss['n_dup_genes']}, DEL={ss['n_del_genes']}, "
              f"known_disease={ss['n_known_disease_genes']}, known_with_cnv={ss['n_known_disease_genes_with_cnv']})")
    if warnings:
        print(f"  warnings={summary['n_warnings']}")
    return 0


def _cmd_parse(args) -> int:
    calls, samples, exons, config = _load(args)
    write_canonical(calls, args.out)
    print(f"Parsed {len(calls)} calls -> {args.out}")
    return 0


def _cmd_harmonize(args) -> int:
    calls, samples, exons, config = _load(args)
    harmonized, warnings = harmonize(calls, {s.sample_id: s for s in samples}, config, exons)
    write_harmonized(harmonized, args.out)
    print(f"Harmonized {len(harmonized)} calls -> {args.out} ({len(warnings)} warnings)")
    return 0


def _cmd_consensus(args) -> int:
    calls, samples, exons, config = _load(args)
    harmonized, warnings = harmonize(calls, {s.sample_id: s for s in samples}, config, exons)
    records = run_consensus(harmonized, samples, config)
    write_consensus(records, args.out, _load_db(args))
    summary = build_summary(records, harmonized, calls, warnings)
    print(f"Consensus: {summary['n_consensus_records']} records, {summary['n_supported']} supported -> {args.out}")
    return 0


def _read_gene_list(path: str) -> List[str]:
    """Read gene symbols: one per line, or the first column of a TSV."""
    genes: List[str] = []
    skip = {"gene", "gene_symbol", "symbol", "genes", "geneid"}
    with open(path, "r", encoding="utf-8-sig") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            token = line.strip().split("\t")[0].split()[0].strip()
            if token.lower() in skip:
                continue
            genes.append(token)
    return genes


def _cmd_annotate(args) -> int:
    db = _load_db(args)
    genes = _read_gene_list(args.genes)
    header = [
        "gene_symbol", "known_disease_gene", "priority", "gene_mim",
        "phenotype_mim", "disease", "inheritance", "cytoband", "source",
    ]
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    import csv

    with open(args.out, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        for g in genes:
            anns = db.lookup(g)
            if not anns:
                w.writerow([g, "0", "none", "", "", "", "", "", ""])
                continue
            for a in anns:
                w.writerow([
                    a.gene_symbol or g, "1", db.priority(g),
                    a.gene_mim or "", a.phenotype_mim or "", a.disease or "",
                    a.inheritance or "", a.cytoband or "", a.source or "",
                ])
    n_known = sum(1 for g in genes if db.has(g))
    print(f"Annotated {len(genes)} genes ({n_known} known disease genes) -> {args.out}")
    return 0


def _cmd_export_db(args) -> int:
    db = _load_db(args)
    group_by = getattr(args, "group_by", "none") or "none"

    if group_by == "theme":
        from .disease_data import THEME_LABELS, THEME_ORDER

        # Grouped main file: rows sorted by THEME_ORDER then tier then gene.
        groups = db.grouped_by_theme()
        order = [
            "theme", "gene_symbol", "gene_name", "gene_mim", "phenotype_mim",
            "disease", "inheritance", "cytoband", "tier", "source",
        ]
        tier_rank = {"1": 0, "2": 1}
        rows = []
        for theme in THEME_ORDER + sorted(k for k in groups if k not in THEME_ORDER):
            for a in sorted(
                groups.get(theme, []),
                key=lambda x: (tier_rank.get(str(x.tier), 9), x.gene_symbol or "", x.phenotype_mim or ""),
            ):
                rows.append([getattr(a, k) or "" for k in order])
        with open(args.out, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(order)
            w.writerows(rows)

        # Sidecar summary: per-theme entry/gene counts with display labels.
        stem, ext = os.path.splitext(args.out)
        summary_path = stem + "_theme_summary" + (ext or ".tsv")
        with open(summary_path, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["theme", "label", "n_genes", "n_entries", "tier1_genes", "tier2_genes"])
            for theme in THEME_ORDER:
                anns = groups.get(theme, [])
                genes = {a.gene_symbol for a in anns}
                t1 = {a.gene_symbol for a in anns if str(a.tier) == "1"}
                t2 = {a.gene_symbol for a in anns if str(a.tier) == "2"}
                w.writerow([theme, THEME_LABELS.get(theme, theme), len(genes), len(anns), len(t1), len(t2)])
        n_g = len(db.known_gene_symbols())
        print(f"Exported {n_g} disease genes grouped by theme -> {args.out}")
        print(f"Theme summary -> {summary_path}")
        for theme in THEME_ORDER:
            anns = groups.get(theme, [])
            print(f"  {theme:<12} ({THEME_LABELS.get(theme, theme)}): "
                  f"{len({a.gene_symbol for a in anns})} genes / {len(anns)} entries")
        return 0

    db.to_tsv(args.out)
    print(f"Exported {len(db.known_gene_symbols())} disease genes -> {args.out}")
    return 0


def _cmd_evaluate(args) -> int:
    truth = read_truth(args.truth)
    by_caller: Dict[str, List] = {}
    for spec in args.calls:
        name, _, path = spec.partition("=")
        if not name or not path:
            raise ValueError(f"--calls expects NAME=PATH, got {spec!r}")
        by_caller[name.strip()] = read_calls_simple(path.strip())
    rows, warnings = compare_callsets(truth, by_caller, min_callers=args.min_callers,
                                      min_reciprocal=args.min_reciprocal)
    write_results(rows, args.out)
    print(f"Truth: {len(truth)} CNV records | call-sets: {len(by_caller)} -> {args.out}")
    for r in rows:
        print(f"  {r['callset']:<28} TP={r['tp']:<3} FP={r['fp']:<3} FN={r['fn']:<3} "
              f"P={r['precision']:<6} R={r['recall']:<6} F1={r['f1']:<6} dir={r['direction_concordance']}")
    for w in warnings:
        print("warning:", w)
    return 0


def _cmd_fetch_genes(args) -> int:
    spans = fetch_genes(args.chrom, args.build, timeout=args.timeout)
    write_gene_annotation(spans, args.out, coords="1based")
    coding = sum(1 for g in spans if g.biotype == "protein_coding")
    print(f"Fetched {len(spans)} genes (chrom={args.chrom}, {args.build}, {coding} protein-coding) -> {args.out}")
    return 0


def _cmd_scan(args) -> int:
    calls, samples, exons, config = _load(args)
    if not exons:
        print("xcnv-auto error: scan requires --exons (the full capture-kit target BED)", file=sys.stderr)
        return 2
    harmonized, warnings = harmonize(calls, {s.sample_id: s for s in samples}, config, exons)
    db = _load_db(args)
    os.makedirs(args.out, exist_ok=True)

    records = run_gene_scan(exons, harmonized, samples, db)
    write_gene_scan(records, os.path.join(args.out, "gene_scan.tsv"))
    matrix, sample_ids = build_exon_status_matrix(exons, harmonized, samples)
    write_exon_status(matrix, sample_ids, os.path.join(args.out, "exon_status.tsv"))
    write_hit_summary(
        group_hits_by_family(exons, harmonized, samples, db),
        "family_id", os.path.join(args.out, "family_summary.tsv"),
    )
    write_hit_summary(
        group_hits_by_batch(exons, harmonized, samples, db),
        "batch", os.path.join(args.out, "batch_summary.tsv"),
    )

    cons_records = run_consensus(harmonized, samples, config)
    write_consensus(cons_records, os.path.join(args.out, "consensus.tsv"), db)

    ss = scan_summary(records)
    cons_summary = build_summary(cons_records, harmonized, calls, warnings)
    render_report(records, cons_records, db, cons_summary, ss, os.path.join(args.out, "report.html"))

    print(f"Scanned {ss['n_genes']} genes (DUP={ss['n_dup_genes']}, DEL={ss['n_del_genes']}, "
          f"known_disease={ss['n_known_disease_genes']}, known_with_cnv={ss['n_known_disease_genes_with_cnv']}) "
          f"-> {args.out}")
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="xcnv-auto",
        description="Sex-aware, batch-stratified, family-level consensus CNV analysis.",
    )
    parser.add_argument("--version", action="version", version=f"xcnv-auto {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="Full pipeline: parse -> harmonize -> consensus -> outputs.")
    _add_common_input_args(p_run)
    _add_analysis_args(p_run)
    p_run.add_argument("--out", default="xcnv_auto_out", help="Output directory.")
    p_run.set_defaults(func=_cmd_run)

    p_parse = sub.add_parser("parse", help="Parse inputs to a canonical calls TSV.")
    _add_common_input_args(p_parse)
    p_parse.add_argument("--out", default="calls_canonical.tsv", help="Output TSV path.")
    p_parse.set_defaults(func=_cmd_parse)

    p_harm = sub.add_parser("harmonize", help="Parse + harmonize to absolute CN / state TSV.")
    _add_common_input_args(p_harm)
    _add_analysis_args(p_harm)
    p_harm.add_argument("--out", default="calls_harmonized.tsv", help="Output TSV path.")
    p_harm.set_defaults(func=_cmd_harmonize)

    p_cons = sub.add_parser("consensus", help="Parse + harmonize + family joint consensus.")
    _add_common_input_args(p_cons)
    _add_analysis_args(p_cons)
    p_cons.add_argument("--out", default="consensus.tsv", help="Output TSV path.")
    p_cons.set_defaults(func=_cmd_consensus)

    p_annot = sub.add_parser("annotate", help="Annotate a gene list with OMIM disease and priority.")
    p_annot.add_argument("--genes", required=True, help="File of gene symbols (one per line, or TSV first column).")
    p_annot.add_argument("--disease-db", default=None, help="Custom disease-gene TSV (defaults to built-in).")
    p_annot.add_argument("--out", default="gene_annotations.tsv", help="Output TSV path.")
    p_annot.set_defaults(func=_cmd_annotate)

    p_export = sub.add_parser("export-disease-db", help="Export the disease-gene table as TSV.")
    p_export.add_argument("--disease-db", default=None, help="Custom disease-gene TSV to re-export.")
    p_export.add_argument("--out", default="omim_x_genes.tsv", help="Output TSV path.")
    p_export.add_argument("--group-by", default="none", choices=["none", "theme"],
                          help="Group the export: 'theme' sorts by organ system "
                               "(kidney/neuro/reproductive/blood/metabolic/other) and "
                               "writes a sidecar *_theme_summary.tsv; 'none' keeps the flat order.")
    p_export.set_defaults(func=_cmd_export_db)

    p_eval = sub.add_parser("evaluate", help="Benchmark call-sets (and their consensus) against a truth TSV.")
    p_eval.add_argument("--truth", required=True, help="Truth TSV: CONTIG/START/END/CALL_TYPE (1-based).")
    p_eval.add_argument("--calls", required=True, action="append",
                        help="Caller name and generic call TSV as NAME=PATH (repeatable).")
    p_eval.add_argument("--min-callers", type=int, default=2,
                        help="Distinct callers required for the consensus row (default 2; 0 disables).")
    p_eval.add_argument("--min-reciprocal", type=float, default=0.5,
                        help="Minimum reciprocal overlap for a TP match (default 0.5).")
    p_eval.add_argument("--out", default="benchmark_results.tsv", help="Output TSV path.")
    p_eval.set_defaults(func=_cmd_evaluate)

    p_fetch = sub.add_parser("fetch-gene-annotation", help="Fetch gene coordinates from Ensembl BioMart for interval->gene mapping.")
    p_fetch.add_argument("--build", default="GRCh38", choices=["GRCh38", "GRCh37"], help="Reference build.")
    p_fetch.add_argument("--chrom", default="X", help="Chromosome name (e.g. X, 1) or 'all'.")
    p_fetch.add_argument("--out", default="x_genes.tsv", help="Output TSV path.")
    p_fetch.add_argument("--timeout", type=int, default=120, help="Network timeout (seconds).")
    p_fetch.set_defaults(func=_cmd_fetch_genes)

    p_scan = sub.add_parser("scan", help="Exhaustive gene-level CNV scan (DUP+DEL) over every gene in the target BED.")
    _add_common_input_args(p_scan)
    _add_analysis_args(p_scan)
    p_scan.add_argument("--out", default="xcnv_auto_scan", help="Output directory.")
    p_scan.set_defaults(func=_cmd_scan)

    args = parser.parse_args(argv)
    try:
        return args.func(args)
    except ValueError as exc:
        print(f"xcnv-auto error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
