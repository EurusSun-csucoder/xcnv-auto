# Changelog (English) — xcnv-auto

Release notes for xcnv-auto, 2026-11-22. Package name: `xcnv` -> `xcnv-auto` (renamed in v0.2.0).

---

## v0.4.4 (current) — `xcnv-auto`

**Date**: 2026-11-22  
**Type**: Feature  
**Tests**: 53 automated unit tests

**Summary**: Benchmark evaluation engine (evaluate) and software-paper benchmark plan

**Added**
- evaluate.py: interval-level TP/FP/FN, precision/recall/F1 and direction concordance of caller call-sets against a truth TSV, with the consensus set evaluated alongside individual callers
- New 'evaluate' subcommand (--truth / --calls NAME=PATH repeatable / --min-callers / --min-reciprocal / --out)
- docs/benchmark_plan.md: full benchmark design for the software paper (perturbation experiment, GIAB route, family MLPA truth, caller configuration, metric definitions, timeline, limitations)

---

## v0.4.3 — `xcnv-auto`

**Date**: 2026-11-22  
**Type**: Feature  
**Tests**: 48 automated unit tests

**Summary**: Duplication-mechanism (dosage-sensitive gain) highlighting in the HTML report

**Added**
- GAIN_MECHANISM / gain_mechanism_of() in disease_data: five evidence-tagged entries (SOX3 312000; MECP2 300260 Lubs type; PLP1 312080; NR0B1 300018; ARX 308350/300215)
- report.html: 'DUP-mech' badge beside the gene symbol (hover shows the mechanism note and its evidence), amber row highlight with a left bar when a DUP is actually detected, a 'DUP-mechanism genes hit' summary card, and a new 'DUP-mechanism genes only' filter mode
- gene_scan.tsv gains gain_pathogenic and gain_note columns; GeneScanRecord mirrors the fields
- examples/example_report_sox3.html demo report

---

## v0.4.2 — `xcnv-auto`

**Date**: 2026-11-22  
**Type**: Feature + data fix  
**Tests**: 45 automated unit tests

**Summary**: Theme-grouped export in export-disease-db (kidney/neuro/reproductive/blood/metabolic/other)

**Added**
- export-disease-db --group-by theme: rows sorted by organ system plus a sidecar *_theme_summary.tsv (genes/entries per theme and tier distribution); theme column round-trips through --disease-db
- DiseaseAnnotation.theme and DiseaseDB.grouped_by_theme()

**Fixed**
- Duplicate AR entry: the merged 300068;313200 row duplicated the v0.4.1 split rows and was removed, correcting the table to 65 genes / 67 entries (earlier notes said 68)
- OTC was missing a theme -> metabolic (urea-cycle disorder)

---

## v0.4.1 — `xcnv-auto`

**Date**: 2026-11-22  
**Type**: Data extension + positioning  
**Tests**: 42 automated unit tests

**Summary**: Disease table extended to 65 genes / 68 entries (as released); scope broadened to all X-linked conditions

**Added**
- Reproductive/endocrine genes verified via NCBI Gene esummary, gene-to-MedGen links with OMIM concept codes, and omim.org entry pages: AR (300068 AIS / 313200 Kennedy disease), ANOS1 (308700 Kallmann syndrome 1), SOX3 (312000 X-linked panhypopituitarism, caused by SOX3 duplication / 300123), BMP15 (300510 ovarian dysgenesis 2 / POI 4), DIAPH2 (300511 POI 2A), POF1B (300604 POI 2B), FANCB (300514 Fanconi anemia group B)
- README / README.en section 6.8 'Scope of applicability': core scenario is X-chromosome exome-level CNV interpretation, and because the rules are interval x sex x absolute copy number, the framework applies to every condition in which clinical and family analysis suggests X-linked inheritance

**Fixed**
- Corrected widely circulated MIM numbers: BMP15 phenotype is 300510 (not 300810); DIAPH2 gene MIM is 300108; POF1B gene MIM is 300603; POF2A phenotype is 300511

---

## v0.4.0 — `xcnv-auto`

**Date**: 2026-11-22  
**Type**: Feature  
**Tests**: 41 automated unit tests

**Summary**: Per-family / per-batch grouped summaries and a self-contained HTML report

**Added**
- family_summary.tsv and batch_summary.tsv (scan.group_hits_by_family / group_hits_by_batch + report.write_hit_summary)
- html_report.py -> report.html: summary cards, consensus table and full gene-level scan table with search and filtering (red = DUP, blue = DEL, star = known disease gene)

**Fixed**
- Overlapping/nested genes were deduplicated: harmonize.py now splits comma-separated gene lists before de-duplication, so each overlapping gene is listed separately

---

## v0.3.0 — `xcnv-auto`

**Date**: 2026-11-22  
**Type**: Feature  
**Tests**: 34 automated unit tests

**Summary**: Exhaustive gene-level scan (deletions and duplications)

**Added**
- scan.py (run_gene_scan / build_exon_status_matrix): every gene in the capture BED is reported with both DUP and DEL status, disease annotation and priority, ranked by priority and involvement; known disease genes without a CNV are listed as checked-negative
- New 'scan' subcommand; 'run' now emits gene_scan.tsv and exon_status.tsv

**Fixed**
- A CNV spanning several genes was attributed only to the first gene -> all distinct genes are now collected
- Windows drive letters were truncated by the ':' separator in --call -> _split_call_path recognises drive-letter colons

---

## v0.2.0 — `xcnv -> xcnv-auto`

**Date**: 2026-11-22  
**Type**: Feature + rename  
**Tests**: 30 automated unit tests

**Summary**: OMIM/HPO disease-gene annotation and priority; package renamed with the 'auto' suffix

**Added**
- Curated X-linked disease-gene table (59 genes at release) with gene MIM, phenotype MIM, disease, inheritance and tier; annotate and export-disease-db subcommands; --disease-db
- Optional 'kit' column in the sample sheet; mixed kits within a family are flagged (mixed_kit_within_family)
- Interval-to-gene backfill: gene_map.py plus fetch_genes.py (Ensembl BioMart) with bundled GRCh38 (2,958 genes) and GRCh37 (2,396 genes) X-chromosome coordinate tables; fetch-gene-annotation subcommand
- Rename: package directory xcnv-package -> xcnv-auto-package, module xcnv -> xcnv_auto, distribution xcnv-auto, CLI xcnv-auto

**Fixed**
- log2-to-CN conversion fixed for CNVkit sex-correction (a male duplication at log2 +1 had been converted to CN 4); four explicit --x-log2-mode settings added
- CNVkit .cns 'gene' column is a G/L flag, not a gene name -> no longer used as a gene label
- ConsensusRecord required fields given defaults; unused import removed

---

## v0.1.0 — `xcnv`

**Date**: 2026-11-22  
**Type**: Initial release  
**Tests**: 21 automated unit tests

**Summary**: Sex-aware, batch-stratified, family-level consensus CNV engine

**Added**
- Inputs: GATK gCNV, CNVkit, ExomeDepth, DECoN and generic TSV, plus a sample sheet and an exon-level target BED
- Sex-aware absolute copy number on non-PAR X (male hemizygous gain = CN 2, female heterozygous gain = CN 3), PAR coordinates for GRCh37/GRCh38, cross-batch merging and advisory X-linked segregation checks
- Pure Python standard library; CLI subcommands run / parse / harmonize / consensus

---
