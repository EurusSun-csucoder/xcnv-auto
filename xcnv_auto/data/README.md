# xcnv-auto disease-gene data — provenance

The built-in X-chromosome disease-gene annotation table (`../disease_data.py`)
is a **curated starter set**, not an exhaustive OMIM dump. It maps a gene symbol
to:

| field | meaning |
|---|---|
| gene_symbol | HGNC gene symbol |
| gene_name | gene description |
| gene_mim | OMIM gene/locus MIM number |
| phenotype_mim | OMIM phenotype MIM number(s), `;`-separated |
| disease | disease/phenotype name |
| inheritance | XLD / XLR / XL |
| cytoband | X chromosome band (where confidently known) |
| tier | 1 = carrier-screening / high-frequency well-established; 2 = other established |
| source | OMIM |

## Sources

- Carrier-screening-recommended X-linked genes: **PMC8488021** (Table 6).
- Top X-linked disease genes from an EHR cohort: **PMC11181165** (Table 1).
- Classic Mendelian X-linked genes verified against **OMIM (omim.org)**.

Each entry was chosen from these public, authoritative sources. Exact OMIM IDs
for key entries (e.g. COL4A5 = gene MIM 303630, Alport syndrome 1 X-linked =
phenotype MIM 301050) were cross-checked against OMIM/PubMed.

## Extending

1. Dump the built-in table: `xcnv-auto export-disease-db --out my_db.tsv`.
2. Edit it (add genes or a full OMIM genemap2-derived list).
3. Pass it to any run: `--disease-db my_db.tsv`, or `xcnv-auto annotate --disease-db my_db.tsv`.

The TSV columns accepted by `--disease-db` / `xcnv-auto annotate` are
`gene_symbol, gene_name, gene_mim, phenotype_mim, disease, inheritance,
cytoband, tier, source` (a minimal `gene_symbol, disease` file also works).

## HPO

The priority rule treats a gene as a "known disease gene" if it is present in
the disease database. For an HPO-based list, provide a TSV whose `gene_symbol`
column lists HPO-annotated disease genes (e.g. derived from the HPO
`phenotype.hpoa` gene-to-phenotype annotations); the same `--disease-db`
mechanism then flags them as known disease genes.

**Caveat**: this is a research aid, not a clinical classifier. Disease-gene
mappings evolve; re-verify against OMIM/HPO before any clinical or publication
decision.

## v0.4.1 additions (reproductive / endocrine / gonadal)

Entries for AR (300068 AIS; 313200 Kennedy disease), ANOS1 (308700 Kallmann
syndrome 1), SOX3 (312000 X-linked hypopituitarism — caused by *SOX3*
duplication; 300123 XLID with GH deficiency), BMP15 (300510 ovarian
dysgenesis 2 / POI 4), DIAPH2 (300511 POI 2A), POF1B (300604 POI 2B) and
FANCB (300514 Fanconi anemia group B) were verified on 2026-11-22 via NCBI
Gene esummary (gene MIM + cytoband), NCBI MedGen elink gene→disease with
OMIM concept codes, and omim.org entry pages (BMP15, ANOS1, SOX3). Note that
several widely circulated MIM numbers for these genes are wrong (e.g. BMP15
is 300247→300510, not 300810; DIAPH2 gene MIM is 300108; POF1B gene MIM is
300603; POF2A phenotype is 300511).

## Gene coordinates

The bundled `x_genes_grch38.tsv` and `x_genes_grch37.tsv` contain X-chromosome
gene spans (gene_symbol, chrom, start, end, strand, biotype, gene_id; 1-based
inclusive) fetched programmatically from **Ensembl BioMart**
(`hsapiens_gene_ensembl`), GRCh38 via `www.ensembl.org` and GRCh37 via the
`grch37.ensembl.org` archive.

- Rebuild/refresh with `xcnv-auto fetch-gene-annotation --build GRCh38 --chrom X`.
- These are *gene spans*, used for interval→gene backfill when a target BED has
  no gene column. Span overlap is an approximation: gene spans can genuinely
  overlap (nested/antisense genes), and the same coordinate maps to different
  genes between GRCh37 and GRCh38 — keep the BED and `--genome-build` consistent.
  Use an exon-level annotation (or a BED gene column) for precise assignment.

