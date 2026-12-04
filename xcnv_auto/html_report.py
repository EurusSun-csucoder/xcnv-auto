"""Self-contained HTML visualization report (v0.4.0).

Renders the gene-level scan and consensus results as a single HTML file with no
external dependencies (inline CSS + vanilla JS). Color convention:
duplication = red, deletion = blue.
"""

import html
from typing import Dict, List

from .annotate import format_disease_summary

_CSS = """
:root{--bg:#f7f8fa;--card:#ffffff;--ink:#1f2430;--muted:#68707f;--border:#e6e8ee;
--dup:#d64545;--del:#3b7dd8;--hi:#b3502a;--med:#3b7dd8;--none:#9aa1ad;}
*{box-sizing:border-box}
body{margin:0;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif;
background:var(--bg);color:var(--ink);line-height:1.45;padding:24px}
h1{font-size:22px;margin:0 0 4px}
.sub{color:var(--muted);font-size:13px;margin-bottom:20px}
.cards{display:flex;flex-wrap:wrap;gap:12px;margin-bottom:20px}
.card{background:var(--card);border:1px solid var(--border);border-radius:10px;padding:14px 18px;min-width:130px}
.card .num{font-size:26px;font-weight:700}
.card .lbl{font-size:12px;color:var(--muted)}
h2{font-size:16px;margin:24px 0 10px;border-bottom:1px solid var(--border);padding-bottom:6px}
table{width:100%;border-collapse:collapse;background:var(--card);border:1px solid var(--border);border-radius:8px;overflow:hidden;font-size:13px}
th,td{padding:7px 9px;text-align:left;border-bottom:1px solid var(--border);vertical-align:top}
th{background:#eef0f4;font-weight:600;position:sticky;top:0}
tr:hover td{background:#fafbfd}
.badge{display:inline-block;padding:2px 8px;border-radius:10px;font-size:11px;font-weight:600;color:#fff}
.b-dup{background:var(--dup)} .b-del{background:var(--del)}
.b-gain{background:#d97706}
tr.row-gain td{background:#fff8ec}
tr.row-gain:hover td{background:#ffefd5}
tr.row-gain td:first-child{box-shadow:inset 3px 0 0 #d97706}
.p-hi{background:var(--hi)} .p-med{background:var(--med)} .p-none{background:var(--none)}
.star{color:#e0a11a;font-weight:700}
.toolbar{margin:8px 0 10px;display:flex;gap:8px;align-items:center;flex-wrap:wrap}
.toolbar input{padding:6px 10px;border:1px solid var(--border);border-radius:6px;font-size:13px;min-width:220px}
.toolbar select{padding:6px 10px;border:1px solid var(--border);border-radius:6px;font-size:13px}
.legend{font-size:12px;color:var(--muted);margin:10px 0}
.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:12px}
.mut{color:var(--muted)}
"""


def _esc(v) -> str:
    if v is None:
        return ""
    return html.escape(str(v))


def _badge(text, cls) -> str:
    return f'<span class="badge {cls}">{_esc(text)}</span>'


def _priority_badge(p) -> str:
    cls = {"high": "p-hi", "medium": "p-med"}.get(p, "p-none")
    return _badge(p or "none", cls)


def _gene_priority(genes: List[str], db) -> str:
    prios = [db.priority(g) for g in genes]
    if "high" in prios:
        return "high"
    if "medium" in prios:
        return "medium"
    return "none"


def render_report(
    scan_records,
    consensus_records,
    db,
    consensus_summary: Dict,
    scan_summ: Dict,
    out_path: str,
    title: str = "xcnv-auto CNV scan report",
) -> None:
    # ---- summary cards -----------------------------------------------------
    cards = [
        ("Genes scanned", scan_summ.get("n_genes", 0)),
        ("Genes with DUP", scan_summ.get("n_dup_genes", 0)),
        ("Genes with DEL", scan_summ.get("n_del_genes", 0)),
        ("Known disease genes", scan_summ.get("n_known_disease_genes", 0)),
        ("Known genes with CNV", scan_summ.get("n_known_disease_genes_with_cnv", 0)),
    ]
    n_gain_hit = sum(
        1 for r in scan_records
        if getattr(r, "gain_pathogenic", "") == "gain" and getattr(r, "any_dup", False)
    )
    if n_gain_hit:
        cards.append(("DUP-mechanism genes hit", n_gain_hit))
    card_html = "".join(
        f'<div class="card"><div class="num">{n}</div><div class="lbl">{l}</div></div>'
        for l, n in cards
    )

    # ---- consensus table ---------------------------------------------------
    cons_rows = []
    for r in consensus_records:
        locus = f"{r.chrom}:{r.start}-{r.end}"
        d = r.direction or ""
        d_badge = (
            _badge(d, "b-dup") if d == "DUP" else (_badge(d, "b-del") if d == "DEL" else _esc(d))
        )
        states = "; ".join(f"{k}={v}" for k, v in sorted(r.sample_states.items()))
        genes = [g.strip() for g in (r.gene or "").split(",") if g.strip()]
        priority = _gene_priority(genes, db) if genes else "none"
        disease = "; ".join(format_disease_summary(db.lookup(g)) for g in genes if db.lookup(g))
        gene_cell = _esc(r.gene)
        if disease:
            gene_cell = f'<span class="star">&#9733;</span> {gene_cell}'
        cons_rows.append(
            "<tr>"
            f"<td>{_esc(r.family_id)}</td><td class='mono'>{_esc(locus)}</td><td>{d_badge}</td>"
            f"<td>{gene_cell}</td><td class='mut'>{_esc(states)}</td>"
            f"<td>{_priority_badge(priority)}</td><td class='mut'>{_esc(disease)}</td>"
            "</tr>"
        )
    cons_html = (
        "<h2>Consensus CNV calls</h2>"
        "<table><thead><tr><th>Family</th><th>Locus</th><th>Dir</th><th>Gene</th>"
        "<th>Sample states</th><th>Priority</th><th>Disease</th></tr></thead><tbody>"
        + "".join(cons_rows)
        + "</tbody></table>"
    )

    # ---- gene scan table ---------------------------------------------------
    gene_rows = []
    for r in scan_records:
        locus = f"{r.chrom}:{r.start}-{r.end}"
        has_cnv = "1" if (r.any_dup or r.any_del) else "0"
        disease = "1" if r.known_disease_gene == "1" else "0"
        gene_cell = _esc(r.gene)
        if disease == "1":
            gene_cell = f'<span class="star">&#9733;</span> {gene_cell}'
        gain_mech = getattr(r, "gain_pathogenic", "") == "gain"
        if gain_mech:
            note = getattr(r, "gain_note", "") or ""
            gene_cell += (
                f' <span class="badge b-gain" title="{_esc(note)}">DUP-mech</span>'
            )
        dup_cell = _badge(f"DUP ×{r.n_exons_dup}", "b-dup") if r.any_dup else '<span class="mut">–</span>'
        del_cell = _badge(f"DEL ×{r.n_exons_del}", "b-del") if r.any_del else '<span class="mut">–</span>'
        gain_hit = "1" if (gain_mech and r.any_dup) else "0"
        gene_rows.append(
            "<tr"
            f" data-cnv='{has_cnv}' data-disease='{disease}' data-gain='{gain_hit}'"
            + (" class='row-gain'" if gain_hit == "1" else "")
            + ">"
            f"<td>{gene_cell}</td><td class='mono'>{_esc(locus)}</td><td>{_esc(r.region)}</td>"
            f"<td>{r.n_exons}</td><td>{dup_cell}</td><td>{del_cell}</td>"
            f"<td class='mut'>{_esc(','.join(r.samples_dup))}</td>"
            f"<td class='mut'>{_esc(','.join(r.samples_del))}</td>"
            f"<td>{_priority_badge(r.priority)}</td><td class='mut'>{_esc(r.omim_disease)}</td>"
            "</tr>"
        )
    gene_html = (
        "<h2>Gene-level scan (all genes)</h2>"
        "<div class='toolbar'>"
        "<input id='q' placeholder='Search gene / disease…' oninput='filterGenes()'>"
        "<select id='mode' onchange='filterGenes()'>"
        "<option value='all'>All genes</option>"
        "<option value='cnv'>With CNV only</option>"
        "<option value='disease'>Known disease genes only</option>"
        "<option value='gain'>DUP-mechanism genes only</option>"
        "</select></div>"
        "<div class='legend'>Legend: <span class='badge b-dup'>DUP</span> = duplication, "
        "<span class='badge b-del'>DEL</span> = deletion, "
        "<span class='badge p-hi'>high</span>/<span class='badge p-med'>medium</span>/"
        "<span class='badge p-none'>none</span> = disease-gene priority, "
        "<span class='star'>&#9733;</span> = known disease gene, "
        "<span class='badge b-gain'>DUP-mech</span> = duplication is an established "
        "disease mechanism (dosage-sensitive gain; hover for the note), "
        "highlighted rows = such a gene with a detected DUP.</div>"
        "<table id='genetable'><thead><tr>"
        "<th>Gene</th><th>Locus</th><th>Region</th><th>Exons</th><th>DUP</th><th>DEL</th>"
        "<th>Samples (DUP)</th><th>Samples (DEL)</th><th>Priority</th><th>Disease</th>"
        "</tr></thead><tbody>"
        + "".join(gene_rows)
        + "</tbody></table>"
    )

    js = """
<script>
function filterGenes(){
  var q=document.getElementById('q').value.toLowerCase();
  var mode=document.getElementById('mode').value;
  document.querySelectorAll('#genetable tbody tr').forEach(function(tr){
    var text=tr.innerText.toLowerCase();
    var cnv=tr.getAttribute('data-cnv')==='1';
    var disease=tr.getAttribute('data-disease')==='1';
    var gain=tr.getAttribute('data-gain')==='1';
    var ok=text.indexOf(q)>=0;
    if(mode==='cnv') ok=ok&&cnv;
    if(mode==='disease') ok=ok&&disease;
    if(mode==='gain') ok=ok&&gain;
    tr.style.display=ok?'':'none';
  });
}
</script>
"""

    page = (
        "<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'>"
        f"<title>{_esc(title)}</title><style>{_CSS}</style></head><body>"
        f"<h1>{_esc(title)}</h1>"
        f"<div class='sub'>input calls={consensus_summary.get('n_input_calls','')}, "
        f"consensus records={consensus_summary.get('n_consensus_records','')}, "
        f"supported={consensus_summary.get('n_supported','')}</div>"
        f"<div class='cards'>{card_html}</div>"
        f"{cons_html}"
        f"{gene_html}"
        f"{js}"
        "</body></html>"
    )

    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(page)
