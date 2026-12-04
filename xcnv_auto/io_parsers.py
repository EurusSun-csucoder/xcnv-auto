"""Parsers for sample sheets, BED files, and CNV caller outputs.

All parsers return :class:`xcnv_auto.models.Call` objects whose coordinates are
0-based half-open. Each parser documents its native coordinate convention and
accepts an override so that off-by-one conventions can be corrected.

Header columns are matched case-insensitively against a list of aliases so that
minor vendor variation in column names is tolerated.
"""

from typing import Dict, List, Optional

from .intervals import canonical_chrom
from .models import Call, Interval, Sample
from .sexaware import parse_sex


# ---------------------------------------------------------------------------
# Column alias resolution helpers
# ---------------------------------------------------------------------------


def _resolve(headers: List[str], aliases: List[str]) -> Optional[int]:
    """Return the index of the first header matching any alias, else None."""
    norm = [h.strip().lower() for h in headers]
    for a in aliases:
        key = a.strip().lower()
        if key in norm:
            return norm.index(key)
    return None


def _get(row: List[str], idx: Optional[int]) -> Optional[str]:
    if idx is None or idx >= len(row):
        return None
    v = row[idx]
    if v is None:
        return None
    v = v.strip()
    return v if v != "" else None


def _to_int(value: Optional[str]) -> Optional[int]:
    if value is None:
        return None
    try:
        return int(float(value))
    except (ValueError, TypeError):
        return None


def _to_float(value: Optional[str]) -> Optional[float]:
    if value is None:
        return None
    try:
        return float(value)
    except (ValueError, TypeError):
        return None


def _parse_tabular(path: str):
    """Yield (headers, row) pairs, skipping blank and comment lines."""
    with open(path, "r", encoding="utf-8-sig") as fh:
        headers = None
        for raw in fh:
            line = raw.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            cols = line.split("\t")
            if headers is None:
                headers = cols
                continue
            yield headers, cols


def _flip_coords(start: int, end: int, coords: str) -> tuple:
    """Convert to 0-based half-open given the stated input convention."""
    if coords == "1based":
        return start - 1, end  # 1-based inclusive [a,b] -> [a-1, b)
    return start, end


# ---------------------------------------------------------------------------
# Sample sheet
# ---------------------------------------------------------------------------


def parse_sample_sheet(path: str) -> List[Sample]:
    """Parse a TSV sample sheet.

    Required columns (aliases):
      sample_id (sample, sample_id, id, individual)
      family_id (family, family_id, fam, pedigree)
      sex       (sex, gender)
      batch     (batch, batch_id)
    Optional columns:
      father_id (father, father_id, paternal_id)
      mother_id (mother, mother_id, maternal_id)
      affected  (affected, status, phenotype, case)  -- 1/0, "1"/"0", true/false
    """
    samples: List[Sample] = []
    seen: set = set()
    for headers, row in _parse_tabular(path):
        i_sample = _resolve(headers, ["sample_id", "sample", "id", "individual", "sample name"])
        i_family = _resolve(headers, ["family_id", "family", "fam", "pedigree", "familyid"])
        i_sex = _resolve(headers, ["sex", "gender"])
        i_batch = _resolve(headers, ["batch", "batch_id", "batchid", "group"])
        i_father = _resolve(headers, ["father_id", "father", "fatherid", "paternal_id"])
        i_mother = _resolve(headers, ["mother_id", "mother", "motherid", "maternal_id"])
        i_affected = _resolve(headers, ["affected", "status", "phenotype", "case", "disease_status"])
        i_kit = _resolve(headers, ["kit", "capture_kit", "library", "capture"])

        sample_id = _get(row, i_sample)
        family_id = _get(row, i_family)
        sex_raw = _get(row, i_sex)
        batch = _get(row, i_batch)
        if not sample_id or not family_id or not sex_raw or not batch:
            raise ValueError(
                f"Sample sheet missing required column values (sample/family/sex/batch): {row}"
            )
        sex = parse_sex(sex_raw)
        father = _get(row, i_father) or "0"
        mother = _get(row, i_mother) or "0"
        kit = _get(row, i_kit) or ""
        affected = False
        aff_raw = _get(row, i_affected)
        if aff_raw is not None:
            aff_l = aff_raw.lower()
            affected = aff_l in ("1", "true", "yes", "affected", "case", "y")

        if sample_id in seen:
            raise ValueError(f"Duplicate sample_id in sample sheet: {sample_id}")
        seen.add(sample_id)

        samples.append(
            Sample(
                sample_id=sample_id,
                family_id=family_id,
                sex=sex,
                batch=batch,
                kit=kit,
                father_id=father,
                mother_id=mother,
                affected=affected,
            )
        )

    _assign_roles(samples)
    return samples


def _assign_roles(samples: List[Sample]) -> None:
    """Assign a simple role: first affected sample becomes the proband."""
    by_family: Dict[str, List[Sample]] = {}
    for s in samples:
        by_family.setdefault(s.family_id, []).append(s)
    for fam, members in by_family.items():
        affected = [m for m in members if m.affected]
        proband = affected[0] if affected else members[0]
        for m in members:
            if m.sample_id == proband.sample_id:
                m.role = "proband"
            elif m.sample_id in (proband.father_id, proband.mother_id):
                m.role = "parent"
            elif m.sample_id not in ("0", ".", ""):
                m.role = "relative"
            else:
                m.role = "member"


# ---------------------------------------------------------------------------
# GATK gCNV
# ---------------------------------------------------------------------------


def parse_gcnv(
    path: str,
    coords: str = "1based",
    sample_id: Optional[str] = None,
    batch: Optional[str] = None,
    caller: str = "gcnv",
) -> List[Call]:
    """Parse a GATK gCNV call TSV.

    Accepted columns (aliases):
      sample  : SAMPLE, SAMPLE_ID, ID
      chrom   : CONTIG, CHR, CHROM, CHROMOSOME
      start   : START, POS, BEGIN
      end     : END, STOP
      cn      : CN, COPY_NUMBER, CNV_COPY_NUMBER, COPY_NUMBER_INTEGER
      type    : TYPE, CNV_TYPE, CN_TYPE  (values DUP/DEL)
      score   : QS, QUALITY, SCORE
    GATK uses 1-based inclusive coordinates by default (``coords="1based"``).
    """
    calls: List[Call] = []
    for headers, row in _parse_tabular(path):
        i_sample = _resolve(headers, ["sample", "sample_id", "id"])
        i_chrom = _resolve(headers, ["contig", "chr", "chrom", "chromosome"])
        i_start = _resolve(headers, ["start", "pos", "begin"])
        i_end = _resolve(headers, ["end", "stop"])
        i_cn = _resolve(headers, ["cn", "copy_number", "cnv_copy_number", "copy_number_integer", "copy_number"])
        i_type = _resolve(headers, ["type", "cnv_type", "cn_type"])
        i_score = _resolve(headers, ["qs", "quality", "score"])

        sid = _get(row, i_sample) or sample_id
        chrom = _get(row, i_chrom)
        start = _to_int(_get(row, i_start))
        end = _to_int(_get(row, i_end))
        if not sid or not chrom or start is None or end is None:
            continue
        start, end = _flip_coords(start, end, coords)
        cn = _to_int(_get(row, i_cn))
        call_type = _get(row, i_type)
        score = _to_float(_get(row, i_score))
        if call_type:
            call_type = _normalize_type(call_type)
        calls.append(
            Call(
                sample_id=sid,
                chrom=canonical_chrom(chrom),
                start=start,
                end=end,
                caller=caller,
                batch=batch,
                cn=cn,
                call_type=call_type,
                score=score,
                source=path,
            )
        )
    return calls


# ---------------------------------------------------------------------------
# CNVkit
# ---------------------------------------------------------------------------


def parse_cnvkit(
    path: str,
    coords: str = "0based",
    sample_id: Optional[str] = None,
    batch: Optional[str] = None,
    caller: str = "cnvkit",
) -> List[Call]:
    """Parse a CNVkit ``.cns`` (called segments) or ``.cnr`` file.

    Expected columns: chromosome, start, end, [gene], [log2], [cn], [depth].
    ``cn`` is used as the absolute copy number when present; otherwise ``log2``
    is kept for downstream conversion. CNVkit segment files are 0-based
    half-open by default (``coords="0based"``).
    """
    calls: List[Call] = []
    for headers, row in _parse_tabular(path):
        i_chrom = _resolve(headers, ["chromosome", "chrom", "chr", "contig"])
        i_start = _resolve(headers, ["start"])
        i_end = _resolve(headers, ["end"])
        i_gene = _resolve(headers, ["gene"])
        i_log2 = _resolve(headers, ["log2", "log2r", "ratio"])
        i_cn = _resolve(headers, ["cn", "copy_number"])
        i_depth = _resolve(headers, ["depth", "probes"])

        chrom = _get(row, i_chrom)
        start = _to_int(_get(row, i_start))
        end = _to_int(_get(row, i_end))
        if not chrom or start is None or end is None:
            continue
        start, end = _flip_coords(start, end, coords)
        cn = _to_int(_get(row, i_cn))
        log2 = _to_float(_get(row, i_log2))
        # NOTE: in a CNVkit .cns file the "gene" column is NOT a gene name; it
        # holds "G"/"L" as a gain/loss sign indicator. Exon assignment is done
        # downstream from the exon BED, so do not treat it as an exon name here.
        calls.append(
            Call(
                sample_id=sample_id or "",
                chrom=canonical_chrom(chrom),
                start=start,
                end=end,
                caller=caller,
                batch=batch,
                cn=cn,
                log2=log2,
                exons=[],
                source=path,
            )
        )
    return calls


# ---------------------------------------------------------------------------
# ExomeDepth
# ---------------------------------------------------------------------------


def parse_exomedepth(
    path: str,
    coords: str = "1based",
    sample_id: Optional[str] = None,
    batch: Optional[str] = None,
    caller: str = "exomedepth",
) -> List[Call]:
    """Parse an ExomeDepth CNV-call table (commonly exported to TSV).

    Accepted columns:
      chrom : chromosome, chr, chrom
      start : start
      end   : end
      type  : type, cnv, call  (values duplication/deletion/dup/del)
      ratio : reads.ratio, ratio, readsratio  (observed/expected)
    If ``type`` is missing, ``ratio`` is converted to a log2 ratio downstream.
    """
    calls: List[Call] = []
    for headers, row in _parse_tabular(path):
        i_sample = _resolve(headers, ["sample", "sample_id", "id"])
        i_chrom = _resolve(headers, ["chromosome", "chrom", "chr"])
        i_start = _resolve(headers, ["start"])
        i_end = _resolve(headers, ["end"])
        i_type = _resolve(headers, ["type", "cnv", "call"])
        i_ratio = _resolve(headers, ["reads.ratio", "readsratio", "ratio"])

        sid = _get(row, i_sample) or sample_id
        chrom = _get(row, i_chrom)
        start = _to_int(_get(row, i_start))
        end = _to_int(_get(row, i_end))
        if not chrom or start is None or end is None:
            continue
        start, end = _flip_coords(start, end, coords)
        call_type = _normalize_type(_get(row, i_type)) if _get(row, i_type) else None
        ratio = _to_float(_get(row, i_ratio))
        log2 = None
        if ratio is not None and ratio > 0:
            import math

            log2 = math.log2(ratio)
        calls.append(
            Call(
                sample_id=sid or "",
                chrom=canonical_chrom(chrom),
                start=start,
                end=end,
                caller=caller,
                batch=batch,
                call_type=call_type,
                log2=log2,
                source=path,
            )
        )
    return calls


# ---------------------------------------------------------------------------
# DECoN
# ---------------------------------------------------------------------------


def parse_decon(
    path: str,
    coords: str = "1based",
    sample_id: Optional[str] = None,
    batch: Optional[str] = None,
    caller: str = "decon",
    exons: Optional[List[Interval]] = None,
) -> List[Call]:
    """Parse a DECoN output table.

    DECoN typically emits ``Sample, Start.p, End.p, CN, Correlation, N.comp, BF``
    without a chromosome column (the rows correspond to the exon BED used as
    input, in order). If a chromosome column is present it is used directly;
    otherwise ``exons`` (in the same order) supplies the chromosome and names.
    ``CN`` is the absolute copy number.
    """
    rows: List[dict] = []
    for headers, row in _parse_tabular(path):
        i_sample = _resolve(headers, ["sample", "sample_id", "id"])
        i_chrom = _resolve(headers, ["chrom", "chr", "chromosome", "contig"])
        i_start = _resolve(headers, ["start.p", "start", "startp"])
        i_end = _resolve(headers, ["end.p", "end", "endp"])
        i_cn = _resolve(headers, ["cn", "copy_number"])
        i_score = _resolve(headers, ["bf", "correlation"])

        sid = _get(row, i_sample) or sample_id
        chrom = _get(row, i_chrom)
        start = _to_int(_get(row, i_start))
        end = _to_int(_get(row, i_end))
        cn = _to_int(_get(row, i_cn))
        score = _to_float(_get(row, i_score))
        if sid is None or start is None or end is None:
            continue
        rows.append({"sid": sid, "chrom": chrom, "start": start, "end": end, "cn": cn, "score": score})

    calls: List[Call] = []
    for idx, r in enumerate(rows):
        chrom = r["chrom"]
        name = None
        gene = None
        if chrom is None and exons is not None and idx < len(exons):
            iv = exons[idx]
            chrom = iv.chrom
            name = iv.name
            gene = iv.gene
        if chrom is None:
            raise ValueError(
                "DECoN output lacks a chromosome column and no exon BED was "
                "supplied to recover it (pass --decon-exons)."
            )
        start, end = _flip_coords(r["start"], r["end"], coords)
        cn = r["cn"]
        exons_list = [name] if name else []
        calls.append(
            Call(
                sample_id=r["sid"],
                chrom=canonical_chrom(chrom),
                start=start,
                end=end,
                caller=caller,
                batch=batch,
                cn=cn,
                score=r["score"],
                exons=exons_list,
                source=path,
            )
        )
    return calls


# ---------------------------------------------------------------------------
# Generic TSV
# ---------------------------------------------------------------------------


def parse_generic(
    path: str,
    coords: str = "0based",
    sample_id: Optional[str] = None,
    batch: Optional[str] = None,
    caller: str = "generic",
) -> List[Call]:
    """Parse a generic TSV of CNV calls.

    Canonical columns (aliases in parentheses):
      sample_id (sample, id), chrom (chr, chromosome, contig),
      start, end, cn (copy_number), log2, call_type (type, cnv_type),
      score, exons (comma-separated), caller.
    """
    calls: List[Call] = []
    for headers, row in _parse_tabular(path):
        i_sample = _resolve(headers, ["sample_id", "sample", "id"])
        i_chrom = _resolve(headers, ["chrom", "chr", "chromosome", "contig"])
        i_start = _resolve(headers, ["start", "pos", "begin"])
        i_end = _resolve(headers, ["end", "stop"])
        i_cn = _resolve(headers, ["cn", "copy_number"])
        i_log2 = _resolve(headers, ["log2", "log2r", "ratio"])
        i_type = _resolve(headers, ["call_type", "type", "cnv_type", "cn_type"])
        i_score = _resolve(headers, ["score", "qs", "quality", "bf"])
        i_exons = _resolve(headers, ["exons", "exon", "targets"])
        i_caller = _resolve(headers, ["caller", "tool", "source"])

        sid = _get(row, i_sample) or sample_id
        chrom = _get(row, i_chrom)
        start = _to_int(_get(row, i_start))
        end = _to_int(_get(row, i_end))
        if not sid or not chrom or start is None or end is None:
            continue
        start, end = _flip_coords(start, end, coords)
        cn = _to_int(_get(row, i_cn))
        log2 = _to_float(_get(row, i_log2))
        call_type = _normalize_type(_get(row, i_type)) if _get(row, i_type) else None
        score = _to_float(_get(row, i_score))
        exons = [e for e in (_get(row, i_exons) or "").split(",") if e.strip()]
        c = _get(row, i_caller) or caller
        calls.append(
            Call(
                sample_id=sid,
                chrom=canonical_chrom(chrom),
                start=start,
                end=end,
                caller=c,
                batch=batch,
                cn=cn,
                log2=log2,
                call_type=call_type,
                score=score,
                exons=exons,
                source=path,
            )
        )
    return calls


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _normalize_type(value: str) -> Optional[str]:
    v = value.strip().lower()
    if v in ("dup", "duplication", "gain", "amplification", "3"):
        return "DUP"
    if v in ("del", "deletion", "loss", "1", "0"):
        return "DEL"
    return None


def parse_calls(
    caller: str,
    path: str,
    coords: str,
    sample_id: Optional[str] = None,
    batch: Optional[str] = None,
    exons: Optional[List[Interval]] = None,
) -> List[Call]:
    """Dispatch to the appropriate parser by caller name."""
    c = caller.lower()
    if c == "gcnv":
        return parse_gcnv(path, coords=coords, sample_id=sample_id, batch=batch)
    if c == "cnvkit":
        return parse_cnvkit(path, coords=coords, sample_id=sample_id, batch=batch)
    if c == "exomedepth":
        return parse_exomedepth(path, coords=coords, sample_id=sample_id, batch=batch)
    if c == "decon":
        return parse_decon(path, coords=coords, sample_id=sample_id, batch=batch, exons=exons)
    if c == "generic":
        return parse_generic(path, coords=coords, sample_id=sample_id, batch=batch)
    raise ValueError(f"Unknown caller {caller!r}")
