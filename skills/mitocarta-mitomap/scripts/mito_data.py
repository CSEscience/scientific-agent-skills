#!/usr/bin/env python3
"""Helpers for MitoCarta3.0 gene/pathway files and MITOMAP mtDNA variant tables.

Library use (from the skill root):

    from scripts.mito_data import load_mitocarta, parse_gmx, annotate_genes

Command line:

    python scripts/mito_data.py gmx2gmt Human.MitoPathways3.0.gmx mitopathways.gmt
    python scripts/mito_data.py annotate Human.MitoCarta3.0.xls de_results.csv --gene-column gene
    python scripts/mito_data.py variants mitomap_disease.tsv --gene MT-ND6 --status Cfrm

Downloads are validated, never guessed: an HTML verification or error page served
with HTTP 200 raises instead of being parsed as data.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import sys
from pathlib import Path
from urllib.request import Request, urlopen

MITOCARTA_URLS = {
    "human_xls": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls",
    "mouse_xls": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Mouse.MitoCarta3.0.xls",
    "human_gmx": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx",
}
MITOMAP_URLS = {
    "disease": "https://mitomap.org/cgi-bin/disease.cgi",
    "polymorphisms": "https://mitomap.org/cgi-bin/polymorphisms.cgi",
}
MITOMAP_DISEASE_COLUMNS = (
    "id", "pos", "ref", "alt", "aachange", "homoplasmy", "heteroplasmy",
    "disease", "status", "pubmed_ids", "gbcnt", "gbfreq",
)
MITOMAP_REQUIRED_COLUMNS = ("pos", "ref", "alt")
RCRS_LENGTH = 16569

# The 37 mtDNA genes on rCRS (NC_012920.1), 1-based inclusive, with coding strand.
# H = heavy-strand transcript (forward on rCRS numbering), L = light strand.
MT_GENES = (
    ("MT-TF", 577, 647, "H", "tRNA"), ("MT-RNR1", 648, 1601, "H", "rRNA"),
    ("MT-TV", 1602, 1670, "H", "tRNA"), ("MT-RNR2", 1671, 3229, "H", "rRNA"),
    ("MT-TL1", 3230, 3304, "H", "tRNA"), ("MT-ND1", 3307, 4262, "H", "protein"),
    ("MT-TI", 4263, 4331, "H", "tRNA"), ("MT-TQ", 4329, 4400, "L", "tRNA"),
    ("MT-TM", 4402, 4469, "H", "tRNA"), ("MT-ND2", 4470, 5511, "H", "protein"),
    ("MT-TW", 5512, 5579, "H", "tRNA"), ("MT-TA", 5587, 5655, "L", "tRNA"),
    ("MT-TN", 5657, 5729, "L", "tRNA"), ("MT-TC", 5761, 5826, "L", "tRNA"),
    ("MT-TY", 5826, 5891, "L", "tRNA"), ("MT-CO1", 5904, 7445, "H", "protein"),
    ("MT-TS1", 7446, 7514, "L", "tRNA"), ("MT-TD", 7518, 7585, "H", "tRNA"),
    ("MT-CO2", 7586, 8269, "H", "protein"), ("MT-TK", 8295, 8364, "H", "tRNA"),
    ("MT-ATP8", 8366, 8572, "H", "protein"), ("MT-ATP6", 8527, 9207, "H", "protein"),
    ("MT-CO3", 9207, 9990, "H", "protein"), ("MT-TG", 9991, 10058, "H", "tRNA"),
    ("MT-ND3", 10059, 10404, "H", "protein"), ("MT-TR", 10405, 10469, "H", "tRNA"),
    ("MT-ND4L", 10470, 10766, "H", "protein"), ("MT-ND4", 10760, 12137, "H", "protein"),
    ("MT-TH", 12138, 12206, "H", "tRNA"), ("MT-TS2", 12207, 12265, "H", "tRNA"),
    ("MT-TL2", 12266, 12336, "H", "tRNA"), ("MT-ND5", 12337, 14148, "H", "protein"),
    ("MT-ND6", 14149, 14673, "L", "protein"), ("MT-TE", 14674, 14742, "L", "tRNA"),
    ("MT-CYB", 14747, 15887, "H", "protein"), ("MT-TT", 15888, 15953, "H", "tRNA"),
    ("MT-TP", 15956, 16023, "L", "tRNA"),
)


def _pandas():
    try:
        import pandas as pd
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise SystemExit("[FAIL] pandas is required: pip install pandas") from exc
    return pd


def _looks_like_html(head: bytes) -> bool:
    text = head.lstrip()[:200].lower()
    return text.startswith((b"<!doctype", b"<html", b"<head", b"<?xml"))


def download(url: str, dest: str | Path, timeout: int = 120) -> dict:
    """Download ``url`` to ``dest``; reject HTML pages; return a provenance record."""
    request = Request(url, headers={"User-Agent": "mito-data-skill"})
    with urlopen(request, timeout=timeout) as response:
        content_type = response.headers.get("Content-Type", "")
        body = response.read()
    if "text/html" in content_type.lower() or _looks_like_html(body):
        raise ValueError(f"{url} returned an HTML page, not data; open it in a browser")
    if not body:
        raise ValueError(f"{url} returned an empty body")
    dest = Path(dest)
    dest.write_bytes(body)
    return {"url": url, "path": str(dest), "bytes": len(body),
            "sha256": hashlib.sha256(body).hexdigest()}


# --------------------------------------------------------------------------- MitoCarta

def normalize_mitocarta(frame):
    """Validate a MitoCarta gene sheet and add tidy list columns.

    Adds ``pathway_list`` (list of dotted hierarchy strings) and ``is_mtdna``
    (symbol starts with ``MT-``). Requires a ``Symbol`` column.
    """
    if "Symbol" not in frame.columns:
        raise ValueError(f"no 'Symbol' column; found {list(frame.columns)[:8]}")
    out = frame.copy()
    out["Symbol"] = out["Symbol"].astype(str).str.strip()
    pathway_col = next((c for c in out.columns if "MitoPathways" in str(c)), None)
    if pathway_col is not None:
        out["pathway_list"] = [
            [p.strip() for p in str(v).split("|") if p.strip()] if v == v and v is not None else []
            for v in out[pathway_col]
        ]
    out["is_mtdna"] = out["Symbol"].str.upper().str.startswith("MT-")
    return out


def load_mitocarta(path: str | Path, sheet: str | None = None):
    """Read the MitoCarta gene sheet from the ``.xls`` workbook (needs ``xlrd``).

    Without ``sheet``, picks the first sheet whose name contains ``MitoCarta3.0``.
    Use ``sheet`` to read the all-genes sheet with its localization scores.
    """
    pd = _pandas()
    book = pd.ExcelFile(path)
    if sheet is None:
        matches = [s for s in book.sheet_names if "mitocarta3.0" in s.lower()]
        if len(matches) != 1:
            raise ValueError(f"expected one MitoCarta3.0 gene sheet, found {matches}; "
                             f"pass sheet= from {book.sheet_names}")
        sheet = matches[0]
    return normalize_mitocarta(book.parse(sheet))


def parse_gmx(path: str | Path) -> dict[str, dict]:
    """Parse MitoPathways GMX: row 1 names, row 2 dotted hierarchy, then genes.

    Returns ``{name: {"hierarchy": str, "genes": [symbols]}}`` in file order.
    """
    with open(path, newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if len(rows) < 3:
        raise ValueError("GMX needs a name row, a hierarchy row, and gene rows")
    names = [n.strip() for n in rows[0]]
    while names and not names[-1]:
        names.pop()
    if len(set(names)) != len(names):
        raise ValueError("duplicate pathway names in GMX header")
    sets = {n: {"hierarchy": "", "genes": []} for n in names}
    for i, name in enumerate(names):
        sets[name]["hierarchy"] = rows[1][i].strip() if i < len(rows[1]) else ""
        for row in rows[2:]:
            gene = row[i].strip() if i < len(row) else ""
            if gene:
                sets[name]["genes"].append(gene)
    empty = [n for n, s in sets.items() if not s["genes"]]
    if empty:
        raise ValueError(f"pathways with no genes: {empty[:5]}")
    return sets


def write_gmt(sets: dict[str, dict], path: str | Path) -> int:
    """Write gene sets as GMT (name, hierarchy as description, genes)."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for name, entry in sets.items():
            writer.writerow([name, entry["hierarchy"] or "na", *entry["genes"]])
    return len(sets)


def annotate_genes(symbols, mitocarta, keep=None):
    """Left-join symbols to MitoCarta; ``in_mitocarta`` flags membership.

    Matching is by exact, case-sensitive HGNC symbol after stripping whitespace.
    Unmatched symbols stay in the output with ``in_mitocarta`` False, so the
    caller can audit aliases instead of losing genes silently.
    """
    pd = _pandas()
    if mitocarta["Symbol"].duplicated().any():
        raise ValueError("duplicate symbols in MitoCarta table; resolve before joining")
    default = [c for c in mitocarta.columns
               if any(k in str(c) for k in ("SubMitoLocalization", "MitoPathways", "Evidence"))
               and "2.0" not in str(c)]
    keep = list(keep) if keep is not None else default
    query = pd.DataFrame({"Symbol": [str(s).strip() for s in symbols]})
    right = mitocarta[["Symbol", *keep, *[c for c in ("is_mtdna",) if c in mitocarta.columns]]]
    out = query.merge(right, on="Symbol", how="left", indicator=True)
    out["in_mitocarta"] = out.pop("_merge").eq("both")
    return out


# ----------------------------------------------------------------------------- MITOMAP

def parse_mitomap_table(source: str | Path):
    """Parse a saved MITOMAP ``disease.cgi`` / ``polymorphisms.cgi`` text table.

    Accepts a path or the text itself. The delimiter is sniffed (tab expected).
    Requires ``pos``, ``ref``, ``alt``; ``pos`` must lie on rCRS (1..16569).
    """
    pd = _pandas()
    is_path = isinstance(source, Path) or (isinstance(source, str) and "\n" not in source)
    text = Path(source).read_text(encoding="utf-8-sig") if is_path else str(source)
    if _looks_like_html(text.encode()[:200]):
        raise ValueError("MITOMAP response is HTML, not a delimited table")
    header = text.splitlines()[0] if text.strip() else ""
    delimiter = "\t" if "\t" in header else ("," if "," in header else None)
    if delimiter is None:
        raise ValueError("no tab or comma delimiter in header; inspect the raw file")
    frame = pd.read_csv(io.StringIO(text), sep=delimiter, dtype=str, keep_default_na=False)
    frame.columns = [c.strip().lower() for c in frame.columns]
    missing = [c for c in MITOMAP_REQUIRED_COLUMNS if c not in frame.columns]
    if missing:
        raise ValueError(f"missing columns {missing}; found {list(frame.columns)}")
    frame["pos"] = pd.to_numeric(frame["pos"], errors="raise").astype(int)
    bad = frame[(frame["pos"] < 1) | (frame["pos"] > RCRS_LENGTH)]
    if len(bad):
        raise ValueError(f"{len(bad)} rows have positions outside rCRS 1..{RCRS_LENGTH}")
    for column in ("gbcnt", "gbfreq"):
        if column in frame.columns:
            frame[column] = pd.to_numeric(frame[column], errors="coerce")
    frame["genes"] = frame["pos"].map(lambda p: ";".join(genes_at(p)) or "noncoding/control")
    return frame


def genes_at(pos: int) -> list[str]:
    """mtDNA genes overlapping an rCRS position (two where genes overlap)."""
    if not 1 <= int(pos) <= RCRS_LENGTH:
        raise ValueError(f"position {pos} is outside rCRS 1..{RCRS_LENGTH}")
    return [name for name, start, end, _, _ in MT_GENES if start <= int(pos) <= end]


def filter_variants(table, gene=None, pos=None, status=None, disease=None, max_gbfreq=None):
    """Filter a parsed MITOMAP table. Text filters are case-insensitive substrings.

    ``max_gbfreq`` is in percent, the unit MITOMAP reports (0.5 means 0.5%).
    """
    out = table
    if gene is not None:
        known = {g[0] for g in MT_GENES}
        if gene not in known:
            raise ValueError(f"unknown mtDNA gene {gene!r}; use HGNC names such as MT-ND1")
        out = out[out["genes"].str.split(";").map(lambda g: gene in g)]
    if pos is not None:
        out = out[out["pos"] == int(pos)]
    for column, value in (("status", status), ("disease", disease)):
        if value is not None:
            if column not in out.columns:
                raise ValueError(f"table has no {column!r} column")
            out = out[out[column].str.contains(value, case=False, regex=False)]
    if max_gbfreq is not None:
        if "gbfreq" not in out.columns:
            raise ValueError("table has no 'gbfreq' column")
        out = out[out["gbfreq"] <= float(max_gbfreq)]
    return out


# --------------------------------------------------------------------------------- CLI

def _cmd_gmx2gmt(args) -> int:
    count = write_gmt(parse_gmx(args.gmx), args.gmt)
    print(f"[OK] wrote {count} gene sets -> {args.gmt}")
    return 0


def _cmd_annotate(args) -> int:
    pd = _pandas()
    carta = load_mitocarta(args.mitocarta)
    table = pd.read_csv(args.table, sep=None, engine="python")
    if args.gene_column not in table.columns:
        print(f"[FAIL] no column {args.gene_column!r} in {args.table}", file=sys.stderr)
        return 2
    notes = annotate_genes(table[args.gene_column], carta).drop(columns="Symbol")
    merged = pd.concat([table.reset_index(drop=True), notes], axis=1)
    merged.to_csv(args.output, index=False)
    print(f"[OK] {int(merged['in_mitocarta'].sum())} of {len(merged)} rows are MitoCarta genes "
          f"-> {args.output}")
    return 0


def _cmd_variants(args) -> int:
    table = parse_mitomap_table(Path(args.table))
    hits = filter_variants(table, gene=args.gene, pos=args.pos, status=args.status,
                           disease=args.disease, max_gbfreq=args.max_gbfreq)
    hits.to_csv(sys.stdout, sep="\t", index=False)
    print(f"[OK] {len(hits)} of {len(table)} variants matched", file=sys.stderr)
    return 0


def _cmd_download(args) -> int:
    urls = {**MITOCARTA_URLS, **{f"mitomap_{k}": v for k, v in MITOMAP_URLS.items()}}
    record = download(urls[args.dataset], args.dest)
    print(f"[OK] {record['bytes']} bytes -> {record['path']} sha256={record['sha256']}")
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("download", help="download a MitoCarta or MITOMAP file with checks")
    p.add_argument("dataset", choices=sorted([*MITOCARTA_URLS, "mitomap_disease",
                                              "mitomap_polymorphisms"]))
    p.add_argument("dest")
    p.set_defaults(func=_cmd_download)

    p = sub.add_parser("gmx2gmt", help="convert MitoPathways GMX to GMT")
    p.add_argument("gmx")
    p.add_argument("gmt")
    p.set_defaults(func=_cmd_gmx2gmt)

    p = sub.add_parser("annotate", help="add MitoCarta columns to a gene table")
    p.add_argument("mitocarta", help="Human.MitoCarta3.0.xls or Mouse.MitoCarta3.0.xls")
    p.add_argument("table", help="CSV/TSV with a gene-symbol column")
    p.add_argument("--gene-column", default="gene")
    p.add_argument("--output", default="annotated.csv")
    p.set_defaults(func=_cmd_annotate)

    p = sub.add_parser("variants", help="filter a saved MITOMAP variant table")
    p.add_argument("table")
    p.add_argument("--gene", help="HGNC mtDNA gene, e.g. MT-ND6")
    p.add_argument("--pos", type=int)
    p.add_argument("--status", help="substring, e.g. Cfrm")
    p.add_argument("--disease", help="substring, e.g. LHON")
    p.add_argument("--max-gbfreq", type=float, help="GenBank frequency ceiling in percent")
    p.set_defaults(func=_cmd_variants)
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, OSError) as exc:
        print(f"[FAIL] {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
