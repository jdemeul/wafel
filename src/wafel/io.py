"""Small I/O helpers: wafel tables, SV breakpoints and JSON.

Tables are tab-separated text, gzip-compressed when the path ends in ``.gz``. The
column order on disk is the order of the DataFrame (which for wafel tables is the
schema order in :mod:`wafel.schema`); reading restores the dtypes that text loses:
``chrom`` is always a string, boolean columns are bool and coordinate columns are
int64.
"""
from __future__ import annotations

import dataclasses
import gzip
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

#: columns that are always strings
STR_COLUMNS = ("chrom",)
#: columns that hold booleans (written as True/False)
BOOL_COLUMNS = ("mask", "phased", "flipped", "wgd", "desert", "confident", "flip")
#: integer coordinate / identifier columns: must be complete and are read as int64
INT_COLUMNS = ("start", "end", "pos", "ps", "segment_id")
#: free-text columns in which an empty field means the empty string, not NaN
TEXT_COLUMNS = ("flags", "call")

_TRUE = {"true", "1", "t", "yes"}
_FALSE = {"false", "0", "f", "no"}


# --------------------------------------------------------------------------- #
# tables
# --------------------------------------------------------------------------- #
def read_covariates(path: str | Path) -> pd.DataFrame:
    """A covariate table: tab-separated with a header, columns chrom, start, end, then
    one numeric column per covariate (for example replication timing); plain or gzipped.
    Lines starting with '#' other than the header are ignored."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"covariate table not found: {path}")
    compression = "gzip" if path.suffix == ".gz" else None
    df = pd.read_csv(path, sep="\t", compression=compression, dtype={"chrom": str})
    df.columns = [str(c).lstrip("#").strip() for c in df.columns]
    for c in ("chrom", "start", "end"):
        if c not in df.columns:
            raise ValueError(f"{path}: covariate table lacks column {c!r} (header: chrom, start, end, ...)")
    if len(df.columns) < 4:
        raise ValueError(f"{path}: covariate table has no value columns")
    df["start"] = df["start"].astype("int64")
    df["end"] = df["end"].astype("int64")
    for c in df.columns[3:]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df



def write_table(df: pd.DataFrame, path: str | Path) -> None:
    """Write a table as TSV (gzip if ``path`` ends in .gz), keeping column order."""
    path = Path(path)
    compression = "gzip" if path.suffix == ".gz" else None
    df.to_csv(path, sep="\t", index=False, compression=compression, na_rep="NaN")


def _to_bool(series: pd.Series, name: str) -> pd.Series:
    if series.dtype == bool:
        return series
    vals = series.astype(str).str.strip().str.lower()
    bad = ~vals.isin(_TRUE | _FALSE)
    if bad.any():
        raise ValueError(f"column {name!r}: cannot read {series[bad].iloc[0]!r} as boolean")
    return vals.isin(_TRUE)


def read_table(path: str | Path) -> pd.DataFrame:
    """Read a table written by :func:`write_table` (or any wafel-schema TSV)."""
    path = Path(path)
    compression = "gzip" if path.suffix == ".gz" else None
    df = pd.read_csv(path, sep="\t", compression=compression,
                     dtype={c: str for c in STR_COLUMNS + TEXT_COLUMNS},
                     keep_default_na=True)
    for c in STR_COLUMNS:
        if c in df.columns:
            if df[c].isna().any():
                raise ValueError(f"{path}: column {c!r} has missing values")
            df[c] = df[c].astype(str)
    for c in TEXT_COLUMNS:
        if c in df.columns:
            df[c] = df[c].fillna("").astype(str)
    for c in BOOL_COLUMNS:
        if c in df.columns:
            df[c] = _to_bool(df[c], c)
    for c in INT_COLUMNS:
        if c in df.columns:
            if df[c].isna().any():
                raise ValueError(f"{path}: integer column {c!r} has missing values")
            df[c] = df[c].astype(np.int64)
    return df


# --------------------------------------------------------------------------- #
# breakpoints
# --------------------------------------------------------------------------- #
#: SV types whose INFO/END is a second breakpoint on the same chromosome
_INTERVAL_SVTYPES = ("DEL", "DUP", "INV", "CNV", "INS")
#: mate coordinate inside a BND ALT string, e.g. N]chr5:12345] or [chr5:12345[N
_BND_RE = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")


def _open_text(path: Path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":  # gzip or bgzip
        return gzip.open(path, "rt")
    return open(path, "rt")


def _parse_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    if info in (".", ""):
        return out
    for item in info.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
        else:
            out[item] = ""
    return out


def _breakpoints_from_vcf(path: Path) -> list[tuple[str, int]]:
    out: list[tuple[str, int]] = []
    with _open_text(path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                raise ValueError(f"{path}: malformed VCF line: {line[:80]!r}")
            chrom, pos, alt, info = f[0], int(f[1]), f[4], _parse_info(f[7])
            out.append((chrom, pos - 1))
            svtype = info.get("SVTYPE", "")
            chr2 = info.get("CHR2")
            end = info.get("END")
            m = _BND_RE.search(alt)
            if m is not None:  # breakend with mate in ALT
                out.append((m.group(1), int(m.group(2)) - 1))
            elif chr2 is not None and end is not None:  # Sniffles-style CHR2 + END
                out.append((chr2, int(end) - 1))
            elif end is not None and any(svtype.startswith(t) for t in _INTERVAL_SVTYPES):
                out.append((chrom, int(end) - 1))
    return out


def _breakpoints_from_bed(path: Path) -> list[tuple[str, int]]:
    out: list[tuple[str, int]] = []
    with _open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                raise ValueError(f"{path}: BED line with fewer than 3 columns: {line[:80]!r}")
            out.append((f[0], int(f[1])))
            out.append((f[0], int(f[2])))
    return out


def chrom_sort_key(chrom: str) -> tuple[int, int, str]:
    """Natural chromosome order: 1..22, X, Y, M, then everything else by name."""
    c = chrom[3:] if chrom.lower().startswith("chr") else chrom
    if c.isdigit():
        return (0, int(c), "")
    special = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    if c.upper() in special:
        return (0, special[c.upper()], "")
    return (1, 0, chrom)


def read_breakpoints(path: str | Path) -> pd.DataFrame:
    """Read SV breakpoints from a VCF (plain or bgzipped) or a BED file.

    VCF: every record's POS; INFO/END of DEL/DUP/INV(-like) records; the mate of a
    breakend from its ALT string (``N]chr5:12345]``) or from INFO/CHR2 + END.
    BED: start and end of every interval. Returned positions are 0-based
    (VCF positions minus one; BED coordinates as given), deduplicated and sorted in
    natural chromosome order. The VCF is parsed as text so arbitrary SV headers work.
    """
    path = Path(path)
    name = path.name.lower()
    if name.endswith((".vcf", ".vcf.gz", ".vcf.bgz", ".bcf")):
        if name.endswith(".bcf"):
            raise ValueError(f"{path}: BCF is not supported; convert to VCF")
        rows = _breakpoints_from_vcf(path)
    elif name.endswith((".bed", ".bed.gz")):
        rows = _breakpoints_from_bed(path)
    else:
        raise ValueError(f"{path}: expected a .vcf[.gz] or .bed[.gz] file")
    df = pd.DataFrame(rows, columns=["chrom", "pos"])
    df["chrom"] = df["chrom"].astype(str)
    df["pos"] = df["pos"].astype(np.int64)
    df = df.drop_duplicates()
    order = sorted(range(len(df)), key=lambda i: (chrom_sort_key(df["chrom"].iat[i]), df["pos"].iat[i]))
    return df.iloc[order].reset_index(drop=True)


# --------------------------------------------------------------------------- #
# JSON
# --------------------------------------------------------------------------- #
def _json_default(obj: Any) -> Any:
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        return dataclasses.asdict(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, np.floating):
        return None if np.isnan(obj) else float(obj)
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, (set, frozenset)):
        return sorted(obj)
    if isinstance(obj, pd.DataFrame):
        return obj.to_dict(orient="records")
    raise TypeError(f"object of type {type(obj).__name__} is not JSON serialisable")


def _finite_or_none(obj: Any) -> Any:
    """Recursively replace float NaN / +-inf by None (strict JSON has neither)."""
    if isinstance(obj, float) and not math.isfinite(obj):
        return None
    if isinstance(obj, dict):
        return {k: _finite_or_none(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_finite_or_none(v) for v in obj]
    return obj


def to_jsonable(obj: Any) -> Any:
    """Convert numpy scalars/arrays, dataclasses and paths to plain JSON types; NaN and
    infinities become None."""
    return _finite_or_none(json.loads(json.dumps(obj, default=_json_default)))


def write_json(obj: Any, path: str | Path, indent: int = 2) -> None:
    """Write ``obj`` as strict JSON: numpy types, dataclasses and paths are converted,
    NaN and infinities are written as null."""
    with open(path, "w") as fh:
        json.dump(to_jsonable(obj), fh, indent=indent, allow_nan=False)
        fh.write("\n")
