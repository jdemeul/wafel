#!/usr/bin/env python3
"""Render docs/VALIDATION.md from benchmarks/VALIDATION.template.md and the result TSVs.

    python3 benchmarks/make_report.py [--results benchmarks/results] [--figdir benchmarks/figures]
                                      [--template benchmarks/VALIDATION.template.md] [--out docs/VALIDATION.md]

Placeholders in the template:
    {{table:NAME}}        a summary table (wbench/summarise.py) as Markdown
    {{val:EXP.KEY[.SUB]}} a value from the summary; rates (k, n, interval) print as
                          "k/n (p%, 95% CI lo-hi%)"
    {{list:EXP.KEY}}      a list of records as Markdown bullets
    {{info:KEY}}          a field of results/run_info.json
    {{fig:NAME}}          relative path from docs/ to a figure file
No number in the rendered report is typed by hand.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "src"))

import numpy as np  # noqa: E402

from wbench import summarise  # noqa: E402


def _fmt_val(v) -> str:
    if isinstance(v, dict) and {"k", "n"} <= set(v):
        if v["n"] == 0:
            return "0/0"
        return f"{v['k']}/{v['n']} ({100 * v['p']:.0f}%, 95% CI {100 * v['lo']:.0f}-{100 * v['hi']:.0f}%)"
    if isinstance(v, dict):
        return ", ".join(f"{k}: {_fmt_val(x)}" for k, x in v.items())
    if isinstance(v, float):
        if np.isnan(v):
            return "NA"
        return f"{v:.3g}" if abs(v) < 1000 else f"{v:.0f}"
    return str(v)


def _md_table(df) -> str:
    if df is None or len(df) == 0:
        return "_(no data: experiment not run)_"
    cols = [str(c) for c in df.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join(_fmt_val(x) if isinstance(x, float) else str(x) for x in r) + " |")
    return "\n".join(out)


def _md_list(records) -> str:
    if not records:
        return "- (none)"
    lines = []
    for r in records:
        lines.append("- " + "; ".join(f"{k} {_fmt_val(v) if isinstance(v, float) else v}" for k, v in r.items()))
    return "\n".join(lines)


def _get(vals, path):
    cur = vals
    for part in path.split("."):
        if isinstance(cur, dict) and part in cur:
            cur = cur[part]
        else:
            return None
    return cur


def render(template: str, tabs: dict, vals: dict, info: dict, fig_rel: str) -> str:
    def sub(m):
        kind, key = m.group(1), m.group(2)
        if kind == "table":
            return _md_table(tabs.get(key))
        if kind == "val":
            v = _get(vals, key)
            return "NA" if v is None else _fmt_val(v)
        if kind == "list":
            return _md_list(_get(vals, key))
        if kind == "info":
            v = _get(info, key)
            return "NA" if v is None else _fmt_val(v)
        if kind == "fig":
            return f"{fig_rel}/{key}"
        return m.group(0)
    return re.sub(r"\{\{(table|val|list|info|fig):([A-Za-z0-9_.\-]+)\}\}", sub, template)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=str(HERE / "results"))
    ap.add_argument("--figdir", default=str(HERE / "figures"))
    ap.add_argument("--template", default=str(HERE / "VALIDATION.template.md"))
    ap.add_argument("--out", default=str(HERE.parent / "docs" / "VALIDATION.md"))
    a = ap.parse_args(argv)
    tabs, vals = summarise.all_tables(Path(a.results))
    info_p = Path(a.results) / "run_info.json"
    info = json.loads(info_p.read_text()) if info_p.exists() else {}
    out = Path(a.out)
    import os
    fig_rel = os.path.relpath(Path(a.figdir).resolve(), out.parent.resolve())
    text = render(Path(a.template).read_text(), tabs, vals, info, fig_rel)
    out.write_text(text)
    (Path(a.results) / "summary.json").write_text(json.dumps(summarise.summarise(Path(a.results)), indent=2,
                                                             default=float))
    print(f"wrote {out} and {Path(a.results) / 'summary.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
