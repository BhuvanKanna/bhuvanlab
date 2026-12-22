# -*- coding: utf-8 -*-
"""
build_matched_pct.py

Expression-matched percentiles of clg_idx and flr_idx, per tissue, for the
browser's ``clg_pct`` / ``flr_pct`` columns.

Both indices track how highly a gene is expressed (see CLAUDE.md: Spearman of
flr_z with mean is +0.67 in muscle), so a raw clg_idx ranks expression level as
much as truncation. This puts the correction on every row: within one tissue,
genes are split into ``N_BINS`` equal-count bins by ``mean`` (the same column
the tables show), and each gene's index is ranked only against the genes in its
own bin. The value is the share of that bin the gene beats,
``100 * (genes strictly below) / n``, floored to an integer 0-99. So 95 means
"higher than 95% of genes with similar expression in this tissue". gnomAD's
LOEUF deciles are the same idea.

What is ranked:
  * the reference set is every row of the tissue's excluded table with
    ``fit_success`` True and a finite ``mean`` and index (QC gates are NOT
    applied, so the browser's own QC column stays a separate, visible choice);
  * clg_idx is the table's own column;
  * flr_idx is the browser's flr_idx, i.e. idk_flr_idx: the 4-parameter
    flr_idx, forced to 0 where ``min <= -0.75`` (compute_idk_flr_idx.py).

clg_idx is exactly 0 for ~96% of genes, and an index of 0 beats nobody, so it
reads 0. A clg_pct above 0 therefore always means a non-zero ceiling, and how
high it goes says how that ceiling ranks among genes of similar expression.

Output, one file per tissue, in genes.tsv order: per gene two 2-character
fields (``clg_pct`` then ``flr_pct``), right-aligned, blank where the gene has
no fitted row in that tissue. ~300 KB a tissue. Patches the ``matched`` block
of docs/manifest.json; build_gui_data.py carries it over.

    cd fourparam
    python build_matched_pct.py                  # all 54 tissues
    python build_matched_pct.py --tissues liver
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUTPUTS = ROOT / "outputs"
DOCS = ROOT.parent / "docs"
OUT_DIR = DOCS / "matched"
GENES_TSV = DOCS / "genes.tsv"
MANIFEST = DOCS / "manifest.json"

N_BINS = 20
WIDTH = 2
FIELDS = ["clg_pct", "flr_pct"]
IDK_FLOOR = -0.75
SUFFIX = "_fourparam_excluded_at_or_below_-1.csv"
OUT_SUFFIX = "_matched_excluded_at_or_below_-1.txt"


def strip_version(gid: str) -> str:
    dot = gid.rfind(".")
    return gid if dot == -1 else gid[:dot]


def load_gene_order() -> list[str]:
    ids = []
    with GENES_TSV.open(encoding="utf-8") as f:
        for line in f:
            if line.strip():
                ids.append(strip_version(line.split("\t", 1)[0]))
    return ids


def below_pct(values: np.ndarray) -> np.ndarray:
    """100 * (count strictly below) / n, for each value: the share of the
    matched genes this one beats. Ties do not lift each other, so an index of
    exactly 0 always reads 0 whatever share of its bin is also 0."""
    n = values.size
    if n == 0:
        return values.astype(float)
    ranks = pd.Series(values).rank(method="min").to_numpy()  # 1-based
    return 100.0 * (ranks - 1) / n


def matched_percentiles(mean: np.ndarray, index: np.ndarray,
                        n_bins: int = N_BINS) -> np.ndarray:
    """Percentile of `index` within equal-count bins of `mean`; NaN where either
    input is not finite."""
    out = np.full(mean.shape, np.nan)
    ok = np.isfinite(mean) & np.isfinite(index)
    if not ok.any():
        return out
    m, v = mean[ok], index[ok]
    # Rank first so tied means split evenly rather than collapsing bins.
    order = pd.Series(m).rank(method="first").to_numpy()
    k = min(n_bins, int(ok.sum()))
    bins = np.minimum((order - 1) * k // ok.sum(), k - 1).astype(int)
    pct = np.empty(v.shape)
    for b in range(k):
        sel = bins == b
        pct[sel] = below_pct(v[sel])
    out[ok] = pct
    return out


def idk_flr_idx(flr: np.ndarray, mn: np.ndarray) -> np.ndarray:
    out = flr.astype(float).copy()
    out[np.isfinite(out) & (mn <= IDK_FLOOR)] = 0.0
    return out


def encode(order: list[str], genes: list[str], cols: list[np.ndarray]) -> str:
    by = {}
    for i, g in enumerate(genes):
        by[strip_version(g)] = i
    parts = []
    for g in order:
        i = by.get(g)
        for c in cols:
            v = np.nan if i is None else c[i]
            parts.append(" " * WIDTH if not np.isfinite(v)
                         else f"{min(99, max(0, int(np.floor(v)))):>{WIDTH}d}")
    return "".join(parts)


def build_tissue(tissue: str, order: list[str]) -> str:
    path = OUTPUTS / f"v11_log2_{tissue}{SUFFIX}"
    df = pd.read_csv(path, usecols=["gene", "mean", "clg_idx", "flr_idx",
                                    "min", "fit_success"])
    fit = df["fit_success"].astype(str).str.strip().str.lower() == "true"
    mean = pd.to_numeric(df["mean"], errors="coerce").to_numpy(float, copy=True)
    mean[~fit.to_numpy()] = np.nan
    clg = pd.to_numeric(df["clg_idx"], errors="coerce").to_numpy(float)
    flr = idk_flr_idx(pd.to_numeric(df["flr_idx"], errors="coerce").to_numpy(float),
                      pd.to_numeric(df["min"], errors="coerce").to_numpy(float))
    cols = [matched_percentiles(mean, clg), matched_percentiles(mean, flr)]
    text = encode(order, df["gene"].tolist(), cols)
    name = f"v11_log2_{tissue}{OUT_SUFFIX}"
    (OUT_DIR / name).write_text(text, encoding="ascii")
    return name


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tissues", help="comma-separated; default all in the manifest")
    args = ap.parse_args()
    man = json.loads(MANIFEST.read_text(encoding="utf-8"))
    tissues = args.tissues.split(",") if args.tissues else man["tissues"]
    order = load_gene_order()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    block = man.get("matched") or {}
    files = dict(block.get("files") or {})
    for t in tissues:
        files[t] = build_tissue(t, order)
        print(f"{t}: {files[t]}")
    man["matched"] = {
        "available": True,
        "base_url": "matched",
        "width": WIDTH,
        "fields": FIELDS,
        "n_bins": N_BINS,
        "reference": "fitted rows of the tissue's excluded table, binned by mean",
        "files": {t: files[t] for t in man["tissues"] if t in files},
    }
    MANIFEST.write_text(json.dumps(man, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
