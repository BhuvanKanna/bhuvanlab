# -*- coding: utf-8 -*-
"""
build_gene_pos.py

Publish each gene's genomic position (GENCODE v47, GRCh38) to the browser, so
the gene box can take a region like ``chr21:30,000,000-40,000,000`` and the
tables can sort and filter by ``chr`` / ``start``.

One line per gene in **genes.tsv order**, ``chr<TAB>start<TAB>end`` with the
``chr`` prefix dropped (``21``, ``X``, ``M``) and 1-based inclusive GTF
coordinates. A gene with no record is an empty line. The browser reads line
``gi``, the same positional trade the gene_type side-car makes, so the file
must have exactly one line per gene.

The source is GTEx's own copy of the annotation, the file the v11 matrices
were quantified against (all 74,628 versioned ids match):

    gsutil cp gs://adult-gtex/references/v11/reference-tables/gencode.v47.genes.gtf .
    cd fourparam
    python build_gene_pos.py --gtf ../../gencode.v47.genes.gtf

Writes ``docs/genepos/gencode_v47_pos.tsv`` and patches the ``gene_pos`` block
of ``docs/manifest.json``. ``build_gui_data.py`` carries the block over; re-run
this whenever genes.tsv is rebuilt, since the file is in its order.
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOCS = HERE.parent.parent / "docs"
OUT_DIR = DOCS / "genepos"
GENES_TSV = DOCS / "genes.tsv"
MANIFEST = DOCS / "manifest.json"
OUT_NAME = "gencode_v47_pos.tsv"

_GENE_ID = re.compile(r'gene_id "([^"]+)"')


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


def read_gtf_positions(lines) -> dict[str, tuple[str, int, int]]:
    """{unversioned id: (chrom without 'chr', start, end)} from `gene` records.
    PAR_Y copies carry a suffix on the same ENSG; the first record (chrX) wins."""
    out: dict[str, tuple[str, int, int]] = {}
    for line in lines:
        if line.startswith("#"):
            continue
        parts = line.split("\t", 8)
        if len(parts) < 9 or parts[2] != "gene":
            continue
        m = _GENE_ID.search(parts[8])
        if not m:
            continue
        chrom = parts[0][3:] if parts[0].startswith("chr") else parts[0]
        out.setdefault(strip_version(m.group(1)),
                       (chrom, int(parts[3]), int(parts[4])))
    return out


def encode(order: list[str], pos: dict[str, tuple[str, int, int]]) -> str:
    rows = []
    for g in order:
        p = pos.get(g)
        rows.append(f"{p[0]}\t{p[1]}\t{p[2]}" if p else "")
    return "\n".join(rows) + "\n"


def patch_manifest(n_found: int, n_genes: int) -> None:
    man = json.loads(MANIFEST.read_text(encoding="utf-8"))
    man["gene_pos"] = {
        "available": True,
        "base_url": "genepos",
        "file": OUT_NAME,
        "source": "GENCODE v47 gene records (GTEx v11 reference), GRCh38, 1-based",
        "n_genes": n_genes,
        "n_found": n_found,
    }
    MANIFEST.write_text(json.dumps(man, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    ap.add_argument("--gtf", required=True, help="GENCODE v47 GTF (.gtf or .gtf.gz)")
    args = ap.parse_args()
    opener = gzip.open if args.gtf.endswith(".gz") else open
    with opener(args.gtf, "rt", encoding="utf-8") as f:
        pos = read_gtf_positions(f)
    order = load_gene_order()
    text = encode(order, pos)
    n_found = sum(1 for g in order if g in pos)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # LF on every OS: the browser splits on "\n" and line count is load-bearing.
    (OUT_DIR / OUT_NAME).write_text(text, encoding="ascii", newline="\n")
    patch_manifest(n_found, len(order))
    print(f"{n_found:,} of {len(order):,} genes placed -> {OUT_DIR / OUT_NAME}")


if __name__ == "__main__":
    main()
