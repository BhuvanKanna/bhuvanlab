"""genepos/ and matched/ are read positionally (line `gi`, or a fixed-width
slice at `gi`), so their geometry is load-bearing: a file one gene short
silently gives every later gene its neighbor's value. The published files are
only checked when they exist."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import build_gene_pos as gp
import build_matched_pct as mp

REPO = Path(__file__).resolve().parents[3]
DOCS = REPO / "docs"
MANIFEST = DOCS / "manifest.json"

GTF = [
    "##description: fake\n",
    'chr21\tHAVANA\tgene\t100\t200\t.\t+\t.\tgene_id "ENSG001.3"; gene_type "protein_coding";\n',
    'chr21\tHAVANA\ttranscript\t100\t200\t.\t+\t.\tgene_id "ENSG001.3";\n',
    'chrX\tHAVANA\tgene\t5\t9\t.\t+\t.\tgene_id "ENSG002.1"; gene_type "lncRNA";\n',
    'chrY\tHAVANA\tgene\t5\t9\t.\t+\t.\tgene_id "ENSG002.1_PAR_Y"; gene_type "lncRNA";\n',
]


def n_genes():
    return sum(1 for line in (DOCS / "genes.tsv").open(encoding="utf-8") if line.strip())


def test_gtf_positions_gene_records_only_first_wins():
    pos = gp.read_gtf_positions(GTF)
    assert pos["ENSG001"] == ("21", 100, 200)
    assert pos["ENSG002"] == ("X", 5, 9)          # PAR_Y copy does not overwrite
    text = gp.encode(["ENSG002", "ENSG009", "ENSG001"], pos)
    assert text.split("\n")[:3] == ["X\t5\t9", "", "21\t100\t200"]


def test_matched_percentile_is_share_beaten_within_bin():
    mean = np.array([0.0, 0.1, 0.2, 0.3, 5.0, 5.1, 5.2, 5.3, np.nan])
    idx = np.array([0.0, 0.0, 0.5, 0.9, 0.0, 0.1, 0.2, 0.3, 0.4])
    out = mp.matched_percentiles(mean, idx, n_bins=2)
    # low bin: two zeros beat nobody, 0.5 beats 2 of 4, 0.9 beats 3 of 4
    assert list(out[:4]) == [0.0, 0.0, 50.0, 75.0]
    assert list(out[4:8]) == [0.0, 25.0, 50.0, 75.0]
    assert np.isnan(out[8])                       # no mean -> no percentile


def test_idk_flr_idx_matches_browser_rule():
    out = mp.idk_flr_idx(np.array([0.4, 0.4, np.nan]), np.array([-0.8, -0.5, -0.9]))
    assert out[0] == 0.0 and out[1] == 0.4 and np.isnan(out[2])


def test_published_genepos_has_one_line_per_gene():
    if not MANIFEST.exists():
        return
    block = json.loads(MANIFEST.read_text(encoding="utf-8")).get("gene_pos")
    if not block:
        return
    lines = (DOCS / block["base_url"] / block["file"]).read_text(encoding="ascii").split("\n")
    assert lines[-1] == ""
    assert len(lines) - 1 == n_genes()


def test_published_matched_files_have_exact_width():
    if not MANIFEST.exists():
        return
    block = json.loads(MANIFEST.read_text(encoding="utf-8")).get("matched")
    if not block:
        return
    want = block["width"] * len(block["fields"]) * n_genes()
    for name in block["files"].values():
        text = (DOCS / block["base_url"] / name).read_text(encoding="ascii")
        assert len(text) == want, name
