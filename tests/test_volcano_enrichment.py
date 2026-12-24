"""Synthetic, offline checks for the combined volcano and enrichment workflow."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from scipy.stats import hypergeom

from cellmcp.tools.volcano_tools import volcano_enrichment


@pytest.fixture
def inputs(project, tmp_path):
    table = pd.DataFrame({
        "gene": [f"Gene{i}" for i in range(100)],
        "lfc": [2.0] * 8 + [-1.0] * 6 + [0.0] * 86,
        "padj": [0.01] * 14 + [1.0] * 86,
    })
    table.loc[0, "padj"] = 0
    table.loc[14] = ["Gm401", 4, 0.001]
    table.loc[15] = ["TestRik", -4, 0.001]
    table.loc[16] = ["Boundary1", -0.5, 0.01]
    table.loc[17] = ["Boundary2", 1, 0.05]
    table.loc[18] = ["Missing", 2, None]
    source = tmp_path / "de.tsv"
    table.to_csv(source, sep="\t", index=False)
    gmt = tmp_path / "local.gmt"
    with gmt.open("w") as handle:
        # Three identical hit lists, including a generic term. All must be tested.
        for name in ("Atlas", "Duplicate", "Cellular Process (GO:001)"):
            print(name, "set", *table.gene[:8].str.upper(), "Gm401", "TestRik", "absent",
                  sep="\t", file=handle)
        print("Reference", "set", *table.gene[8:18], sep="\t", file=handle)
        print("Too small", "set", *table.gene[:9], sep="\t", file=handle)
    return dict(project_id=project, source=str(source), library=str(gmt),
                test="Burn", reference="Sham")


def test_directions_background_and_display(inputs, tmp_path):
    result = volcano_enrichment(**inputs, must_label=["gEnE22"], n_label=1)
    assert result["ok"], result
    s = result["summary"]
    assert (s["n_background"], s["n_excluded"], s["n_test"], s["n_reference"]) == (99, 2, 8, 6)
    assert s["terms_tested"] == 4 and s["terms_shown"] == 2
    root = Path(s["directory"])
    labels = pd.read_csv(root / "labels.csv")
    assert set(labels.gene) == {"Gene0", "Gene8", "Gene22"}
    assert labels.iloc[0].padj == 0 and labels.iloc[0].score == 300
    full, shown = (pd.read_csv(root / f"{key}.csv") for key in ("enrichment", "shown"))
    assert len(full) == 4
    assert list(shown.direction) == ["test", "reference"]
    assert list(shown.term) == ["Atlas", "Reference"]
    assert list(shown.hits) == [8, 6] and list(shown.term_size) == [10, 10]
    assert shown.iloc[0].padj == pytest.approx(hypergeom.sf(7, 99, 10, 8), rel=1e-8, abs=0)
    assert all(Path(p).is_file() for p in s["paths"].values())
    # Reuse the saved table by artifact ID and redraw without the source or server.
    preview = volcano_enrichment(**{**inputs, "source": s["tables"]["genes"]},
                                 dry_run=True, drop_predicted=False)
    assert preview["ok"] and preview["summary"]["n_test"] == 9
    assert "paths" not in preview["summary"]
    subprocess.run([sys.executable, "-I", s["paths"]["script"]], cwd=tmp_path, check=True)
    assert next(root.glob("redraw_*/volcano_enrichment.pdf")).stat().st_size > 1000


def test_no_hits_or_labels_and_column_mapping(inputs):
    source = Path(inputs["source"])
    source.write_text("id\tdelta\tq\nAA\t0\t1\nBB\t1\t0.9\n")
    r = volcano_enrichment(**inputs, gene="id", effect="delta", padj="q", n_label=0)
    assert r["ok"], r
    s = r["summary"]
    assert s["terms_tested"] == s["terms_shown"] == s["labels"] == 0
    for key in ("enrichment", "shown", "labels"):
        assert pd.read_csv(Path(s["directory"]) / f"{key}.csv").empty


@pytest.mark.parametrize("row", ["AA\t0.2\t1.4", "AA\tinf\t0.05", "bb\t1\t0.001"])
def test_invalid_table(inputs, row):
    Path(inputs["source"]).write_text(f"gene\tlfc\tpadj\n{row}\nBB\t0\t1\n")
    result = volcano_enrichment(**inputs)
    assert not result["ok"] and result["error"]["code"] == "BAD_PARAM"


@pytest.mark.parametrize("options", [
    {"reference": "Burn"}, {"padj_threshold": 1}, {"effect_threshold": -1},
    {"n_terms": 0}, {"n_label": -1},
])
def test_invalid_settings(inputs, options):
    result = volcano_enrichment(**{**inputs, **options}, dry_run=True)
    assert not result["ok"] and result["error"]["code"] == "BAD_PARAM"


def test_tied_genes_and_empty_panel_fit_the_export(inputs, monkeypatch):
    """Tied P values and no term hits still need visible, distinct labels."""
    from itertools import combinations

    import matplotlib.pyplot as plt

    from cellmcp.style.rcparams import style
    from cellmcp.tools import volcano_tools

    def check_layout(ctx, kind, render, tables, settings, caption):
        with style("publication"):
            fig = render(tables, settings)
            try:
                fig.canvas.draw()
                markers = [text for axis in fig.axes for text in axis.texts]
                for text in markers:
                    box = text.get_window_extent()
                    assert 0 <= box.x0 < box.x1 <= fig.bbox.width
                    assert 0 <= box.y0 < box.y1 <= fig.bbox.height
                labels = [text.get_bbox_patch().get_window_extent()
                          for text in fig.axes[0].texts if text.get_bbox_patch()]
                assert len(labels) == 4
                assert all(not a.overlaps(b) for a, b in combinations(labels, 2))
            finally:
                plt.close(fig)

    monkeypatch.setattr(volcano_tools, "save_panel", check_layout)
    Path(inputs["library"]).write_text("Unmatched\tx\tunknown\n")
    inputs.update(reference="Long reference group", test="Long treatment group")
    result = volcano_enrichment(**inputs, n_label=2)
    assert result["ok"], result


@pytest.mark.parametrize("field,value", [("padj", "0.05"), ("effect", "1.5")])
def test_cutoff_in_column_field_has_actionable_retry(inputs, field, value):
    wrong = volcano_enrichment(**inputs, **{field: value})
    assert wrong["error"]["code"] == "BAD_PARAM" and not wrong["artifacts"]
    assert f"{field}_threshold" in wrong["error"]["remedy"]
    assert f"Omit {field}" in wrong["error"]["remedy"]
    retry = volcano_enrichment(**inputs, **{f"{field}_threshold": float(value)}, dry_run=True)
    assert retry["ok"] and retry["summary"]["n_test"] == 8


def test_numeric_header_is_still_a_valid_column(inputs):
    path = Path(inputs["source"])
    path.write_text("gene\tlfc\t0.05\nAA\t0\t1\nBB\t1\t0.01\n")
    result = volcano_enrichment(**inputs, padj="0.05", dry_run=True)
    assert result["ok"] and result["summary"]["n_test"] == 1
