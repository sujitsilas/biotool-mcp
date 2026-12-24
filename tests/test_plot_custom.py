"""`cell.plot.custom` — agent-written matplotlib against the house style.

This exists because the typed plot tools cannot set an axis label, a title, an
order, a figure size or a per-figure palette, and adding a parameter for every
such need is a losing game. The trade is that the model writes the code, so the
guardrails here are: it is gated, it cannot touch the data, it starts with the
style layer already bound, and unlike every typed plot tool it records code that
actually regenerates the figure.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from cellmcp import registry
from cellmcp.config import CONFIG
from cellmcp.tools import plot_tools


def _mint(project):
    n, g = 60, 8
    x = np.random.default_rng(0).poisson(1.0, (n, g)).astype("float32")
    a = ad.AnnData(
        X=x,
        obs=pd.DataFrame({"grp": pd.Categorical(["A", "B"] * (n // 2))},
                         index=[f"c{i}" for i in range(n)]),
        var=pd.DataFrame(index=[f"g{i}" for i in range(g)]))
    a.layers["counts"] = x.copy()
    a.obsm["X_umap"] = np.random.default_rng(1).normal(size=(n, 2))
    return registry.mint(project, a, parent_id=None, op="test", params={})


@pytest.fixture()
def enabled(monkeypatch):
    monkeypatch.setattr(CONFIG, "allow_plot_code", True)


class TestGating:
    def test_disabled_by_default(self, project, monkeypatch):
        monkeypatch.setattr(CONFIG, "allow_plot_code", False)
        out = plot_tools.custom(code="pass", project_id=project)
        assert out["ok"] is False
        assert out["error"]["code"] == "BAD_PARAM"
        # The remedy must distinguish this gate from the arbitrary-exec one, or
        # a reader concludes they have to enable raw exec to draw a figure.
        assert "allow-plot-code" in out["error"]["remedy"]
        assert "cannot write" in out["error"]["remedy"] or "not permit" in out["error"]["remedy"]

    def test_is_not_marked_destructive(self):
        from cellmcp.tools._base import REGISTRY

        # Drawing a figure is not the same risk as rewriting an experiment.
        assert REGISTRY["cell.plot.custom"].destructive is False

    def test_takes_no_confirm_argument(self):
        import inspect

        params = inspect.signature(plot_tools.custom).parameters
        assert "confirm" not in params, "a figure per confirm is friction, not safety"

    def test_dry_run_reports_without_executing(self, project, monkeypatch):
        monkeypatch.setattr(CONFIG, "allow_plot_code", False)
        out = plot_tools.custom(code="1/0", dry_run=True, project_id=project)
        assert out["ok"] is True
        assert out["summary"]["enabled"] is False


class TestDrawing:
    def test_writes_and_registers_a_figure(self, project, enabled):
        ds = _mint(project)
        code = ("with style('standard'):\n"
                "    fig, ax = plt.subplots()\n"
                "    ax.scatter(adata.obsm['X_umap'][:,0], adata.obsm['X_umap'][:,1], s=3)\n"
                "    panels.style_umap_axis(ax, title='t')\n"
                "    savefig(fig, FIGDIR / 'unit_fig')\n"
                "    plt.close(fig)\n")
        out = plot_tools.custom(code=code, dataset_id=ds, caption="a caption",
                                group="unit", project_id=project)
        assert out["ok"], out.get("error")
        assert out["summary"]["exit_code"] == 0, out["summary"].get("stdout_tail")
        names = out["summary"]["figures"]
        assert "unit_fig.pdf" in names and "unit_fig.png" in names, names
        assert [a for a in out["artifacts"] if a["kind"] == "figure"]

    def test_records_code_that_regenerates_the_figure(self, project, enabled):
        # The typed plot tools record either nothing or a sketch that would not
        # reproduce the figure. This path records the real thing.
        ds = _mint(project)
        code = ("with style('standard'):\n"
                "    fig, ax = plt.subplots()\n"
                "    savefig(fig, FIGDIR / 'x')\n    plt.close(fig)\n")
        out = plot_tools.custom(code=code, dataset_id=ds, group="unit", project_id=project)
        assert out["code"] == code
        assert out["ok"]

    def test_binds_the_objects_palette(self, project, enabled):
        ds = _mint(project)
        a = registry.load(project, ds)
        from cellmcp.style import palettes as PAL

        PAL.apply_to_adata(a, "grp", {"A": "#111111", "B": "#222222"})
        ds2 = registry.mint(project, a, parent_id=ds, op="pal", params={})
        code = ("assert PALETTE.get('A') == '#111111', PALETTE\n"
                "with style('standard'):\n"
                "    fig, ax = plt.subplots(); savefig(fig, FIGDIR / 'p'); plt.close(fig)\n")
        out = plot_tools.custom(code=code, dataset_id=ds2, group="unit", project_id=project)
        assert out["summary"]["exit_code"] == 0, out["summary"].get("stdout_tail")

    def test_a_failing_script_does_not_fail_the_server(self, project, enabled):
        out = plot_tools.custom(code="raise RuntimeError('boom')", group="unit",
                                project_id=project)
        # ok=True: the tool did its job, the code did not. The distinction keeps
        # the session alive and puts the traceback where it can be read.
        assert out["ok"] is True
        assert out["summary"]["exit_code"] != 0
        assert any("exit code" in w for w in out["warnings"])

    def test_silence_about_a_figure_that_was_never_written(self, project, enabled):
        out = plot_tools.custom(code="x = 1 + 1", group="unit", project_id=project)
        assert out["summary"]["n_figures"] == 0
        assert any("wrote no figure" in w for w in out["warnings"]), \
            "a run that draws nothing must say so, not look like success"


class TestNotebookProvenance:
    """Custom figures must survive into the exported notebook, which needs
    OUTDIR and the style layer bound in the params cell."""

    def test_params_cell_binds_what_custom_code_uses(self, project):
        from cellmcp.tools.export_tools import _params_cell

        cell = _params_cell(project)
        for name in ("OUTDIR", "FIGDIR", "savefig", "style", "PAL"):
            assert name in cell, f"{name} missing from the notebook params cell"
