"""
TACTICS Manuscript — Reagent Score Landscape Plots (ROCS)

Per-reagent "Riley-style" posterior-separation scatter for the 20 ROCS
similarity libraries — the ligand-based analogue of the docking
reagent-posterior-separation figure (`tutorials/manuscript_sar_plots.py` in the
TACTICS engine repo). Riley (2024) showed that for ROCS, reagents that produce
top compounds tend to have a high mean ROCS score and low variance ("stand out
from the crowd"); this notebook makes that visible per component.

Note: the ROCS score is a 3D shape + electrostatic/color (pharmacophore) overlay
score (TanimotoCombo), not a 2D structural similarity.

For each reagent the (mean ROCS score, std ROCS score) posterior is pooled over
all (product × query) scores across every product containing the reagent and
every one of the 109 query molecules. Points are z-scored within each component
and coloured by the reagent's mean top-N hit frequency across the queries.

Scope note: this is the *descriptive* per-reagent posterior-separation scatter.
The docking-specific three-mechanism reagent classifier
(coverage / allocation / imbalance) is intentionally NOT ported here — it is fit
to the 8 docking libraries and does not generalize to ROCS (see the TACTICS
research log dead-end on hidden-hub SAR classifiers for ROCS).

Reads only `data/scores/{lib}.parquet` (no benchmark outputs needed).

Run as app: marimo run code/manuscript_sar_plots_ROCS.py
Edit mode:  marimo edit code/manuscript_sar_plots_ROCS.py
"""

import marimo

__generated_with = "0.21.1"
app = marimo.App(
    width="full",
    app_title="TACTICS Manuscript — ROCS Reagent Score Landscape",
)


@app.cell
def _():
    """Imports."""
    import io
    import marimo as mo
    import sys
    from pathlib import Path

    import matplotlib.pyplot as plt
    # Force a light theme so figures render correctly in marimo regardless of the
    # editor's dark/light mode (white background; black axes, ticks, labels, titles).
    plt.rcParams.update({
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "savefig.transparent": False,
        "text.color": "black", "axes.labelcolor": "black", "axes.edgecolor": "black",
        "axes.titlecolor": "black", "xtick.color": "black", "ytick.color": "black",
    })
    import numpy as np
    import polars as pl

    def fig_to_pdf_bytes(fig):
        """Convert a matplotlib figure to PDF bytes in memory.

        Includes any per-axes legends as bbox_extra_artists so legends placed
        OUTSIDE the axes are not clipped by the tight bbox.
        """
        from matplotlib.legend import Legend as _Legend

        buf = io.BytesIO()
        _extra = []
        for _ax in fig.axes:
            _extra.extend(_c for _c in _ax.get_children() if isinstance(_c, _Legend))
        _extra.extend(_lg for _lg in fig.legends if isinstance(_lg, _Legend))
        fig.savefig(buf, format="pdf", bbox_inches="tight", dpi=300,
                    bbox_extra_artists=_extra or None)
        return buf.getvalue()

    try:
        project_root = Path(__file__).parent.parent.resolve()
    except NameError:
        project_root = Path.cwd()

    sys.path.insert(0, str(project_root))
    sys.path.insert(0, str(project_root / "src"))
    return fig_to_pdf_bytes, mo, np, pl, plt, project_root


@app.cell
def _(mo):
    """ROCS Reagent Score Landscape section header + per-library dropdown + top-N slider."""
    _rocs_libs = [
        "rxn101", "rxn102a", "rxn108b", "rxn111b", "rxn114b",
        "rxn203", "rxn205", "rxn206", "rxn207", "rxn208",
        "amide-suzuki", "betti", "dobener", "groebke-blackburn-bienayme",
        "mannich", "niementowski", "orru", "passerini", "petasis", "poparov",
    ]
    library_selector = mo.ui.dropdown(
        options=_rocs_libs,
        value="rxn108b",
        label="ROCS Library",
    )
    topn_slider = mo.ui.slider(
        start=25, stop=2500, step=25, value=100, label="Top-N"
    )
    mo.vstack([
        mo.md(r"""
        # Reagent Score Landscape — ROCS Libraries (Mean Across All Queries)

        For ROCS-similarity libraries, each library has 109 query molecules. The reagent
        posterior used here is the per-reagent (mean ROCS score, std ROCS score)
        computed by **pooling all (product × query) ROCS scores** across every
        product containing the reagent and every query. The ROCS score is a 3D
        shape + electrostatic/color (pharmacophore) overlay score, not a 2D similarity.

        Reagents are coloured by **total hit count in top-N across all queries** (sum
        over the 109 queries of how many times the reagent appears in that query's
        top-N ground truth), averaged per query. The hit-count coloring serves as a
        complementary check: if the reagents flagged as mean-separable by the mean
        reagent-score landscape are also consistently hit across queries, the
        library-level aggregation is
        a representative summary of the actual enriched building blocks. Slide Top-N to
        watch the hit reagents erode toward the population mean as the first
        reagent-score series is exhausted and second-tier reagents are needed.
        """),
        mo.hstack([library_selector, topn_slider], gap=2),
    ])
    return library_selector, topn_slider


@app.cell
def _(
    fig_to_pdf_bytes,
    library_selector,
    mo,
    np,
    pl,
    plt,
    project_root,
    topn_slider,
):
    """Mean reagent score landscape for the selected ROCS library.

    Per reagent at each component: pool all (product × query) ROCS scores
    across all products containing that reagent and across all 109 queries.
    Mean and std define the Riley-style (z(mean), z(std)) point. Colour = mean
    across queries of per-query top-N hit count.
    """
    from matplotlib.colors import Normalize as _Normalize
    from matplotlib import cm as _cm

    _ROCS_NCOMP = {
        "rxn101": 2, "rxn102a": 2, "rxn108b": 2, "rxn111b": 2, "rxn114b": 2,
        "rxn203": 2, "rxn205": 2, "rxn206": 2, "rxn207": 2, "rxn208": 2,
        "amide-suzuki": 3, "betti": 3, "dobener": 3,
        "groebke-blackburn-bienayme": 3, "mannich": 3, "niementowski": 3,
        "orru": 3, "passerini": 3, "petasis": 3, "poparov": 3,
    }

    _SCORES_DIR = project_root / "data" / "scores"
    _lib_id = library_selector.value
    _TOP_N = topn_slider.value
    _n_comp = _ROCS_NCOMP[_lib_id]
    _comp_names = [f"Component {i + 1}" for i in range(_n_comp)]

    _df = pl.read_parquet(_SCORES_DIR / f"{_lib_id}.parquet")
    _name_col = "Product_Code" if "Product_Code" in _df.columns else "Name"
    _query_cols = sorted(c for c in _df.columns if c.startswith("query_"))

    _codes = _df[_name_col].to_list()
    _parsed = []
    for _c in _codes:
        _pts = _c.split("_")
        _parsed.append(tuple(_pts) if len(_pts) == _n_comp else None)

    # Map reagent → list of product row indices, per component
    _reagent_to_idx = [{} for _ in range(_n_comp)]
    for _i, _p in enumerate(_parsed):
        if _p is None:
            continue
        for _ci in range(_n_comp):
            _reagent_to_idx[_ci].setdefault(_p[_ci], []).append(_i)

    # Materialize a (n_products × n_queries) score matrix
    _qarrs = [_df[_q].to_numpy() for _q in _query_cols]
    _qstack = np.column_stack(_qarrs)  # shape (n_products, n_queries)

    # Per-query top-N hit counts per reagent per component
    _hit_per_comp = [{} for _ in range(_n_comp)]
    for _qi in range(len(_query_cols)):
        _scores = _qstack[:, _qi]
        _valid = ~np.isnan(_scores)
        _valid_idx = np.where(_valid)[0]
        # Descending sort for similarity (higher is better)
        _sorted_idx = _valid_idx[np.argsort(-_scores[_valid_idx])][:_TOP_N]
        for _idx in _sorted_idx:
            _p = _parsed[_idx]
            if _p is None:
                continue
            for _ci in range(_n_comp):
                _hit_per_comp[_ci][_p[_ci]] = _hit_per_comp[_ci].get(_p[_ci], 0) + 1

    _cmap = _cm.YlOrRd
    _global_max_count = 0
    _plot_data = []

    for _ci in range(_n_comp):
        _unique = sorted(_reagent_to_idx[_ci].keys())
        _means = np.empty(len(_unique))
        _stds = np.empty(len(_unique))
        for _ri, _r in enumerate(_unique):
            _idx = _reagent_to_idx[_ci][_r]
            _block = _qstack[_idx, :]
            _flat = _block[~np.isnan(_block)]
            if len(_flat) == 0:
                _means[_ri] = np.nan
                _stds[_ri] = np.nan
            else:
                _means[_ri] = float(np.mean(_flat))
                _stds[_ri] = float(np.std(_flat))
        # Mean hits per query (sum across queries / n_queries). Aligns the
        # coloring convention with the diversity-vs-recovery analysis, which
        # also uses per-query means.
        _counts = np.array(
            [_hit_per_comp[_ci].get(r, 0) for r in _unique], dtype=float
        ) / max(len(_query_cols), 1)

        _hc = _counts[_counts > 0]
        if len(_hc) > 0:
            _global_max_count = max(_global_max_count, float(_hc.max()))

        _vmask = ~np.isnan(_means) & ~np.isnan(_stds)
        if _vmask.sum() > 0:
            _sig = float(np.var(_means[_vmask]))
            _noise = float(np.mean(_stds[_vmask] ** 2))
            _gmic = 0.5 * np.log(1 + _sig / _noise) if _noise > 0 else 0.0
        else:
            _gmic = 0.0
        _plot_data.append((_ci, _means, _stds, _counts, _unique, _gmic))

    _gs = plt.GridSpec(1, _n_comp + 1, width_ratios=[1] * _n_comp + [0.05], wspace=0.35)
    _fig = plt.figure(figsize=(7 * _n_comp, 6), facecolor="white")
    _axes = [_fig.add_subplot(_gs[0, c]) for c in range(_n_comp)]
    _norm = _Normalize(vmin=0.0, vmax=max(_global_max_count, 0.1))

    for _ci, _means, _stds, _counts, _unique, _gmic in _plot_data:
        _ax = _axes[_ci]
        _ax.set_facecolor("white")

        _vmask = ~np.isnan(_means) & ~np.isnan(_stds)
        _vmeans = _means[_vmask]
        _vstds = _stds[_vmask]
        _vcounts = _counts[_vmask]

        _m_mu, _m_sig = float(np.mean(_vmeans)), float(np.std(_vmeans))
        _s_mu, _s_sig = float(np.mean(_vstds)), float(np.std(_vstds))
        _zm = (_vmeans - _m_mu) / _m_sig if _m_sig > 0 else _vmeans * 0
        _zs = (_vstds - _s_mu) / _s_sig if _s_sig > 0 else _vstds * 0

        _zero = _vcounts == 0
        _ax.scatter(_zm[_zero], _zs[_zero], c="#CCCCCC", s=40, alpha=0.6,
                    edgecolors="none", zorder=2)
        _hit = _vcounts > 0
        if _hit.any():
            _ax.scatter(_zm[_hit], _zs[_hit], c=_vcounts[_hit], cmap=_cmap,
                        norm=_norm, s=60, alpha=0.9, edgecolors="black",
                        linewidths=0.5, zorder=3)

        _ax.set_xlabel("Reagent Mean ROCS Score (z)", fontsize=14, color="black")
        if _ci == 0:
            _ax.set_ylabel("Reagent ROCS-Score SD (z)", fontsize=14, color="black")
        _n_hit = int(_hit.sum())
        _ax.set_title(
            f"{_comp_names[_ci]} ({_n_hit}/{int(_vmask.sum())}) — GMIC {_gmic:.3f}",
            fontsize=13, fontweight="bold", color="black",
        )
        _ax.tick_params(colors="black", labelsize=12)
        _ax.grid(alpha=0.3, color="grey", zorder=1)
        for _sp in _ax.spines.values():
            _sp.set_color("black")

    _cbar_ax = _fig.add_subplot(_gs[0, _n_comp])
    _cbar = _fig.colorbar(_cm.ScalarMappable(norm=_norm, cmap=_cmap), cax=_cbar_ax)
    _cbar.set_label(
        f"Mean hits per query in top-{_TOP_N} (averaged across 109 queries)",
        fontsize=13, color="black",
    )
    _cbar.ax.tick_params(colors="black", labelsize=12)

    _fig.suptitle(
        f"{_lib_id} — Mean Reagent Score Landscape Across Queries vs Top-{_TOP_N} Hit Frequency (ROCS)",
        fontsize=16, fontweight="bold", color="black", y=1.02,
    )
    _fig.tight_layout()

    mo.vstack([
        plt.gcf(),
        mo.download(
            data=fig_to_pdf_bytes(_fig),
            filename=f"reagent_posterior_separation_rocs_{_lib_id}_top{_TOP_N}.pdf",
            mimetype="application/pdf",
            label="Download as PDF",
        ),
    ])
    return


@app.cell
def _(mo):
    """Mechanism section header."""
    mo.md(r"""
    # Mechanism — Why Legacy RWS Degrades with Top-N (2-Component)

    Single-query dissection (**rxn108b / query_005**) of *why* Legacy Enhanced-RWS
    loses ground to TACTICS as the recovery window widens. The story is explicitly
    **two-component-specific**: the reagent-level budget-targeting mechanism shown
    here explains the 2-component advantage but is **not** what drives the
    3-component gains (Panel E quantifies that scope).

    - **A** reagent score landscape coloured by hit frequency, top-100 vs top-250.
    - **B** per-reagent sampling/budget differential (TACTICS vs Legacy RWS), 2×2 component × top-N.
    - **C** BitBIRCH structural-series map of the top-250 hits; TT-TS-only recoveries ringed.
    - **D** productive-budget precision across 109 queries × 20 replicates.
    - **E** 3-component generalisation: recovery gains hold, reagent precision does not.
    - **F** reagent enrichment vs sampling budget: TACTICS over-invests in enriched reagents.
    - **G** budget allocation by reagent enrichment (all 10 libraries): explore/exploit balance (RWS / Greedy / TACTICS).

    Search-log-derived tables are precomputed by `code/compute_mechanism.py`
    (the 30 GB raw search logs live on Zenodo, not in this repo).
    """)
    return


@app.cell
def _(mo, pl, project_root):
    """Mechanism selectors — library dropdown.

    Showcase queries (5 per library, chosen where TACTICS most beats Legacy RWS at
    top-250 with Legacy RWS degrading) are precomputed in
    data/mechanism/showcase_queries.parquet by code/compute_mechanism.py.
    """
    showcase_q = pl.read_parquet(project_root / "data" / "mechanism" / "showcase_queries.parquet")
    mech_lib_sel = mo.ui.dropdown(
        options=showcase_q["library"].unique(maintain_order=True).to_list(),
        value="rxn108b", label="Mechanism — library")
    mech_lib_sel
    return mech_lib_sel, showcase_q


@app.cell
def _(mech_lib_sel, mo, pl, showcase_q):
    """Showcase-query dropdown for the selected library (label shows the top-250 gain)."""
    _opts = showcase_q.filter(pl.col("library") == mech_lib_sel.value).sort("gain250", descending=True)
    _labels = {f'{_r["query"]}  (+{_r["gain250"]:.0f} pp @top-250)': _r["query"]
               for _r in _opts.iter_rows(named=True)}
    mech_query_sel = mo.ui.dropdown(
        options=_labels, value=(next(iter(_labels)) if _labels else None),
        label="Showcase query")
    mech_query_sel
    return (mech_query_sel,)


@app.cell
def _(mech_lib_sel, mech_query_sel, pl, project_root, showcase_q):
    """Resolve current (library, query, n_comp) + load its reagent table if precomputed."""
    MECH_LIB = mech_lib_sel.value
    MECH_QUERY = mech_query_sel.value
    MECH_NCOMP = int(showcase_q.filter(pl.col("library") == MECH_LIB)["n_comp"][0])
    _p = project_root / "data" / "mechanism" / f"reagent_table_{MECH_LIB}_{MECH_QUERY}.parquet"
    mech_tbl = pl.read_parquet(_p) if (MECH_QUERY and _p.exists()) else None
    return MECH_LIB, MECH_NCOMP, MECH_QUERY, mech_tbl


@app.cell
def _(
    MECH_LIB,
    MECH_NCOMP,
    MECH_QUERY,
    fig_to_pdf_bytes,
    mo,
    np,
    pl,
    plt,
    project_root,
):
    """Panel A — single-query reagent score landscape vs top-N hit frequency.

    Each point is one reagent: x = z(mean ROCS score of its products vs the query),
    y = z(std), colour = number of its products in the query's top-N. Top row
    top-100, bottom row top-250. The hit-bearing (coloured) reagents drift from
    high-x (separable) toward x=0 (mean-uninformative) as the window widens — the
    wide-top-N hits live in reagents exploitation cannot reach.
    """
    from matplotlib.colors import Normalize as _Norm
    from matplotlib import cm as _cm

    _df = pl.read_parquet(project_root / "data" / "scores" / f"{MECH_LIB}.parquet")
    _names = _df["Name"].to_list()
    _q = _df[MECH_QUERY].to_numpy()
    _parsed = [tuple(c.split("_")) for c in _names]
    _r2i = [{} for _ in range(MECH_NCOMP)]
    for _i, _p in enumerate(_parsed):
        for _ci in range(MECH_NCOMP):
            _r2i[_ci].setdefault(_p[_ci], []).append(_i)
    _order = np.argsort(-np.where(np.isnan(_q), -np.inf, _q))
    _topn = [100, 250]
    _tsets = {tn: set(_order[:tn].tolist()) for tn in _topn}

    _fig, _axes = plt.subplots(len(_topn), MECH_NCOMP, figsize=(7 * MECH_NCOMP, 6 * len(_topn)),
                               facecolor="white", squeeze=False)
    for _ri, _tn in enumerate(_topn):
        _ts = _tsets[_tn]
        for _ci in range(MECH_NCOMP):
            _ax = _axes[_ri][_ci]; _ax.set_facecolor("white")
            _uniq = sorted(_r2i[_ci])
            _m = np.empty(len(_uniq)); _s = np.empty(len(_uniq)); _h = np.empty(len(_uniq))
            for _k, _r in enumerate(_uniq):
                _idx = _r2i[_ci][_r]; _v = _q[_idx]; _v = _v[~np.isnan(_v)]
                _m[_k] = _v.mean() if len(_v) else np.nan
                _s[_k] = _v.std() if len(_v) else np.nan
                _h[_k] = sum(1 for _j in _idx if _j in _ts)
            _vm = ~np.isnan(_m) & ~np.isnan(_s)
            _zm = np.full(len(_uniq), np.nan); _zs = np.full(len(_uniq), np.nan)
            _zm[_vm] = (_m[_vm] - _m[_vm].mean()) / _m[_vm].std()
            _zs[_vm] = (_s[_vm] - _s[_vm].mean()) / _s[_vm].std()
            _hit = _vm & (_h > 0); _zero = _vm & (_h == 0)
            _ax.scatter(_zm[_zero], _zs[_zero], c="#CCCCCC", s=34, alpha=0.55, edgecolors="none", zorder=2)
            if _hit.any():
                _sc = _ax.scatter(_zm[_hit], _zs[_hit], c=_h[_hit], cmap=_cm.YlOrRd,
                                  norm=_Norm(0, max(float(_h[_hit].max()), 1)), s=72, alpha=0.95,
                                  edgecolors="black", linewidths=0.5, zorder=3)
                _fig.colorbar(_sc, ax=_ax, label=f"# products in query top-{_tn}")
            _ax.axvline(0, color="grey", ls="--", lw=1)
            _ax.set_xlabel("Reagent Mean ROCS Score (z)", fontsize=12)
            _ax.set_ylabel("Reagent ROCS-Score SD (z)", fontsize=12)
            _ax.set_title(f"Component {_ci + 1} — top-{_tn} ({int(_hit.sum())} hit reagents)",
                          fontsize=12, fontweight="bold")
            _ax.grid(alpha=0.3, color="grey", zorder=1)
    _fig.suptitle(f"Panel A — {MECH_LIB} / {MECH_QUERY}: reagent score landscape vs top-N hit frequency",
                  fontsize=14, fontweight="bold", y=1.0)
    _fig.tight_layout()
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig),
        filename=f"mechanism_panelA_landscape_{MECH_LIB}_{MECH_QUERY}.pdf",
        mimetype="application/pdf", label="Download Panel A as PDF")])
    return


@app.cell
def _(
    MECH_LIB,
    MECH_NCOMP,
    MECH_QUERY,
    fig_to_pdf_bytes,
    mech_tbl,
    mo,
    np,
    pl,
    plt,
):
    """Panel B — per-reagent SAMPLING / BUDGET differential (TACTICS vs Legacy RWS),
    laid out 2×2 to mirror Panel A: rows = top-100 (upper) / top-250 (lower), columns
    = component (1 | 2). Colour = log2( TACTICS budget / Legacy RWS budget ) per
    reagent = log2((ev_TTTS + 1) / (ev_RWS + 1)), where ev_* is the mean search-phase
    evaluations a method spends on the reagent over the 20 replicates. Diverging
    scale: orange = TACTICS spends more budget on the reagent, purple = Legacy RWS
    spends more, white = equal. This shows HOW each algorithm allocates its fixed
    evaluation budget across reagents: on Component 2 (the enriched component — more
    products per reagent) TACTICS concentrates budget on the enriched reagents
    (orange), while Legacy RWS spreads more evenly / explores Component 1. (The raw
    difference ev_TTTS − ev_RWS is dominated by a few very-enriched reagents, so the
    log-ratio is plotted; the enrichment→budget relationship is quantified in Panel
    F.) Circles = core reagents (hit at top-100); triangles = marginal reagents (added
    at top-250); grey = no product in the top-N. Same (z ROCS-score) axes as Panel A.
    """
    mo.stop(mech_tbl is None,
            mo.md(f"⚠️ reagent table for {MECH_LIB}/{MECH_QUERY} not precomputed — "
                  f"run `code/compute_mechanism.py`."))
    from matplotlib.lines import Line2D as _L2
    _topn = [100, 250]
    # per-reagent sampling/budget differential: log2 ratio of mean evals each method
    # spends on the reagent (+1 pseudocount). >0 = TACTICS samples more than RWS.
    _evR = mech_tbl["ev_RWS"].fill_null(0).to_numpy().astype(float)
    _evT = mech_tbl["ev_TTTS"].fill_null(0).to_numpy().astype(float)
    _lr = np.log2((_evT + 1.0) / (_evR + 1.0))
    _mt = mech_tbl.with_columns(pl.Series("budlr", _lr))
    _hit_all = _mt["is_hit250"].to_numpy()
    _V = max(float(np.nanpercentile(np.abs(_lr[_hit_all]), 95)), 0.5)  # symmetric scale
    # data-driven shared axis limits (some hit reagents sit at z-SD ≈ +8.8).
    _allzm = _mt["zmean"].to_numpy(); _allzs = _mt["zstd"].to_numpy()
    _xlo, _xhi = float(np.nanmin(_allzm)), float(np.nanmax(_allzm))
    _ylo, _yhi = float(np.nanmin(_allzs)), float(np.nanmax(_allzs))
    _xpad = 0.05 * (_xhi - _xlo); _ypad = 0.05 * (_yhi - _ylo)
    _fig, _axes = plt.subplots(len(_topn), MECH_NCOMP,
                               figsize=(6.6 * MECH_NCOMP, 5.4 * len(_topn)),
                               facecolor="white", squeeze=False, constrained_layout=True)
    _sc = None
    for _ti, _n in enumerate(_topn):
        for _ci in range(MECH_NCOMP):
            _ax = _axes[_ti][_ci]; _ax.set_facecolor("white")
            _t = _mt.filter(pl.col("comp") == _ci)
            _zm = _t["zmean"].to_numpy(); _zs = _t["zstd"].to_numpy(); _v = _t["budlr"].to_numpy()
            _hit = ~np.isnan(_t[f"rateR_{_n}"].to_numpy().astype(float))
            _marg = _t["is_marginal"].to_numpy()
            _ax.scatter(_zm[~_hit], _zs[~_hit], c="#E8E8E8", s=16, edgecolors="none", zorder=1)
            _core = _hit & ~_marg; _mg = _hit & _marg
            if _core.any():
                _sc = _ax.scatter(_zm[_core], _zs[_core], c=_v[_core], cmap="PuOr_r", vmin=-_V, vmax=_V,
                                  marker="o", s=80, edgecolors="black", linewidths=0.4, zorder=3)
            if _mg.any():
                _sc = _ax.scatter(_zm[_mg], _zs[_mg], c=_v[_mg], cmap="PuOr_r", vmin=-_V, vmax=_V,
                                  marker="^", s=140, edgecolors="black", linewidths=0.8, zorder=4)
            _ax.axvline(0, color="grey", ls="--", lw=1)
            _ax.set_xlim(_xlo - _xpad, _xhi + _xpad); _ax.set_ylim(_ylo - _ypad, _yhi + _ypad)
            _ax.set_title(f"Component {_ci + 1} · top-{_n} ({int(_hit.sum())} hit reagents)",
                          fontweight="bold", fontsize=11)
            _ax.set_xlabel("Reagent Mean ROCS Score (z)", fontsize=11)
            _ax.set_ylabel("Reagent ROCS-Score SD (z)", fontsize=11)
            _ax.grid(alpha=0.3, color="grey", zorder=1)
    if _sc is not None:
        _cb = _fig.colorbar(_sc, ax=_axes.ravel().tolist(), fraction=0.046, pad=0.02)
        _cb.set_label("log2( TACTICS budget / Legacy RWS budget )  per reagent", fontsize=10)
        _cb.ax.text(1.0, 1.015, "TACTICS samples more", transform=_cb.ax.transAxes, ha="right", va="bottom", fontsize=8)
        _cb.ax.text(1.0, -0.015, "Legacy RWS samples more", transform=_cb.ax.transAxes, ha="right", va="top", fontsize=8)
    _axes[1][0].legend(handles=[
        _L2([], [], marker='o', color='w', markerfacecolor='grey', markersize=9, markeredgecolor='k', label='core (hit at top-100)'),
        _L2([], [], marker='^', color='w', markerfacecolor='grey', markersize=12, markeredgecolor='k', label='marginal (added at top-250)')],
        loc="lower right", fontsize=8)
    _fig.suptitle(f"Panel B — {MECH_LIB} / {MECH_QUERY}: per-reagent sampling/budget differential "
                  f"(orange = TACTICS samples it more than Legacy RWS)",
                  fontweight="bold", fontsize=12)
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="mechanism_panelB_recovery.pdf",
        mimetype="application/pdf", label="Download Panel B as PDF")])
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    "\"\"Panel C — BitBIRCH structural-series map + per-product recovery contrast.

    Products are enumerated from their reagents (data/reactions.csv SMARTS),
    fingerprinted (ECFP4), Tanimoto-clustered with BitBIRCH (bblean), and laid out
    by MDS on Tanimoto distance. Two rows (top-100, top-250) × two columns:
      • left  — colour = structural series (6 largest named; grey = singleton/rare);
      • right — colour = per-product recovery contrast pΔ = p(TT-TS) − p(Legacy RWS)
                on the same viridis scale as Panel B (bright = TACTICS recovers it
                where Legacy RWS does not).
    Circle = top-100, triangle = marginal (added 101-250); products recovered by
    TT-TS but not Legacy RWS (pT ≥ 0.5, pR < 0.5) are ringed in bright cyan. Reading
    the two columns together shows whether TACTICS's extra recoveries land in many
    different structural series (diverse hits) — the diversity behind its higher
    recovery rate. Per-product recovery is precomputed by code/compute_mechanism.py;
    if absent, the panel falls back to the series map alone.
    "\"\"
    import csv as _csv
    try:
        from rdkit import Chem as _Chem
        from rdkit.Chem import AllChem as _AllChem, DataStructs as _DS
        from rdkit import RDLogger as _RDL
        from sklearn.manifold import MDS as _MDS
        from bblean import BitBirch as _BitBirch, fps_from_smiles as _fps_from_smiles
        _RDL.DisableLog('rdApp.*')
    except Exception as _e:
        mo.stop(True, mo.md(f"⚠️ Panel C needs rdkit + scikit-learn + bblean. Import failed: `{_e}`"))
    import matplotlib.cm as _cm
    from matplotlib.lines import Line2D as _L2

    def _load_smi(_p):
        _m = {}
        for _line in open(_p):
            _x = _line.split()
            if len(_x) >= 2:
                _m[_x[1]] = _x[0]
        return _m
    _r0 = _load_smi(project_root / f"data/reagents/{MECH_LIB}/{MECH_LIB}_reagent_0.smi")
    _r1 = _load_smi(project_root / f"data/reagents/{MECH_LIB}/{MECH_LIB}_reagent_1.smi")
    _smarts = [row["SMARTS"] for row in _csv.DictReader(open(project_root / "data/reactions.csv"))
               if list(row.values())[0].strip() == MECH_LIB][0]
    _rxn = _AllChem.ReactionFromSmarts(_smarts)
    _df = pl.read_parquet(project_root / f"data/scores/{MECH_LIB}.parquet")
    _names = _df["Name"].to_list(); _q = _df[MECH_QUERY].to_numpy()
    _top = [_names[i] for i in np.argsort(-np.where(np.isnan(_q), -np.inf, _q))[:250]]

    def _enum(_nm):
        _a, _b = _nm.split("_")
        if _a not in _r0 or _b not in _r1:
            return None
        _m0 = _Chem.MolFromSmiles(_r0[_a]); _m1 = _Chem.MolFromSmiles(_r1[_b])
        if not _m0 or not _m1:
            return None
        try:
            for _ps in _rxn.RunReactants((_m0, _m1)):
                _p = _ps[0]; _Chem.SanitizeMol(_p); return _Chem.MolToSmiles(_p)
        except Exception:
            return None
        return None
    _smis = []; _keep = []
    for _nm in _top:
        _s = _enum(_nm)
        if _s:
            _smis.append(_s); _keep.append(_nm)
    _is_core = np.array([i < 100 for i in range(len(_keep))])
    _fps = _fps_from_smiles(_smis, kind='ecfp4', n_features=2048)
    _brc = _BitBirch(threshold=0.55, branching_factor=50, merge_criterion='diameter')
    _brc.fit(_fps)
    _clusters = _brc.get_cluster_mol_ids()
    _csize = {ci: len(m) for ci, m in enumerate(_clusters)}
    _lab = np.full(len(_smis), -1)
    for _ci, _mem in enumerate(_clusters):
        for _mi in _mem:
            _lab[_mi] = _ci
    _named = sorted(range(len(_clusters)), key=lambda i: -len(_clusters[i]))[:6]
    _pal = _cm.tab10(np.linspace(0, 1, 10))
    _clucol = {c: _pal[k] for k, c in enumerate(_named)}
    _cols = np.array([_clucol.get(l, (0.78, 0.78, 0.78, 1)) for l in _lab])
    _mols = [_Chem.MolFromSmiles(s) for s in _smis]
    _rfps = [_AllChem.GetMorganFingerprintAsBitVect(m, 2, 2048) for m in _mols]
    _n = len(_rfps); _D = np.zeros((_n, _n))
    for _i in range(_n):
        _D[_i] = 1 - np.array(_DS.BulkTanimotoSimilarity(_rfps[_i], _rfps))
    _emb = _MDS(n_components=2, dissimilarity='precomputed', random_state=0,
                normalized_stress='auto').fit_transform(_D)

    # Per-product recovery contrast for the cluster map (Panel-B-style colouring):
    # pΔ = p(TT-TS recovers) − p(Legacy RWS recovers), per product, at top-100 and
    # top-250; _onlyN = strict TT-TS-only recoveries (TT-TS ≥ _THRESH, RWS < _THRESH).
    # Written by code/compute_mechanism.py; degrade gracefully to the series map alone.
    _THRESH = 0.5
    _prec_p = project_root / "data" / "mechanism" / f"product_recovery_{MECH_LIB}_{MECH_QUERY}.parquet"
    _have_prec = _prec_p.exists()
    _c100 = np.zeros(len(_keep)); _c250 = np.zeros(len(_keep))
    _only100 = np.zeros(len(_keep), dtype=bool); _only250 = np.zeros(len(_keep), dtype=bool)
    if _have_prec:
        _pr = pl.read_parquet(_prec_p)
        _pmap = {_r["Name"]: (_r["pR_100"], _r["pT_100"], _r["pR_250"], _r["pT_250"])
                 for _r in _pr.iter_rows(named=True)}
        for _i, _nm in enumerate(_keep):
            _pR1, _pT1, _pR2, _pT2 = _pmap.get(_nm, (0.0, 0.0, 0.0, 0.0))
            _c100[_i] = _pT1 - _pR1; _c250[_i] = _pT2 - _pR2
            _only100[_i] = (_pT1 >= _THRESH) and (_pR1 < _THRESH)
            _only250[_i] = (_pT2 >= _THRESH) and (_pR2 < _THRESH)

    _allmask = np.ones(len(_keep), dtype=bool)
    _rows = [(100, _is_core, _c100, _only100, "top-100 (circles)"),
             (250, _allmask, _c250, _only250, "top-250 (circle=top-100, ▲=marginal)")]

    def _draw_series(_ax, _drawn):
        _ax.scatter(_emb[:, 0], _emb[:, 1], c="#F0F0F0", s=18, edgecolors="none", zorder=1)
        _circ = _drawn & _is_core; _tri = _drawn & ~_is_core
        _ax.scatter(_emb[_circ, 0], _emb[_circ, 1], c=_cols[_circ], s=95, marker="o",
                    edgecolors="black", linewidths=0.4, zorder=3)
        if _tri.any():
            _ax.scatter(_emb[_tri, 0], _emb[_tri, 1], c=_cols[_tri], s=150, marker="^",
                        edgecolors="black", linewidths=0.6, zorder=4)

    def _draw_contrast(_ax, _drawn, _cvals):
        _ax.scatter(_emb[:, 0], _emb[:, 1], c="#F0F0F0", s=18, edgecolors="none", zorder=1)
        _circ = _drawn & _is_core; _tri = _drawn & ~_is_core
        _h = _ax.scatter(_emb[_circ, 0], _emb[_circ, 1], c=_cvals[_circ], cmap="viridis",
                         vmin=0, vmax=1, s=95, marker="o", edgecolors="black", linewidths=0.4, zorder=3)
        if _tri.any():
            _h = _ax.scatter(_emb[_tri, 0], _emb[_tri, 1], c=_cvals[_tri], cmap="viridis",
                             vmin=0, vmax=1, s=150, marker="^", edgecolors="black", linewidths=0.6, zorder=4)
        return _h

    def _ring(_ax, _drawn, _only):
        _hl = _only & _drawn
        if _hl.any():
            _ax.scatter(_emb[_hl, 0], _emb[_hl, 1], s=240, facecolors="none",
                        edgecolors="#00E5FF", linewidths=2.6, zorder=6)

    _sc = None
    if _have_prec:
        _fig, _axes = plt.subplots(2, 2, figsize=(16, 14), facecolor="white", constrained_layout=True)
        for _ri, (_n, _drawn, _cvals, _only, _lbl) in enumerate(_rows):
            _axL = _axes[_ri][0]; _axR = _axes[_ri][1]
            _draw_series(_axL, _drawn); _ring(_axL, _drawn, _only)
            _sc = _draw_contrast(_axR, _drawn, _cvals); _ring(_axR, _drawn, _only)
            _axL.set_title(f"{_lbl} — structural series", fontweight="bold")
            _axR.set_title(f"{_lbl} — recovery contrast (TT-TS − RWS)", fontweight="bold")
            for _ax in (_axL, _axR):
                _ax.set_facecolor("white"); _ax.set_xlabel("chemical-space MDS-1"); _ax.set_ylabel("MDS-2")
        if _sc is not None:
            _cb = _fig.colorbar(_sc, ax=_axes[:, 1].tolist(), fraction=0.046, pad=0.02)
            _cb.set_label("pΔ = p(TT-TS) − p(Legacy RWS)", fontsize=10)
    else:
        _fig, _axes = plt.subplots(1, 2, figsize=(17, 7.5), facecolor="white", constrained_layout=True)
        for _ax, (_n, _drawn, _cvals, _only, _lbl) in zip(_axes, _rows):
            _draw_series(_ax, _drawn)
            _ax.set_title(_lbl, fontweight="bold")
            _ax.set_facecolor("white"); _ax.set_xlabel("chemical-space MDS-1"); _ax.set_ylabel("MDS-2")

    _leg = [_L2([], [], marker='o', color='w', markerfacecolor=_clucol[c], markeredgecolor='k', markersize=11,
                label=f"Series {chr(65 + k)} (n={_csize[c]})") for k, c in enumerate(_named)]
    _leg += [_L2([], [], marker='o', color='w', markerfacecolor=(0.78,) * 3 + (1,), markeredgecolor='k', markersize=11, label="singleton / rare"),
             _L2([], [], marker='^', color='w', markerfacecolor='grey', markeredgecolor='k', markersize=12, label="marginal (added 101-250)")]
    if _have_prec:
        _leg.append(_L2([], [], marker='o', color='w', markerfacecolor='none', markeredgecolor='#00E5FF',
                        markeredgewidth=2.4, markersize=13, label='recovered by TT-TS, not Legacy RWS'))
    _axes.ravel()[0].legend(handles=_leg, loc="best", fontsize=8, framealpha=0.9)
    _fig.suptitle(f"Panel C — {MECH_LIB} / {MECH_QUERY}: structural diversity vs recovery contrast "
                  f"(does TACTICS recover more diverse clusters?)", fontweight="bold", fontsize=12)
    _note = ([] if _have_prec else [mo.md(
        "ℹ️ *Recovery-contrast colouring + TT-TS-only rings unavailable — run "
        "`python code/compute_mechanism.py --benchmark <…>` to write "
        f"`data/mechanism/product_recovery_{MECH_LIB}_{MECH_QUERY}.parquet`.*")])
    mo.vstack([_fig, *_note, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="mechanism_panelC_bitbirch.pdf",
        mimetype="application/pdf", label="Download Panel C as PDF")])
    """)
    return


@app.cell
def _(MECH_LIB, fig_to_pdf_bytes, mo, pl, plt, project_root):
    """Panel D — productive-budget precision (109 queries × 20 reps) for the selected library.

    At equal evaluation budget, the share of evaluations landing on a hit-bearing
    reagent. On 2-component libraries TACTICS spends ~94% productively vs Legacy RWS
    ~82% (3× less waste); on 3-component libraries this gap nearly vanishes (Panel E).
    Precomputed for rxn108b, mannich, poparov, dobener.
    """
    _p = project_root / "data" / "mechanism" / f"precision_{MECH_LIB}.parquet"
    mo.stop(not _p.exists(),
            mo.md(f"⚠️ `data/mechanism/precision_{MECH_LIB}.parquet` not precomputed "
                  f"(available: rxn108b, mannich, poparov, dobener) — run "
                  f"`code/compute_mechanism.py --precision-libs {MECH_LIB}`."))
    _SH = {"Legacy Standard-Greedy": "Legacy Greedy", "Legacy Enhanced-RWS": "Legacy RWS",
           "TACTICS Enhanced-TT-TS (GMIC)": "TACTICS TT-TS", "TACTICS Enhanced-RWS (GMIC)": "TACTICS RWS"}
    _COL = {"Legacy Greedy": "#76B7B2", "Legacy RWS": "#B07AA1", "TACTICS TT-TS": "#E45756", "TACTICS RWS": "#4C78A8"}
    _order = ["Legacy Greedy", "Legacy RWS", "TACTICS TT-TS", "TACTICS RWS"]
    _res = pl.read_parquet(_p).with_columns(pl.col("method").replace_strict(_SH).alias("m"))
    _fig, _axes = plt.subplots(1, 2, figsize=(15, 6), facecolor="white")
    _data = [_res.filter(pl.col("m") == _mm)["or"].to_numpy() for _mm in _order]
    _parts = _axes[0].violinplot(_data, showmeans=True, showextrema=True)
    for _pc, _mm in zip(_parts['bodies'], _order):
        _pc.set_facecolor(_COL[_mm]); _pc.set_alpha(0.7)
    _axes[0].set_xticks(range(1, 5)); _axes[0].set_xticklabels(_order, rotation=15)
    _axes[0].set_ylabel("productive-budget % (per query × replicate)")
    _axes[0].set_title("Precision: share of equal budget on productive reagents", fontweight="bold")
    _axes[0].grid(axis="y", alpha=0.3)
    _rep = _res.group_by(["qn", "m"]).agg(pl.col("or").std().alias("rsd"))
    _data2 = [_rep.filter(pl.col("m") == _mm)["rsd"].to_numpy() for _mm in _order]
    _parts2 = _axes[1].violinplot(_data2, showmeans=True)
    for _pc, _mm in zip(_parts2['bodies'], _order):
        _pc.set_facecolor(_COL[_mm]); _pc.set_alpha(0.7)
    _axes[1].set_xticks(range(1, 5)); _axes[1].set_xticklabels(_order, rotation=15)
    _axes[1].set_ylabel("within-query SD across replicates (%)")
    _axes[1].set_title("Reproducibility (lower = more consistent)", fontweight="bold")
    _axes[1].grid(axis="y", alpha=0.3)
    _fig.suptitle(f"Panel D — productive-budget precision & reproducibility ({MECH_LIB})",
                  fontweight="bold", y=1.0)
    _fig.tight_layout()
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="mechanism_panelD_precision.pdf",
        mimetype="application/pdf", label="Download Panel D as PDF")])
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    "\"\"Panel E — 3-component generalisation.

    Left: per-library TACTICS TT-TS − Legacy RWS recovery gain at top-250 with 95%
    CI across the 109 queries (forest plot). The advantage is significant on 8/10
    ROCS 3-component libraries. Right: the productive-budget precision gap that
    explains the 2-component mechanism (rxn108b) nearly vanishes on 3-component
    libraries — reagent-level targeting is NOT the 3-component mechanism.
    "\"\"
    _rs = project_root / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_summary.parquet"
    mo.stop(not _rs.exists(),
            mo.md("⚠️ `outputs/full_benchmark_2pct/analysis/recovery_summary.parquet` not found (Zenodo benchmark data)."))
    _R = "Legacy Enhanced-RWS"; _T = "TACTICS Enhanced-TT-TS (GMIC)"
    _ROCS3 = ["amide-suzuki", "betti", "dobener", "groebke-blackburn-bienayme", "mannich",
              "niementowski", "orru", "passerini", "petasis", "poparov"]
    _df = (pl.read_parquet(_rs)
           .filter(pl.col("library_id").is_in(_ROCS3) & (pl.col("top_n") == 250) & pl.col("method").is_in([_R, _T])))
    _perq = (_df.group_by(["library_id", "query_id", "method"]).agg((pl.col("recovery_frac").mean() * 100).alias("rec"))
             .pivot(values="rec", index=["library_id", "query_id"], on="method")
             .with_columns((pl.col(_T) - pl.col(_R)).alias("gain")))
    _stats = []
    for _lib in _ROCS3:
        _g = _perq.filter(pl.col("library_id") == _lib)["gain"].to_numpy()
        _m = float(_g.mean()); _se = float(_g.std(ddof=1) / np.sqrt(len(_g)))
        _stats.append((_lib, _m, _m - 1.96 * _se, _m + 1.96 * _se))
    _stats.sort(key=lambda x: x[1])
    _fig, _axes = plt.subplots(1, 2, figsize=(16, 6.5), facecolor="white")
    _y = np.arange(len(_stats))
    for _i, (_lib, _m, _lo, _hi) in enumerate(_stats):
        _sig = _lo > 0
        _axes[0].errorbar(_m, _i, xerr=[[_m - _lo], [_hi - _m]], fmt="o", color="#E45756" if _sig else "#999999",
                          markersize=8, capsize=4, lw=1.8)
    _axes[0].axvline(0, color="black", lw=1)
    _axes[0].set_yticks(_y); _axes[0].set_yticklabels([s[0] for s in _stats])
    _axes[0].set_xlabel("TACTICS TT-TS − Legacy RWS recovery @ top-250 (%, 95% CI)")
    _axes[0].set_title("3-component recovery gains hold (red = significant)", fontweight="bold")
    _axes[0].grid(axis="x", alpha=0.3)
    # right: precision FRAC gap (TT-TS − Legacy RWS) per library, 2-comp vs 3-comp
    _ps = project_root / "data" / "mechanism" / "precision_summary.parquet"
    if _ps.exists():
        _p = pl.read_parquet(_ps)
        _w = _p.pivot(values="FRAC_pct", index=["library", "n_comp"], on="method")
        _w = _w.with_columns((pl.col("TACTICS TT-TS") - pl.col("Legacy RWS")).alias("gap")).sort("n_comp")
        _libs = _w["library"].to_list(); _gaps = _w["gap"].to_numpy(); _ncs = _w["n_comp"].to_list()
        _bcol = ["#E45756" if nc == 2 else "#4C78A8" for nc in _ncs]
        _axes[1].bar(range(len(_libs)), _gaps, color=_bcol, edgecolor="black")
        _axes[1].set_xticks(range(len(_libs))); _axes[1].set_xticklabels(_libs, rotation=20)
        _axes[1].set_ylabel("precision gap: TT-TS − Legacy RWS (FRAC %)")
        _axes[1].set_title("Reagent-precision gap: large on 2-comp (red), ~0 on 3-comp (blue)", fontweight="bold")
        _axes[1].grid(axis="y", alpha=0.3)
    else:
        _axes[1].text(0.5, 0.5, "precision_summary.parquet missing", ha="center")
    _fig.suptitle("Panel E — 3-component: recovery advantage generalises, reagent-precision mechanism does not",
                  fontweight="bold", y=1.0)
    _fig.tight_layout()
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="mechanism_panelE_3comp.pdf",
        mimetype="application/pdf", label="Download Panel E as PDF")])
    """)
    return


@app.cell
def _(
    MECH_LIB,
    MECH_NCOMP,
    MECH_QUERY,
    fig_to_pdf_bytes,
    mech_tbl,
    mo,
    np,
    pl,
    plt,
    project_root,
):
    """Panel F — reagent enrichment vs sampling budget (the budget-targeting
    correlation). For the selected query, each point is a hit reagent: x = enrichment
    (number of the reagent's products in the query top-250), y = mean search-phase
    evaluations a method spends on it across the 20 replicates. Legacy RWS (grey) and
    TACTICS (orange) are shown per component with least-squares fits and Pearson r /
    Spearman ρ. Both budgets rise with enrichment — more-enriched reagents have more
    products, so any sampler touches them more — but TACTICS's slope is STEEPER: it
    over-invests in enriched reagents. The headline statistic is the budget
    DIFFERENTIAL vs enrichment, corr(enrichment, ev_TTTS − ev_RWS), printed per
    component: TACTICS's budget ADVANTAGE grows with enrichment, strongest on the
    enriched Component 2. (Single demonstrator query, like Panels A–C.)
    """
    mo.stop(mech_tbl is None,
            mo.md(f"⚠️ reagent table for {MECH_LIB}/{MECH_QUERY} not precomputed."))
    try:
        from scipy.stats import spearmanr as _spearmanr
    except Exception:
        _spearmanr = None
    # per-reagent enrichment = # of the reagent's products in the query top-250
    _scF = pl.read_parquet(project_root / "data" / "scores" / f"{MECH_LIB}.parquet")
    _namesF = _scF["Name"].to_list(); _qF = _scF[MECH_QUERY].to_numpy()
    _topF = set(np.argsort(-np.where(np.isnan(_qF), -np.inf, _qF))[:250].tolist())
    _r2iF = [{} for _ in range(MECH_NCOMP)]
    for _i, _nm in enumerate(_namesF):
        _pp = _nm.split("_")
        for _ci in range(MECH_NCOMP):
            _r2iF[_ci].setdefault(_pp[_ci], []).append(_i)
    _figF, _axesF = plt.subplots(1, MECH_NCOMP, figsize=(7 * MECH_NCOMP, 6),
                                 facecolor="white", squeeze=False, constrained_layout=True)
    for _ci in range(MECH_NCOMP):
        _ax = _axesF[0][_ci]; _ax.set_facecolor("white")
        _t = mech_tbl.filter(pl.col("comp") == _ci)
        _reag = _t["reagent"].to_list()
        _eR = _t["ev_RWS"].fill_null(0).to_numpy().astype(float)
        _eT = _t["ev_TTTS"].fill_null(0).to_numpy().astype(float)
        _hit = ~np.isnan(_t["rateR_250"].to_numpy().astype(float))
        _enr = np.array([sum(1 for _j in _r2iF[_ci].get(_r, []) if _j in _topF) for _r in _reag], dtype=float)
        _x = _enr[_hit]
        for _ev, _col, _lab in [(_eR[_hit], "#8c8c8c", "Legacy RWS"), (_eT[_hit], "#E66100", "TACTICS")]:
            _ax.scatter(_x, _ev, c=_col, s=34, alpha=0.7, edgecolors="none", label=_lab, zorder=3)
            if len(_x) > 2 and _x.std() > 0:
                _r = float(np.corrcoef(_x, _ev)[0, 1])
                _rho = float(_spearmanr(_x, _ev).correlation) if _spearmanr else float("nan")
                _m, _b = np.polyfit(_x, _ev, 1); _xs = np.array([_x.min(), _x.max()])
                _ax.plot(_xs, _m * _xs + _b, color=_col, lw=2, zorder=4)
                _ann = f"{_lab}: r={_r:+.2f}" + (f", ρ={_rho:+.2f}" if _spearmanr else "")
                _ax.text(0.03, 0.97 - (0.07 if _lab == "TACTICS" else 0.0), _ann,
                         transform=_ax.transAxes, va="top", color=_col, fontsize=10, fontweight="bold")
        # headline: budget DIFFERENTIAL vs enrichment (isolates TACTICS over-allocation)
        _dev = _eT[_hit] - _eR[_hit]
        _rd = float(np.corrcoef(_x, _dev)[0, 1]) if (len(_x) > 2 and _x.std() > 0) else float("nan")
        _ax.text(0.03, 0.80, f"corr(enrich, ev_TTTS − ev_RWS) = {_rd:+.2f}",
                 transform=_ax.transAxes, va="top", color="black", fontsize=10)
        _ax.set_title(f"Component {_ci + 1}", fontweight="bold")
        _ax.set_xlabel("Reagent enrichment (# products in top-250)", fontsize=11)
        _ax.set_ylabel("Mean evaluation budget (evals / replicate)", fontsize=11)
        _ax.grid(alpha=0.3, color="grey"); _ax.legend(loc="lower right", fontsize=9)
    _figF.suptitle(f"Panel F — {MECH_LIB} / {MECH_QUERY}: reagent enrichment vs sampling budget "
                   f"(TACTICS over-invests in enriched reagents)", fontweight="bold", fontsize=12)
    mo.vstack([_figF, mo.download(
        data=fig_to_pdf_bytes(_figF), filename="mechanism_panelF_budget_corr.pdf",
        mimetype="application/pdf", label="Download Panel F as PDF")])
    return


@app.cell
def _(fig_to_pdf_bytes, mo, np, pl, plt, project_root):
    """Panel G — budget allocation by reagent enrichment across all 10 two-component
    libraries: the explore/exploit balance behind TACTICS > Greedy > RWS.

    (a) mean budget share a method gives a reagent of each enrichment level (per-mille
    of the component budget); (b) the difference vs each legacy method. Library = unit
    of replication: each library's mean per enrichment bin, then mean ±1 SD across the
    10 libraries. Built offline from the per-reagent cache written by
    code/budget_vs_enrichment.py (which streams the hpc3 search logs once); this cell
    only reads the small cached parquet.

    Legacy RWS under-funds enriched reagents everywhere (over-explores); Legacy Greedy
    matches TACTICS on the richest but starves the mid-tier (over-exploits); TACTICS
    funds both — out-exploiting RWS at high enrichment (b, blue) and out-exploring
    Greedy in the mid-tier (b, orange, peaking at 8-15).
    """
    _cache = project_root / "outputs" / "full_benchmark_2pct" / "analysis" / "budget_vs_enrichment_pool.parquet"
    mo.stop(not _cache.exists(), mo.md(
        "⚠️ budget-vs-enrichment cache not found — run "
        "`python code/budget_vs_enrichment.py --benchmark ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats` "
        "(streams the hpc3 search logs once; writes "
        "`outputs/full_benchmark_2pct/analysis/budget_vs_enrichment_pool.parquet`)."))
    _pool = pl.read_parquet(_cache)            # columns: library, e, sG, sR, sT
    _BINS = [(1, 1), (2, 3), (4, 7), (8, 15), (16, 10 ** 9)]
    _LAB = ["1", "2-3", "4-7", "8-15", "16+"]
    def _binof(_e):
        for (_lo, _hi), _l in zip(_BINS, _LAB):
            if _lo <= _e <= _hi:
                return _l
        return None
    _libs = _pool["library"].unique().to_list()
    _acc = {}
    for _r in _pool.iter_rows(named=True):
        _a = _acc.setdefault((_r["library"], _binof(_r["e"])), [[], [], []])
        _a[0].append(_r["sG"] * 1000); _a[1].append(_r["sR"] * 1000); _a[2].append(_r["sT"] * 1000)
    _lm = {_k: (float(np.mean(_v[0])), float(np.mean(_v[1])), float(np.mean(_v[2]))) for _k, _v in _acc.items()}

    def _msd(_vals):
        return float(np.mean(_vals)), (float(np.std(_vals, ddof=1)) if len(_vals) > 1 else 0.0)
    _Gm, _Gs, _Rm, _Rs, _Tm, _Ts = [], [], [], [], [], []
    _dTGm, _dTGs, _dTRm, _dTRs = [], [], [], []
    for _l in _LAB:
        _per = [_lm[(_lib, _l)] for _lib in _libs if (_lib, _l) in _lm]
        _v, _s = _msd([p[0] for p in _per]); _Gm.append(_v); _Gs.append(_s)
        _v, _s = _msd([p[1] for p in _per]); _Rm.append(_v); _Rs.append(_s)
        _v, _s = _msd([p[2] for p in _per]); _Tm.append(_v); _Ts.append(_s)
        _v, _s = _msd([p[2] - p[0] for p in _per]); _dTGm.append(_v); _dTGs.append(_s)
        _v, _s = _msd([p[2] - p[1] for p in _per]); _dTRm.append(_v); _dTRs.append(_s)

    _x = np.arange(len(_LAB)); _ek = dict(capsize=3, capthick=1.0, elinewidth=1.0, ecolor="black")
    _fig, (_a0, _a1) = plt.subplots(1, 2, figsize=(15, 5.6), facecolor="white")
    _w = 0.26
    _a0.bar(_x - _w, _Rm, _w, yerr=_Rs, label="Legacy RWS (over-explores)", color="#9ecae1", edgecolor="black", linewidth=0.4, error_kw=_ek)
    _a0.bar(_x, _Gm, _w, yerr=_Gs, label="Legacy Greedy (over-exploits)", color="#bdbdbd", edgecolor="black", linewidth=0.4, error_kw=_ek)
    _a0.bar(_x + _w, _Tm, _w, yerr=_Ts, label="TACTICS TT-TS (balances)", color="#E66100", edgecolor="black", linewidth=0.4, error_kw=_ek)
    _a0.set_title("a  Budget allocation profile", fontsize=12, fontweight="bold", loc="left")
    _a0.set_ylabel("Budget share per reagent (per-mille of component budget)", fontsize=11)
    _a0.legend(fontsize=9.5, frameon=False)
    _w2 = 0.38
    _a1.bar(_x - _w2 / 2, _dTRm, _w2, yerr=_dTRs, label="TACTICS − Legacy RWS (exploitation gain)", color="#9ecae1", edgecolor="black", linewidth=0.4, error_kw=_ek)
    _a1.bar(_x + _w2 / 2, _dTGm, _w2, yerr=_dTGs, label="TACTICS − Legacy Greedy (exploration gain)", color="#E66100", edgecolor="black", linewidth=0.4, error_kw=_ek)
    _a1.axhline(0, color="black", lw=0.8)
    _a1.set_title("b  Where TACTICS reallocates vs each legacy method", fontsize=12, fontweight="bold", loc="left")
    _a1.set_ylabel("Δ budget share vs legacy method (per-mille)", fontsize=11)
    _a1.legend(fontsize=9.5, frameon=False)
    for _ax in (_a0, _a1):
        _ax.set_xticks(_x); _ax.set_xticklabels(_LAB)
        _ax.set_xlabel("Reagent enrichment (number of products in query top-250)", fontsize=11)
        _ax.grid(axis="y", alpha=0.3)
        for _sp in ("top", "right"):
            _ax.spines[_sp].set_visible(False)
    _fig.suptitle("TACTICS balances explore/exploit: out-explores Greedy in the mid-tier, out-exploits RWS at the top\n"
                  "(10 two-component libraries; error bars ±1 SD across libraries)", fontsize=12, fontweight="bold")
    _fig.tight_layout(rect=(0, 0, 1, 0.93))
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="mechanism_panelG_budget_vs_enrichment.pdf",
        mimetype="application/pdf", label="Download Panel G as PDF")])
    return


@app.cell
def _(mo):
    """§3.6 mechanism — section header (two mechanisms: budget allocation + pairing)."""
    mo.md(r"""
    ---
    # §3.6 — How TACTICS spends its evaluation budget (two mechanisms)

    The recovery advantages of §3.1–§3.3 have one root cause — *where* a method spends its
    fixed budget across the reagent grid — realised through **two complementary mechanisms**,
    both signatures of Thompson sampling:

    1. **Adaptive budget allocation** (*which reagents* to sample). TACTICS concentrates
       evaluations on the enriched reagents. It out-funds blind Legacy RWS on **both** arities,
       and out-funds mean-chasing Legacy Greedy **only on 3-component** libraries (on 2-comp
       Greedy's sharp mean already funds them). *(budget-reallocation + arity-structure figures)*
    2. **Adaptive pairing** (*which partner* to build each reagent with, at matched budget).
       TACTICS co-selects high-value partners, recovering the **asymmetric** high-mean × low-mean
       pairs that Greedy (exploiting both components toward the top mean) skips — this is TACTICS's
       edge over Greedy on 2-component libraries. *(pairing figure)*

    Which mechanism carries which case is set by the library's **mean-signal sharpness**
    (arity-structure figure): sharp on 2-comp (Greedy's budget lands right, only pairing separates
    them), soft on 3-comp (Greedy mis-allocates, so budget separates them too).

    *Data cached by `code/mechanism_3comp.py` (structure from `data/scores`; budget from the
    hpc3-verified `budget_enrichment_topn_pool.parquet`), `code/pairing_test.py` (pairing recovery)
    and `code/pairing_matrix.py` (the joint pairing-budget matrix bridging the budget and pairing
    figures) — the latter two streamed once from the hpc3 search logs.*
    """)
    return


@app.cell
def _(fig_to_pdf_bytes, mo, np, pl, plt, project_root):
    """Arity structure: (a) mean-score percentile by enrichment tier, (b) % of top-250
    value by tier — 2-comp vs 3-comp. Reads mech3_arity_structure.csv (data/scores)."""
    _csv = project_root / "outputs" / "full_benchmark_2pct" / "analysis" / "mech3_arity_structure.csv"
    mo.stop(not _csv.exists(), mo.md(
        "⚠️ run `python code/mechanism_3comp.py` to build `mech3_arity_structure.csv`."))
    _S = pl.read_csv(_csv)
    _BL = ["1", "2-3", "4-7", "8-15", "16+"]
    # Arity colours — deliberately OUTSIDE the method palette (Greedy #76B7B2,
    # RWS #B07AA1, TT-TS #E45756, T-RWS #4C78A8) so 2-comp/3-comp are never read as methods.
    _C = {"2-comp": "#F28E2B", "3-comp": "#8E44AD"}

    def _agg(_arity, _col):
        _d = _S.filter(pl.col("arity") == _arity)
        _m = [float(_d.filter(pl.col("tier") == _t)[_col].mean()) for _t in _BL]
        _s = [float(_d.filter(pl.col("tier") == _t)[_col].std(ddof=1)) for _t in _BL]
        return np.array(_m), np.array(_s)

    _Rof = {_a: float(_S.filter(pl.col("arity") == _a)["reagents_per_comp"].mean())
            for _a in ("2-comp", "3-comp")}
    _x = np.arange(len(_BL))
    _fig, (_axA, _axB) = plt.subplots(1, 2, figsize=(13, 5.2), facecolor="white")
    for _a in ("2-comp", "3-comp"):
        _m, _s = _agg(_a, "mean_pctl")
        _axA.errorbar(_x, _m, yerr=_s, marker="o", lw=2.2, ms=7, capsize=3, color=_C[_a],
                      label=f"{_a} (~{_Rof[_a]:.0f} reagents/comp)")
    _axA.set_xticks(_x); _axA.set_xticklabels(_BL)
    _axA.axhline(50, color="grey", ls=":", lw=1); _axA.set_ylim(45, 102)
    _axA.set_xlabel("Reagent enrichment tier (# products in top-250)", fontsize=10)
    _axA.set_ylabel("Mean-score percentile of the reagents\ncarrying that tier's top compounds", fontsize=10)
    _axA.set_title("a  Mean is a softer signal on 3-component libraries", fontsize=12, fontweight="bold", loc="left")
    _axA.legend(fontsize=9, frameon=False); _axA.grid(alpha=0.3)
    _w = 0.38
    for _i, _a in enumerate(("2-comp", "3-comp")):
        _m, _s = _agg(_a, "mass_pct")
        _axB.bar(_x + (_i - 0.5) * _w, _m, _w, yerr=_s, capsize=3, color=_C[_a],
                 edgecolor="black", lw=0.4, label=_a)
    _axB.set_xticks(_x); _axB.set_xticklabels(_BL)
    _axB.set_xlabel("Reagent enrichment tier (# products in top-250)", fontsize=10)
    _axB.set_ylabel("% of the query's top-250 compounds\ncarried by reagents in that tier", fontsize=10)
    _axB.set_title("b  3-component value concentrates on few enriched reagents", fontsize=12, fontweight="bold", loc="left")
    _axB.legend(fontsize=9, frameon=False); _axB.grid(axis="y", alpha=0.3)
    for _ax in (_axA, _axB):
        for _sp in ("top", "right"):
            _ax.spines[_sp].set_visible(False)
    _fig.suptitle("Why the explore/exploit balance must differ by arity (10+10 libraries, 109 queries each)",
                  fontsize=12, fontweight="bold")
    _fig.tight_layout(rect=(0, 0, 1, 0.94))
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="mech3_arity_structure.pdf",
        mimetype="application/pdf", label="Download arity-structure figure as PDF")])
    return


@app.cell
def _(fig_to_pdf_bytes, mo, np, pl, plt, project_root):
    """Budget reallocation (combined): TACTICS (TT-TS) − legacy Δ budget per enrichment tier,
    two-component | three-component. Mechanism 1. Against Legacy RWS (never targets) TACTICS
    out-funds the enriched reagents on both arities; against Legacy Greedy it out-funds them
    only on 3-comp (on 2-comp Greedy's sharp mean already funds them ⇒ deltas ≈0). Reads
    mech2_budget_tier.csv + mech3_budget_tier.csv (code/mechanism_2comp_budget.py + mechanism_3comp.py)."""
    _p2 = project_root / "outputs" / "full_benchmark_2pct" / "analysis" / "mech2_budget_tier.csv"
    _p3 = project_root / "outputs" / "full_benchmark_2pct" / "analysis" / "mech3_budget_tier.csv"
    mo.stop(not (_p2.exists() and _p3.exists()), mo.md(
        "⚠️ run `python code/mechanism_2comp_budget.py` and `python code/mechanism_3comp.py` "
        "to build `mech2_budget_tier.csv` + `mech3_budget_tier.csv`."))
    _TI = ["0", "1", "2-3", "4-7", "8-15", "16+"]
    _LAB = ["0\n(none)", "1", "2-3", "4-7", "8-15", "16+"]

    def _deltas(_csv):
        _B = pl.read_csv(_csv); _out = {}
        for _lo in ("R", "G"):
            _m, _s = [], []
            for _t in _TI:
                _v = (_B.filter(pl.col("tier") == _t)["budget_T"] - _B.filter(pl.col("tier") == _t)[f"budget_{_lo}"]).to_numpy()
                _m.append(float(np.mean(_v))); _s.append(float(np.std(_v, ddof=1)))
            _out[_lo] = (np.array(_m), np.array(_s))
        return _out

    _d2, _d3 = _deltas(_p2), _deltas(_p3)
    _x = np.arange(len(_TI)); _w = 0.38
    _ek = dict(capsize=3, capthick=1.0, elinewidth=1.0, ecolor="black")
    _fig, _axes = plt.subplots(1, 2, figsize=(15, 5.6), facecolor="white", sharey=True)
    for _ax, _d, _name in [(_axes[0], _d2, "Two-component"), (_axes[1], _d3, "Three-component")]:
        _ax.bar(_x - _w / 2, _d["R"][0], _w, yerr=_d["R"][1], color="#B07AA1", edgecolor="black", lw=0.4,
                error_kw=_ek, label="TACTICS (TT-TS) − Legacy RWS")
        _ax.bar(_x + _w / 2, _d["G"][0], _w, yerr=_d["G"][1], color="#76B7B2", edgecolor="black", lw=0.4,
                error_kw=_ek, label="TACTICS (TT-TS) − Legacy Greedy")
        _ax.axhline(0, color="black", lw=0.9)
        _ax.set_xticks(_x); _ax.set_xticklabels(_LAB)
        _ax.set_xlabel("Reagent enrichment tier (# products in query top-250)", fontsize=11)
        _ax.set_title(_name, fontsize=12, fontweight="bold")
        _ax.grid(axis="y", alpha=0.3)
        for _sp in ("top", "right"):
            _ax.spines[_sp].set_visible(False)
    _axes[0].set_ylabel("Δ budget vs legacy method\n(% of evaluation budget)", fontsize=11)
    _axes[0].legend(fontsize=9.5, frameon=False)
    _fig.suptitle("TACTICS out-funds blind RWS at the enriched reagents on both arities — and out-funds mean-chasing Greedy only on 3-component",
                  fontsize=11, fontweight="bold")
    _fig.tight_layout(rect=(0, 0, 1, 0.95))
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="mech_budget_delta_combined.pdf",
        mimetype="application/pdf", label="Download combined budget figure as PDF")])
    return


@app.cell
def _(fig_to_pdf_bytes, mo, np, pl, plt, project_root):
    """Pairing MATRIX (2-component) — the bridge between the budget figure (above) and the
    pairing-recovery figure (below). Joint evaluation-budget share over reagent-pair
    (mean-percentile × mean-percentile) cells, TACTICS TT-TS minus Legacy Greedy, averaged
    over the 10 two-component libraries (±SD per cell). It shows WHY matched per-reagent budget
    can hide a pairing difference: budget per reagent is a marginal, but a compound is a pair.
    Greedy piles budget onto the high×high symmetric corner; TACTICS reallocates it to the
    asymmetric high-mean × low-mean cells — the pairs it then recovers (next figure). Reads the
    CSV cache written by code/pairing_matrix.py (which streams the hpc3 search logs once)."""
    _csv = project_root / "outputs" / "full_benchmark_2pct" / "analysis" / "pairing_matrix_cell_share_2comp.csv"
    mo.stop(not _csv.exists(), mo.md(
        "⚠️ run `python code/pairing_matrix.py` (streams the hpc3 search logs once) to build "
        "`pairing_matrix_cell_share_2comp.csv`."))
    _BL = ["<50", "50-75", "75-90", "90-100"]; _NB = 4
    _df = pl.read_csv(_csv)
    _libs = sorted(_df["library"].unique().to_list())

    def _cellmat(_lib, _method):
        _M = np.zeros((_NB, _NB))
        for _r in _df.filter((pl.col("library") == _lib) & (pl.col("method") == _method)).iter_rows(named=True):
            _M[_r["i"], _r["j"]] = _r["share_pct"]
        return _M

    _diffs = np.stack([_cellmat(_l, "TACTICS") - _cellmat(_l, "Greedy") for _l in _libs], axis=0)
    _mean = _diffs.mean(axis=0); _sd = _diffs.std(axis=0)
    _lim = float(np.nanmax(np.abs(_mean)))
    _fig, _ax = plt.subplots(figsize=(7.8, 6.8), facecolor="white")
    _im = _ax.imshow(_mean, origin="lower", cmap="RdBu_r", vmin=-_lim, vmax=_lim, aspect="auto")
    for _i in range(_NB):
        for _j in range(_NB):
            _ax.text(_j, _i + 0.10, f"{_mean[_i, _j]:+.1f}", ha="center", va="center",
                     fontsize=12, color="black", fontweight="bold")
            _ax.text(_j, _i - 0.22, f"±{_sd[_i, _j]:.1f}", ha="center", va="center",
                     fontsize=8.5, color="#444444")
    _ax.set_xticks(range(_NB)); _ax.set_xticklabels(_BL)
    _ax.set_yticks(range(_NB)); _ax.set_yticklabels(_BL)
    _ax.set_xlabel("Component-2 reagent mean-score percentile", fontsize=12)
    _ax.set_ylabel("Component-1 reagent mean-score percentile", fontsize=12)
    _ax.set_title(f"Joint evaluation-budget share: TACTICS TT-TS − Legacy Greedy (%)\n"
                  f"mean ± SD across {len(_libs)} two-component libraries — Greedy piles on high×high (blue),\n"
                  f"TACTICS shifts to asymmetric high×low pairs (red)", fontsize=11)
    _cb = _fig.colorbar(_im, ax=_ax, fraction=0.046, pad=0.02)
    _cb.set_label("TACTICS − Greedy budget share (%)", fontsize=11)
    _fig.tight_layout()
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="pairing_matrix_2comp_aggregate.pdf",
        mimetype="application/pdf", label="Download pairing-matrix figure as PDF")])
    return


@app.cell
def _(fig_to_pdf_bytes, mo, np, pl, plt, project_root):
    """Pairing mechanism (2-component): recovery rate by weaker-partner mean-score percentile.
    At matched budget, TACTICS's edge over Legacy Greedy is recovering ASYMMETRIC pairs — a
    high-mean reagent paired with a low-mean one that Greedy (exploiting both components toward
    the top mean) skips. Reads the CSV cache written by code/pairing_test.py (which streams the
    hpc3 search logs once); this cell is offline."""
    _csv = project_root / "outputs" / "full_benchmark_2pct" / "analysis" / "pairing_recovery_by_asymmetry_2comp.csv"
    mo.stop(not _csv.exists(), mo.md(
        "⚠️ run `python code/pairing_test.py` (streams the hpc3 search logs once) to build "
        "`pairing_recovery_by_asymmetry_2comp.csv`."))
    _piv = (pl.read_csv(_csv)
            .pivot(values="recrate", index=["library", "wbin"], on="method")
            .with_columns([(pl.col("TACTICS") - pl.col("Greedy")).alias("dG"),
                           (pl.col("TACTICS") - pl.col("RWS")).alias("dR")]))
    _BL = ["<50", "50-75", "75-90", "90-100"]
    _x = np.arange(len(_BL)); _w = 0.38
    _ek = dict(capsize=3, capthick=1.0, elinewidth=1.0, ecolor="black")
    _fig, _ax = plt.subplots(figsize=(9, 5.6), facecolor="white")
    _ax.axhline(0, color="black", lw=1.0, zorder=1)
    for _col, _color, _lab, _off in [("dG", "#76B7B2", "TACTICS TT-TS − Legacy Greedy", -_w / 2),
                                      ("dR", "#B07AA1", "TACTICS TT-TS − Legacy RWS", +_w / 2)]:
        _m = np.array([float(_piv.filter(pl.col("wbin") == _b)[_col].mean()) for _b in _BL])
        _s = np.array([float(_piv.filter(pl.col("wbin") == _b)[_col].std(ddof=1)) for _b in _BL])
        _ax.bar(_x + _off, _m, _w, yerr=_s, color=_color, edgecolor="black", lw=0.4, error_kw=_ek, label=_lab, zorder=2)
    _ax.set_xticks(_x); _ax.set_xticklabels(_BL)
    _ax.set_xlabel("Weaker-partner mean-score percentile of the top-250 compound\n(min over the pair's two reagents)", fontsize=11)
    _ax.set_ylabel("Δ recovery rate: TACTICS − legacy method (%)", fontsize=11)
    _ax.set_title("TACTICS's edge over Greedy is the asymmetric pairs — the gap collapses to ~0\n"
                  "on high×high pairs Greedy already builds (10 two-component libraries, ±1 SD)",
                  fontsize=11, fontweight="bold")
    _ax.legend(fontsize=10, frameon=False, loc="upper right"); _ax.grid(axis="y", alpha=0.3)
    for _sp in ("top", "right"):
        _ax.spines[_sp].set_visible(False)
    _fig.tight_layout()
    mo.vstack([_fig, mo.download(
        data=fig_to_pdf_bytes(_fig), filename="mech_pairing_by_asymmetry.pdf",
        mimetype="application/pdf", label="Download pairing figure as PDF")])
    return


@app.cell
def _(mo):
    """Scope caveat."""
    mo.md(r"""
    **Scope.** Panels A–D, F and G dissect the **two-component** mechanism (reagent
    targeting / budget precision): wide-top-N hits move into mean-uninformative,
    chemically-scattered reagents (A, C); TACTICS spends more of its evaluation budget
    than Legacy RWS on the productive reagents (B), and over-invests in proportion to
    enrichment (F); aggregate budget precision confirms this across 109 queries (D).

    The **three-component** mechanism is the *Three-Component Mechanism* section above:
    the advantage over Legacy RWS grows with top-N and is an **adaptive explore/exploit
    balance** driven by three structural facts — ~10× fewer reagents/component (cheap
    exploration), enrichment concentrated on the 16+ tier (57% of the top-250), and a
    softer mean signal — with TACTICS reallocating budget onto the enriched reagents that
    uniform RWS and mean-chasing Greedy both under-fund. **This supersedes Panel E's
    earlier "the reagent-level precision mechanism does not generalise to 3-component
    libraries" reading** (that rested on the binary hit-bearing-reagent precision, which
    saturates on 3-comp; the graded enrichment-tier view above is the resolving analysis).
    """)
    return


@app.cell
def _():
    return


if __name__ == "__main__":
    app.run()
