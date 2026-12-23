"""Build the static project website into ``_site/``.

The site sources live in ``site/``. This script

1. copies them to ``_site/``;
2. fits the four parameters on every literature dataset with the installed
   ``aec_modelling`` package and writes ``_site/data/electrolyzers.json``
   (parameters, metrics and measured points used by the interactive demo);
3. writes ``_site/data/reference.json``: model values computed in Python, so
   ``scripts/check_site_model.mjs`` can check the JavaScript port against them;
4. renders ``docs/model.md`` into ``_site/model.html`` and ``docs/references.md``
   into ``_site/references.html``;
5. copies ``docs/images`` into ``_site/images``.

Usage::

    pip install -e ".[site]"
    python scripts/build_site.py            # build into _site/
    python scripts/build_site.py --serve    # build, then serve on http://127.0.0.1:8000
"""

from __future__ import annotations

import argparse
import datetime as dt
import functools
import http.server
import json
import os
import shutil
import urllib.error
import urllib.request
from pathlib import Path

import markdown
import numpy as np
import pandas as pd

import aec_modelling
from aec_modelling import datasets, fit_polarization
from aec_modelling.electrochemistry import _contributions
from aec_modelling.thermo import thermoneutral_voltage

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "site"
OUT = ROOT / "_site"

# One entry per electrolyser shown in the demo. de Groot's two files come from
# the same cell, so they are fitted together (this also separates C1 and C2).
ELECTROLYZERS = [
    {
        "id": "ulleberg",
        "label": "Ulleberg 2003",
        "sets": ["ulleberg"],
        "description": "PHOEBUS 26 kW pressurised stack",
    },
    {
        "id": "sakas",
        "label": "Sakas 2022",
        "sets": ["sakas"],
        "description": "Industrial 3 MW plant",
    },
    {
        "id": "sanchez",
        "label": "Sánchez 2018",
        "sets": ["sanchez"],
        "description": "15 kW stack, 12 cells",
    },
    {
        "id": "degroot",
        "label": "de Groot 2022",
        "sets": ["degroot_pressure", "degroot_temperature"],
        "description": "Advanced single cell, 10–30 bar",
    },
]


def fit_electrolyzers() -> list[dict]:
    out = []
    for e in ELECTROLYZERS:
        df = pd.concat([datasets.load(s) for s in e["sets"]], ignore_index=True)
        meta = datasets.info(e["sets"][0])
        fit = fit_polarization(df)
        pressures = sorted(float(p) for p in df["P"].unique())
        out.append(
            {
                "id": e["id"],
                "label": e["label"],
                "description": e["description"],
                "reference": meta.reference,
                "doi": meta.doi,
                "P": float(np.median(df["P"])),
                "P_values": pressures,
                "w": float(np.median(df["w"])),
                "T_min": float(df["T"].min()),
                "T_max": float(df["T"].max()),
                "j_min": float(df["j"].min()),
                "j_max": float(df["j"].max()),
                "params": {k: float(v) for k, v in fit.params.items()},
                "stderr": {k: float(v) for k, v in fit.stderr.items()},
                "Ea_kJ": float(fit.model.activation_energy() / 1000),
                "r2": float(fit.r2),
                "rmse_mV": float(fit.rmse * 1000),
                "n": int(fit.n_points),
                "points": [
                    [round(float(r.j), 3), round(float(r.T), 2), round(float(r.V), 5), float(r.P)]
                    for r in df.itertuples()
                ],
            }
        )
    return out


def reference_values(electrolyzers: list[dict]) -> dict:
    """Model outputs on a small grid, for checking the JavaScript port."""
    cases = []
    for e in electrolyzers:
        p = e["params"]
        for j in (5.0, 50.0, 300.0, 750.0):
            for T in (303.15, 343.15, 363.15):
                for P in (1.0, 10.0, 30.0):
                    for w in (0.2, 0.3, 0.4):
                        rev, ohm, act = _contributions(
                            j, T, P, w, p["delta_l"], p["alpha"], p["C1"], p["C2"], "tafel"
                        )
                        cases.append(
                            {
                                "id": e["id"],
                                "j": j,
                                "T": T,
                                "P": P,
                                "w": w,
                                "V_rev": float(rev),
                                "V_act": float(act),
                                "V_ohm": float(ohm),
                                "V_tn": float(thermoneutral_voltage(T)),
                            }
                        )
    return {"tolerance_V": 1e-9, "cases": cases}


DOC_PAGES = [
    {
        "source": "docs/model.md",
        "output": "model.html",
        "title": "Model description",
        "description": (
            "Equations implemented in aec-modelling: four-parameter electrochemical model, "
            "KOH electrolyte properties, thermodynamics and 0D/1D thermal models."
        ),
        "nav_key": "model",
    },
    {
        "source": "docs/references.md",
        "output": "references.html",
        "title": "References",
        "description": (
            "Literature references for aec-modelling categorised by model component: "
            "datasets, reversible voltage, electrode kinetics, electrolyte properties, "
            "separator and bubbles."
        ),
        "nav_key": "references",
    },
]


GITHUB_REPO = "Lingkangjin/AEC-Modelling"

STAR_SVG = (
    '<svg class="gh-star" viewBox="0 0 16 16" aria-hidden="true">'
    '<path fill="currentColor" d="M8 .25a.75.75 0 0 1 .673.418l1.882 3.815 4.21.612'
    "a.75.75 0 0 1 .416 1.279l-3.046 2.97.719 4.192a.751.751 0 0 1-1.088.791L8 12.347"
    "l-3.766 1.98a.75.75 0 0 1-1.088-.79l.72-4.194L.818 6.374a.75.75 0 0 1 .416-1.28"
    'l4.21-.611L7.327.668A.75.75 0 0 1 8 .25Z"/></svg>'
)


def fetch_github_stars(repo: str = GITHUB_REPO) -> int | None:
    """Fetch repository star count at build time (zero client-side requests)."""
    url = f"https://api.github.com/repos/{repo}"
    headers = {
        "Accept": "application/vnd.github+json",
        "User-Agent": "aec-modelling-site-builder",
    }
    token = os.environ.get("GITHUB_TOKEN")
    if token:
        headers["Authorization"] = f"Bearer {token}"
    req = urllib.request.Request(url, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=5) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            count = data.get("stargazers_count")
            return int(count) if count is not None else None
    except (urllib.error.URLError, TimeoutError, ValueError, KeyError):
        return None


def github_stars_badge_html(stars: int | None) -> str:
    if stars is None:
        return ""
    label = f"{stars / 1000:.1f}k" if stars >= 1000 else str(stars)
    return f'<span class="gh-stars" aria-label="{stars} GitHub stars">{STAR_SVG}{label}</span>'


def render_doc_pages(stars_badge: str) -> None:
    template = (SRC / "doc.template.html").read_text(encoding="utf-8")
    for spec in DOC_PAGES:
        md = markdown.Markdown(
            extensions=["tables", "fenced_code", "toc", "pymdownx.arithmatex"],
            extension_configs={
                "pymdownx.arithmatex": {"generic": True},
                "toc": {"permalink": False},
            },
        )
        body = md.convert((ROOT / spec["source"]).read_text(encoding="utf-8"))
        page = (
            template.replace("{{ title }}", spec["title"])
            .replace("{{ description }}", spec["description"])
            .replace("{{ source_path }}", spec["source"])
            .replace(
                "{{ nav_model_current }}",
                ' aria-current="page"' if spec["nav_key"] == "model" else "",
            )
            .replace(
                "{{ nav_references_current }}",
                ' aria-current="page"' if spec["nav_key"] == "references" else "",
            )
            .replace("{{ github_stars_badge }}", stars_badge)
            .replace("{{ content }}", body)
            .replace("{{ toc }}", md.toc)
        )
        (OUT / spec["output"]).write_text(page, encoding="utf-8")
    (OUT / "doc.template.html").unlink()


def build_univpm_data() -> dict:
    """Fit and serialise the UNIVPM NaOH rooftop field campaign (22 June 2023)."""
    df = datasets.load("univpm").copy()
    df["time_dt"] = pd.to_datetime(df["time"])
    df = df.sort_values("time_dt").reset_index(drop=True)
    t0 = df["time_dt"].iloc[0]

    # Wide bounds to accommodate the NaOH electrolyte low-j Tafel slope
    w_proxy = 0.25
    p0 = (0.5, 0.06, -5000.0, 15.0)
    bounds = ((0.0, 0.01, -1.5e4, -10.0), (5.0, 1.0, 0.0, 40.0))

    warm_mask = df["time_dt"] <= pd.Timestamp("2023-06-22 16:07:00")
    steady_mask = (df["time_dt"] >= pd.Timestamp("2023-06-22 16:20:00")) & (df["V"] > 1.45)

    w_df = df[warm_mask]
    s_df = df[steady_mask]
    fw = fit_polarization(w_df, w=w_proxy, p0=p0, bounds=bounds)
    fs = fit_polarization(s_df, w=w_proxy, p0=p0, bounds=bounds)

    j_grid = np.linspace(15.0, 128.0, 45)

    def pack_regime(sub_df: pd.DataFrame, fit, temps_c: list[int]) -> dict:
        v_pred = fit.model.voltage(
            sub_df["j"].to_numpy(),
            sub_df["T"].to_numpy(),
            P=sub_df["P"].to_numpy(),
            w=w_proxy,
        )
        v_meas = sub_df["V"].to_numpy()
        mape = float(np.mean(np.abs(v_pred - v_meas) / v_meas) * 100.0)
        p_med = float(np.median(sub_df["P"]))
        curves = []
        for tc in temps_c:
            vs = fit.model.voltage(j_grid, tc + 273.15, P=p_med, w=w_proxy)
            curves.append(
                {
                    "T_C": tc,
                    "j": [round(float(x), 1) for x in j_grid],
                    "V": [round(float(y), 4) for y in vs],
                }
            )
        return {
            "n": int(len(sub_df)),
            "T_min_C": round(float(sub_df["T"].min() - 273.15), 1),
            "T_max_C": round(float(sub_df["T"].max() - 273.15), 1),
            "P_min": round(float(sub_df["P"].min()), 2),
            "P_max": round(float(sub_df["P"].max()), 2),
            "r2": round(float(fit.r2), 4),
            "rmse_mV": round(float(fit.rmse * 1000.0), 1),
            "mape_pct": round(mape, 2),
            "Ea_kJ": round(float(fit.model.activation_energy() / 1000.0), 1),
            "params": {k: float(v) for k, v in fit.params.items()},
            "curves": curves,
        }

    points = []
    for row in df.itertuples():
        if row.time_dt <= pd.Timestamp("2023-06-22 16:07:00"):
            regime = "warmup"
            v_pred = float(fw.model.voltage(row.j, row.T, P=row.P, w=w_proxy))
        elif row.V > 1.45:
            regime = "steady"
            v_pred = float(fs.model.voltage(row.j, row.T, P=row.P, w=w_proxy))
        else:
            regime = "transient"
            v_pred = float(fs.model.voltage(row.j, row.T, P=row.P, w=w_proxy))
        points.append(
            {
                "t_min": round(float((row.time_dt - t0).total_seconds() / 60.0), 1),
                "time_str": row.time_dt.strftime("%H:%M"),
                "j": round(float(row.j), 2),
                "T_C": round(float(row.T - 273.15), 1),
                "V": round(float(row.V), 4),
                "P": round(float(row.P), 2),
                "regime": regime,
                "V_pred": round(v_pred, 4),
            }
        )

    return {
        "meta": {
            "date": "2023-06-22",
            "n_cells": 160,
            "cell_area_cm2": 450,
            "nominal_power_kW": 23,
            "nominal_h2_Nm3_h": 4,
            "w_proxy": w_proxy,
            "n_total": int(len(df)),
        },
        "regimes": {
            "warmup": pack_regime(w_df, fw, [35, 45, 55]),
            "steady": pack_regime(s_df, fs, [54]),
        },
        "points": points,
    }


def build() -> None:
    if OUT.exists():
        shutil.rmtree(OUT)
    shutil.copytree(SRC, OUT)
    shutil.copytree(ROOT / "docs" / "images", OUT / "images")
    (OUT / "data").mkdir(exist_ok=True)

    stars = fetch_github_stars()
    stars_badge = github_stars_badge_html(stars)
    index_path = OUT / "index.html"
    index_path.write_text(
        index_path.read_text(encoding="utf-8").replace("{{ github_stars_badge }}", stars_badge),
        encoding="utf-8",
    )

    electrolyzers = fit_electrolyzers()
    payload = {
        "generated": dt.date.today().isoformat(),
        "package_version": aec_modelling.__version__,
        "electrolyzers": electrolyzers,
    }
    (OUT / "data" / "electrolyzers.json").write_text(json.dumps(payload), encoding="utf-8")
    (OUT / "data" / "reference.json").write_text(
        json.dumps(reference_values(electrolyzers)), encoding="utf-8"
    )
    univpm_data = build_univpm_data()
    (OUT / "data" / "univpm.json").write_text(json.dumps(univpm_data), encoding="utf-8")
    render_doc_pages(stars_badge)
    (OUT / ".nojekyll").touch()

    for e in electrolyzers:
        print(f"  {e['label']:<15} R2 = {e['r2']:.4f}   RMSE = {e['rmse_mV']:.1f} mV")
    if stars is not None:
        print(f"  GitHub stars    {stars}")
    print(f"Site built in {OUT}")


def serve(port: int) -> None:
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(OUT))
    with http.server.ThreadingHTTPServer(("127.0.0.1", port), handler) as httpd:
        print(f"Serving on http://127.0.0.1:{port}  (Ctrl+C to stop)")
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--serve", action="store_true", help="serve _site/ after building")
    parser.add_argument("--port", type=int, default=8000)
    args = parser.parse_args()
    build()
    if args.serve:
        serve(args.port)
