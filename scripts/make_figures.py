"""Regenerate the README / documentation figures in ``docs/images``.

Runs every script in ``examples/`` without opening windows, then copies the
figures they save (``examples/figures/0*.png``) to ``docs/images``.

Usage::

    pip install -e ".[plot]"
    python scripts/make_figures.py
"""

from __future__ import annotations

import os
import runpy
import shutil
from pathlib import Path

os.environ["MPLBACKEND"] = "Agg"

import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
TARGET = ROOT / "docs" / "images"


def main() -> None:
    for script in sorted(EXAMPLES.glob("0*.py")):
        print(f"--- {script.name}")
        runpy.run_path(str(script), run_name="__main__")
        plt.close("all")
    for png in sorted((EXAMPLES / "figures").glob("0*.png")):
        shutil.copy2(png, TARGET / png.name)
        print(f"updated docs/images/{png.name}")


if __name__ == "__main__":
    main()
