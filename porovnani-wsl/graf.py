#!/usr/bin/env python3
import argparse
import csv
import math
from pathlib import Path
from statistics import median
from typing import NamedTuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator

from porovnej import SOLVERS, STEPS


class Timing(NamedTuple):
    minimum: float
    median: float
    maximum: float


def load_timings(source):
    with source.open(encoding="utf-8-sig", newline="") as file:
        rows = list(csv.DictReader(file))
    if not rows:
        raise ValueError(f"Soubor {source} je prázdný.")
    if any(row["environment"] != "WSL2" or row["steps"] != str(STEPS) for row in rows):
        raise ValueError(f"Soubor {source} musí obsahovat měření {STEPS} kroků ve WSL2.")
    if any(row["solver"] not in SOLVERS for row in rows):
        raise ValueError(f"Soubor {source} obsahuje neznámý řešič.")

    if "wall_s" in rows[0]:
        samples = {}
        for row in rows:
            seconds = float(row["wall_s"])
            if row["kind"] != "run" or not math.isfinite(seconds) or seconds <= 0:
                raise ValueError(f"Neplatný záznam doby běhu v {source}.")
            samples.setdefault(row["solver"], []).append(seconds)
        return {name: Timing(min(values), median(values), max(values)) for name, values in samples.items()}

    timings = {}
    for row in rows:
        name = row["solver"]
        bounds = Timing(float(row["min_s"]), float(row["median_s"]), float(row["max_s"]))
        if (
            name in timings
            or not all(math.isfinite(value) for value in bounds)
            or not 0 < bounds.minimum <= bounds.median <= bounds.maximum
        ):
            raise ValueError(f"Neplatný souhrn doby běhu {name} v {source}.")
        timings[name] = bounds
    return timings


def label_bars(axis, values, decimals):
    for index, value in enumerate(values):
        axis.annotate(f"{value:.{decimals}f}".replace(".", ","), (index, value),
                      xytext=(0, 5), textcoords="offset points", ha="center",
                      va="bottom", color="#182934", fontsize=9.5)


def draw(source, output):
    timings = load_timings(source)
    names = [name for name in SOLVERS if name in timings]
    reference = timings.get("SemPeridynam")
    medians = [timings[name].median for name in names]
    centers = range(len(names))
    colors = ["#17425B" if name == "SemPeridynam" else "#418087" for name in names]
    page_width_mm, page_height_mm = (297, 210) if reference else (210, 148.5)
    left = 0.09 if reference else 0.145

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
        "font.size": 10, "pdf.fonttype": 42,
        "text.color": "#182934", "axes.labelcolor": "#182934",
        "xtick.color": "#182934", "ytick.color": "#182934",
    })
    fig, axes = plt.subplots(
        1, 2 if reference else 1, squeeze=False,
        figsize=(page_width_mm / 25.4, page_height_mm / 25.4),
    )
    fig.subplots_adjust(left=left, right=0.97, top=0.84 if reference else 0.79,
                        bottom=0.15, wspace=0.29)
    fig.text(left, 0.952, "Výpočetní časy peridynamických řešičů", fontsize=16, fontweight="semibold")
    fig.text(left, 0.91 if reference else 0.895,
             "WSL2 · porušení desky s otvorem · 50 000 explicitních kroků bez exportu", fontsize=9.5)

    for axis in axes[0, :]:
        axis.set_xticks(centers, labels=names)
        axis.set_xlabel("Řešič")
        axis.set_xlim(-0.55, len(names) - 0.45)
        axis.tick_params(axis="x", length=0, pad=7, labelsize=9.5)
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#DCE3E7", linewidth=0.7)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        axis.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 2.5, 5, 10]))
        axis.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:g}".replace(".", ",")))

    time_axis = axes[0, 0]
    time_axis.bar(centers, medians, width=0.58, color=colors, label="Medián")
    time_axis.set_ylim(0, max(medians) * 1.22)
    time_axis.set_ylabel(r"Celkový výpočetní čas $t$ [s]")
    time_axis.legend(loc="upper left", frameon=False)
    label_bars(time_axis, medians, 1)

    if reference:
        ratio_axis = axes[0, 1]
        ratios = [value / reference.median for value in medians]
        ratio_axis.bar(centers, ratios, width=0.58, color=colors)
        ratio_axis.axhline(1, color="#5B6972", linestyle="--", linewidth=1,
                           zorder=1, label="SemPeridynam = 1,00")
        ratio_axis.set_ylim(0, max(ratios) * 1.22)
        ratio_axis.set_ylabel("Poměr mediánů k SemPeridynamu [–]")
        ratio_axis.legend(loc="upper left", frameon=False)
        label_bars(ratio_axis, ratios, 2)

    fig.savefig(output.with_suffix(".pdf"))
    fig.savefig(output.with_suffix(".png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Vykresli sloupcové grafy výpočetních časů ve WSL2.")
    parser.add_argument("csv", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="Název výstupu bez přípony.")
    args = parser.parse_args()
    draw(args.csv, args.out)
