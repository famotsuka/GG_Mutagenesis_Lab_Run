#!/usr/bin/env python3
"""
ddlA codon-covariation PCR assembly pipeline — Stage 4
=======================================================

Takes Stage 3's `GG_plate.csv` and renders it as a standard 96-well plate
map (8 rows A-H x 12 columns), one cell per well, showing the well ID and
its `Frag1_note` (the mutation identity of that assembly) — a quick visual
sanity check before you actually run the Golden Gate reactions.

Wells are colour-coded by locus (WT gets its own fixed colour; each other
locus gets its own colour from a repeating palette); wells with no entry
in GG_plate.csv are left blank/grey.

Usage:
    python plate_layout.py
    python plate_layout.py --plan outputs/GG_plate.csv --outdir outputs
    python plate_layout.py --missing D01 E01
"""

import argparse
import csv
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

WELL_ROWS = "ABCDEFGH"
N_COLS = 12
WT_COLOR = "#d9d9d9"
EMPTY_COLOR = "#f7f7f7"
MISSING_COLOR = "#ffffff"
MISSING_EDGE = "#d62728"
PALETTE = [
    "#a6cee3", "#b2df8a", "#fdbf6f", "#cab2d6", "#fb9a99",
    "#8dd3c7", "#ffed6f", "#bebada", "#fccde5", "#ccebc5",
]

DEFAULT_PLAN_PATH = Path.cwd() / "outputs" / "GG_plate.csv"
DEFAULT_OUTDIR = Path.cwd() / "outputs"


def load_plan(plan_path):
    print(f"[1/3] Reading GG plate layout from: {plan_path}")
    if not plan_path.is_file():
        raise FileNotFoundError(
            f"Plan file not found: {plan_path}. Run frags_to_GG.py first, "
            f"or pass --plan explicitly."
        )
    with open(plan_path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    print(f"      Loaded {len(rows)} well(s).")
    return rows


def parse_well(well):
    """'C03' -> ('C', 3). Returns None if it doesn't look like a well."""
    if len(well) < 2 or well[0] not in WELL_ROWS:
        return None
    try:
        col = int(well[1:])
    except ValueError:
        return None
    if not (1 <= col <= N_COLS):
        return None
    return well[0], col


def assign_colors(rows):
    """One fixed colour for WT, one colour per other distinct locus,
    cycling through PALETTE in the order loci first appear."""
    colors = {"WT": WT_COLOR}
    next_idx = 0
    for r in rows:
        locus = r["locus"]
        if locus not in colors:
            colors[locus] = PALETTE[next_idx % len(PALETTE)]
            next_idx += 1
    return colors


def render_plate(rows, out_path, title, missing=()):
    print("[2/3] Laying out the 96-well grid...")
    by_well = {}
    skipped = []
    for r in rows:
        parsed = parse_well(r["output_well"])
        if parsed is None:
            skipped.append(r["output_well"])
            continue
        by_well[parsed] = r
    if skipped:
        print(f"      !! Skipped {len(skipped)} row(s) with an unrecognized "
              f"well label: {', '.join(skipped)}")

    colors = assign_colors(rows)

    missing_set = set(missing)
    planned = {r["output_well"] for r in rows}
    unknown = sorted(missing_set - planned)
    if unknown:
        print(f"      !! --missing well(s) not in GG_plate.csv, ignored: "
              f"{', '.join(unknown)}")
    missing_set &= planned
    if missing_set:
        print(f"      Marking {len(missing_set)} well(s) as missing: "
              f"{', '.join(sorted(missing_set))}")

    fig, ax = plt.subplots(figsize=(N_COLS * 1.3, len(WELL_ROWS) * 1.1))
    ax.set_xlim(0, N_COLS)
    ax.set_ylim(0, len(WELL_ROWS))
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.axis("off")
    ax.set_title(title, fontsize=16, weight="bold", pad=32)

    # column numbers along the top, row letters down the left
    for c in range(N_COLS):
        ax.text(c + 0.5, -0.35, str(c + 1), ha="center", va="center", fontsize=11)
    for ri, row_letter in enumerate(WELL_ROWS):
        ax.text(-0.35, ri + 0.5, row_letter, ha="center", va="center", fontsize=11)

    for ri, row_letter in enumerate(WELL_ROWS):
        for c in range(N_COLS):
            well_key = (row_letter, c + 1)
            r = by_well.get(well_key)
            well_label = f"{row_letter}{c+1:02d}"
            is_missing = r is not None and well_label in missing_set
            color = colors.get(r["locus"], EMPTY_COLOR) if r else EMPTY_COLOR
            box = FancyBboxPatch(
                (c + 0.06, ri + 0.06), 0.88, 0.88,
                boxstyle="round,pad=0.02,rounding_size=0.08",
                linewidth=2.0 if is_missing else 0.8,
                edgecolor=MISSING_EDGE if is_missing else "#888888",
                facecolor=MISSING_COLOR if is_missing else color,
                hatch="////" if is_missing else None,
            )
            ax.add_patch(box)
            if is_missing:
                label_bg = dict(facecolor="white", edgecolor="none", pad=1.5)
                ax.text(c + 0.5, ri + 0.28, well_label, ha="center", va="center",
                        fontsize=7, weight="bold", bbox=label_bg)
                ax.text(c + 0.5, ri + 0.62, "MISSING", ha="center", va="center",
                        fontsize=7, weight="bold", color=MISSING_EDGE, bbox=label_bg)
            elif r:
                note = r.get("Frag1_note", "") or ""
                wrapped = "\n".join(textwrap.wrap(note, width=12)[:3])
                ax.text(c + 0.5, ri + 0.28, well_label, ha="center", va="center",
                        fontsize=7, weight="bold")
                ax.text(c + 0.5, ri + 0.62, wrapped, ha="center", va="center",
                        fontsize=6)

    # legend
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=col, edgecolor="#888888")
               for col in colors.values()]
    labels = list(colors.keys())
    if missing_set:
        handles.append(plt.Rectangle((0, 0), 1, 1, facecolor=MISSING_COLOR,
                                     edgecolor=MISSING_EDGE, hatch="////"))
        labels.append("missing")
    ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, -0.02),
               ncol=min(6, len(labels)), fontsize=8, frameon=False)

    plt.tight_layout()
    print(f"[3/3] Saving plate map -> {out_path}")
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(
        description="Stage 4: GG_plate.csv -> visual 96-well plate map"
    )
    ap.add_argument("--plan", default=str(DEFAULT_PLAN_PATH),
                     help="Path to GG_plate.csv")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR),
                     help="Directory to write the plate map image into")
    ap.add_argument("--title", default="GG assembly plate layout",
                     help="Title printed at the top of the plate map")
    ap.add_argument("--missing", nargs="*", default=[],
                     help="GG output_well values to mark as missing, "
                          "e.g. D01 E01 (same as plating_ID.py)")
    args = ap.parse_args()

    rows = load_plan(Path(args.plan))
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    render_plate(rows, outdir / "GG_plate_layout.png", args.title,
                 missing=args.missing)


if __name__ == "__main__":
    main()
