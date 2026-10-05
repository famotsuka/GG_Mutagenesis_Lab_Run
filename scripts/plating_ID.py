#!/usr/bin/env python3
"""
Generate FACS plating IDs from a GG_plate.csv file.

Usage:
    python scripts/plating_ID.py outputs/GG_plate.csv \
        --date 261001 \
        --block_range 1-3 \
        --missing D01 E01 \
        --replicates 4 \
        --time 2h
"""

import argparse
import sys
import pandas as pd

# ---------------------------------------------------------------------------
# Well generators
# ---------------------------------------------------------------------------

ROWS_96 = list("ABCDEFGH")      # 8 rows
ROWS_24 = list("ABCD")          # 4 rows


def well_96(index: int) -> str:
    """Column-major 96-well position (0-indexed)."""
    col = index // 8 + 1
    row = ROWS_96[index % 8]
    return f"{row}{col:02d}"


def well_24(index: int) -> str:
    """Column-major 24-well position (0-indexed)."""
    col = index // 4 + 1
    row = ROWS_24[index % 4]
    return f"{row}{col:02d}"


# ---------------------------------------------------------------------------
# Sample name extraction
# ---------------------------------------------------------------------------

def sample_name(row: pd.Series) -> str:
    """Derive the human-readable sample label from a GG_plate row."""
    if row["locus"] == "WT":
        return "WT"
    # Use Frag1_note; strip trailing fragment-counter suffixes like '; rep 1/4'
    note = str(row["Frag1_note"]).strip()
    # Remove '; rep N/N' annotations added by some entries
    import re
    note = re.sub(r";\s*rep\s+\d+/\d+", "", note, flags=re.IGNORECASE).strip()
    # If there are additional frags with their own notes, append them
    for frag_note_col in ["Frag2_note", "Frag3_note"]:
        if frag_note_col in row.index:
            val = str(row[frag_note_col]) if pd.notna(row.get(frag_note_col)) else ""
            val = re.sub(r";\s*rep\s+\d+/\d+", "", val, flags=re.IGNORECASE).strip()
            if val and val.lower() not in ("nan", ""):
                note = f"{note}; {val}"
    return note


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description="Generate FACS plating IDs.")
    p.add_argument("csv", help="Path to GG_plate.csv")
    p.add_argument("--date", required=True, help="Date stamp, e.g. 261001")
    p.add_argument("--block_range", required=True,
                   help="Block range, e.g. 1-3 or 1-1")
    p.add_argument("--missing", nargs="*", default=[],
                   help="output_well values to mark as missing, e.g. D01 E01")
    p.add_argument("--replicates", type=int, required=True,
                   help="Number of replicates per sample")
    p.add_argument("--time", required=True, help="Time label, e.g. 2h")
    return p.parse_args()


def main():
    args = parse_args()

    # Parse block range
    try:
        start_block, end_block = [int(x) for x in args.block_range.split("-")]
    except ValueError:
        sys.exit("ERROR: --block_range must be in format START-END, e.g. 1-3")

    # Load CSV
    try:
        df = pd.read_csv(args.csv)
    except FileNotFoundError:
        sys.exit(f"ERROR: File not found: {args.csv}")

    required_cols = {"Block", "output_well", "locus", "Frag1_note"}
    if not required_cols.issubset(df.columns):
        sys.exit(f"ERROR: CSV missing columns: {required_cols - set(df.columns)}")

    # Filter blocks
    mask = (df["Block"] >= start_block) & (df["Block"] <= end_block)
    selected = df[mask]  # keep original index: agar well position is global across blocks

    if selected.empty:
        sys.exit(f"ERROR: No rows found for block range {args.block_range}")

    missing_set = set(args.missing)

    # Build output rows
    records = []
    facs_index = 0  # global counter across all samples × replicates

    for sample_idx, row in selected.iterrows():
        gg_well = row["output_well"]
        agar_well = well_24(sample_idx % 24)  # new agar plate every 24 samples (4 blocks)
        is_missing = gg_well in missing_set
        sname = "missing" if is_missing else sample_name(row)

        for rep in range(1, args.replicates + 1):
            facs_w = well_96(facs_index)
            facs_index += 1

            if is_missing:
                id_str = "missing"
            else:
                id_str = f"{args.date}_{facs_w}_{sname}_{args.time}_Rep{rep:02d}"

            records.append({
                "Original GG well": gg_well,
                "Agar plate Well":  agar_well,
                "Date":             args.date,
                "FACS_well":        facs_w,
                "Sample":           sname,
                "time":             args.time,
                "Rep":              rep,
                "ID":               id_str,
            })

    out = pd.DataFrame(records)

    # Write output
    block_label = args.block_range.replace("-", "_")
    out_path = f"outputs/plating_{args.date}_blocks{block_label}.csv"
    out.to_csv(out_path, index=False)
    print(f"Wrote {len(out)} rows to {out_path}")


if __name__ == "__main__":
    main()
