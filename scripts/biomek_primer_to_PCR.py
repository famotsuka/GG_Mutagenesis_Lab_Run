#!/usr/bin/env python3
"""
ddlA codon-covariation PCR assembly pipeline — Stage 2
=======================================================

Converts Stage 1's `PCR_frag_amplification.csv` (one row per PCR reaction:
a Fw source well + a Rv source well -> one destination well) into a Biomek
liquid-handler picklist (one row per individual pipetting transfer).

Each input reaction becomes exactly TWO output rows — a Fw-primer transfer
and a Rv-primer transfer — both aimed at the SAME destination well, because
both rows are read off the SAME input row. That's what keeps the Fw/Rv
pairing correct: the pairing was already locked in when Stage 1 built
PCR_frag_amplification.csv, and this script never re-derives or re-matches
primers, it only melts 1 row -> 2 rows. If that link were ever broken (e.g.
by sorting the two output rows independently before this script ran), wrong
primer pairs could end up in the same well — so this script does its own
validation pass over the whole plan file, and refuses to write anything if
it finds a problem, rather than writing a partially-wrong picklist.

Usage:
    python biomek_primer_to_PCR.py
    python biomek_primer_to_PCR.py --plan outputs/PCR_frag_amplification.csv --outdir outputs/Biomek
"""

import argparse
import csv
import sys
from pathlib import Path

PRIMER_VOLUME = 3  # uL, flat volume for every Fw and every Rv transfer
DESTINATION_PLATE_NAME = "PCR_frag_reaction"
MAX_WELLS_PER_PLATE = 96

DEFAULT_PLAN_PATH = Path.cwd() / "outputs" / "PCR_frag_amplification.csv"
DEFAULT_OUTDIR = Path.cwd() / "outputs" / "Biomek"


def clean_name(text):
    """Make a Name cell safe for the Biomek import: no commas and no
    double quotes. The csv module wraps any cell containing a comma in
    quotes (e.g. "WT_Full-length_WT, full-length single PCR"), and the
    Biomek import does not accept quoted cells. Commas become spaces,
    quotes are dropped, and runs of whitespace are collapsed."""
    text = text.replace('"', "").replace(",", " ")
    return " ".join(text.split())


def load_plan(plan_path):
    print(f"[1/3] Reading PCR reaction plan from: {plan_path}")
    if not plan_path.is_file():
        raise FileNotFoundError(
            f"Plan file not found: {plan_path}. Run primer_pipeline.py "
            f"first, or pass --plan explicitly."
        )
    with open(plan_path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    print(f"      Loaded {len(rows)} PCR reaction(s).")
    return rows


def validate_plan(rows):
    """Fail loud, fail before writing anything, on anything that would
    put a wrong or unresolved primer into a well."""
    print("[2/3] Validating plan before generating transfers...")
    problems = []

    if len(rows) > MAX_WELLS_PER_PLATE:
        problems.append(
            f"Plan has {len(rows)} reactions, which exceeds the "
            f"{MAX_WELLS_PER_PLATE}-well capacity of a single destination "
            f"plate. This script only targets one destination plate — "
            f"split the request upstream in primer_pipeline.py."
        )

    seen_wells = {}
    required = ["output_well", "locus", "fw_primer", "fw_well", "rv_primer", "rv_well"]
    for i, r in enumerate(rows, start=2):  # +2: header is row 1
        for field in required:
            val = (r.get(field) or "").strip()
            if not val or "?" in val:
                problems.append(
                    f"Row {i} (locus={r.get('locus')}, well={r.get('output_well')}): "
                    f"unresolved or missing '{field}' = {val!r}. This reaction's "
                    f"primer pairing was never fully resolved upstream — refusing "
                    f"to generate a transfer for it."
                )
        well = r.get("output_well")
        if well in seen_wells:
            problems.append(
                f"Row {i}: destination well {well} is already used by row "
                f"{seen_wells[well]} (locus={rows[seen_wells[well]-2]['locus']}) "
                f"— two different reactions can't share one destination well."
            )
        else:
            seen_wells[well] = i

    if problems:
        print(f"      Found {len(problems)} problem(s):")
        for p in problems:
            print(f"      !! {p}")
        raise ValueError(
            "Plan failed validation — no picklist was written. Fix the "
            "issues above (likely in primer_pipeline.py's locus handling) "
            "and regenerate PCR_frag_amplification.csv."
        )
    print("      OK — every reaction has a fully-resolved Fw/Rv pair "
          "and a unique destination well.")


def build_picklist(rows, volume=PRIMER_VOLUME):
    print(f"[3/3] Building Biomek picklist (2 transfers per reaction, "
          f"{volume:g} uL each)...")
    picklist = []
    for r in rows:
        # Name tracks the fragment (locus, role, and the specific mutation/
        # rep it represents) so the same identifier can be carried through
        # to the next (combinatorial assembly) stage. Both the Fw and Rv
        # transfer of one reaction share this Name, since they're two
        # halves of the same fragment landing in the same destination well.
        name = clean_name(
            f"{r.get('locus','')}_{r.get('fragment_role','')}_{r.get('note','')}"
        )
        dest_well = r["output_well"]
        picklist.append({
            "Name": name,
            "Source Plate": r["fw_primer"],
            "Source Well": r["fw_well"],
            "Destination Plate": DESTINATION_PLATE_NAME,
            "Destination Well": dest_well,
            "Volume": f"{volume:g}",
        })
        picklist.append({
            "Name": name,
            "Source Plate": r["rv_primer"],
            "Source Well": r["rv_well"],
            "Destination Plate": DESTINATION_PLATE_NAME,
            "Destination Well": dest_well,
            "Volume": f"{volume:g}",
        })
    print(f"      Built {len(picklist)} transfer rows from {len(rows)} reactions.")
    return picklist


def write_picklist(picklist, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / "biomek_primer_to_PCR.csv"
    fields = ["Name", "Source Plate", "Source Well",
              "Destination Plate", "Destination Well", "Volume"]
    with open(out_path, "w", newline="") as fh:
        # QUOTE_NONE: the Biomek import can't read quoted cells, so if any
        # cell ever contained a comma the writer errors out here instead of
        # silently wrapping it in quotes.
        w = csv.DictWriter(fh, fieldnames=fields, quoting=csv.QUOTE_NONE,
                           escapechar=None)
        w.writeheader()
        w.writerows(picklist)
    print(f"      Written -> {out_path}")
    return out_path


def main():
    ap = argparse.ArgumentParser(
        description="Stage 2: PCR_frag_amplification.csv -> Biomek primer picklist"
    )
    ap.add_argument("--plan", default=str(DEFAULT_PLAN_PATH),
                     help="Path to PCR_frag_amplification.csv (default: "
                          "./outputs/PCR_frag_amplification.csv relative "
                          "to your current directory)")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR),
                     help="Directory to write the Biomek picklist into "
                          "(default: ./outputs/Biomek)")
    ap.add_argument("--volume", type=float, default=PRIMER_VOLUME,
                     help=f"Volume in uL for every Fw and Rv transfer "
                          f"(default: {PRIMER_VOLUME:g})")
    args = ap.parse_args()

    rows = load_plan(Path(args.plan))
    validate_plan(rows)
    picklist = build_picklist(rows, volume=args.volume)
    write_picklist(picklist, args.outdir)


if __name__ == "__main__":
    main()
