#!/usr/bin/env python3
"""
ddlA codon-covariation PCR assembly pipeline — Stage 1
=======================================================

Parses the raw IDT plate-spec Excel file (3 x 96-well plates of primers)
into a clean, annotated primer library, then — given a list of desired
mutant loci (WT is always included) — works out exactly which primer
wells to combine, how many PCR reactions are needed per fragment, and
writes an output PCR-reaction plate (column-wise fill: A01, B01, ... H01,
A02, ...).

This is Stage 1 of the pipeline. Its output (PCR_frag_amplification.csv) is meant
to be consumed by the downstream combinatorial Golden Gate assembly step.

Usage:
    python primer_pipeline.py 260:261 323:324 175:228
    python primer_pipeline.py --specs data/my_plates.xlsx --outdir results 260:261

    (WT is always added automatically as the first construct, no need to
    pass it explicitly)

Locus notation on the command line:
    "260:261"  -> an adjacent covariation pair (2 fragments)
    "175:228"  -> an independent, far-apart double locus (3 fragments)
    "8:9"      -> a gene-edge locus (1 fragment, no splice) if configured
                  in LOCUS_OVERRIDES
    Adjacent vs. independent-double is auto-classified by codon distance
    (positions 1 codon apart => adjacent pair); true exceptions to that
    rule are hardcoded in LOCUS_OVERRIDES below.
"""

import argparse
import sys
import re
import math
import csv
from pathlib import Path
from collections import defaultdict

import openpyxl

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------


def _discover_specs_path(inputs_dir="inputs"):
    """Find the plate-spec workbook to use when --specs isn't given.

    Looks in `inputs/` *relative to the current working directory* (i.e.
    your project root — run this script from there, not from inside
    scripts/), not relative to where this .py file lives, since the
    script is meant to be cloned into many different project folders.
    """
    inputs_dir = Path.cwd() / inputs_dir
    if not inputs_dir.is_dir():
        raise FileNotFoundError(
            f"No '{inputs_dir}' directory found relative to your current "
            f"working directory ({Path.cwd()}). Run this script from your "
            f"project root, or pass --specs explicitly."
        )
    candidates = sorted(inputs_dir.glob("*.xlsx"))
    if len(candidates) == 0:
        raise FileNotFoundError(
            f"No .xlsx file found in {inputs_dir}. Drop the plate-spec "
            f"workbook there, or pass --specs explicitly."
        )
    if len(candidates) > 1:
        names = ", ".join(c.name for c in candidates)
        raise FileNotFoundError(
            f"Multiple .xlsx files found in {inputs_dir} ({names}) — "
            f"ambiguous. Pass --specs explicitly to pick one."
        )
    return candidates[0]


DEFAULT_OUTDIR = Path.cwd() / "outputs"

# Wells needed per invariant fragment, per variant reaction — i.e. one
# invariant-fragment PCR rep provides enough template DNA for
# INVARIANT_REPS_PER downstream assembly reactions.
INVARIANT_REPS_PER = 3

# Known exceptions that can't be inferred purely from primer-name adjacency:
#   "gene_edge_single_fragment": the locus is so close to the gene's start
#       that its mutation is carried directly in the Fw cloning primer —
#       there is no internal fragment at all (1 reaction = 1 full-length PCR).
#   direction overrides for independent-double loci where the first site is
#       carried by the Fw primer of Fragment 1 rather than the default Rv.
LOCUS_OVERRIDES = {
    (8, 9): {"type": "gene_edge_single_fragment"},
    (11, 79): {"type": "independent_double", "site_a_direction": "Fw"},
}

WELL_ROWS = "ABCDEFGH"

# If more than HALF_PLATE reactions are planned, a second WT reaction is
# placed at SECOND_WT_WELL (A07 = first well of plate half 2).
HALF_PLATE = 48
SECOND_WT_WELL = "A07"


# ---------------------------------------------------------------------------
# Step 1: parse the raw plate spec file into a structured primer library
# ---------------------------------------------------------------------------

MUT_RE = re.compile(r"(\d+):([ACGT]+)>([ACGT]+)\((MUT|WT),([A-Z\*])\)")
INVARIANT_RE = re.compile(r"^(Fw|Rv)_((?:\(\d+, \d+\)(?:\s*&\s*)?)+)_Frag(\d+)$")
TUPLE_RE = re.compile(r"\((\d+),\s*(\d+)\)")


def parse_name(name):
    """Parse one primer's sequence-name into a structured record fragment."""
    rec = {
        "is_cloning": False,
        "is_invariant_start": False,
        "direction": None,
        "frag_tag": None,
        "locus_tuples": [],
        "positions": [],
        "mutations": [],
    }

    if name.startswith("Clo"):
        rec["is_cloning"] = True
        rec["direction"] = "Fw" if "_Fw_" in name else "Rv"
        return rec

    m = INVARIANT_RE.match(name)
    if m:
        rec["is_invariant_start"] = True
        rec["direction"] = m.group(1)
        rec["frag_tag"] = f"Frag{m.group(3)}"
        rec["locus_tuples"] = [tuple(int(x) for x in t) for t in TUPLE_RE.findall(m.group(2))]
        return rec

    direction, rest = name.split("_", 1)
    rec["direction"] = direction
    for pos, frm, to, tag, aa in MUT_RE.findall(rest):
        rec["mutations"].append(
            {"position": int(pos), "codon_from": frm, "codon_to": to, "tag": tag, "aa": aa}
        )
        rec["positions"].append(int(pos))
    return rec


def load_primer_library(specs_path):
    print(f"[1/4] Reading raw plate specs from: {specs_path}")
    wb = openpyxl.load_workbook(specs_path, data_only=True)
    ws = wb["Plate Specs"]
    rows = list(ws.iter_rows(min_row=2, values_only=True))

    library = []
    for r in rows:
        plate, well, name, seq = r[0], r[5], r[6], r[7]
        parsed = parse_name(name)
        parsed.update({"plate": plate, "well": well, "name": name, "sequence": seq})
        library.append(parsed)

    print(f"      Parsed {len(library)} primers across "
          f"{len(set(x['plate'] for x in library))} plates.")
    return library


def write_primer_library_csv(library, out_path):
    print(f"[2/4] Writing annotated primer library -> {out_path}")
    # aminoacid / WT_codon / MUT_codon are comma-joined in position order
    # (same order as the "positions" column) — position i's amino acid /
    # WT codon / MUT codon are all at index i in their respective columns.
    # A WT-tagged mutation entry has WT_codon == MUT_codon (no change);
    # that equality is how "WT vs MUT at this position" is recoverable
    # without a separate tag column.
    fields = ["plate", "well", "name", "direction", "role", "frag_tag",
              "locus_tuples", "positions", "aminoacid", "WT_codon",
              "MUT_codon", "sequence"]
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for rec in library:
            if rec["is_cloning"]:
                role = "cloning_primer"
            elif rec["is_invariant_start"]:
                role = "invariant_fragment_start"
            else:
                role = "variant_junction_primer"
            w.writerow({
                "plate": rec["plate"], "well": rec["well"], "name": rec["name"],
                "direction": rec["direction"], "role": role,
                "frag_tag": rec["frag_tag"] or "",
                "locus_tuples": ";".join(str(t) for t in rec["locus_tuples"]),
                "positions": ",".join(str(p) for p in rec["positions"]),
                "aminoacid": ", ".join(m["aa"] for m in rec["mutations"]),
                "WT_codon": ", ".join(m["codon_from"] for m in rec["mutations"]),
                "MUT_codon": ", ".join(m["codon_to"] for m in rec["mutations"]),
                "sequence": rec["sequence"],
            })
    print(f"      Done ({len(library)} rows).")


# ---------------------------------------------------------------------------
# Step 2: index the library for lookups
# ---------------------------------------------------------------------------

def build_index(library):
    idx = {
        "cloning_fw": None,
        "cloning_rv": None,
        "invariant_starts": defaultdict(list),   # (locus_tuple, frag_tag) -> [rec, ...]
        "variant_by_positions": defaultdict(list),  # frozenset(positions) -> [rec, ...]
    }
    for rec in library:
        if rec["is_cloning"]:
            if rec["direction"] == "Fw":
                idx["cloning_fw"] = rec
            else:
                idx["cloning_rv"] = rec
        elif rec["is_invariant_start"]:
            for t in rec["locus_tuples"]:
                idx["invariant_starts"][(t, rec["frag_tag"])].append(rec)
        else:
            key = frozenset(rec["positions"])
            if key:
                idx["variant_by_positions"][key].append(rec)
    return idx


def variants_matching(idx, allowed_positions):
    """All variant primers whose mutated-position set is a non-empty
    subset of allowed_positions (covers single-site and combined records)."""
    out = []
    allowed = set(allowed_positions)
    for key, recs in idx["variant_by_positions"].items():
        if key and key.issubset(allowed):
            out.extend(recs)
    return out


def variants_exact(idx, position):
    return idx["variant_by_positions"].get(frozenset([position]), [])


# ---------------------------------------------------------------------------
# Step 3: work out the fragment/reaction plan for one requested locus
# ---------------------------------------------------------------------------

def classify_locus(positions):
    if tuple(positions) in LOCUS_OVERRIDES:
        return LOCUS_OVERRIDES[tuple(positions)]["type"], LOCUS_OVERRIDES[tuple(positions)]
    if len(positions) == 1:
        return "single_site", {}
    p1, p2 = positions
    if abs(p2 - p1) == 1:
        return "adjacent_pair", {}
    return "independent_double", {}


def plan_for_locus(idx, locus_label, positions):
    """Returns a list of reaction dicts: fragment role, reaction type,
    fw/rv source (plate, well), and a human-readable note."""
    reactions = []

    if locus_label == "WT":
        reactions.append({
            "fragment_role": "Full-length", "reaction_type": "invariant",
            "fw_primer": idx["cloning_fw"]["plate"], "fw_well": idx["cloning_fw"]["well"],
            "rv_primer": idx["cloning_rv"]["plate"], "rv_well": idx["cloning_rv"]["well"],
            "note": "WT, full-length single PCR",
        })
        return reactions

    ltype, overrides = classify_locus(positions)

    if ltype == "gene_edge_single_fragment":
        p1, p2 = positions
        fw_variants = variants_matching(idx, {p1, p2})
        for v in fw_variants:
            reactions.append({
                "fragment_role": "Full-length", "reaction_type": "variant",
                "fw_primer": v["plate"], "fw_well": v["well"],
                "rv_primer": idx["cloning_rv"]["plate"], "rv_well": idx["cloning_rv"]["well"],
                "note": "; ".join(f"{m['position']}{m['aa']}({m['codon_to']})" for m in v["mutations"]),
            })
        return reactions

    if ltype == "adjacent_pair":
        p1, p2 = positions
        frag1_variants = variants_matching(idx, {p1, p2})
        for v in frag1_variants:
            reactions.append({
                "fragment_role": "Frag1", "reaction_type": "variant",
                "fw_primer": idx["cloning_fw"]["plate"], "fw_well": idx["cloning_fw"]["well"],
                "rv_primer": v["plate"], "rv_well": v["well"],
                "note": "; ".join(f"{m['position']}{m['aa']}({m['codon_to']})" for m in v["mutations"]),
            })
        n_invariant = math.ceil(len(frag1_variants) / INVARIANT_REPS_PER)
        frag2_starts = idx["invariant_starts"].get(((p1, p2), "Frag2"), [])
        if not frag2_starts:
            print(f"      !! WARNING: no invariant Frag2 start primer found for locus {locus_label}")
        else:
            src = frag2_starts[0]
            for i in range(n_invariant):
                reactions.append({
                    "fragment_role": "Frag2", "reaction_type": "invariant_replicate",
                    "fw_primer": src["plate"], "fw_well": src["well"],
                    "rv_primer": idx["cloning_rv"]["plate"], "rv_well": idx["cloning_rv"]["well"],
                    "note": f"invariant, rep {i+1}/{n_invariant}",
                })
        return reactions

    if ltype == "independent_double":
        p1, p2 = positions
        site_a_dir = overrides.get("site_a_direction", "Rv")
        site_a_variants = variants_exact(idx, p1)
        site_b_variants = variants_exact(idx, p2)

        for v in site_a_variants:
            if site_a_dir == "Fw":
                reactions.append({
                    "fragment_role": "Frag1", "reaction_type": "variant",
                    "fw_primer": v["plate"], "fw_well": v["well"],
                    "rv_primer": "?", "rv_well": "?(Frag1 fixed end not resolved for this locus)",
                    "note": "; ".join(f"{m['position']}{m['aa']}({m['codon_to']})" for m in v["mutations"]),
                })
            else:
                reactions.append({
                    "fragment_role": "Frag1", "reaction_type": "variant",
                    "fw_primer": idx["cloning_fw"]["plate"], "fw_well": idx["cloning_fw"]["well"],
                    "rv_primer": v["plate"], "rv_well": v["well"],
                    "note": "; ".join(f"{m['position']}{m['aa']}({m['codon_to']})" for m in v["mutations"]),
                })

        frag2_starts = idx["invariant_starts"].get(((p1, p2), "Frag2"), [])
        if not frag2_starts:
            print(f"      !! WARNING: no invariant Frag2 start primer found for locus {locus_label}")
        else:
            src = frag2_starts[0]
            for v in site_b_variants:
                reactions.append({
                    "fragment_role": "Frag2", "reaction_type": "variant",
                    "fw_primer": src["plate"], "fw_well": src["well"],
                    "rv_primer": v["plate"], "rv_well": v["well"],
                    "note": "; ".join(f"{m['position']}{m['aa']}({m['codon_to']})" for m in v["mutations"]),
                })

        n_variant_total = len(site_a_variants) + len(site_b_variants)
        n_invariant = math.ceil(n_variant_total / INVARIANT_REPS_PER)
        frag3_starts = idx["invariant_starts"].get(((p1, p2), "Frag3"), [])
        if not frag3_starts:
            print(f"      !! WARNING: no invariant Frag3 start primer found for locus {locus_label}")
        else:
            src = frag3_starts[0]
            for i in range(n_invariant):
                reactions.append({
                    "fragment_role": "Frag3", "reaction_type": "invariant_replicate",
                    "fw_primer": src["plate"], "fw_well": src["well"],
                    "rv_primer": idx["cloning_rv"]["plate"], "rv_well": idx["cloning_rv"]["well"],
                    "note": f"invariant, rep {i+1}/{n_invariant}",
                })
        return reactions

    raise ValueError(f"Don't know how to plan locus {locus_label} (type={ltype})")


# ---------------------------------------------------------------------------
# Step 4: lay reactions out on an output PCR-reaction plate (col-wise fill)
# ---------------------------------------------------------------------------

def well_generator():
    col = 1
    while True:
        for row in WELL_ROWS:
            yield f"{row}{col:02d}"
        col += 1


def parse_locus_arg(arg):
    """'260:261' -> ('260:261', [260, 261]); '11' -> ('11', [11])"""
    positions = [int(x) for x in arg.split(":")]
    return arg, positions


def build_PCR_frag_amplification(loci_args, specs_path, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    library_csv = outdir / "primer_library_annotated.csv"
    plan_csv = outdir / "PCR_frag_amplification.csv"

    library = load_primer_library(specs_path)
    write_primer_library_csv(library, library_csv)
    idx = build_index(library)

    print(f"[3/4] Planning reactions for: WT + {', '.join(loci_args)}")
    all_rows = []

    constructs = [("WT", [])] + [parse_locus_arg(a) for a in loci_args]
    for label, positions in constructs:
        reactions = plan_for_locus(idx, label, positions)
        n_var = sum(1 for r in reactions if r["reaction_type"] == "variant")
        n_inv = sum(1 for r in reactions if r["reaction_type"] in ("invariant_replicate", "invariant"))
        print(f"      {label}: {len(reactions)} PCR reaction(s) "
              f"({n_var} variant, {n_inv} invariant reps)")
        for r in reactions:
            r["locus"] = label
            all_rows.append(r)

    # --- Second WT for the right half of the plate ---
    # If reactions spill past column 6 (48 wells), put an extra WT in A07
    # (the 49th well in column-wise fill) and shift the rest down by one.
    if len(all_rows) > HALF_PLATE:
        wt2 = dict(plan_for_locus(idx, "WT", [])[0])
        wt2["locus"] = "WT"
        wt2["note"] = "WT, full-length single PCR (2nd WT, plate half 2)"
        all_rows.insert(HALF_PLATE, wt2)
        print(f"      WT: +1 extra PCR reaction in {SECOND_WT_WELL} "
              f"({len(all_rows) - 1} reactions > {HALF_PLATE})")

    wells = well_generator()
    for r in all_rows:
        r["output_well"] = next(wells)
    if len(all_rows) > HALF_PLATE:
        assert all_rows[HALF_PLATE]["output_well"] == SECOND_WT_WELL

    # --- Safety check: ensure we do not exceed 96 wells ---
    # Runs BEFORE the file is opened for writing, so a plan that doesn't
    # fit on one plate never gets written to disk at all.
    if len(all_rows) > 96:
        print(f"ERROR: {len(all_rows)} reactions requested — exceeds the "
              f"96-well limit of a single plate! No plan file was written.")
        sys.exit(1)

    print(f"[4/4] Writing assembly plan -> {plan_csv} ({len(all_rows)} reactions total)")
    fields = ["output_well", "locus", "fragment_role", "reaction_type",
              "fw_primer", "fw_well", "rv_primer", "rv_well", "note"]
    with open(plan_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in all_rows:
            w.writerow({k: r[k] for k in fields})

    return all_rows


def main():
    ap = argparse.ArgumentParser(description="ddlA PCR primer-selection pipeline (Stage 1)")
    ap.add_argument("loci", nargs="*", default=["260:261", "323:324", "175:228"],
                     help="Loci to build, e.g. 260:261 323:324 175:228 "
                          "(WT is always included automatically)")
    ap.add_argument("--specs", default=None,
                     help="Path to the plate-specs .xlsx file. If omitted, "
                          "auto-discovers the single .xlsx in ./inputs/ "
                          "(relative to your current directory).")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR),
                     help="Directory to write primer_library_annotated.csv "
                          "and PCR_frag_amplification.csv into (default: "
                          "./outputs relative to your current directory)")
    args = ap.parse_args()
    specs_path = args.specs or _discover_specs_path()
    build_PCR_frag_amplification(args.loci, specs_path, args.outdir)


if __name__ == "__main__":
    main()
