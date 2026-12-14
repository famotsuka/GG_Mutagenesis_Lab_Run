#!/usr/bin/env python3
"""
ddlA codon-covariation PCR assembly pipeline — Stage 3
=======================================================

Takes Stage 1's `PCR_frag_amplification.csv` (one row per amplified
fragment, already sitting in its own well on the "PCR_frag_reaction"
plate after Stage 2's Biomek transfer) and works out how those fragment
wells combine into Golden Gate assembly reactions — i.e. which wells to
pipette together to reconstitute each full-length construct.

Writes two files:
  - GG_plate.csv     human-readable: one row per GG assembly, showing
                     which source well(s) feed it and the mutation at
                     each fragment, for eyeballing before you commit.
  - frags_to_GG.csv  the Biomek transfer list (one row per fragment-well
                     -> GG-well pipetting action), volume 3.uL.

Combining rules per locus type:
  - WT / gene-edge single fragment: 1 source well -> 1 GG well directly
    (nothing to combine, still tracked/transferred for consistency).
  - Adjacent-pair loci (2 fragments): every Frag1 variant is a distinct
    final mutant. It's combined with an invariant Frag2 rep, grouped in
    batches of 3 variants per rep (matching how many reps Stage 1 made).
  - Independent double-locus loci (3 fragments, e.g. 11:79, 23:105,
    175:228): FULL FACTORIAL across Frag1 x Frag2 — every Frag1 option
    combined with every Frag2 option — EXCEPT the WT+WT combination,
    which is deliberately excluded (it's identical to the standalone WT
    construct already made). This naturally yields both single-mutant
    scans and every double mutant in one rule. Frag3 (fully invariant
    closer) is distributed round-robin, one rep per up to 3 assemblies,
    same as the adjacent-pair rule.

    --three-frag-mode scan makes only the single-site assemblies
    (n1+n2-2). Use the same mode as primer_to_PCR.py, which sizes the
    PCRs for it: in factorial mode it makes extra replicate wells
    (reaction_type 'variant_replicate', same variant_id) for site options
    drawn more than 3 times, and this script spreads the draws over them.

    The WT option at each site is read from the ' WT' mark Stage 1 puts at
    the end of its note. For older plan files without that mark, the
    script asks which well is WT.

WT interleaving: rather than appearing once at the start, the WT
construct is re-inserted as a repeated control (same source well every
time) in fixed blocks of non-WT assemblies (default: 2 mutants, WT, 2 more
mutants, repeating), landing
at regular, predictable positions on the plate.

Usage:
    python frags_to_GG.py
    python frags_to_GG.py --plan outputs/PCR_frag_amplification.csv --outdir outputs
"""

import argparse
import csv
import sys
from pathlib import Path
from collections import defaultdict

GG_VOLUME = 3  # uL, flat volume for every fragment transfer into a GG well
SOURCE_PLATE_NAME = "PCR_frag_reaction"   # must match Stage 2's destination plate name
DEST_PLATE_NAME = "GG_reaction"
REPS_GROUP_SIZE = 3  # how many downstream assemblies one invariant rep well supports

DEFAULT_PLAN_PATH = Path.cwd() / "outputs" / "PCR_frag_amplification.csv"
DEFAULT_OUTDIR = Path.cwd() / "outputs"
DEFAULT_BIOMEK_OUTDIR = Path.cwd() / "outputs" / "Biomek"

WELL_ROWS = "ABCDEFGH"

def clean_name(text):
    return " ".join(text.replace('"', "").replace(",", " ").split())

def well_generator():
    col = 1
    while True:
        for row in WELL_ROWS:
            yield f"{row}{col:02d}"
        col += 1


def load_plan(plan_path):
    print(f"[1/5] Reading PCR reaction plan from: {plan_path}")
    if not plan_path.is_file():
        raise FileNotFoundError(
            f"Plan file not found: {plan_path}. Run primer_pipeline.py "
            f"first, or pass --plan explicitly."
        )
    with open(plan_path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    print(f"      Loaded {len(rows)} fragment reaction(s).")
    return rows


def group_by_locus(rows):
    by_locus = defaultdict(list)
    for r in rows:
        by_locus[r["locus"]].append(r)
    return by_locus


def prompt_choice(prompt_text, options):
    """options: list of row dicts. Ask the user to pick one by index,
    re-prompting on invalid input. Returns the chosen row dict."""
    print(prompt_text)
    for i, r in enumerate(options, start=1):
        print(f"      [{i}] well={r['output_well']}  note={r['note']}")
    while True:
        raw = input(f"      Enter 1-{len(options)}: ").strip()
        if raw.isdigit() and 1 <= int(raw) <= len(options):
            return options[int(raw) - 1]
        print(f"      Not a valid choice, try again.")


def plan_locus(locus, rows, three_frag_mode="factorial"):
    """Returns a list of assembly dicts:
       {"locus", "fragments": [(fragment_role, well, note), ...]}
    """
    roles_present = set(r["fragment_role"] for r in rows)

    # --- WT / single-fragment (no combination needed) ---
    # One assembly PER full-length reaction. WT has a single row, but gene-edge
    # loci (e.g. 8:9) have many (one per Fw-primer variant), and each is its
    # own construct — taking only rows[0] silently dropped all the others.
    if roles_present == {"Full-length"}:
        return [{"locus": locus,
                 "fragments": [("Full-length", r["output_well"], r["note"])]}
                for r in rows]

    # --- Adjacent-pair locus: 2 fragments ---
    if roles_present == {"Frag1", "Frag2"}:
        frag1_variants = [r for r in rows if r["fragment_role"] == "Frag1"
                           and r["reaction_type"] == "variant"]
        frag2_reps = [r for r in rows if r["fragment_role"] == "Frag2"
                      and r["reaction_type"] == "invariant_replicate"]
        if not frag2_reps:
            raise ValueError(f"Locus {locus}: no invariant Frag2 rep found — can't assemble.")

        assemblies = []
        for i, v in enumerate(frag1_variants):
            rep = frag2_reps[i // REPS_GROUP_SIZE]
            assemblies.append({
                "locus": locus,
                "fragments": [
                    ("Frag1", v["output_well"], v["note"]),
                    ("Frag2", rep["output_well"], rep["note"]),
                ],
            })
        return assemblies

    # --- Independent double-locus: 3 fragments ---
    if roles_present == {"Frag1", "Frag2", "Frag3"}:
        frag1_variants = [r for r in rows if r["fragment_role"] == "Frag1"
                           and r["reaction_type"] == "variant"]
        frag2_variants = [r for r in rows if r["fragment_role"] == "Frag2"
                           and r["reaction_type"] == "variant"]
        frag3_reps = [r for r in rows if r["fragment_role"] == "Frag3"
                      and r["reaction_type"] == "invariant_replicate"]
        if not frag3_reps:
            raise ValueError(f"Locus {locus}: no invariant Frag3 rep found — can't assemble.")

        # WT option per site: Stage 1 now marks it with ' WT' at the end of
        # the note (from the IDT (WT,...) tag). Older plans lack the mark,
        # so fall back to asking.
        def pick_wt(role, options):
            marked = [r for r in options
                      if (r.get("variant_id") or r["note"]).endswith(" WT")]
            if len(marked) == 1:
                print(f"      {locus} {role}: WT option is {marked[0]['output_well']} "
                      f"({marked[0]['note']}), from the primer's WT tag.")
                return marked[0]
            if len(marked) == 0:
                print(f"\n      Locus {locus}: no WT-tagged {role} option in the plan — "
                      f"please confirm which well is WT.")
            return prompt_choice(f"      {role} options for locus {locus} — which is WT?", options)
        wt1 = pick_wt("Frag1", frag1_variants)
        wt2 = pick_wt("Frag2", frag2_variants)

        # Replicate PCR wells of the same site option (reaction_type
        # 'variant_replicate', same variant_id). Each well serves at most
        # REPS_GROUP_SIZE GG draws, like the invariant reps.
        def pool(primary):
            vid = primary.get("variant_id") or ""
            reps = [r for r in rows if r["reaction_type"] == "variant_replicate"
                    and r["fragment_role"] == primary["fragment_role"]
                    and vid and r.get("variant_id") == vid]
            return [primary] + reps
        pools = {r["output_well"]: pool(r) for r in frag1_variants + frag2_variants}
        draws = defaultdict(int)

        def draw(primary):
            wells = pools[primary["output_well"]]
            k = draws[primary["output_well"]]
            draws[primary["output_well"]] += 1
            if k // REPS_GROUP_SIZE >= len(wells):
                raise ValueError(
                    f"Locus {locus}: {primary['note']} is needed in more than "
                    f"{len(wells) * REPS_GROUP_SIZE} assemblies but only "
                    f"{len(wells)} PCR well(s) were made. Regenerate the plan "
                    f"with primer_to_PCR.py --three-frag-mode {three_frag_mode}.")
            w = wells[k // REPS_GROUP_SIZE]
            return (primary["fragment_role"], w["output_well"], w["note"])

        # mode "scan" (default): single-site scans only — each non-WT Frag1
        #   with WT Frag2, and WT Frag1 with each non-WT Frag2 (n1+n2-2
        #   assemblies). This is what Stage 1 sized the Frag3 reps for.
        # mode "factorial": every Frag1 x Frag2 combination except WT+WT
        #   (n1*n2-1), i.e. the scans plus all double mutants.
        is_wt1 = lambda v: v["output_well"] == wt1["output_well"]
        is_wt2 = lambda v: v["output_well"] == wt2["output_well"]
        assemblies = []
        for v1 in frag1_variants:
            for v2 in frag2_variants:
                if is_wt1(v1) and is_wt2(v2):
                    continue
                if three_frag_mode == "scan" and not (is_wt1(v1) or is_wt2(v2)):
                    continue
                assemblies.append({
                    "locus": locus,
                    "fragments": [draw(v1), draw(v2)],
                })

        # Distribute the invariant Frag3 closer round-robin, one rep per
        # up to REPS_GROUP_SIZE assemblies (same rule as adjacent-pair Frag2).
        # NOTE: Stage 1 sizes the number of Frag3 reps off (n1+n2) — enough
        # for the scan-only design, not off (n1*n2-1) — what full-factorial
        # actually needs. For 2 options per site these happen to coincide;
        # for 3+ options per site they can diverge, so this errors loudly
        # instead of silently over-drawing a rep well past what was made.
        needed_reps = -(-len(assemblies) // REPS_GROUP_SIZE)  # ceil div
        if needed_reps > len(frag3_reps):
            raise ValueError(
                f"Locus {locus}: {three_frag_mode} assembly needs {len(assemblies)} "
                f"GG reactions ({needed_reps} Frag3 reps of {REPS_GROUP_SIZE} "
                f"draws each), but Stage 1 only made {len(frag3_reps)} Frag3 "
                f"rep(s) (it sizes reps off n1+n2, not the full-factorial "
                f"count). Regenerate the plan with primer_to_PCR.py "
                f"--three-frag-mode {three_frag_mode}, or use the same mode here "
                f"as the plan was made with."
            )
        wt_wells1 = {r["output_well"] for r in pools[wt1["output_well"]]}
        wt_wells2 = {r["output_well"] for r in pools[wt2["output_well"]]}
        n_double = sum(1 for a in assemblies
                       if a["fragments"][0][1] not in wt_wells1
                       and a["fragments"][1][1] not in wt_wells2)
        print(f"      {locus} ({three_frag_mode}): {len(assemblies) - n_double} "
              f"single-site + {n_double} double-mutant assemblies.")
        for i, a in enumerate(assemblies):
            rep = frag3_reps[i // REPS_GROUP_SIZE]
            a["fragments"].append(("Frag3", rep["output_well"], rep["note"]))
        return assemblies

    raise ValueError(f"Locus {locus}: unrecognized fragment-role combination {roles_present}")


def interleave_wt(assemblies, block_size=5, wt_before=2):
    """Pull the WT assembly out of the sequential stream, then re-insert a
    repeated WT transfer (same source well every time) in fixed BLOCKS of
    non-WT assemblies: within each block of `block_size` mutants, WT is
    placed right after the first `wt_before` of them. Every assembly
    (mutant or WT) is tagged with a 1-indexed "block" number, so the block
    boundaries are visible in GG_plate.csv for downstream analysis.

    e.g. block_size=5, wt_before=2 -> mut, mut, WT, mut, mut, mut | mut,
    mut, WT, mut, mut, mut | ... i.e. blocks of 6 total wells (5 mutants +
    1 WT) with WT sitting at position 3 of each block.

    A final partial block (fewer than block_size mutants left) still gets
    its own WT after its first wt_before mutants (or after all of them, if
    fewer than wt_before remain).
    """
    # All WT source reactions (A01, plus A07 when Stage 1 made a 2nd WT).
    wt_sources = [a for a in assemblies if a["locus"] == "WT"]
    others = [a for a in assemblies if a["locus"] != "WT"]
    if not wt_sources or block_size <= 0 or wt_before <= 0:
        for a in assemblies:
            a["block"] = 1
        return assemblies

    n_blocks = -(-len(others) // block_size)  # ceil div

    # Split the WT copies into contiguous, near-equal chunks, one per WT
    # source well, in source order: first chunk of blocks draws from A01,
    # next chunk from A07. Extra copy (odd count) goes to the last source.
    k = len(wt_sources)
    base, extra = divmod(n_blocks, k)
    source_for_block = []
    for i, src in enumerate(wt_sources):
        source_for_block += [src] * (base + (1 if i >= k - extra else 0))

    def wt_copy(src):
        return {"locus": "WT", "fragments": list(src["fragments"])}

    interleaved = []
    for block_num, start in enumerate(range(0, len(others), block_size), start=1):
        block = others[start:start + block_size]
        src = source_for_block[block_num - 1]
        block_items = block[:wt_before] + [wt_copy(src)] + block[wt_before:]
        for item in block_items:
            item["block"] = block_num
        interleaved.extend(block_items)

    split = ", ".join(
        f"{source_for_block.count(s)} from {s['fragments'][0][1]}" for s in wt_sources
    )
    print(f"      Interleaved {n_blocks} WT control well(s) in blocks of "
          f"{block_size} mutants + 1 WT (WT after the first {wt_before} "
          f"mutants of each block): {split}.")
    return interleaved


def build_gg_plan(rows, wt_block_size=5, wt_before=2, three_frag_mode="factorial"):
    print("[2/5] Grouping fragments by locus and planning assemblies...")
    by_locus = group_by_locus(rows)
    all_assemblies = []
    # WT first internally (doesn't matter — it's pulled out and
    # re-interleaved next), then everything else in file order.
    ordered_loci = sorted(by_locus.keys(), key=lambda l: (l != "WT",))
    for locus in ordered_loci:
        assemblies = plan_locus(locus, by_locus[locus], three_frag_mode)
        used = {(role, well) for a in assemblies for role, well, _ in a["fragments"]}
        dropped = [r for r in by_locus[locus]
                   if r["reaction_type"] == "variant"
                   and (r["fragment_role"], r["output_well"]) not in used]
        if dropped:
            raise ValueError(
                f"Locus {locus}: {len(dropped)} variant fragment(s) were PCR'd "
                f"but never used in any assembly (wells: "
                f"{', '.join(r['output_well'] for r in dropped)}). Refusing to "
                f"continue rather than silently dropping constructs."
            )
        print(f"      {locus}: {len(assemblies)} GG assembly(ies)")
        all_assemblies.extend(assemblies)

    all_assemblies = interleave_wt(all_assemblies, wt_block_size, wt_before)

    if len(all_assemblies) > 96:
        print(f"ERROR: {len(all_assemblies)} GG assemblies requested — exceeds "
              f"the 96-well limit of a single plate! No files were written.")
        sys.exit(1)

    wells = well_generator()
    for a in all_assemblies:
        a["output_well"] = next(wells)
    return all_assemblies


def write_gg_plate_csv(assemblies, out_path):
    print(f"[3/5] Writing human-readable GG plate -> {out_path}")
    fields = ["Block", "output_well", "locus",
              "Frag1", "Frag1_note", "Frag2", "Frag2_note", "Frag3", "Frag3_note"]
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for a in assemblies:
            row = {"Block": f"{a.get('block', 1):02d}",
                   "output_well": a["output_well"], "locus": a["locus"],
                   "Frag1": "", "Frag1_note": "", "Frag2": "", "Frag2_note": "",
                   "Frag3": "", "Frag3_note": ""}
            for role, well, note in a["fragments"]:
                key = "Frag1" if role in ("Frag1", "Full-length") else role
                row[key] = well
                row[f"{key}_note"] = note
            w.writerow(row)
    print(f"      Done ({len(assemblies)} rows).")


def build_and_write_biomek(assemblies, out_path):
    print(f"[4/5] Building Biomek transfer list...")
    picklist = []
    for a in assemblies:
        for role, well, note in a["fragments"]:
            picklist.append({
                "Name": clean_name(f"{a['locus']}_{role}_{note}"),
                "Source Plate": SOURCE_PLATE_NAME,
                "Source Well": well,
                "Destination Plate": DEST_PLATE_NAME,
                "Destination Well": a["output_well"],
                "Volume": GG_VOLUME,
            })
    print(f"[5/5] Writing Biomek transfer list -> {out_path} ({len(picklist)} transfers)")
    fields = ["Name", "Source Plate", "Source Well",
              "Destination Plate", "Destination Well", "Volume"]
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(picklist)


def main():
    ap = argparse.ArgumentParser(
        description="Stage 3: PCR_frag_amplification.csv -> Golden Gate assembly plan"
    )
    ap.add_argument("--plan", default=str(DEFAULT_PLAN_PATH),
                     help="Path to PCR_frag_amplification.csv")
    ap.add_argument("--outdir", default=str(DEFAULT_OUTDIR),
                     help="Directory to write GG_plate.csv into")
    ap.add_argument("--biomek-outdir", default=str(DEFAULT_BIOMEK_OUTDIR),
                     help="Directory to write frags_to_GG.csv into")
    ap.add_argument("--wt-block-size", type=int, default=5,
                     help="Number of MUTANTS per block for WT interleaving "
                          "(default: 5, giving 6-well blocks: 5 mutants + "
                          "1 WT). Set to 0 to disable interleaving (WT "
                          "appears once, first).")
    ap.add_argument("--wt-before", type=int, default=2,
                     help="How many mutants precede the WT within each "
                          "block (default: 2, so blocks read "
                          "mut,mut,WT,mut,mut,mut,...).")
    ap.add_argument("--three-frag-mode", choices=["scan", "factorial"],
                     default="factorial",
                     help="For 3-fragment loci (11:79, 23:105, 175:228): "
                          "'factorial' (default) = every site-A x site-B "
                          "combination except WT+WT; 'scan' = single-site "
                          "mutants only. Use the same mode as primer_to_PCR.py.")
    args = ap.parse_args()

    rows = load_plan(Path(args.plan))
    assemblies = build_gg_plan(rows, wt_block_size=args.wt_block_size, wt_before=args.wt_before,
                               three_frag_mode=args.three_frag_mode)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    biomek_outdir = Path(args.biomek_outdir)
    biomek_outdir.mkdir(parents=True, exist_ok=True)

    write_gg_plate_csv(assemblies, outdir / "GG_plate.csv")
    build_and_write_biomek(assemblies, biomek_outdir / "frags_to_GG.csv")


if __name__ == "__main__":
    main()
