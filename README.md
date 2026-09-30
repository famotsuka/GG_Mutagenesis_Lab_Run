# ddlA Golden Gate mutagenesis pipeline

Three scripts that take the raw IDT plate-spec file for the ddlA
codon-covariation primer library and turn it into ready-to-run Biomek
liquid-handler picklists, from individual primer wells all the way to
combined Golden Gate assembly reactions.

```
inputs/   -> your plate-spec .xlsx for this experiment (git-ignored)
outputs/  -> everything the scripts generate (git-ignored)
scripts/  -> the pipeline itself (this is what's version-controlled)
```

Each experiment folder (a clone of this repo) supplies its own
`inputs/` and generates its own `outputs/` — those aren't tracked in
git since they're specific to one run, not to the tool.

## Stage 1 — `scripts/primer_to_PCR.py`

Parses the plate-spec workbook into an annotated primer library, then
works out which primer wells to pair per PCR reaction for a requested
set of mutant loci (WT is always included).

```bash
python scripts/primer_to_PCR.py 260:261 323:324 175:228
```

- Auto-discovers the single `.xlsx` in `./inputs/` (or pass `--specs`).
- Writes `outputs/primer_library_annotated.csv` and
  `outputs/PCR_frag_amplification.csv`.
- Aborts (no file written) if the plan would need more than 96 wells.

Locus notation: `pos1:pos2` for a pair, or a single `pos`. Adjacent
pairs (1 codon apart) get 2-fragment handling; far-apart pairs get
3-fragment "independent double locus" handling — see the exceptions
hardcoded in `LOCUS_OVERRIDES` at the top of the script.

## Stage 2 — `scripts/biomek_primer_to_PCR.py`

Converts `PCR_frag_amplification.csv` (one row per PCR reaction) into a
Biomek picklist (one row per pipetting transfer — Fw and Rv primer,
each 3.5 uL, into the same destination well).

```bash
python scripts/biomek_primer_to_PCR.py
```

- Reads `outputs/PCR_frag_amplification.csv` by default.
- Validates every reaction has a fully-resolved Fw/Rv pair and a
  unique destination well before writing anything.
- Writes `outputs/Biomek/biomek_primer_to_PCR.csv`.

## Stage 3 — `scripts/frags_to_GG.py`

Combines the individually-amplified fragment wells (now sitting on the
physical `PCR_frag_reaction` plate) into Golden Gate assembly reactions.

```bash
python scripts/frags_to_GG.py
```

- Adjacent-pair loci: each Frag1 variant + its invariant Frag2 rep.
- Independent double-locus loci (e.g. 175:228): **full factorial**
  across Frag1 x Frag2 (every combination), except the WT+WT pair,
  which is skipped as redundant with the standalone WT construct.
  This yields both single-mutant scans and the double mutant.
  **Interactive**: for every such locus, you'll be asked in the
  terminal which well is the WT choice at each site — the plan file
  alone can't tell you that.
- WT is interleaved as a repeated control across the plate in fixed
  blocks (default: 2 mutants, WT, 2 mutants, repeating) rather than
  appearing once — tune with `--wt-block-size` / `--wt-before`.
- Writes `outputs/GG_plate.csv` (human-readable check) and
  `outputs/Biomek/frags_to_GG.csv` (the Biomek transfer list, 3.5 uL
  per fragment).

## Stage 4 — `scripts/plating_ID.py`
 - Script to generate Ids for the FACS assay.
 - Usage example:
 ```bash
python scripts/plating_ID.py outputs/GG_plate.csv --date 261001 --block_range 1-1 --missing D01 E01 --replicates 4 --time 2h
```
 - Features:
Original GG well = output_well from CSV
Agar plate Well = column-wise position in a 24-well plate (A-D rows, 01-06 cols), assigned sequentially across all samples in selected blocks
Sample = Frag1_note (truncated for WT to just WT, missing→missing)
FACS_well = sequential 96-well position (A-H, 01-12) assigned to each replicate row across all replicates of all samples
ID = date_FACSwell_Sample_time_RepNN or missing


## Known gaps

- `LOCUS_OVERRIDES` (Stage 1) only covers the loci validated so far
  (8:9, 11:79). A new independent-double locus that doesn't follow the
  default Rv/Rv orientation needs its own entry there.
- Stage 1 sizes the Frag3 invariant-rep count off `n1+n2`. Stage 3's
  full-factorial assembly needs `n1*n2-1` — these coincide when each
  site has exactly 2 options (WT + 1 mutant), but diverge for 3+
  options per site. Stage 3 will error clearly rather than silently
  over-drawing a rep well if this ever happens; fixing it properly
  means updating Stage 1's rep-count formula for that locus type.
