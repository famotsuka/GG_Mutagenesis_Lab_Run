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
git since they're specific to one run, not to the tool. Run every
script from the experiment folder (the repo root), not from `scripts/`.

## Stage 1 — `scripts/primer_to_PCR.py`

Parses the plate-spec workbook into an annotated primer library, then
works out which primer wells to pair per PCR reaction for a requested
set of mutant loci (WT is always included).

```bash
python scripts/primer_to_PCR.py 260:261 323:324 175:228
python scripts/primer_to_PCR.py 23:105 226:227 --three-frag-mode scan
```

- Auto-discovers the single `.xlsx` in `./inputs/` (or pass `--specs`).
- Writes `outputs/primer_library_annotated.csv` and
  `outputs/PCR_frag_amplification.csv`.
- Aborts (no file written) if the plan would need more than 96 wells.
- A second WT reaction goes in A07 when the plan has more than 48 wells.

Locus notation: `pos1:pos2` for a pair, or a single `pos`. Adjacent
pairs (1 codon apart) get 2-fragment handling; far-apart pairs get
3-fragment "independent double locus" handling — see the exceptions
hardcoded in `LOCUS_OVERRIDES` at the top of the script.

3-fragment loci (`--three-frag-mode`, use the same mode in Stage 3):

- `factorial` (default): PCRs sized for every site-A x site-B
  combination except WT+WT (`n1*n2-1` assemblies). Frag3 reps are
  `ceil((n1*n2-1)/3)`. A site option drawn more than 3 times gets extra
  PCR wells (`reaction_type = variant_replicate`, same `variant_id`),
  e.g. each 105 option of 23:105 gets 2 wells.
- `scan`: single-site mutants only (`n1+n2-2` assemblies).

The primer tagged `(WT,...)` in its IDT name gets ` WT` at the end of
its note (e.g. `23S(TCG) WT`), so Stage 3 finds the WT option itself.

Every invariant or replicate well serves at most 3 GG draws
(`INVARIANT_REPS_PER`), i.e. 9 uL at 3 uL per draw — check the SPRI
elution volume leaves that plus dead volume.

## Stage 2 — `scripts/biomek_primer_to_PCR.py`

Converts `PCR_frag_amplification.csv` (one row per PCR reaction) into
two Biomek picklists, one for the Fw primers and one for the Rv
primers (3 uL each, `PRIMER_VOLUME`), into the same destination wells.

```bash
python scripts/biomek_primer_to_PCR.py
```

- Reads `outputs/PCR_frag_amplification.csv` by default.
- Validates before writing anything: every reaction has a
  fully-resolved Fw/Rv pair and a unique destination well, and every
  locus is `WT` or `N:M` with its codons matching the note.
- Writes `outputs/Biomek/biomek_primer_to_PCR_Fw.csv` and
  `outputs/Biomek/biomek_primer_to_PCR_Rv.csv`.

**Don't open and save the plan CSV in Excel.** Excel reads `23:105` as
a time and writes it back as `24:45:00`; Stage 2 then refuses the
plan. Edit it in a text editor, or import it in Excel with the locus
column set to Text.

## Stage 3 — `scripts/frags_to_GG.py`

Combines the individually-amplified fragment wells (now sitting on the
physical `PCR_frag_reaction` plate) into Golden Gate assembly reactions.

```bash
python scripts/frags_to_GG.py
python scripts/frags_to_GG.py --three-frag-mode skip
```

- Adjacent-pair loci: each Frag1 variant + its invariant Frag2 rep.
- 3-fragment loci (e.g. 23:105, 175:228), `--three-frag-mode`:
  - `ask` (default): asks per locus — factorial, scan, or leave out.
  - `factorial`: every Frag1 x Frag2 combination except WT+WT; draws
    are spread over replicate wells, max 3 per well. Needs a plan made
    in factorial mode — errors clearly otherwise.
  - `scan`: single-site mutants only.
  - `skip`: leave the locus out of the GG plate (its PCR wells go
    unused) — e.g. to assemble a plate whose PCR was planned before
    factorial mode existed.
- WT option per site is read from the ` WT` mark in the plan; plans
  without it (older Stage 1) fall back to asking in the terminal.
- WT is interleaved as a repeated control across the plate in fixed
  blocks (default: 2 mutants, WT, 3 mutants, i.e. 5 mutants + 1 WT per
  block) — tune with `--wt-block-size` / `--wt-before`.
- Writes `outputs/GG_plate.csv` (human-readable check) and
  `outputs/Biomek/frags_to_GG.csv` (the Biomek transfer list, 3 uL per
  fragment, `GG_VOLUME`).

GG volume: 2-fragment wells get 6 uL of fragments and 3-fragment wells
9 uL, but WT wells get only 3 uL (one full-length fragment). With the
16 uL recipe at 6 uL fragments (10 uL master-mix aliquot), top up the
WT wells with 3 uL water.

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
- 11:79: the Frag1 fixed (Rv) end is not resolved — Stage 1 writes `?`
  for it and Stage 2 refuses the plan. Add the Rv primer for that
  fragment before running this locus.
- Factorial 3-fragment loci need more PCR wells than scan (23:105: 18
  vs 12), so a batch that fit 96 wells in scan mode may not in
  factorial mode — Stage 1 will refuse it; move a locus to the next
  batch.
- Stage 4 (`plating_ID.py`) has not been checked against factorial
  3-fragment plates: the site-B mutation is in `Frag2_note`, and
  replicate wells carry a ` rep k/m` suffix there (e.g. `105I(ATA) rep
  2/2`), so the same variant could get two different sample names.
