# Exoenzyme feature: test summary and reproduction

This page summarizes what was tested for the exoenzyme / extracellular polymer degradation
feature and how to reproduce every result. All commands assume the repo root as working
directory and a conda environment created from `gapseq_env.yml` (plus `r-highs`, needed by
the gap-filling LP path: `mamba install -n gapseq -c conda-forge r-highs r-rlang`).

## Feature overview

- `dat/exoenzymes.tsv` — 30 polymer categories (canonical substrate → monomer), EC lists,
  default kcat/Km. `dat/exoenzyme_enzymes.csv` — 71 literature-curated enzymes
  (IUBMB / CAZy / MEROPS).
- `src/add_exoenzyme_reactions.R` — `add_exoenzyme_reactions()` copies draft reactions with
  exoenzyme ECs into `e0` (`<rxn>_e0`, `gs.origin=10`, kcat/Km annotated);
  `detect_exoenzyme_reactions()` adds candidate-table hits (bitscore ≥ `-l`) directly to `e0`;
  `add_exoenzyme_protein_cost()` (opt-in `-E`) adds GECKO-style synthesis+secretion and
  `v ≤ kcat·E` coupling.
- CLI: `-x auto|none|<secretome file>`, `-X <categories>`, `-k <kinetics.tsv>`, `-E`
  (in `gapseq draft` and `gapseq doall`).
- Test runners: `unit/dynfba_exoenzymes.R` (single species), `unit/community_dynfba.R`
  (two species, shared `e0`, optional Michaelis-Menten uptake).

## Reproduction

```bash
# environment
mamba create -n gapseq -f gapseq_env.yml && mamba install -n gapseq -c conda-forge r-highs r-rlang
export PATH=$CONDA_PREFIX/envs/gapseq/bin:$PATH

# CI / sanity
./gapseq test                      # -> Passed tests: 3/3

# draft construction on the toy genome (no alignment DB needed)
Rscript src/generate_GSdraft.R -r toy/myb71-all-Reactions.tbl -t toy/myb71-Transporter.tbl \
  -p toy/myb71-all-Pathways.tbl -b pos -f out -s -x auto
# log shows: "Added 23 extracellular copies ..." / "Detected 13 exoenzyme reactions ..."

# with enzyme production cost
Rscript src/generate_GSdraft.R -r toy/myb71-all-Reactions.tbl -t toy/myb71-Transporter.tbl \
  -p toy/myb71-all-Pathways.tbl -b pos -f out_E -s -x auto -E
# log shows: "Added GECKO-style enzyme production cost for 36 exoenzymes"

# gap-filling on polymer media
Rscript src/gf.suite.R -m out/myb71-draft.RDS -n dat/media/M9_starch.csv -b 50 -f gf_starch -s

# single-species dynamic FBA (glucose+starch+protein medium)
Rscript unit/dynfba_exoenzymes.R gf_starch/myb71.RDS dat/media/M9_lowglu_starch_protein.csv dyn_out 30 0.1

# two-species community dynFBA, WT:mut 1:100..100:1 on starch, MM uptake
Rscript unit/community_dynfba.R <gapfilled amylase model> dat/media/M9_starch.csv comm_out rxn90038_c0_e0 24 0.1
```

## Results

### Draft construction (toy myb71, `-x auto`)

- 23 draft reactions externalized + 13 detected from candidates; ecoli draft: 75 + 5.
- `-x none` → 0; `-X starch` → starch only. Secretion-list mode and `-k` overrides verified.

### Growth predictions (gap-filled)

| Genome | Medium | Growth | Notes |
|---|---|---|---|
| myb71 + amylase | M9_starch | 9.58–9.71 | starch consumed; with cytosolic amylase knocked out, flux routes fully through `rxn90038_c0_e0` |
| myb71 | M9_lowglu+starch+protein | 9.44 | dynFBA: biomass 14.1, glucose+starch consumed in 30 h |
| control (no `-x`) | same | 0.11 | starch untouched |
| myb71 | M9_phytate (sole P source) | no growth | no phytase (3.1.3.8/26) in genome — correct negative |
| ecoli | M9_starch | no starch-active e0 reaction in draft | post-gapfill growth is the pre-existing unevidenced-reaction artifact |

### Community dynFBA (WT vs amylase-negative mutant, shared e0, starch-only)

WT:mut ratios 1:100 → 100:1, 24 h. Without enzyme cost, mutant relative fitness = 1
(cost-free public good); community is hydrolysis-limited below ~10–20% producers
(fold-change 1.1–2.8, starch left), saturates above (starch fully consumed). With MM uptake
(Km from `dat/exoenzymes.tsv`, starch Km=10 mM) the same transition holds with smoother
pool depletion. With `-E` enzyme cost, the producer pays the proteome budget — the
defector fitness advantage (W > 1 at high producer frequency) predicted by public-goods
theory becomes observable.

### Enzyme cost (`-E`) verification

- 36 synthesis/secretion pairs added; usage coefficient in e0 reactions = `-1/kcat`
  (verified −0.01 for kcat=100); per-enzyme budget 1.4e-5 mmol/gDW; growth on starch
  unchanged (9.58); `gapseq test` 3/3.
