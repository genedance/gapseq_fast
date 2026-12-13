# Exoenzymes and polymer degradation

Many bacteria use macromolecular resources (starch, cellulose, protein, DNA, ...) that
cannot cross the cell membrane. They secrete **exoenzymes** (extracellular hydrolases) that
break polymers down in the extracellular space into oligomers/monomers, which are then
taken up by ordinary transporters.

gapseq models this with the existing extracellular compartment (`e0`): for every draft
reaction whose EC number matches the curated exoenzyme list in
[`dat/exoenzymes.tsv`](https://github.com/genedance/gapseq_fast/blob/main/dat/exoenzymes.tsv),
an **extracellular copy** `<reaction>_e0` is added in which all metabolites are placed in
`e0` (e.g. `starch[e0] + H2O[e0] -> dextrin[e0]`). The gene-protein-reaction association
is copied, and exchange reactions for the polymer (`EX_<cpd>_e0`) are created automatically
by the existing `add_missing_exchanges` step. Transport of the resulting monomers into the
cell reuses the standard transporter predictions — no new transporter code is needed.

In addition, a **detection step** (`detect_exoenzyme_reactions`) scans the genome's full
candidate reaction table (`*-all-Reactions.tbl`, i.e. also hits below the core bitscore
cutoff, down to `-l`) for exoenzyme ECs and adds the matching SEED reactions **directly to
`e0`** as `<seed>_c0_e0` with the detected genes as GPR — even if the reaction is not part of
the cytosolic draft. Watch for the log line
`Detected N exoenzyme reactions in genome candidates and added them to e0`.

## Quick start

```bash
# 1. Reconstruct a model that can grow on starch as sole carbon source
gapseq doall -m dat/media/M9_starch.csv -f results toy/myb71.faa.gz

# 2. Check that extracellular exoenzyme reactions were added (watch for this line in the output)
#    "Added N extracellular exoenzyme reactions"

# 3. Inspect the draft model in R
Rscript -e 'm <- readRDS("results/myb71-draft.RDS"); ra <- m@react_attr; \
  cat("exoenzyme e0 reactions:", sum(ra$gs.origin == 10 & !grepl("^EX_", ra$seed), na.rm = TRUE), "\n"); \
  cat("starch exchange present:", "EX_cpd90003_e0" %in% m@react_id, "\n"); \
  print(ra[ra$gs.origin == 10 & !grepl("^EX_", ra$seed), .(seed, ec, exo.category, kcat, km)])'
```

Other ready-made polymer media: `dat/media/M9_protein.csv` (protein as C/N source),
`dat/media/M9_phytate.csv` (phytate as phosphate source).

## Polymer categories

Two data files (plain delimited tables, not inline in code) define the exoenzyme database:

- **`dat/exoenzymes.tsv`** — the table the pipeline reads. One row per polymer **category**
  (canonical form: one polymer substrate → one representative monomer/oligomer product), with
  a custom display `name`, the SEED polymer compound (`polymer_cpd`), `product_cpd`s, the
  matching exoenzyme EC numbers, and default `kcat_s`/`km_mM`. 30 categories are covered:
  starch, glycogen, cellulose, beta-glucan, laminarin, dextran, pullulan, inulin, levan,
  chitin, xylan, arabinan, mannan, galactomannan, glucomannan, xyloglucan, pectin, agar,
  alginate, xanthan, hyaluronan, chondroitin, protein, dna, rna, triglyceride, phospholipid,
  cutin, phytate, lignin.
- **`dat/exoenzyme_enzymes.csv`** — the detailed literature database: one row per enzyme
  (71 entries) with `ec`, `enzyme_name`, `category`, `substrate`, `monomer_product`,
  `cazy_family` (CAZy GH/PL/CE/AA families or MEROPS peptidase families) and `source`
  (IUBMB / CAZy / MEROPS), e.g. `3.2.1.4,endoglucanase,cellulose,cellulose,cellobiose; glucose,GH5/GH9/GH12,IUBMB; CAZy`.

EC entries in `exoenzymes.tsv` act as prefixes: `3.4.21` matches `3.4.21.4` (trypsin) etc.

### Adding your own polymer

Append one line to `dat/exoenzymes.tsv` (tab-separated):

```
mylipid	Triglyceride	cpdXXXXX	Triglyceride	cpd00149;cpd00001	Glycerol;H2O	3.1.1.3	30	2
```

Find the SEED compound ID for your polymer in `dat/seed_metabolites_edited.tsv` (column `id`)
and use the EC numbers of the corresponding hydrolases. Then use the compound ID in your
medium file (next section).

## Usage and options

The feature is on by default (`-x auto`) in `gapseq draft` and `gapseq doall`:

```bash
gapseq doall -m dat/media/M9_starch.csv toy/myb71.faa.gz

# restrict to certain polymer categories
gapseq doall -m my_medium.csv -X starch,protein,phytate toy/myb71.faa.gz

# only externalize enzymes whose genes are predicted secreted (one gene ID per line)
gapseq doall -m my_medium.csv -x secretome.txt toy/myb71.faa.gz

# disable the feature
gapseq doall -x none toy/myb71.faa.gz
```

Options (also available in `gapseq draft`):

- `-x auto|none|<file>` — `auto` externalizes all reactions with a known exoenzyme EC
  (best guess, no secretion prediction required). `none` disables the feature. A file
  path restricts externalization to reactions whose genes appear in the file (one gene ID
  per line, `#` comments allowed), e.g. a SignalP/secretome prediction:
  ```
  # secretome.txt
  MYb71_2_2135
  MYb71_4_0892
  ```
- `-X starch,protein,phytate` — restrict to a subset of categories from `dat/exoenzymes.tsv`.
- `-k <file.tsv>` — TSV with a `category` (or `ec`) column plus `kcat_s` and `km_mM`
  columns to override the default kinetic parameters (see below).

## Media with polymers (custom compound identity)

Media files are CSV/TSV with columns `compounds,name,maxFlux`; the `name` column gives the
compound a custom, human-readable identity. Use the `polymer_cpd` IDs from the table above.
Copy an existing medium and replace the carbon source:

```bash
sed 's/^cpd00027,D-Glucose,5$/cpd90003,Starch,10/' dat/media/MM_glu.csv > my_starch_medium.csv
head -5 my_starch_medium.csv
```
```
compounds,name,maxFlux
cpd00001,H2O,100
cpd00007,O2,10
cpd00009,Phosphate,100
cpd90003,Starch,10
```

Then use it: `gapseq doall -m my_starch_medium.csv toy/myb71.faa.gz`. During gap-filling
the polymer exchange is allowed and growth is predicted only if the genome encodes the
required exoenzyme **and** uptake of the hydrolysis products (e.g. maltose/glucose
transporters for starch).

## Kinetics / enzyme-constrained modeling (GECKO-style)

Constraint-based models normally assume unlimited enzyme capacity. To make exoenzyme
capacity explicit (as in GECKO/ecModels), every extracellular exoenzyme reaction is
annotated in the model's reaction attributes with `kcat` (1/s) and `km` (mM) taken from
`dat/exoenzymes.tsv` or overridden via `-k`. Example override file `my_kinetics.tsv`:

```
category	kcat_s	km_mM
starch	250	1.5
```

```
gapseq draft -r myb71-all-Reactions.tbl -t myb71-Transporter.tbl -k my_kinetics.tsv ...
```

The default values are best-guess placeholders; replace them with measured or
BRENDA-derived values for quantitative work. The annotations are stored in the draft RDS
(`react_attr$kcat`, `react_attr$km`, `react_attr$exo.category`, `gs.origin = 10`) and in
the SBML output, so downstream tools can build enzyme constraints (`sum(v) <= kcat * E`)
without changing gapseq itself.

With `-E` (off by default), gapseq applies a GECKO-style enzyme production cost directly:
each extracellular exoenzyme reaction `<rxn>_e0` gets a synthesis reaction
(`syn_exoE_<rxn>_c0`, bounded by a per-enzyme proteome budget
`f_prot * Ptot / MW / n_enzymes`, defaults 0.05 * 0.5 g/gDW / 50 kDa) and a secretion
reaction (`sec_exoE_<rxn>`), and the e0 reaction consumes `exoE_<rxn>[e0]` with coefficient
`-1/kcat`, so `v <= kcat * E`. This makes exoenzyme production costly for the producer —
the effect visible as a defector (non-producer) fitness advantage in community simulations
(`unit/community_dynfba.R`).

## Rules of the extracellular pool (`e0`)

These semantics are implemented in the draft construction and the test runners:

1. **One shared pool per model.** All `e0` metabolites of a model form a single pool. Every
   reaction and exchange of that model draws from the same pool — e.g. glucose released by an
   extracellular amylase and glucose supplied via the medium are the same pool variable.
2. **Private across organisms.** Each gapseq model has its own `e0`. Nothing crosses between
   separately reconstructed genomes unless the models are coupled into a community model with a
   shared `e0` (see `unit/community_dynfba.R` for a two-species example).
3. **Exchange bounds define the medium.** `EX_<cpd>_e0` reactions with `lb = 0` allow only
   secretion; uptake requires the compound to be in the medium (`constrain.model` sets
   `lb = -maxFlux`). Polymer exchanges for all categories in `dat/exoenzymes.tsv` are created
   automatically (`gs.origin = 10`).
4. **Exoenzyme reactions act on the pool.** Externalized reactions (`<rxn>_e0`) consume/produce
   `e0` metabolites only; in a community they are public goods — their products enter the shared
   pool and are available to all species.
5. **Dynamic simulations** (`unit/dynfba_exoenzymes.R`, `unit/community_dynfba.R`) update the
   pool each time step with the signed exchange fluxes × biomass × dt, optionally with
   Michaelis-Menten uptake `v ≤ Vmax·S/(Km+S)` (Km from `dat/exoenzymes.tsv` or the `-k`
   override file).

## Testing with dynamic FBA

To see polymer utilization over time (e.g. diauxic use of glucose before starch), a small
dynamic FBA runner is provided:

```bash
Rscript unit/dynfba_exoenzymes.R results/myb71.RDS dat/media/M9_lowglu_starch_protein.csv dyn_out 30 0.1
```

It gap-filled-model FBA iteratively updates biomass and extracellular substrate
concentrations (glucose `cpd00027`, starch `cpd90003`, protein `cpd11463` are tracked) and
writes the trajectory to `dyn_out-dynfba.tsv`. `dat/media/M9_lowglu_starch_protein.csv` is a
ready-made medium with a little glucose plus starch and protein.

## Troubleshooting

- **"Added 0 ..." / "Detected 0 ..."**: no candidate reaction with a listed exoenzyme EC was
  found. Check the ECs in your `-all-Reactions.tbl` (column `ec`), or add a category/EC to
  `dat/exoenzymes.tsv`. Only reactions with sequence evidence (bitscore >= `-l`) are
  detected; reactions added later by gap-filling are not externalized.
- **Polymer in medium but no uptake flux**: the genome likely lacks a transporter for the
  hydrolysis products (e.g. maltose). Check `*-Transporter.tbl` or let gap-filling add
  them; verify with the R snippet in Quick start that `EX_<polymer>_e0` exists and that
  `<rxn>_e0` reactions carry flux in the gap-filled model.
- **Too many/too few externalized reactions**: use `-X` to restrict categories, or `-x`
  with a secretome list to externalize only evidence-based secreted enzymes.

## Limitations

- Polymers are represented as SEED pseudo-compounds with unspecified degree of
  polymerization; hydrolysis stoichiometry therefore uses one representative monomer/oligomer.
- Secretion is inferred from the EC list by default; provide `-x secretome.txt` (e.g. from
  SignalP) for evidence-based externalization.
