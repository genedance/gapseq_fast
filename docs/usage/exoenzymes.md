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

## Polymer categories

`dat/exoenzymes.tsv` covers the 10 most common polymer categories, each with a custom
display `name`, the SEED polymer compound (`polymer_cpd`), representative hydrolysis
`product_cpd`s, the matching exoenzyme EC numbers, and default kinetic parameters:

| category | polymer | example exoenzyme ECs |
|---|---|---|
| starch | `cpd90003` | 3.2.1.1, 3.2.1.2, 3.2.1.3, 3.2.1.41 |
| glycogen | `cpd00155` | 3.2.1.3, 3.2.1.33, 3.2.1.68 |
| cellulose | `cpd90020` | 3.2.1.4, 3.2.1.21, 3.2.1.91 |
| chitin | `cpd11683` | 3.2.1.14, 3.2.1.52 |
| xylan | `cpd90021` | 3.2.1.8, 3.2.1.32, 3.2.1.55 |
| pectin | `cpd27519` | 3.2.1.15, 4.2.2.2 |
| protein | `cpd11463` | 3.4.11 – 3.4.25 (proteases/peptidases) |
| dna | `cpd11461` | 3.1.21.1, 3.1.26, 3.1.30.1 |
| rna | `cpd11462` | 3.1.26, 3.1.27 |
| phytate | `cpd00885` | 3.1.3.2, 3.1.3.8, 3.1.3.26 |

EC entries act as prefixes: `3.4.21` matches `3.4.21.4` (trypsin) etc.

## Usage

The feature is on by default (`-x auto`) in `gapseq draft` and `gapseq doall`:

```bash
gapseq doall -m dat/media/M9_starch.csv toy/myb71.faa.gz
```

Options (also available in `gapseq draft`):

- `-x auto|none|<file>` — `auto` externalizes all reactions with a known exoenzyme EC
  (best guess, no secretion prediction required). `none` disables the feature. A file
  path restricts externalization to reactions whose genes appear in the file (one gene ID
  per line), e.g. a SignalP/secretome prediction.
- `-X starch,protein,phytate` — restrict to a subset of categories.
- `-k <file.tsv>` — TSV with `category` (or `ec`) plus `kcat_s` and `km_mM` columns to
  override the default kinetic parameters.

## Media with polymers (custom compound identity)

Media files are CSV/TSV with columns `compounds,name,maxFlux`; the `name` column gives the
compound a custom, human-readable identity. Use the `polymer_cpd` IDs above, e.g.
`dat/media/M9_starch.csv`:

```
compounds,name,maxFlux
cpd90003,Starch,10
...
```

Example media shipped in `dat/media/`: `M9_starch.csv` (starch as carbon source),
`M9_protein.csv` (protein as carbon/nitrogen source), `M9_phytate.csv` (phytate as
phosphate source). During gap-filling the polymer exchange is then allowed and growth is
predicted if the genome encodes the required exoenzyme plus uptake of the hydrolysis
products.

## Kinetics / enzyme-constrained modeling (GECKO-style)

Constraint-based models normally assume unlimited enzyme capacity. To make exoenzyme
capacity explicit (as in GECKO/ecModels), every extracellular exoenzyme reaction is
annotated in the model's reaction attributes with `kcat` (1/s) and `km` (mM) taken from
`dat/exoenzymes.tsv` or overridden via `-k`. The default values are best-guess
placeholders; replace them with measured or BRENDA-derived values for quantitative work.
The annotations are stored in the draft RDS (`react_attr$kcat`, `react_attr$km`,
`react_attr$exo.category`, `gs.origin = 10`) and in the SBML output, so downstream tools
can build enzyme constraints (`sum(v) <= kcat * E`) without changing gapseq itself.

## Limitations

- Polymers are represented as SEED pseudo-compounds with unspecified degree of
  polymerization; hydrolysis stoichiometry therefore uses one representative monomer/oligomer.
- Secretion is inferred from the EC list by default; provide `-x secretome.txt` (e.g. from
  SignalP) for evidence-based externalization.
