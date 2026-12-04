# gapseq
> **Fork notice:** this repository is a modified fork of [jotech/gapseq](https://github.com/jotech/gapseq) (v2.1.0, tag `v2.2.0` here). Modifications: performance optimizations and a `batch` subcommand — see "Performance improvements (v2.2.0)" below. Licensed under GPLv3 like the original; see LICENSE.

_Informed prediction and analysis of bacterial metabolic pathways and genome-scale networks_  
[![Documentation Status](https://readthedocs.org/projects/gapseq/badge/?version=latest)](https://gapseq.readthedocs.io/en/latest/?badge=latest)
[![DOI:10.1186/s13059-021-02295-1](https://zenodo.org/badge/DOI/10.1186/s13059-021-02295-1.svg)](https://doi.org/10.1186/s13059-021-02295-1) [![conda build](https://img.shields.io/conda/v/bioconda/gapseq)](https://anaconda.org/bioconda/gapseq)


_gapseq_ is designed to combine metabolic pathway analysis with metabolic network reconstruction and curation.
Based on genomic information and databases for pathways and reactions, _gapseq_ can be used for:
- prediction of metabolic pathways from various databases
- transporter inference
- metabolic model construction
- multi-step gap filling 

<p align="center">
<img src="https://github.com/jotech/gapseq/raw/master/docs/gfx/flowchart.png" alt="alt text" title="Title" width="600">
</p>

## Publication
Zimmermann, J., Kaleta, C. & Waschina, S. [gapseq: informed prediction of bacterial metabolic pathways and reconstruction of accurate metabolic models.](https://doi.org/10.1186/s13059-021-02295-1) *Genome Biology* 22, 81 (2021)


## Installation
The latest release can be downloaded [here](https://github.com/jotech/gapseq/releases).
Besides this, the current development version can be accessed via:
```
git clone https://github.com/jotech/gapseq
```
Detailed information on [installation and troubleshooting](https://github.com/jotech/gapseq/blob/master/docs/install.md).

### Using Bioconda
Gapseq has a [bioconda](https://anaconda.org/bioconda/gapseq) package. You must have conda/miniconda/[miniforge](https://github.com/conda-forge/miniforge#install) installed already.
```bash
conda create -c conda-forge -c bioconda -n gapseq gapseq

# activate gapseq environment
conda activate gapseq

# Download reference sequence database
gapseq update-sequences -t Bacteria
gapseq update-sequences -t Archaea
```


## Quickstart
For detailed use cases and full tutorials, see the [documentation](https://gapseq.readthedocs.io/).

Prediction of network candidate reactions, building of a draft model and gap filling:
```
gapseq doall toy/myb71.faa.gz
```
Do the same but with a defined medium for gap filling:
```
gapseq doall -m dat/media/MM_glu.csv toy/ecoli.faa.gz
```
Reconstruct many genomes in parallel (workers x per-genome threads ~ total cores):
```
gapseq batch -P 8 -K 2 -A diamond -t Bacteria -O -f results -- genomes/
```


------

## Performance improvements (v2.2.0)

This fork speeds up per-genome `gapseq` runtimes. Results stay equivalent: draft and gapfill `-q` outputs are bit-identical to upstream; the end-to-end growth rate on the toy E. coli genome is identical.

What changed (branch `perf`, merged via `dev` into `main`, tag `v2.2.0`):

- HiGHS LP solver for FBA/pFBA (`src/highs_solver.R`), with GLPK fallback if the `highs` package is missing
- Memo cache for repeated identical LP solves in gap filling
- Group testing (chunks of 32 reactions) for the gapfill essentiality loop
- Bound-blocking instead of `rmReact` where LP-equivalent; biomass sinks added/removed once per loop
- Bulk append in `sync_full_mod` (verified bit-identical)
- Cached DB file reads; vectorized/hash-indexed lookups in `getDBhit`, `generate_GSdraft`, `prepare_candidate_reaction_tables`, `filter_pathways`

Wall-clock on the toy E. coli genome (`toy/ecoli.faa.gz`, 5-core sandbox):

| Step | upstream | v2.2.0 | speedup |
|---|---|---|---|
| draft | 159 s | 53 s | ~3.0x |
| gapfill `-q` | 123 s | 61 s | ~2.0x |
| gapfill (full) | 766 s | 197 s | ~3.9x |
| `doall` (complete, incl. gap filling) | 961 s | 372 s | ~2.6x |

### Limitations

- Full gapfill is not bit-identical: ~0.1% of reactions differ (Jaccard ~0.99) due to LP solver tie-breaks at the `obj >= 1e-7` boundary. Not caused by group testing or the pFBA swap.
- The LP cache is capped at 500 entries; memory grows with the number of unique models.
- Still single-threaded per genome — split batches across containers for parallelism.
- Numbers measured on one toy genome in a 5-core sandbox; expect different absolute times on real genomes/CPLEX-class hardware.

## LICENSE

Copyright 2020 Johannes Zimmermann, Christoph Kaleta, & Silvio Waschina; University of Kiel, Germany

GNU General Public License version 3.0 ([GPLv3](https://www.gnu.org/licenses/gpl-3.0.html)) is applied to all copyrightable parts of gapseq. **gapseq** uses information on biochemical reactions, compounds, compartments, enzymes, and biological sequences from different external sources. The copyright and licensing terms for each of the resources are listed and cross-linked below. Identifiers for reactions, enzymes, compounds, and compartments may be identical to the external sources but can also differ to those. In both cases, the data from **gapseq** may be considered to be subject to the original copyright and licensing restrictions of the external resource.

- **MNXref**: Copyright 2011-2019 SystemsX, SIB Swiss Institute of Bioinformatics. 
  Licensed under a Creative Commons Attribution 4.0 International License.
  Link to license: https://creativecommons.org/licenses/by/4.0/
  Website: https://www.metanetx.org/
- **MetaCyc**: Copyright © SRI International 1999-2020, Marine Biological Laboratory  1998-2001, DoubleTwist Inc 1998-1999.
  Link to license: https://metacyc.org/ptools-academic-license.shtml .
  Website: https://metacyc.org/
- **MODELSEED**: Copyright 2015 ModelSEED.
  Licensed under Creative Commons  Attribution 4.0 International License.
  Link to license: https://creativecommons.org/licenses/by/4.0/ 
  Website: https://modelseed.org/
- **KEGG**: [Copyright](https://www.kegg.jp/kegg/legal.html) 1995-2020 [Kanehisa Laboratories](https://www.kanehisa.jp/).
  For license terms see file `dat/licenses/LICENSE.kegg` .
  Website: http://www.kegg.jp
- **BRENDA**: Copyright 2020 Prof. Dr. D. Schomburg, Technische Universität Braunschweig,  BRICS, Department of Bioinformatics and Biochemistry, Rebenring 56, 38106 Braunschweig, Germany.
  Licensed under the Creative Commons Attribution License [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) is applied to all[ copyrightable parts](https://wiki.creativecommons.org/wiki/Data#Can_databases_be_released_under_CC_licenses.3F) of BRENDA.
  Link to license: https://creativecommons.org/licenses/by/4.0/
  Website: https://www.brenda-enzymes.org/
- **UNIPROT**: Copyright 2002 –2020 [UniProt Consortium](https://www.uniprot.org/help/about).
  Licensed under the Creative Commons Attribution License [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) is applied to all[ copyrightable parts](https://wiki.creativecommons.org/wiki/Data#Can_databases_be_released_under_CC_licenses.3F) of UNIPROT.
  Link to license: https://creativecommons.org/licenses/by/4.0/
  Website: https://www.uniprot.org/
- **TCDB**: Copyright 2005 - 2020 Saier Lab.
  The text of the TCDB website (TCDB.ORG) is available for modification and reuse under  the terms of the Creative Commons Attribution-Sharealike 3.0 Unported  License and the GNU Free Documentation License.
  Link to license: https://creativecommons.org/licenses/by-sa/3.0/de/
  Website: http://www.tcdb.org/
- **BIGG**: Copyright © 2019 The Regents of the University of California. 
  All Rights Reserved by the licenser. For license terms and conditions see file `dat/licenses/LICENSE.bigg` .
  Website: http://bigg.ucsd.edu/
- **GTDBtk**: Copyright 2017 Pierre-Alain Chaumeil.
  Licensed under the [GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.en.html) license.
  Link to license: https://github.com/Ecogenomics/GTDBTk/blob/master/LICENSE
  Website: https://ecogenomics.github.io/GTDBTk/

## Citation
- Zimmermann, J., Kaleta, C. & Waschina, S. gapseq: informed prediction of bacterial metabolic pathways and reconstruction of accurate metabolic models. Genome Biol 22, 81 (2021). https://doi.org/10.1186/s13059-021-02295-1
- De Bernardini, N., Zampieri, G., Campanaro, S., Zimmermann, J., Waschina, S. & Treu, L. pan-Draft: automated reconstruction of species-representative metabolic models from multiple genomes. Genome Biol 25, 280 (2024). https://doi.org/10.1186/s13059-024-03425-1
