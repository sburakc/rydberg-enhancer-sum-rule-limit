# Changelog

## 2.0.0

The package follows the new version of the article, "Sum-rule limit on the noise temperature of Rydberg-atom receivers with passive
field enhancers". The article now states the limit as a floor on the noise temperature of the receiver, and it adds real materials,
a second resonator and a model of a published split ring.

Added

- `src/fem_symmetric.py`: solver with symmetry planes, copper loss, glass loss and several ports. Families: loop-gap block, two blocks,
  block with strip dipoles, split ring of Holloway et al. (2022) with its glass cell.
- `src/fem_field.py`, `src/fem_field_glass.py`, `src/fem_single_block_sweep.py`: computed fields of Figs. 1, 4 and 5 and the wide sweep of the
  block in Fig. 4(b).
- Analysis of the new runs: symmetric model, coupled modes, two resonators, loss, split ring of Holloway et al., field over a laser
  beam, static factor L0 of a beam, checks of the noise formulas, count of the runs.
- `numbers/make_numbers_3.py` (noise temperature, loss, example, second resonator), `numbers/check_numbers.py` (independent check) and
  `numbers/reference/` (macros and table bodies as used in the article).
- `data/symmetric/`, `data/fields/`, `data/runs.csv` and `data/run_count.json`: 184 run files with 3600 full-wave solutions for 74 structures.
- 20 preliminary sweeps and one direction scan in `data/enhancer/` and two earlier split-ring sweeps in `data/fem/` which were not in
  version 1.0.0.
- `page/index.html`: interactive page for the floor and the noise temperature, which also recomputes 142 printed values of the article.

Changed

- Figures, tables and equations follow the numbers of the new article. All seven figures are new or redrawn.
- The two rows of the split ring of Holloway et al. use the field in the bare glass cell from a full-wave model and the published width of
  the resonance curve (rows 1 and 2 of Table IV).
- `quick_test.py` also covers the noise floor, the worked example and the static factor of a beam.

Removed (still available in version 1.0.0, https://doi.org/10.5281/zenodo.24864829)

- The atomic calculations `analysis/arc_quantum.py` and `analysis/arc_stark_dc.py` and their data. The new article uses published
  sensitivities only.
- `analysis/regimes.py` and `data/derivation/regime.json` (mode-volume and radiation regimes of the HF designs), and the quick-look plot of
  `analysis/benchmark.py`: not used in the new article.
- The figure and the table of the sensitivity gains (Fig. 4 and Table IV of version 1.0.0). `analysis/sensitivity_band.py` stays, since the
  article quotes the published atomic bandwidths which it collects.

## 1.0.0

First version (https://doi.org/10.5281/zenodo.24864829), for the article "Sum-Rule Limit on the Field Enhancement and Bandwidth of
Resonator-Enhanced Rydberg-Atom Receivers".
