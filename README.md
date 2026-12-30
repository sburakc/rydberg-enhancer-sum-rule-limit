# Code and data for 'Sum-rule limit on the noise temperature of Rydberg-atom receivers with passive field enhancers'

This repository holds the code and the data behind the article "Sum-rule limit on the noise temperature of Rydberg-atom receivers
with passive field enhancers" (S. B. Celik, manuscript, December 2026; see `CITATION.cff`). It contains the full-wave solvers, the
stored runs, the analysis scripts, and the scripts which produce every figure, every table and every number quoted in the article. Equation, figure, table and section numbers below refer to the manuscript of December 2026.

A passive structure (an enhancer) raises the field at the atoms by the factor G. For a probe volume V_p, the integral over all
frequencies obeys (Eq. 12)

    ∫ ω² G²(ω)/D(ω) dω ≤ 2π² c³ (1 − L0) / V_p ,

where D is the directivity and L0 the static depolarization factor of V_p. A single narrow resonance then has (Eq. 13)

    G² · FBW ≤ (1 − L0) · D λ³ / (2π² V_p) ,

and a band of fractional width B with the smallest enhancement G_min has (Eq. 14)

    G_min² · B (1 + B²/12) ≤ (1 − L0) · D λ0³ / (4π V_p) .

For atoms with the rms field sensitivity S0 which are read in the beam volume V_b, the noise temperature of the readout at the center
of a resonance with the half-power band B (in Hz) has the floor (Eq. 20)

    T_fl = π ε0 S0² V_b B / (2 k_B (1 − L0)) .

## Interactive page

An interactive page at https://sburakc.github.io/rydberg-enhancer-sum-rule-limit/ gives the floor and the noise temperature for any
atoms, beam, and enhancer, and it recomputes 142 printed values of the paper in the browser. The same file is stored here as
`page/index.html`. It loads no other file and works offline.

## Contents

```
src/                  full-wave solvers (NGSolve finite elements, spherical PML)
  fem_split_ring.py       split ring of Sec. IV B: transmitting sweep, 72 incidence directions            -> results/fem/
  fem_enhancer.py         enhancer families lgr (loop gap), folded (plates), keyhole (loop-gap block of Fig. 1), with glass;
                          modes sweep, auto, dir, dc                                                      -> results/enhancer/
  fem_symmetric.py        model with symmetry planes, copper loss, glass loss and several ports; families keyhole, dipole
                          (two resonators, Fig. 4), pair, holloway (published split ring); modes sweep, auto, dir -> results/symmetric/
  fem_field.py            fields of Figs. 1(b) and 4(a)                                                    -> results/fields/
  fem_field_glass.py      field of Fig. 5(a), block with copper and glass plates                          -> results/fields/
  fem_single_block_sweep.py   wide sweep of the single block in Fig. 4(b)                                 -> results/fields/
analysis/             scripts which turn the stored runs and the published numbers into results (they write to results/)
  split_ring_analysis.py, enhancer_analysis.py, symmetric_analysis.py    fraction of the limit from the pole, the curve and the energy
  enhancer_summary.py     family tables, fit of the fringing field (Eq. 29), copper loss by perturbation
  loss_summary.py         copper and glass loss (Table III)
  coupled_modes.py, coupled_modes_fem.py, two_resonator_summary.py       coupled-mode model and the design of Fig. 4
  holloway_summary.py     model of the published split ring (rows 1 and 2 of Table IV)
  benchmark.py            published enhancers relative to the limit (Table IV, Fig. 6)
  sensitivity_band.py     published sensitivities and atomic bandwidths
  sum_rule_exact.py, counterexample_tests.py, appendix_a.py              closed-form tests of the sum rule (Appendix A)
  beam_field.py           field averaged over a laser beam in the slot (Sec. V G)
  beam_depolarization.py  static factor L0 of a Gaussian beam (Secs. II B, III C, V G)
  noise_and_band_checks.py    numerical checks of V_b, of Eq. (24) and of the in-band form for two poles
  count_runs.py           count of the stored runs, data/run_count.json and data/runs.csv
numbers/              make_numbers_1.py, _2.py, _3.py: every number of the article (LaTeX macros) and the six table bodies -> numbers/out/
                      check_numbers.py: independent check; reference/: the macros and table bodies as used in the article
figures/              one script per figure; scenes/: stored 3-D views of Figs. 1(b) and 4(a)              -> figures/out/
data/                 the stored runs and results
page/index.html       interactive page (one file, no installation)
quick_test.py         short check of the main results
```

## Installation

Tested with Python 3.13.13 on macOS (arm64) and the versions in `requirements.txt`. Other platforms and versions were not tested.

```
python3.13 -m venv .venv
source .venv/bin/activate              # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

The quick test and the number scripts need numpy and scipy only, and the figures also need matplotlib and Pillow. NGSolve and Netgen
are needed for the solvers in `src/`, for `analysis/beam_field.py` and for `analysis/beam_depolarization.py`. PyVista is needed only to
render the 3-D views again.

## Quick test

```
python quick_test.py
```

The test recomputes the main results from the stored inputs and compares them with the stored values and with the values printed in the
article. It takes less than one second on an Apple M5 Max and ends with `PASS`.

| Part | Content | Result |
|---|---|---|
| 1 | fraction of the limit for the 14 published results of Table IV | 45 % at most among the comparable rows, all below 100 % |
| 2 | closure of the sum rule for a sphere (prediction 2/3) and a plate line (prediction 1) | 0.666666687, 0.999999369, 0.999999204 |
| 3 | floor per MHz of band, Table I | 230, 4.19 and 1.73 K/MHz |
| 4 | example of Sec. V G: readout, loss, sum, best band | 82 K, 110 K, 190 K, 25 MHz |
| 5 | static factor L0 of a beam: far from metal, plates at 4 w0, slot of the block | 0.500, 0.397, 0.288 |

## Figures, tables and numbers

Run the scripts from the repository root. They read `data/` and write to `numbers/out/` and `figures/out/`.

```
python numbers/make_numbers_1.py        # then _2.py and _3.py, in this order
python numbers/make_numbers_2.py
python numbers/make_numbers_3.py
python numbers/check_numbers.py         # last lines: DIFFERENCES 0
python figures/fig1_block.py            # and the other six figure scripts, in any order
```

Each script takes less than 5 s. The figure scripts write a pdf and a png at the printed size.

| Article | Script | Data read (`data/`) |
|---|---|---|
| Fig. 1 | `figures/fig1_block.py` (view: `fig1_scene.py`, `scenes.py`) | `fields/block.npz`, `fields/block.json`, `enhancer/k4_mesh2_pml_sweep.json` |
| Fig. 2 | `figures/fig2_noise.py` | `numbers_3.json`, `numbers/reference/numbers_2.tex` |
| Fig. 3 | `figures/fig3_fraction.py` | `enhancer/analysis.json`, `enhancer/k4_mesh2_pml_sweep.json` |
| Fig. 4 | `figures/fig4_two_resonators.py` (view: `fig4_scene.py`, `scenes.py`) | `fields/two.*`, `symmetric/s_mesh3_sweep.json`, `fields/single_block_sweep.json`, `symmetric/two_resonator_summary.json` |
| Fig. 5 | `figures/fig5_block_noise.py` | `fields/glass_block.*`, `numbers_3.json` |
| Fig. 6 | `figures/fig6_benchmark.py` | `numbers_3.json` |
| Fig. 7 (Appendix A) | `figures/fig7_closure.py` | `enhancer/appendix_a.json` |
| Table I | `numbers/make_numbers_3.py` (`table1_noise.tex`) | `benchmark.json`, `symmetric/holloway_summary.json`; sensitivities and beams with their sources in the script |
| Table II | `make_numbers_2.py`, `make_numbers_3.py` (`table2_design.tex`) | `enhancer/analysis.json`, `enhancer/k4*` |
| Table III | `make_numbers_3.py` (`table3_loss.tex`) | `symmetric/loss_summary.json` |
| Table IV | `make_numbers_1.py`, `make_numbers_3.py` (`table4_benchmark.tex`) | `benchmark.json`, `symmetric/holloway_summary.json` |
| Table V (Appendix A) | `make_numbers_2.py` (`table5_closure.tex`) | `enhancer/appendix_a.json` |
| Table VI (Appendix B) | `make_numbers_2.py`, `make_numbers_3.py` (`table6_definitions.tex`) | `benchmark.json`, `symmetric/holloway_summary.json` |
| numbers in the text | `numbers_1.tex` (limit, benchmark, split ring), `numbers_2.tex` (design, Appendix A), `numbers_3.tex` (noise, loss, example, second resonator) | all of the above, `beam_field.json`, `beam_depolarization.json`, `noise_and_band_checks.json`, `run_count.json` |

`data/numbers_3.json` holds the values of `make_numbers_3.py` with full precision. The 3-D views in Figs. 1(b) and 4(a) are stored as
images without loss (`figures/scenes/`). `python figures/scenes.py --render` renders them again from `data/fields/` with PyVista. The
pixels of a new rendering can depend on the graphics driver.

## Origin of the computed curves and maps

Every computed curve, point and field map of the figures is an output of the codes in this repository:

| Figure | Computed content | Solver or formula | Stored output (`data/`) | Processing |
|---|---|---|---|---|
| 1(a) | drawing with the dimensions of the block | (none) | `enhancer/k4_mesh2_pml_sweep.json` (`params`) | |
| 1(b) | field map | `src/fem_field.py block` | `fields/block.npz` | `figures/scenes.py` |
| 2 | floors and readout lines of two enhancers, floor of a bare cell | Eqs. (20), (21) and (25) with published values | `numbers_3.json` | `numbers/make_numbers_3.py`; field in the bare cell: `src/fem_symmetric.py`, `analysis/holloway_summary.py` |
| 3(a) | fraction versus slot width | `src/fem_enhancer.py` | `enhancer/k*_sweep.json`, `enhancer/b*_sweep.json` | `analysis/enhancer_analysis.py` |
| 3(b) | receiving curve and single pole | `src/fem_enhancer.py` | `enhancer/k4_mesh2_pml_sweep.json` | `analysis/enhancer_analysis.py` |
| 4(a) | field map | `src/fem_field.py two` | `fields/two.npz` | `figures/scenes.py` |
| 4(b) | two resonators, single block, coupled modes | `src/fem_symmetric.py`, `src/fem_single_block_sweep.py` | `symmetric/s_mesh3_sweep.json`, `fields/single_block_sweep.json` | `analysis/two_resonator_summary.py` |
| 5(a), 5(b) | field maps in two cross-sections | `src/fem_field_glass.py` | `fields/glass_block.npz` | |
| 5(c) | sum of the readout and loss terms | Eqs. (20), (21) and (23) | `numbers_3.json` | `src/fem_symmetric.py` with `analysis/loss_summary.py`, `analysis/beam_field.py` |
| 6 | fractions of the published results; star: split ring | Eqs. (13) and (14) with published values; `src/fem_split_ring.py` | `benchmark.json`, `fem/` | `analysis/benchmark.py`, `analysis/split_ring_analysis.py`, `numbers/make_numbers_1.py`, `_3.py` |
| 7 | closure of the resistance integral | closed forms of Appendix A | `enhancer/appendix_a.json` | `analysis/appendix_a.py` |

## Re-running the analysis

The analysis scripts read `data/` and write to `results/`, and the stored copies in `data/` are not overwritten. Examples:

```
python analysis/benchmark.py
python analysis/sum_rule_exact.py
python analysis/enhancer_analysis.py data/enhancer/*_sweep.json
python analysis/symmetric_analysis.py data/symmetric/k4_eighth_sweep.json
python analysis/coupled_modes_fem.py data/symmetric/s_mesh3_sweep.json
python analysis/count_runs.py                                       # -> results/run_count.json, results/runs.csv
```

On the stored data the scripts return the stored numbers, `beam_depolarization.py` within a relative 10⁻¹⁴. For two stored rows a new
run gives slightly different values: the row `loss_c0_0` of `symmetric/analysis.json`, which holds 16 of the 17 frequencies of its sweep,
and the row `f2_wa2_La22.5` of `symmetric/coupled_modes_fem.json`, a design trial whose fitted parameters differ by less than 1 %.
The article uses neither row.

## Full-wave runs

Each solver writes one json file per run and saves it after every frequency. The options are in metres and hertz. A stored run keeps
its options under the key `params`, so its command line can be written again. `--workers` sets the number of threads and `--dry` stops
after the mesh.

The loop-gap block of Fig. 1, one eighth of the structure, 53 k unknowns (about 1 s per frequency with 4 threads on an Apple M5 Max):

```
python src/fem_symmetric.py --name demo --family keyhole --mod sweep --sim xyz --dry
    ndof 52968, ne 4653, mult 8, slot: V_p 2893.597 mm³ d 2.000 mm
python src/fem_symmetric.py --name demo --family keyhole --mod sweep --sim xyz --f1 3.065e9 --f2 3.185e9 --n 17 --dirs=+z,+x
    f 3.12500 GHz  R0 6.8516e+02  X0 -6.2792e+01  (0.9 s)
python analysis/symmetric_analysis.py results/symmetric/demo_sweep.json
    [slot] 1 pole: f0 3.12627 Q 99.30 ρ 0.8747 ...
```

The same block with copper and glass plates (34 s), and the block with two strip dipoles on the coarsest mesh (29 s); each command is one line:

```
python src/fem_symmetric.py --name lossy --family keyhole --mod auto --sim xyz --glass 0.0004 --hglass 0.002 --tand 0.0058
    --sigma 5.8e7 --f1 2.3e9 --f2 3.1e9 --n 17 --ncoarse 9
    PRE: f0 2.62953 GHz, Q 137.17, residual 1.28e-06
python src/fem_symmetric.py --name two --family dipole --mod sweep --sim xyz --ndip 2 --La 0.022 --wa 0.002 --hd 0.0025
    --Rd 0.08 --Rp 0.13 --hmax 0.012 --hgap 0.0025 --hmetal 0.006 --grading 0.5 --f1 2.6e9 --f2 3.7e9 --n 45
python analysis/coupled_modes_fem.py results/symmetric/two_sweep.json
    ... κ/ω0 0.0441 | γ2/κ 1.392 (1.414) ...
```

The field of Fig. 1(b) (about 35 s, 150 k unknowns) and the field average over the beam (about 5 s):

```
python src/fem_field.py block
python analysis/beam_field.py
```

These commands were run for this version, and the results agree with the stored files within a relative 10⁻⁹. The full model without
symmetry planes (`src/fem_enhancer.py`, up to 558 k unknowns) and the split ring (`src/fem_split_ring.py`) take longer, up to a few
minutes per frequency. The meshes of all 104 stored sweeps were built again with the stored options, and the numbers of unknowns, the
numbers of elements and V_p are the same.

## Data

`data/runs.csv` lists the stored full-wave runs, one row per file: file, structure, mode, number of unknowns, number of frequencies,
number of incidence directions, run time in seconds, and the parameters as a json string. Files with the same `structure` string have
the same family, dimensions and permittivity. The mesh, the matched layer, the conductivity and the loss tangent do not enter this string.
Totals: 184 files, 3600 frequency solutions, 74 structures (21 loop-gap blocks,
4 split rings, 6 plate resonators, 7 pairs of blocks, 33 blocks with strip dipoles, 3 models of the published split ring), 33 081 to
558 378 unknowns.

- The run time is empty for 10 files (seven direction scans and three low-frequency runs in `data/enhancer/`), because the solver did not
  record it at that time. No run time was estimated. The other 174 files add up to 11.1 hours.
- A direction scan counts as one frequency solution. `symmetric/s_mesh2_dir.json` holds five frequencies and also counts as one. Short
  preliminary solutions inside the field scripts and the scan `fem/g2_coarse_dir.json` are not in the list. The total of 3600 is thus a
  lower value.

| Folder / file (`data/`) | Contents | Written by |
|---|---|---|
| `fem/` | split ring of Sec. IV B: two mesh levels, a wider gap, a gap with glass; 72 directions | `src/fem_split_ring.py`, `analysis/split_ring_analysis.py` |
| `enhancer/` | blocks, plates and loop gaps in the full model: `*_pre.json` (search of the resonance), `*_sweep.json`, `*_dir.json` (directions), `*_dc.json` (static limit, L0) | `src/fem_enhancer.py` |
| `enhancer/analysis.json`, `g2_summary.json`, `appendix_a.json`, `sensitivity_band.json` | results of the analysis scripts of the same names | `analysis/` |
| `symmetric/` | runs with symmetry planes: design trials with two resonators (`c*` two blocks; `d*` to `h*` block with strip dipoles), selected design (`g4_*`, `s_*`), loss (`loss_*`), published split ring (`hol_*`), short blocks with a wide slot (`p*`) | `src/fem_symmetric.py` |
| `symmetric/*_summary.json`, `coupled_modes*.json`, `analysis.json` | results of the analysis scripts of the same names | `analysis/` |
| `symmetric/holloway2022_fig2a.json`, `mao2024_fig3c.json` | digitized points of Fig. 2(a) of Holloway et al. (2022) and of Fig. 3(c) of Mao et al. (2024) | read from the published figures |
| `fields/` | fields of Figs. 1, 4 and 5 (`npz`: surface mesh and cuts), wide sweep of the single block | `src/fem_field*.py`, `src/fem_single_block_sweep.py` |
| `published/` | numbers read from the published articles, with page or figure of the source | read by hand |
| `benchmark.json`, `table_margin.json` | published enhancers relative to the limit | `analysis/benchmark.py`, `numbers/make_numbers_1.py` |
| `derivation/counterexample_tests.json`, `sum_rule_exact.json` | closed-form tests of the sum rule | `analysis/counterexample_tests.py`, `analysis/sum_rule_exact.py` |
| `beam_field.json`, `beam_depolarization.json`, `noise_and_band_checks.json` | beam average, L0 of the beam, checks | `analysis/` |
| `runs.csv`, `run_count.json` | list and count of the runs | `analysis/count_runs.py data` |
| `split_ring_summary.json` | summary of the split-ring check | collected from `fem/` |

Names of the block runs: `Rb` hole radius, `Lg` slot length, `t` block thickness, `g` slot width, in millimetres. `k4` is the block of
Fig. 1 (`k4_mesh2`, `k4_mesh3` finer meshes, `k4_mesh2_pml` with a larger matched layer, `k4_eighth` one eighth of it), `k4glass1` has
glass plates on the slot faces and `k4glass2` a closed glass cell in the slot. `La`, `wa` and `hd` are the arm length, the width and the
height of the strip dipoles.

## Units and notation

SI units unless the name of a key says otherwise (`_mm3`, `_GHz`, `_MHz`, `_dB`). G is a ratio of field amplitudes, FBW the fractional
half-power band of G², Q a power quality factor, D the directivity (1.5 for a small structure), `rho` the fraction of the limit from the
pole and `xi` the fraction from the stored energy. Reported sensitivities are field amplitudes in V/m/√Hz, and S0 in Eq. (20) is the rms
value (amplitude/√2). Temperatures are in kelvin at the center of the band. The solvers use the time factor e^{−iωt} and the coupled-mode
scripts e^{jωt}.

## Scope

- The limit holds for linear, passive, time-invariant and reciprocal structures and for atoms in their linear response. It bounds the
  coherent average of the field over V_p. The field at one point can be higher.
- The noise temperatures use published sensitivities and an estimated temperature of the readout. The designs were computed and were not
  measured.
- The fit of the fringing field (Eq. 29) belongs to seven blocks with a slot width of about 0.02 λ0. The fraction lost for wider slots
  grows more slowly than this fit.
- The two-resonator design is computed without loss and without glass. The vapor is not part of the full-wave models.
- The published rows differ in the definition of G and V_p (Table VI). Rows 8 to 14 of Table IV are indicative.

## Sources of the published numbers

Holloway et al., Appl. Phys. Lett. 120, 204001 (2022), 10.1063/5.0088532; Sandidge et al., IEEE Trans. Microw. Theory Techn. 72, 2057
(2024), 10.1109/TMTT.2024.3355763; Jing et al., Nat. Phys. (2020), 10.1038/s41567-020-0918-5; Wu et al., Commun. Eng. 5, 63 (2026),
10.1038/s44172-026-00631-6; Wu et al., IEEE Trans. Antennas Propag. 73, 863 (2025), 10.1109/TAP.2024.3480459; Wang et al., IEEE Antennas
Wireless Propag. Lett. 25, 1925 (2026), 10.1109/LAWP.2026.3667578; Gao et al., IEEE Antennas Wireless Propag. Lett. 25, 189 (2026),
10.1109/LAWP.2025.3621295; Yang et al., IEEE Trans. Antennas Propag. 72, 6060 (2024), 10.1109/TAP.2024.3385918; Mao et al., IEEE Trans.
Antennas Propag. 72, 8165 (2024), 10.1109/TAP.2024.3439862; Zhou et al., IEEE Trans. Antennas Propag. 73, 10948 (2025),
10.1109/TAP.2025.3596373; Wan et al., IEEE Antennas Wireless Propag. Lett. 25, 19 (2026), 10.1109/LAWP.2025.3614240; Nan et al. (2026),
arXiv:2610.35315. Further sources of single values are named in the scripts.

## Versions, licence and citation

S. B. Celik, "Code and data for 'Sum-rule limit on the noise temperature of Rydberg-atom receivers with passive field enhancers'," Zenodo, V. 2.0.0, Dataset, https://doi.org/10.5281/zenodo.24864828 (2026).

Version 2.0.0 belongs to the article named above, and `CHANGELOG.md` lists the changes. Version 1.0.0 belongs to an earlier article and
remains available at https://doi.org/10.5281/zenodo.24864829. The concept DOI https://doi.org/10.5281/zenodo.24864828 always leads to the
latest version.

The code is licensed under the MIT licence (`LICENSE`), and the data under the Creative Commons Attribution 4.0 International licence
(`LICENSE-DATA.md`). Please cite the article and this record (see `CITATION.cff`).
