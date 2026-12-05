# Sum-rule limit on the field enhancement and bandwidth of resonator-enhanced Rydberg-atom receivers: code and data

This repository holds the code and the data behind the article "Sum-Rule Limit on the Field Enhancement and Bandwidth of
Resonator-Enhanced Rydberg-Atom Receivers" (see `CITATION.cff`). It contains the two full-wave solvers, the analysis scripts, the
stored results and the scripts which produce every figure, every table and every number quoted in the article.

The article bounds the field enhancement G of a passive structure that feeds a Rydberg-atom probe volume V_p. A sum rule over all
frequencies (Eq. 12 of the article),

    ∫ ω² G²(ω)/D(ω) dω ≤ 2π² c³ (1 − L0) / V_p,

gives for a single resonance the limit (Eq. 13)

    G² · FBW ≤ (1 − L0) · D λ³ / (2π² V_p),

and for a flat band of fractional width B the in-band form (Eq. 14) G²_min · B (1 + B²/12) ≤ (1 − L0) · D λ0³ / (4π V_p).
D is the directivity of the structure seen from the probe volume and L0 its static depolarization factor. Equation, figure and
table numbers in this repository refer to the version of the article submitted to Physical Review Applied.

## Contents

```
src/                full-wave solvers (NGSolve finite elements, spherical PML)
  fem_split_ring.py   split-ring resonator: transmit sweep, receive problem, direction scan            -> results/fem/
  fem_enhancer.py     enhancer families lgr (loop gap), folded (short-circuited plates), keyhole (block with holes
                      and a slot), optional glass; modes sweep, auto, dir, dc                          -> results/enhancer/
analysis/           scripts which turn the stored runs and the published numbers into results (they write to results/)
  split_ring_analysis.py   share of the bound used by the split ring (pole fit, three routes)
  enhancer_analysis.py     share of the bound for every enhancer run (three routes), reciprocity, directivity
  enhancer_summary.py      family tables, fringe-field fit, copper loss, plate family
  benchmark.py             published enhancers relative to the bound (Table II, Fig. 3)
  sensitivity_band.py      sensitivity-bandwidth law and published sensitivity gains (Table IV, Fig. 4)
  sum_rule_exact.py        two closed-form checks of the sum rule (sphere, TEM line with glass)
  appendix_a.py            closure of the sum rule with frequency and the counterexample table (Appendix A, Fig. 5, Table V)
  counterexample_tests.py  semi-analytic tests of the bound (touching metal and glass, multi-pole responses, averages)
  regimes.py               mode-volume and Chu/efficiency regimes, decomposition of two published designs
  arc_quantum.py           atomic quantities of the benchmark designs with ARC (Alkali Rydberg Calculator)
  arc_stark_dc.py          DC polarizability from a Stark map (ARC)
numbers/            numbers/make_numbers_1.py and make_numbers_2.py: every number quoted in the article (LaTeX macros in
                    numbers/out/numbers_1.tex and numbers_2.tex) and the five table bodies (numbers/out/table_*.tex)
figures/            one script per figure of the article; output in figures/out/
data/               the stored results (57 JSON files, 0.8 MB), read by the number, table and figure scripts
quick_test.py       a short check of the bound and of the sum rule against the stored data
```

## Installation

Tested with Python 3.13.13 on macOS (arm64) and the versions in `requirements.txt`: numpy 2.5.4, scipy 1.18.1, matplotlib 3.11.2,
and ngsolve / netgen-mesher 6.2.2608. Other platforms and versions were not tested.

```
python3.13 -m venv .venv
source .venv/bin/activate              # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
```

NGSolve and Netgen are needed only for the two solvers in `src/`. The figures, the tables, the numbers, the analysis scripts and the
quick test need numpy, scipy and matplotlib only. The two ARC scripts need `ARC-Alkali-Rydberg-Calculator` 3.10.2; they were run in a
separate environment whose versions are listed at the end of `requirements.txt`.

## Quick test

```
python quick_test.py
```

The test writes the limit in closed form again (Eqs. 13 and 14 and the second-order Butterworth form) and recomputes, for each of the
15 published designs of `data/benchmark.json`, the share of the limit from the stored inputs (frequency, G, Q range, V_p, D, line
shape). It then evaluates the sum rule for two closed-form ports: a sphere with a uniform current in free space (prediction
1 − L0 = 2/3) and a parallel-plate TEM line whose probe section touches both plates, without glass and with touching glass
(prediction 1). The last line reads `PASS` when every recomputed value agrees with the stored one within a relative 10⁻⁹ and every
closure is within 10⁻⁶. On an Apple M5 Max it takes 0.3 s. The printed closures are:

| Port | N (computed) | prediction | |N − prediction| |
|---|---|---|---|
| sphere, free space | 0.666666687 | 2/3 | 2.0e-08 |
| TEM line, no glass | 0.999999369 | 1 | 6.3e-07 |
| TEM line, touching glass (ε_r = 4.6, t = 0.25 l) | 0.999999204 | 1 | 8.0e-07 |

The largest relative difference between the recomputed shares of the limit and the stored ones is 3.3e-16.

## Figures, tables and numbers

Each script reads the stored data in `data/` and writes its output to `figures/out/` or `numbers/out/`. Run them from the repository
root:

```
python numbers/make_numbers_1.py                         # -> numbers/out/numbers_1.tex, table_margin.tex, table_margin.json
python numbers/make_numbers_2.py                         # -> numbers/out/numbers_2.tex, table_design.tex, table_definitions.tex,
                                                         #    table_sensitivity.tex, table_appendix_a.tex
python figures/fig1_geometry.py
python figures/fig2_approaching_bound.py k4_mesh2_pml +z # best design and incidence direction used in the article
python figures/fig3_benchmark.py
python figures/fig4_sensitivity_band.py
python figures/fig5_closure.py
```

The two number scripts and the five figure scripts take less than 3 s together. `numbers_1.tex` and `numbers_2.tex` define one LaTeX
macro for every number quoted in the article; the scripts check the stored values against each other (`assert` statements) before
they write a number.

| Article | Script | Data read (`data/`) |
|---|---|---|
| Fig. 1 | `figures/fig1_geometry.py` | `enhancer/k4_mesh2_pml_sweep.json` (run parameters), `enhancer/analysis.json` |
| Fig. 2 | `figures/fig2_approaching_bound.py` | `enhancer/analysis.json`, `enhancer/k4_mesh2_pml_sweep.json` |
| Fig. 3 | `figures/fig3_benchmark.py` | `table_margin.json` |
| Fig. 4 | `figures/fig4_sensitivity_band.py` | `enhancer/sensitivity_band.json` |
| Fig. 5 | `figures/fig5_closure.py` | `enhancer/appendix_a.json` |
| Table I | `numbers/make_numbers_2.py` (`table_design.tex`) | `enhancer/analysis.json`, `enhancer/g2_summary.json`, `enhancer/k4*` runs |
| Table II | `numbers/make_numbers_1.py` (`table_margin.tex`) | `benchmark.json` |
| Table III | `numbers/make_numbers_2.py` (`table_definitions.tex`) | `benchmark.json` (V_p and D of the rows; the text of the table is in the script) |
| Table IV | `numbers/make_numbers_2.py` (`table_sensitivity.tex`) | `enhancer/sensitivity_band.json` |
| Table V | `numbers/make_numbers_2.py` (`table_appendix_a.tex`) | `enhancer/appendix_a.json` |

`numbers/make_numbers_1.py` also writes `numbers/out/table_margin.json`, the input of Fig. 3; it is identical to the stored
`data/table_margin.json`.

## Re-running the analysis

The analysis scripts read `data/` and write to `results/`; the stored copies in `data/` are not overwritten.

```
python analysis/benchmark.py                 # -> results/benchmark.json (+ table and quick-look plot)
python analysis/sensitivity_band.py          # -> results/enhancer/sensitivity_band.json
python analysis/appendix_a.py                # -> results/enhancer/appendix_a.json
python analysis/sum_rule_exact.py            # -> results/sum_rule_exact.json
python analysis/counterexample_tests.py      # -> results/derivation/counterexample_tests.json   (about 7 s)
python analysis/regimes.py                   # -> results/derivation/regime.json
python analysis/split_ring_analysis.py data/fem/*_sweep.json        # -> results/fem/analysis.json (reads the *_dir.json of a run itself)
python analysis/enhancer_analysis.py data/enhancer/*_sweep.json     # -> results/enhancer/analysis.json (the same)
python analysis/enhancer_summary.py          # -> results/enhancer/g2_summary.json
python analysis/arc_quantum.py               # ARC environment, -> results/arc_quantum.json
python analysis/arc_stark_dc.py              # ARC environment, -> results/arc_stark_dc.json (about 15 s)
```

Run on the stored data, all eleven analysis scripts reproduce the stored files exactly: every number is equal (only the order of
the keys in the two `analysis.json` files may differ).

## Full-wave runs

The solvers write one JSON file per run and save it after every frequency point. Each stored run keeps its full parameter set
under the key `params` (lengths in metres, frequencies in hertz), so the command line can be rebuilt from it, for example for the
design of Figs. 1 and 2:

```
python src/fem_enhancer.py --name k4_mesh2_pml --family keyhole --mod sweep --Ri 0.008 --Ro 0.012 --t 0.06 --Rb 0.003 --Rb2 0.0
    --Lg 0.024 --tw 0.002 --nholes 2 --L 0.022 --w 0.025 --tp 0.001 --g 0.002 --slices 0,0.15,0.3,0.45,0.6,0.8,1 --glass 0.0 --er 4.6
    --Rd 0.062 --Rp 0.112 --alfa 1.5 --hmax 0.01 --hgap 0.002 --hmetal 0.0045 --grading 0.45 --p 2 --f1 3065000000.0
    --f2 3185000000.0 --n 17 --f0 3000000000.0 --nt 6 --nphi 12 --energy --recv --ncoarse 25 --wide 2.0 --workers 5
    --solver sparsecholesky
```

(one line). Adding `--dry` builds the geometry, the mesh and the finite-element space only and prints the number of unknowns, the
number of elements and V_p. For all 27 stored enhancer sweeps this mesh-only run reproduces the stored numbers exactly (each in
0.5–1.8 s). The field solutions are expensive: the time per frequency point is stored under `time_s`, and the stored enhancer sweeps
took 1 to 57 minutes each (27 sweeps, 5.6 hours together), the four split-ring sweeps 4 to 10 minutes each. The full-wave runs were not
repeated for this repository. To analyse new runs, pass the files in `results/` to `analysis/split_ring_analysis.py` or
`analysis/enhancer_analysis.py`.

## Data

| Folder / file (`data/`) | Contents | Written by |
|---|---|---|
| `fem/*_sweep.json`, `fem/*_dir.json` | split-ring runs: gap 2 mm on two mesh levels, gap 3 mm with glass, gap 4 mm; direction scan | `src/fem_split_ring.py` |
| `fem/analysis.json` | share of the bound of the split-ring runs | `analysis/split_ring_analysis.py` |
| `split_ring_summary.json` | summary of the split-ring check (pole share, peak resistance, geometry) | assembled during the study |
| `enhancer/*_sweep.json`, `*_dir.json`, `*_dc.json` | enhancer runs: transmit sweeps, direction scans, low-frequency limit (L0) | `src/fem_enhancer.py` |
| `enhancer/analysis.json` | share of the bound of every enhancer run | `analysis/enhancer_analysis.py` |
| `enhancer/g2_summary.json` | family tables, fringe-field fit, copper loss, plate family | `analysis/enhancer_summary.py` |
| `enhancer/sensitivity_band.json` | sensitivity-bandwidth law and published sensitivity gains | `analysis/sensitivity_band.py` |
| `enhancer/appendix_a.json` | closure curves and counterexample table of Appendix A | `analysis/appendix_a.py` |
| `benchmark.json` | published enhancers relative to the bound | `analysis/benchmark.py` |
| `table_margin.json` | rows of Table II (input of Fig. 3) | `numbers/make_numbers_1.py` |
| `sum_rule_exact.json` | closed-form checks of the sum rule | `analysis/sum_rule_exact.py` |
| `derivation/counterexample_tests.json`, `derivation/regime.json` | tests of the bound, regimes | `analysis/counterexample_tests.py`, `analysis/regimes.py` |
| `arc_quantum.json`, `arc_stark_dc.json` | atomic quantities (ARC 3.10.2) | `analysis/arc_quantum.py`, `analysis/arc_stark_dc.py` |
| `published/published_rows_scan.json`, `published/published_rows_fulltext.json` | numbers read from the published articles, with page and figure of the source | read by hand |
| `mao2024_fig3c.json` | digitized curves of Fig. 3c of Mao et al. (2024) | digitized by hand |

Names of the enhancer runs: the first letter gives the family (`a` loop gap, `b` folded plates, `c`, `d`, `k` keyhole block), then
the main sizes in millimetres (`2h` two holes, `Rb` hole radius, `Lg` slot length, `t` block thickness, `L`, `w` plate length and
width, `g` gap). `k4` is the design of Figs. 1 and 2; `k4_mesh2`, `k4_mesh3` are finer meshes of it, `k4_mesh2_pml` the `k4_mesh2` mesh
with a larger PML (outer radius 0.112 m instead of 0.097 m, PML parameter 1.5 instead of 3), `k4glass1` and `k4glass2` the design
with glass on the slot faces and with a closed cell in the slot (both with the larger PML).

Units and notation: SI units unless the key names another unit (`_mm3`, `_GHz`, `_dB`, ...). G is a field-amplitude ratio, FBW
the fractional bandwidth read from the G² curve, Q a power Q (Q_power = √3 Q_field for a Lorentzian when a paper gives the half
width of the field curve), D the directivity (1.5 for a small structure), V_p the probe volume, L0 the static depolarization
factor and ρ (`rho_pole`) the share of the limit reached by a resonance. Sensitivities S are in V/m/√Hz. The solvers use the time
factor e^{-iωt}.

The published designs of the benchmark and their sources (identifiers from the reference list of the article): Holloway et al.,
Appl. Phys. Lett. (2022), 10.1063/5.0088532; Sandidge et al., IEEE Trans. Microw. Theory Techn. (2024), 10.1109/TMTT.2024.3355763;
Wu et al., Commun. Eng. (2026), 10.1038/s44172-026-00631-6; Wang et al., IEEE AWPL (2026), 10.1109/LAWP.2026.3667578; Gao et al.,
IEEE AWPL (2026), 10.1109/LAWP.2025.3621295; Wu et al., IEEE TAP (2025), 10.1109/TAP.2024.3480459; Yang et al., IEEE TAP (2024),
10.1109/TAP.2024.3385918; Zhou et al., IEEE TAP (2025), 10.1109/TAP.2025.3596373; Wan et al., IEEE AWPL (2026),
10.1109/LAWP.2025.3614240; Mao et al., IEEE TAP (2024), 10.1109/TAP.2024.3439862; Nan et al. (2026), arXiv:2610.35315.
ARC: Sibalic et al., Comput. Phys. Commun. 220, 319 (2017), 10.1016/j.cpc.2017.06.015.

## Licence

The code is licensed under the MIT licence (`LICENSE`). The data in `data/` are licensed under the Creative Commons Attribution 4.0
International licence (`LICENSE-DATA.md`). The numbers read from published articles are quoted with their sources.

## Citation

Please cite the article (see `CITATION.cff`).
