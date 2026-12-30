"""Common part of the figures: paths, style and saving.
save(fig, name) writes figures/out/<name>.pdf and .png (300 dpi). The figures are drawn at the printed size (one column 8.5 cm, two columns 17 cm)."""
import json, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent; K = HERE.parent
OUT = HERE/'out'; OUT.mkdir(parents=True, exist_ok=True); ENH = K/'data/enhancer'; FEM = K/'data/symmetric'; FIELDS = K/'data/fields'
import numpy as np                                                                       # noqa: E402
import matplotlib; matplotlib.use('Agg')                                                 # noqa: E402,E702
import matplotlib.pyplot as plt                                                          # noqa: E402
import plotstyle as st                                                                 # noqa: E402
CM = 1/2.54; W1, W2 = 8.5*CM, 17*CM
st.build(); matplotlib.rcParams.update({'legend.fontsize': 8, 'xtick.labelsize': 8, 'ytick.labelsize': 8})   # smallest text 8 pt at the printed size
numbers = lambda: json.loads((K/'data/numbers_3.json').read_text())


def save(fig, name, dpi=300):
    for u in ('pdf', 'png'): fig.savefig(OUT/f'{name}.{u}', dpi=dpi if u == 'png' else 600)
    print('written: figures/out/' + name + '.pdf, .png')
