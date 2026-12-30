"""Grey curve of Fig. 4(b): direction-averaged S = G^2/D of the single block (k4) over the whole band of Fig. 4. k4_eighth_sweep.json covers only 3.065-3.185 GHz;
the wide range is swept again with the same code, mesh settings and 1/8 model (transmit solution only). Output: results/fields/single_block_sweep.json."""
import argparse, json, sys
import numpy as np
from fem_field import fs, ng, S, FIELDS
a = argparse.Namespace(**json.loads((S/'k4_eighth_sweep.json').read_text())['params']); a.glass, a.closedcell, a.recv, a.energy, a.name = 0.0, 0, 0, 0, 'single_block'
fs.FOLDER = FIELDS; f0 = 3.12627e9
fl = np.unique(np.r_[np.linspace(2.45e9, 3.8e9, 28), f0*(1+np.linspace(-.05, .05, 41)), f0*(1+np.linspace(-.012, .012, 25))]).round(-3)
ng.SetNumThreads(4)
with ng.TaskManager(): fs.sweep(a, None, fl)
