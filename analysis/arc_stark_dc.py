#!/usr/bin/env python3
"""DC polarizability by diagonalizing the Stark map (ARC 3.10.2; check of the Mao 2024 value). Run: python analysis/arc_stark_dc.py"""
import numpy as np, warnings, json, pathlib
warnings.filterwarnings("ignore")
from arc import Caesium, StarkMap
cs = Caesium()
out = {}
for (n,l,j,mj,Emax) in [(64,2,2.5,0.5,300.0),(64,2,2.5,1.5,300.0),(64,2,2.5,2.5,300.0),(70,0,0.5,0.5,300.0),(72,2,2.5,0.5,200.0),(44,2,2.5,0.5,2000.0)]:
    sm = StarkMap(cs)
    sm.defineBasis(n,l,j,mj,n-8,n+8,20,progressOutput=False)
    sm.diagonalise(np.linspace(0.,Emax,60), progressOutput=False)
    a = sm.getPolarizability(showPlot=False, minStateContribution=0.9)
    print(f"{n}{'SPDF'[l]}{int(2*j)}/2 mj={mj}: DC alpha = {a:.2f} MHz cm2/V2  (Emax {Emax} V/m)")
    out[f"{n}{'SPDF'[l]}{int(2*j)}/2 mj={mj}"] = {"alfa_DC_MHzcm2V2": float(a), "Emax_V/m": Emax}
(pathlib.Path(__file__).resolve().parent.parent / "results").mkdir(exist_ok=True)
(pathlib.Path(__file__).resolve().parent.parent / "results" / "arc_stark_dc.json").write_text(json.dumps(out, indent=1))
