"""Run count of the full-wave solutions: frequency points, directions, unknowns and time of every stored json file, and the list data/runs.csv.

Run: python analysis/count_runs.py [folder]   -> <folder>/run_count.json and <folder>/runs.csv (default folder: results; the stored copies are in data/).
One frequency point = one solution of a finite element matrix. In the direction files many right-hand sides are solved at one frequency; they are counted separately.
Run times: a file without a stored time has an empty cell in runs.csv (and 0 in run_count.json); no time is estimated.
"""
import collections, csv, glob, json, os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DIRS = ['data/fem', 'data/enhancer', 'data/symmetric', 'data/fields']
TARGET = os.path.join(ROOT, sys.argv[1] if len(sys.argv) > 1 else 'results')
r = lambda v: round(float(v), 7)


def structure(p):
    """Structure = the dimensions that fix the geometry and the dielectric. Settings of the mesh, the PML, the frequency, the conductivity and the loss do not enter;
    default values that are stored in the file but not used by the family do not enter either."""
    p = dict(p); a = p.get('family')
    if a is None and 'Rb' in p:                                                        # field runs (src/fem_field.py): block without dipoles, or block with two dipoles
        if p.get('La') is None: a = 'keyhole'; p['Lg2'] = 0
        else: a = 'dipole'; p.setdefault('ndip', 2)
    glass = r(p.get('glass', 0) or 0); er = r(p['er']) if glass > 0 else None
    if a in (None, 'lgr'): return ('ring',) + tuple(r(p[k]) for k in ('Ri', 'Ro', 't', 'g')) + (glass, er)
    if a == 'folded': return (a,) + tuple(r(p[k]) for k in ('L', 'w', 'tp', 'g')) + (glass, er)
    if a == 'keyhole':
        new = 'Lg2' in p; nh = 2 if new else p.get('nholes', 2); Rb2 = p['Rb'] if new or not p.get('Rb2') else p['Rb2']
        return (a,) + tuple(r(p[k]) for k in ('Rb', 'Lg', 'tw', 't', 'g')) + (r(Rb2) if nh == 2 else None, nh, glass, p.get('closedcell', 0) if glass > 0 else None, er)
    if a == 'pair': return (a,) + tuple(r(p[k]) for k in ('Rb', 'Lg', 'g', 'tw', 't', 'Rb2', 'Lg2', 'g2', 'tw2', 't2', 's', 'Hextra2'))
    if a == 'dipole': return (a,) + tuple(r(p[k]) for k in ('Rb', 'Lg', 'g', 'tw', 't', 'La', 'wa', 'ta', 'hd', 'tpd', 'ndip'))
    if a == 'holloway':
        hc = p.get('cell', 0); return (a,) + tuple(r(p[k]) for k in ('w_strip', 't_metal', 'gp', 'Lp', 'Wy', 'Hx', 'xlev')) + (p.get('nometal', 0), hc, (r(p['er']), r(p['tc']), r(p['Lc'])) if hc else None)
    raise ValueError(a)


row, same, PAR = [], collections.Counter(), {}
for d in DIRS:
    for f in sorted(glob.glob(os.path.join(ROOT, d, '**', '*.json'), recursive=True)):
        try:
            j = json.load(open(f))
        except ValueError:
            continue
        if not isinstance(j, dict) or 'ndof' not in j:
            continue
        nk = j.get('points') or []
        yn = j.get('dirs') or []
        fr = len(nk) if nk else 1
        time = j.get('time_s') or sum(n.get('time_s', n.get('time', 0)) or 0 for n in nk or j.get('freqs') or [] if isinstance(n, dict))
        row.append(dict(file=os.path.relpath(f, ROOT), ndof=j['ndof'], freq=fr, directions=len(yn), time_s=time, structure='|'.join(map(str, structure(j.get('params', {}))))))
        same[(j['ndof'], fr, os.path.basename(f))] += 1
        PAR[row[-1]['file']] = j.get('params', {})

summary = dict(file=len(row), structure=len({s['structure'] for s in row}), freq=sum(s['freq'] for s in row), dir_right_hand_sides=2 * sum(s['directions'] for s in row),
            max_ndof=max(s['ndof'] for s in row), min_ndof=min(s['ndof'] for s in row),
            files_with_time=sum(1 for s in row if s['time_s']), time_hours=sum(s['time_s'] for s in row) / 3600,
            family=dict(collections.Counter(y.split('|')[0] for y in {s['structure'] for s in row})), same_name=[k for k, v in same.items() if v > 1])
for d in DIRS:
    a = [s for s in row if s['file'].startswith(d)]
    summary[d] = dict(file=len(a), freq=sum(s['freq'] for s in a), directions=sum(s['directions'] for s in a), largest=max((s['ndof'] for s in a), default=0))
os.makedirs(TARGET, exist_ok=True)
json.dump(dict(summary=summary, row=row), open(os.path.join(TARGET, 'run_count.json'), 'w'), ensure_ascii=False, indent=1)
with open(os.path.join(TARGET, 'runs.csv'), 'w', newline='') as fcsv:
    out_csv = csv.writer(fcsv, lineterminator='\n')
    out_csv.writerow(['file', 'structure', 'mode', 'unknowns', 'frequencies', 'directions', 'run_time_s', 'parameters'])
    for s in row:
        p = PAR[s['file']]
        out_csv.writerow([s['file'], s['structure'], p.get('mod', 'single'), s['ndof'], s['freq'], s['directions'], round(s['time_s'], 3) if s['time_s'] else '',
                          json.dumps({k: v for k, v in p.items() if k not in ('name', 'mod')}, sort_keys=True)])
print(json.dumps(summary, ensure_ascii=False, indent=1))
for s in sorted(row, key=lambda s: -s['ndof'])[:8]:
    print(s)
