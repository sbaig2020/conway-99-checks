"""Part E: my own audit of the production result files (runs_gram/prod/results_m*.txt): every cube that is not known-bad must have,
for ONE block and ONE worker count nw, all slices 0..nw-1, each with leaves=0 and complete=1, no SOLUTION line anywhere.
Known-bad is decided by my own code (core.known_violation), not by the project's list."""
import sys, os, glob, pickle, collections
HERE = os.path.dirname(os.path.abspath(__file__)); M3DIR = os.environ.get('M3DIR') or os.path.dirname(HERE)
from core import Model, cube_known, known_violation
cl = pickle.load(open(os.path.join(M3DIR, 'runs_gram', 'cubes14.pkl'), 'rb')); mo = Model(14)
bad_mine = set(n for n, (part, M, Psi, st) in enumerate(cl) if known_violation(mo, *cube_known(mo, M, Psi)) is not None)
bad_list = set(pickle.load(open(os.path.join(M3DIR, 'runs_gram', 'knownbad14.pkl'), 'rb')))
print("known-bad: mine", len(bad_mine), "listed", len(bad_list), "identical", bad_mine == bad_list)
sl = collections.defaultdict(lambda: collections.defaultdict(list)); other = 0; sol = 0; lines = 0; vers = collections.Counter()
for f in sorted(glob.glob(os.path.join(M3DIR, 'runs_gram', 'prod', 'results_m*.txt'))):
    for line in open(f):
        lines += 1
        if 'SOLUTION' in line: sol += 1
        p = line.split()
        if len(p) < 6 or p[0] != 'slice' or p[5] != 'RESULT': other += 1; continue
        kv = dict(x.split('=') for x in p[6:] if '=' in x)
        sl[int(p[1])][(int(p[2]), int(p[4]))].append((int(p[3]), kv)); vers[kv.get('ver')] += 1
clean = 0; notclean = []
for n in range(len(cl)):
    if n in bad_mine: continue
    good = False
    for (bl, nw), rows in sl[n].items():
        have = collections.defaultdict(list)
        for wk, kv in rows: have[wk].append(kv)
        if set(have) == set(range(nw)) and all(kv['leaves'] == '0' and kv['complete'] == '1' for v in have.values() for kv in v) \
           and len(set(kv['root'] for v in have.values() for kv in v)) == 1: good = True
    if good and all(kv['leaves'] == '0' for rows in sl[n].values() for wk, kv in rows): clean += 1
    else: notclean.append(n)
print(f"result lines {lines} (RESULT {sum(vers.values())}, versions {dict(vers)}), other lines {other}, SOLUTION lines {sol}")
print(f"cubes {len(cl)} = known-bad {len(bad_mine)} + to search {len(cl) - len(bad_mine)}; fully covered with leaves=0 complete=1: {clean}; not clean: {len(notclean)} {notclean[:10]}")
print("result lines for known-bad cubes:", sum(1 for n in bad_mine if n in sl))
