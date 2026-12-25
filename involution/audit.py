"""Final audit of the central-involution production run (Mac side, reads runs_gram/prod).
For every feasible cube of the probe file: exactly one (block, nwk) in the task files, every worker 0..nwk-1 has a RESULT line with
complete=1, all slices of the cube report the same root count, and the root nodes visited by the workers add up to that count
(the workers split the candidate types of the first orbit by index mod nwk, so a lost or doubled share shows here).
usage: audit.py   -> prints the tally and lists every cube that is not clean."""
import re, glob, collections
D = 'runs_gram/prod/'; feas = set(); bad = set()
for l in open(D + 'probes_v3.txt'):
    m = re.match(r'probe (\d+) part \[[^]]*\] (KNOWNBAD|res)', l)
    if m: (bad if m[2] == 'KNOWNBAD' else feas).add(int(m[1]))
plan = collections.defaultdict(set)
for f in ('tasks_m6_A.txt', 'tasks_m6_B2.txt', 'tasks_m5_B1.txt'):
    for l in open(D + f):
        if l.strip(): n, bl, wk, nwk = map(int, l.split()); plan[n].add((bl, nwk, wk))
R = collections.defaultdict(dict); other = []; sol = []; ver = collections.Counter(); dup = 0; cpu = 0.0
for f in sorted(glob.glob(D + 'results_m*.txt')):
    for l in open(f):
        m = re.match(r'slice (\d+) (\d+) (\d+) (\d+) RESULT ver=(\d+) root=(\d+) leaves=(\d+) complete=(\d) .*seconds=([\d.]+) .*levels: (\d+)', l)
        if not m:
            (sol if ' SOLUTION' in l else other).append(l.strip()[:200]); continue
        n, bl, wk, nwk, v, root, lv, comp = map(int, m.group(1, 2, 3, 4, 5, 6, 7, 8)); key = (bl, nwk, wk)
        if key in R[n]: dup += 1
        R[n][key] = (root, lv, comp, int(m[10]), v); ver[v] += 1; cpu += float(m[9])
clean = 0; prob = []
for n in sorted(feas):
    P = plan[n]; shapes = {(bl, nwk) for bl, nwk, wk in P}
    if len(shapes) != 1 or {wk for _, _, wk in P} != set(range(next(iter(shapes))[1])): prob.append((n, 'plan not one full split')); continue
    miss = [k for k in P if k not in R[n]]
    if miss: prob.append((n, f'{len(miss)} of {len(P)} slices missing')); continue
    rows = [R[n][k] for k in P]
    if any(r[2] != 1 for r in rows): prob.append((n, 'incomplete slice')); continue
    if any(r[1] != 0 for r in rows): prob.append((n, 'LEAVES > 0')); continue
    if len({r[0] for r in rows}) != 1: prob.append((n, 'root counts differ')); continue
    if sum(r[3] for r in rows) != rows[0][0]: prob.append((n, f'root nodes {sum(r[3] for r in rows)} != root {rows[0][0]}')); continue
    clean += 1
kinds = collections.Counter(p[1].split(' of ')[-1] if 'missing' in p[1] else p[1] for p in prob)
print(f"cubes: {len(feas)} feasible + {len(bad)} known-bad = {len(feas) + len(bad)}; clean (all slices complete, leaves 0, roots add up): {clean}; not clean: {len(prob)}")
print("not clean by kind:", dict(collections.Counter('slices missing' if 'missing' in p[1] else p[1] for p in prob)))
print(f"result lines: {sum(ver.values())} RESULT (engine versions {dict(ver)}), duplicates {dup}, SOLUTION {len(sol)}, other {len(other)}; CPU h {cpu / 3600:.0f}")
print("stray results (cube not feasible or slice not planned):", sum(1 for n in R for k in R[n] if n not in feas or k not in plan[n]))
for p in prob:
    if 'missing' not in p[1]: print("  cube", *p)
for l in sol + other: print("  LINE", l)
