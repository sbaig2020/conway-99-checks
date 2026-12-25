"""Status of the central-involution production run from local copies: prodstat.py <probes> <tasks files...> -- <results files...>"""
import sys, re, collections
a = sys.argv[1:]; k = a.index("--"); probes, tfiles, rfiles = a[0], a[1:k], a[k + 1:]
P = {}; kb = 0
for l in open(probes):
    m = re.match(r'probe (\d+) .* best (\d+) est ([\d.]+)', l)
    if m: P[int(m[1])] = (int(m[2]), float(m[3]))
    kb += 'KNOWNBAD' in l
T = set()
for f in tfiles: T |= {tuple(map(int, l.split())) for l in open(f) if l.strip()}
done = {}; leaves = collections.Counter(); bad = []; sol = []; vers = collections.Counter(); cpu = 0.0
import os
for f in [f for f in rfiles if os.path.exists(f)]:
    for l in open(f):
        m = re.match(r'slice (\d+) (\d+) (\d+) (\d+) RESULT (ver=\S+ )?root=\d+ leaves=(\d+) complete=(\d) deepest=\d+ seconds=([\d.]+)', l)
        if m:
            t = tuple(map(int, m.group(1, 2, 3, 4))); cpu += float(m[8]); vers[m[5]] += 1; leaves[m[6]] += 1
            if m[7] == '1': done[t] = float(m[8])
            else: bad.append(l[:120])
        elif 'SOLUTION' in l: sol.append(l[:200])
        elif l.strip(): bad.append(l[:160])
need = collections.Counter(t[0] for t in T); got = collections.Counter(t[0] for t in done if t in T)
est_done = sum(P[t[0]][1] / t[3] for t in done if t in T); est_all = sum(P[n][1] for n in need)
act = sum(v for t, v in done.items() if t in T)
print(f"cubes: feasible {len(P)} (known-bad {kb}); planned {len(need)}; complete {sum(got[n] == need[n] for n in need)}")
print(f"slices: {len([t for t in done if t in T])}/{len(T)} complete; stray (not in tasks) {len([t for t in done if t not in T])}")
print(f"CPU h used {cpu/3600:.1f}; estimate for the finished slices {est_done/3600:.1f} h -> actual/estimate {act/max(est_done,1):.2f}; planned total {est_all/3600:.0f} h; projected total {est_all/3600*act/max(est_done,1):.0f} h = ${est_all/3600*act/max(est_done,1)*0.0247:.0f}")
print(f"leaves histogram {dict(leaves)}; engine versions {dict(vers)}; SOLUTION lines {len(sol)}; incomplete/error/other lines {len(bad)}")
for l in sol[:5] + bad[:5]: print("   ", l.rstrip())
