"""One-off (2026-12-23): spread the unfinished slices over six boxes. The two running boxes keep the head of their own lists (their
pools walk the list in order and cannot be changed while running); the rest goes to the new boxes. Writes runs_gram/prod/keep_<box>.txt
and tasks2_<box>.txt. No slice is assigned twice."""
import re, random
D = 'runs_gram/prod/'; P = {}
for l in open(D + 'probes_v3.txt'):
    m = re.match(r'probe (\d+) .* best (\d+) est ([\d.]+)', l)
    if m: P[int(m[1])] = float(m[3])
def tasks(f): return [tuple(map(int, l.split())) for l in open(D + f) if l.strip()]
def done(f): return {tuple(map(int, m.group(1, 2, 3, 4))) for m in (re.match(r'slice (\d+) (\d+) (\d+) (\d+) RESULT .*complete=1', l) for l in open(D + f)) if m}
w = lambda t: P[t[0]] / t[3]
old = {'m5': tasks('tasks_m5_B1.txt'), 'm6': tasks('tasks_m6_A.txt')}; extra = tasks('tasks_m6_B2.txt')
dn = done('results_m5.txt') | done('results_m6.txt'); cap = {'m5': 96, 'm6': 224, 'm7': 224, 'm8': 224, 'm9': 128, 'm10': 128}; tot = sum(cap.values())
todo = {b: [t for t in old[b] if t not in dn] for b in old}; W = sum(map(w, todo['m5'])) + sum(map(w, todo['m6'])) + sum(map(w, extra))
pool = list(extra); keep = {}
for b in old:
    share = W * cap[b] / tot; acc = 0; k = 0
    while k < len(todo[b]) and acc < share: acc += w(todo[b][k]); k += 1
    keep[b] = todo[b][:k]; pool += todo[b][k:]; open(D + f'keep_{b}.txt', 'w').write("".join("%d %d %d %d\n" % t for t in keep[b]))
    print(b, 'not done', len(todo[b]), 'keeps', k, 'est h %.0f' % (acc / 3600))
random.Random(11).shuffle(pool); new = ['m7', 'm8', 'm9', 'm10']; out = {b: [] for b in new}; load = {b: 0.0 for b in new}
for t in sorted(pool, key=w, reverse=True):
    b = min(new, key=lambda x: load[x] / cap[x]); out[b].append(t); load[b] += w(t)
for b in new:
    random.Random(5).shuffle(out[b]); open(D + f'tasks2_{b}.txt', 'w').write("".join("%d %d %d %d\n" % t for t in out[b])); print(b, 'slices', len(out[b]), 'est h %.0f' % (load[b] / 3600))
allt = [t for b in old for t in keep[b]] + [t for b in new for t in out[b]]
assert len(allt) == len(set(allt)) and set(allt) | dn >= set(old['m5']) | set(old['m6']) | set(extra) and not (set(allt) & dn)
print('remaining slices', len(allt), 'est h %.0f' % (W / 3600), '-> x1.22 x0.89 = %.0f vCPU-h, %.1f h on %d vCPUs' % (W / 3600 * 1.22 * 0.89, W / 3600 * 1.22 * 0.89 / tot, tot))
