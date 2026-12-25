"""tally of the output files of parts B and C (out/*.txt)"""
import sys, glob, re, os, collections
d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out')
# ---- B
tot = collections.Counter(); cubes = set(); kb = 0; kbbad = 0; prob = []; resc = collections.Counter()
for f in glob.glob(os.path.join(d, 'b_all_*.txt')):
    for line in open(f):
        if not line.startswith('cube'):
            prob.append(line.strip()[:300]); continue
        n = int(line.split()[1])
        if n in cubes: continue
        cubes.add(n)
        if 'KNOWNBAD' in line: kb += 1; kbbad += 'problems=0' not in line; continue
        if 'ERROR' in line: prob.append(line.strip()[:300]); continue
        for k, v in re.findall(r'(\w+)=(\d+)', line): tot[k] += int(v)
        resc[re.search(r'res \[([\d, ]+)\]', line).group(1).replace(', ', '/')] += 1
print(f"B: cubes done {len(cubes)} (known-bad {kb}, disagreeing with the list {kbbad}); compared {len(cubes)-kb}; residual classes {dict(resc)}")
print("   totals:", dict(tot)); print("   problem lines:", len(prob)); [print("     ", p) for p in prob[:10]]
# ---- C
RES = {}
pf = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'runs_gram', 'prod', 'probes_v3.txt')
if os.path.exists(pf):
    for line in open(pf):
        mm = re.match(r'probe (\d+) part .* res (\S+) types', line)
        if mm: RES[int(mm.group(1))] = mm.group(2)
def tally(pat, tag):
    c = collections.Counter(); cub = set(); notes = []; perm = collections.Counter(); nk = collections.Counter(); last = None
    for f in glob.glob(os.path.join(d, pat)):
        for line in open(f):
            if line.startswith('   '):
                notes.append(line.strip()[:260]); kind = re.sub(r'\d+', 'N', line.strip().split(', e.g.')[0]); nk[(kind, RES.get(last, '?'))] += 1; continue
            if 'ERROR' in line: c['errors'] += 1; c['err_timeout'] += 'TimeoutError' in line; c['err_nofile'] += 'no file' in line; continue
            m = re.search(r'cube (\d+) block (\d+) orbits \[([\d, ]+)\] ntypes \[([\d, ]+)\] myS (\d+) myW (\d+) engine \[([\d, ]+)\] levelsW \[([\d, ]+)\].* danger (\d+) notes (\d+)', line)
            if not m: continue
            last = int(m.group(1))
            c['cases'] += 1; cub.add(int(m.group(1))); perm[RES.get(int(m.group(1)), '?')] += 1; perm['withW ' + RES.get(int(m.group(1)), '?')] += int(m.group(6)) > 0; S, W = int(m.group(5)), int(m.group(6)); eng = list(map(int, m.group(7).split(', ')))
            c['S_leaves'] += S; c['W_leaves'] += W; c['engine_leaves_bin0'] += eng[0]; c['cases_with_W_leaves'] += W > 0; c['cases_with_S_leaves'] += S > 0
            c['cases_all_engines_equal_W'] += all(e == W for e in eng); c['danger'] += int(m.group(9)); c['cases_with_notes'] += int(m.group(10)) > 0
            c['my_nodes'] += sum(map(int, m.group(8).split(', '))); c['norb_%d' % len(m.group(3).split(','))] += 1
            c['bins'] = len(eng)
            j = re.search(r'f3: nodes (\d+) dead-list (\d+) no-partner (\d+) passed (\d+) sig: pairs (\d+) wild (\d+) viol (\d+)', line)
            if j:
                c['join_nodes'] += int(j.group(1)); c['join_no_partner'] += int(j.group(3)); c['join_passed'] += int(j.group(4)); c['sig_pairs'] += int(j.group(5)); c['sig_viol'] += int(j.group(7))
                c['cases_join_fired'] += int(j.group(1)) > 0; c['cases_join_fired_and_W_leaves'] += (int(j.group(1)) > 0 and W > 0); c['cases_join_fired_and_S_leaves'] += (int(j.group(1)) > 0 and S > 0)
    print(f"{tag}: cubes {len(cub)}", dict(c)); print("   cases by residual class (pr/ps/mr/ms):", dict(perm)); print("   note lines:", len(notes)); [print("     ", v, "x", k) for k, v in sorted(nk.items())]
tally('c_static_*.txt', 'C static'); tally('c_deep_*.txt', 'C deep'); tally('c_hint_*.txt', 'C hint'); tally('c_h2_*.txt', 'C hint2')
for f in glob.glob(os.path.join(d, 'c_hint_*.txt')):
    for line in open(f):
        if line.startswith('hint cube'): print("   ", line.strip()[:200])
