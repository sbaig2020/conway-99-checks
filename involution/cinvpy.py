"""Export for cinv.c, an independent Python reference of the same rule set, controls, and the per-cube driver (central involution, v=99).
CLI:
  cinvpy.py sub <cube> <seed> <ntypes>        C vs Python reference, full depth, on a random sub-instance of a v=99 cube (block orbits only)
  cinvpy.py ctl <graph name> <seed> [nknown [ndecoy]]   positive control on a real Cayley graph srg(81,..) with sigma = -1: must FIND it;
                                                        then TIGHT (one rank bound lowered by 1): must NOT find it
  cinvpy.py cube <cube> <dir> [tmax]          production: one (M,Psi) cube of srg(99,14,1,2) + central involution
"""
import sys, os, math, random, subprocess, pickle, itertools, time
from fractions import Fraction as Fr
import central as C
HERE = os.path.dirname(os.path.abspath(__file__)); BIN = os.environ.get('CINVBIN') or os.path.join(HERE, 'cinv')

def scaled(Q, nm):
    t = Q.tab[nm]; KV = Q.KV
    vals = [t['t00']] + [t['t0'][x] for x in KV] + [t['T'][x][y] for x in KV for y in KV] + [Q.dg[nm], Q.dg1[nm]] + [C.offdiag(Q.P, *s)[nm] for s in C.STATES]
    L = 1
    for x in vals: L = L * x.denominator // math.gcd(L, x.denominator)
    return L, [int(x * L) for x in vals]
def export(Q, orbits, types, loops, nb, path, exact=('ps', 'ms'), lam=1, mu=2, res=None):
    """orbits: representatives in index order (block = first nb); types[w]: list of frozensets of known vertices"""
    KV = Q.KV; idx = {x: i for i, x in enumerate(KV)}; sig = Q.Mo['sig']; nk = len(KV); assert nk <= 64 and len(orbits) <= 30
    spaces = list(exact) + [nm for nm in C.NAMES if nm not in exact]; res = res or [Q.res[nm] for nm in exact]
    out = [f"{nk} {len(orbits)} {nb} {lam} {mu} {Q.P['k']} {res[0]} {res[1]}", " ".join(str(idx[sig[x]]) for x in KV)]
    for x in KV: out.append(" ".join(str(Q.adj(x, y)) for y in KV))
    for i, nm in enumerate(spaces):
        L, ints = scaled(Q, nm); t00, t0, T, dgs, offs = ints[0], ints[1:1+nk], ints[1+nk:1+nk+nk*nk], ints[-6:-4], ints[-4:]
        if i < 2 and max(abs(d) for d in dgs) >= 2**29: raise OverflowError("exact-space entries too large for the 128/192-bit arithmetic")
        assert 60 * max(abs(x) for x in ints) < 2**62
        out.append(f"{dgs[0]} {dgs[1]} {' '.join(map(str, offs))} {t00}"); out.append(" ".join(map(str, t0)))
        for a in range(nk): out.append(" ".join(map(str, T[a*nk:(a+1)*nk])))
    for w in orbits:
        out.append(f"{loops[w]} {len(types[w])}")
        for nb_ in types[w]: out.append(f"{len(nb_)} " + " ".join(str(idx[x]) for x in sorted(nb_)))
    open(path, 'w').write("\n".join(out) + "\n")
def run_c(path, tmax=1e9, maxdepth=99, flags=0, worker=None):
    r = subprocess.run([BIN, path, str(tmax), str(maxdepth), str(flags)] + ([str(worker[0]), str(worker[1])] if worker else []), capture_output=True, text=True); assert r.returncode == 0, r.stderr
    sols = []; info = None
    for line in r.stdout.splitlines():
        if line.startswith("SOLUTION"):
            sols.append([list(map(int, part.split())) for part in line.split("|")[1:]])
        if line.startswith("RESULT"):
            info = dict(kv.split("=") for kv in line.split() if "=" in kv); head, fk = line.split("levels:")[1].split("fk:"); info['levels'] = list(map(int, head.split())); info['line'] = line
    return info, sols

# ---------------------------------------------------------------- independent reference (Fractions, whole-structure checks)
def ref_levels(Q, orbits, types, loops, maxdepth, exact=('ps', 'ms'), lam=1, mu=2, res=None):
    sig = Q.Mo['sig']; kk = Q.P['k']; res = dict(zip(exact, res)) if res else {nm: Q.res[nm] for nm in exact}; counts = [0] * (maxdepth + 2); sols = []
    dgw = lambda nm, w: (Q.dg1 if loops[w] else Q.dg)[nm]
    def schur(nm, ws, nbs, st):
        m = len(ws); return [[(dgw(nm, ws[i]) if i == j else C.offdiag(Q.P, *st[(min(i, j), max(i, j))])[nm]) - C.r_base(Q, nm, nbs[i], nbs[j]) for j in range(m)] for i in range(m)]
    def nbhds(ws, nbs, st):
        N = C.r_nbhds(Q, ws, nbs, st)
        for w in ws:
            if loops[w]: N[w].add(sig[w]); N[sig[w]].add(w)
        return N
    def vertex_ok(N):
        V = list(N)
        for a in range(len(V)):
            if len(N[V[a]]) > kk: return False
            for b in range(a):
                if len(N[V[a]] & N[V[b]]) > (lam if V[b] in N[V[a]] else mu): return False
        return True
    def rec(d, nbs, st):
        if d == len(orbits): sols.append((list(nbs), dict(st))); return
        if d >= maxdepth: return
        w = orbits[d]; ws = orbits[:d+1]
        for nb in types[w]:
            dd = {nm: dgw(nm, w) - C.r_base(Q, nm, nb, nb) for nm in C.NAMES}
            if any(x < 0 for x in dd.values()) or any(res[nm] == 0 and dd[nm] != 0 for nm in exact): continue
            per = []
            for e in range(d):
                de = {nm: dgw(nm, orbits[e]) - C.r_base(Q, nm, nbs[e], nbs[e]) for nm in C.NAMES}; lst = []
                for s in C.STATES:
                    if len(nbs[e] & nb) > (lam if s[0] else mu) or len(nbs[e] & {sig[x] for x in nb}) > (lam if s[1] else mu): continue
                    if all((C.offdiag(Q.P, *s)[nm] - C.r_base(Q, nm, nbs[e], nb))**2 <= de[nm] * dd[nm] for nm in C.NAMES): lst.append(s)
                if not lst: break
                per.append(lst)
            else:
                for ss in itertools.product(*per):
                    st2 = dict(st); st2.update({(e, d): ss[e] for e in range(d)}); nbs2 = nbs + [nb]
                    if not vertex_ok(nbhds(ws, nbs2, st2)): continue
                    good = True
                    for nm in exact:
                        p, rk = C.psd_rank(schur(nm, ws, nbs2, st2))
                        if not p or rk > res[nm]: good = False; break
                    if good: counts[d+1] += 1; rec(d+1, nbs2, st2)
    rec(0, [], {}); return counts[1:], sols

BLOCKS = (3, 5, 7, 9, 11, 13)
def cube_base(n, k=14):
    cl = pickle.load(open(os.path.join(HERE, f'runs_gram/cubes{k}.pkl'), 'rb')); part, M, Psi, stb = cl[n]; Q = C.Cube(k, M, Psi); return Q, {w: Q.types(w)[2] for w in Q.unk}, part
def cube_export(Q, T, bl, path):
    """block = the 10 orbits on the lines of labels bl, bl+1, placed first (any block is valid: it only fixes the order of placement)"""
    name = Q.Mo['name']; inb = lambda w: bool({bl, bl + 1} & set(name[w])); block = [w for w in Q.unk if inb(w)]; rest = [w for w in Q.unk if not inb(w)]; assert len(block) == Q.P['k'] - 4
    orbits = block + sorted(rest, key=lambda w: len(T[w])); export(Q, orbits, T, {w: 0 for w in orbits}, len(block), path); return orbits
def cube_probe(Q, T, path, tprobe, nwk):
    """time estimate (CPU s) of the full search per block: the engine's sampling estimator (random first type, random accepted second
    type, whole subtree timed; unbiased for the time below depth 2), tprobe seconds per block. Returns {block: (estimate, standard error)}."""
    est = {}
    for bl in BLOCKS:
        cube_export(Q, T, bl, path); r = subprocess.run([BIN, path], capture_output=True, text=True, env=dict(os.environ, CINVSAMPLE=f"1000000,{bl},{tprobe}")); assert r.returncode == 0, r.stderr
        line = [l for l in r.stdout.splitlines() if l.startswith("SAMPLE")][0]; kv = dict(x.split("=") for x in line.split()[1:])
        est[bl] = (0.0, 0.0) if int(kv['leaves']) else (float(kv['est_seconds']), float(kv['se']))      # a completion would be reported by the full run
    return est
def cube_instance(n, k=14, bl=3):       # bl = odd label: the block is the 10 orbits on the lines of labels bl, bl+1
    cl = pickle.load(open(os.path.join(HERE, f'runs_gram/cubes{k}.pkl'), 'rb')); part, M, Psi, stb = cl[n]; Q = C.Cube(k, M, Psi); name = Q.Mo['name']
    T = {w: Q.types(w)[2] for w in Q.unk}; inb = lambda w: bool({bl, bl + 1} & set(name[w])); block = [w for w in Q.unk if inb(w)]; rest = [w for w in Q.unk if not inb(w)]; assert len(block) == k - 4
    return Q, T, block, rest, part

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == 'sub':
        n, seed, ntyp = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = random.Random(seed); Q, T, block, rest, part = cube_instance(n)
        orbits = block; types = {w: sorted(rng.sample(T[w], min(ntyp, len(T[w]))), key=sorted) for w in orbits}; loops = {w: 0 for w in orbits}
        path = os.path.join(os.environ.get('CINVDIR', '/tmp'), f"sub_{n}_{seed}_{ntyp}.txt"); export(Q, orbits, types, loops, len(orbits), path)
        t0 = time.time(); info, sols = run_c(path, flags=3); t1 = time.time(); info2, sols2 = run_c(path, flags=0); ref, rs = ref_levels(Q, orbits, types, loops, 99)
        ref = [x for x in ref if x]; ok = info['levels'] == ref and len(sols) == len(rs) == len(sols2) and info['complete'] == '1' and info2['complete'] == '1'
        print(f"sub cube {n} seed {seed} ntypes {ntyp}: C static {info['levels']} leaves {len(sols)} ({t1-t0:.1f}s) | C dynamic+fc leaves {len(sols2)} levels {info2['levels']} | python {ref} leaves {len(rs)} ({time.time()-t1:.0f}s) -> {'AGREE' if ok else 'MISMATCH'}", flush=True)
        os.remove(path)
    if mode == 'ctl':
        try: import pysat.solvers
        except ImportError:                              # only ctl20.cayley is used here; it needs no SAT solver
            import types; m1 = types.ModuleType('pysat'); m2 = types.ModuleType('pysat.solvers')
            for nm in ('Cadical195', 'Cadical153', 'Glucose4', 'Glucose42', 'MapleChrono'): setattr(m2, nm, None)
            m1.solvers = m2; sys.modules['pysat'] = m1; sys.modules['pysat.solvers'] = m2
        import ctl20
        name = sys.argv[2]; seed = int(sys.argv[3]); nknown = int(sys.argv[4]) if len(sys.argv) > 4 else 11; ndec = int(sys.argv[5]) if len(sys.argv) > 5 else 15
        rng = random.Random(seed); els, idx, adj, Sset, k, r, s, c_in = ctl20.cayley(name); v = 81; lam, mu = map(int, name[:-1].split(",")[2:])
        sig = {idx[e]: idx[tuple((-x) % 3 for x in e)] for e in els}; f = Fr(-k - (v-1)*s, r - s); g = v - 1 - f; assert f.denominator == 1 and f % 2 == 0 and g % 2 == 0
        assert sum(1 for x in range(v) if sig[x] == x) == 1 and sum(1 for x in range(v) if sig[x] in adj[x]) == k
        P = dict(k=k, v=v, r=r, s=s, cr=Fr(k - s, v), cs=Fr(k - r, v), R=dict(pr=int(f)//2, ps=int(g)//2, mr=int(f)//2, ms=int(g)//2))
        reps = [x for x in range(v) if x < sig[x]]; kn = sorted(rng.sample(reps, nknown)); KV = [idx[(0, 0, 0, 0)]] + [y for x in kn for y in (x, sig[x])]
        Q = C.Cube.general(P, sig, KV, lambda x, y: int(y in adj[x])); assert Q.psd
        small = [nm for nm in C.NAMES if 1 <= Q.res[nm] <= 4]
        print(f"{name} seed {seed}: known orbits {len(Q.orbs)}, residual {[(nm, Q.res[nm]) for nm in C.NAMES]}", flush=True)
        if len(small) < 2: print("   SKIP: fewer than two spaces with residual 1..4"); sys.exit()
        exact = tuple(small[:2]); orbits = [x for x in reps if x not in kn]; rng.shuffle(orbits); loops = {w: int(sig[w] in adj[w]) for w in orbits}
        real = {w: frozenset(x for x in KV if x in adj[w]) for w in orbits}; types = {}
        for w in orbits:
            cs = {real[w]}
            while len(cs) < ndec + 1:
                nb = set(real[w])
                for _ in range(rng.randint(1, 3)):
                    if nb and rng.random() < 0.5: nb.discard(rng.choice(sorted(nb)))
                    else: nb.add(rng.choice(KV))
                cs.add(frozenset(nb))
            types[w] = sorted(cs, key=sorted)
        rst = lambda i, j: (int(orbits[j] in adj[orbits[i]]), int(sig[orbits[j]] in adj[orbits[i]]))
        # real Schur ranks (tightness)
        rk = {}
        for nm in exact:
            m = len(orbits); Sm = [[((Q.dg1 if loops[orbits[i]] else Q.dg)[nm] if i == j else C.offdiag(P, *rst(i, j))[nm]) - C.r_base(Q, nm, real[orbits[i]], real[orbits[j]]) for j in range(m)] for i in range(m)]
            p, rk[nm] = C.psd_rank(Sm); assert p and rk[nm] <= Q.res[nm]
        path = os.path.join(os.environ.get('CINVDIR', '/tmp'), f"ctl_{name}_{seed}_{nknown}_{ndec}_{os.getpid()}.txt"); tmax = float(os.environ.get('TMAX', 600))
        for tight in (False, True):
            res = [Q.res[nm] for nm in exact]
            if tight:
                if rk[exact[0]] != res[0]: print("   TIGHT skipped: real rank below the bound"); break
                res[0] -= 1
            export(Q, orbits, types, loops, len(orbits), path, exact=exact, lam=lam, mu=mu, res=res)
            if os.environ.get('CINVKEEP'):
                import shutil; shutil.copy(path, path + f'.keep{int(tight)}'); pickle.dump((orbits, types, real, [[rst(i, j) for j in range(len(orbits))] for i in range(len(orbits))]), open(path + '.real.pkl', 'wb'))
            info, sols = run_c(path, tmax=tmax)
            found = False
            for sol in sols:
                okk = True
                for e, ent in enumerate(sol):
                    o, t, sts = ent[0], ent[1], ent[2:]
                    if types[orbits[o]][t] != real[orbits[o]]: okk = False; break
                    for fdx, sv in enumerate(sts):
                        if (sv & 1, sv >> 1) != rst(o, sol[fdx][0]): okk = False; break
                    if not okk: break
                found |= okk
            verdict = ("UNDECIDED" if info['complete'] != '1' and not found else ("PASS" if found != tight else "FAIL"))
            print(f"   {'TIGHT ' if tight else ''}exact {exact} res {res} real rank {[rk[nm] for nm in exact]}: leaves {len(sols)} real found {found} complete {info['complete']} levels {info['levels'][:8]}.. {info['seconds']}s pk/f3 {info['line'].split('pk:')[1].strip()} -> {verdict}", flush=True)
        os.remove(path)
    if mode in ('probe', 'run'):
        # probe <cube> <dir> [tprobe [nwk]]   -> one line: best block and time estimates
        # run <cube> <block> <dir> [tmax]     -> one line: RESULT of the full search (plus SOLUTION lines if any)
        n = int(sys.argv[2]); t0 = time.time(); part, M_, Psi_, stb_ = pickle.load(open(os.path.join(HERE, 'runs_gram/cubes14.pkl'), 'rb'))[n]
        kb = C.known_bad(C.model(14), M_, Psi_)
        if kb: print(f"{'probe' if mode == 'probe' else 'cube'} {n} part {part} KNOWNBAD {kb}", flush=True); sys.exit()      # the known part already breaks lambda/mu
        Q, T, part = cube_base(n); tsz = f"{min(map(len, T.values()))}-{max(map(len, T.values()))}"
        if mode == 'probe':
            d = sys.argv[3]; tp = float(sys.argv[4]) if len(sys.argv) > 4 else 20; nwk = int(sys.argv[5]) if len(sys.argv) > 5 else 20; path = os.path.join(d, f"probe{n}.txt")
            try: est = cube_probe(Q, T, path, tp, nwk)
            except OverflowError as ex: print(f"probe {n} part {part} SKIP {ex}", flush=True); sys.exit()
            os.remove(path); bl = min(est, key=est.get)
            print(f"probe {n} part {part} res {'/'.join(str(Q.res[nm]) for nm in C.NAMES)} types {tsz} best {bl} est {est[bl][0]:.1f} se {est[bl][1]:.1f} all {' '.join(f'{b}:{est[b][0]:.0f}' for b in BLOCKS)} wall {time.time()-t0:.0f}", flush=True)
        else:
            bl = int(sys.argv[3]); d = sys.argv[4]; tmax = float(sys.argv[5]) if len(sys.argv) > 5 else 1e9; path = os.path.join(d, f"cube{n}.txt")
            orbits = cube_export(Q, T, bl, path); info, sols = run_c(path, tmax=tmax); os.remove(path)
            print(f"cube {n} part {part} block {bl} types {tsz} {info['line']}", flush=True)
            for sol in sols: print(f"cube {n} block {bl} SOLUTION {sol}", flush=True)
    if mode == 'cube':
        n = int(sys.argv[2]); d = sys.argv[3]; tmax = float(sys.argv[4]) if len(sys.argv) > 4 else 1e9; t0 = time.time()
        Q, T, block, rest, part = cube_instance(n); orbits = block + sorted(rest, key=lambda w: len(T[w])); loops = {w: 0 for w in orbits}; path = os.path.join(d, f"cube{n}.txt")
        try: export(Q, orbits, T, loops, len(block), path)
        except OverflowError as ex: print(f"cube {n} part {part} SKIP {ex}", flush=True); sys.exit()
        info, sols = run_c(path, tmax=tmax); os.remove(path)
        print(f"cube {n} part {part} types {min(len(T[w]) for w in orbits)}-{max(len(T[w]) for w in orbits)} prep {time.time()-t0-float(info['seconds']):.0f}s {info['line']}", flush=True)
        for sol in sols: print(f"cube {n} SOLUTION {sol}", flush=True)
