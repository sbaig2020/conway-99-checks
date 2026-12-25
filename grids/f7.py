"""F_7 / all-grids frame, FINAL encoding A (generic srg encoder part.build with constants folded).
Hypothesis H: vertex 0 of a srg(v,k,1,2); every two of its k/2 lines span an induced 3x3 grid.
Clause families:
  F1 srg constraints (degree k; every pair has exactly lam/mu common neighbours)                       [definition]
  F2 frame constants: N[0]; quad 4-cycles; pair-vertices sharing exactly one line are non-adjacent     [hypothesis + paper lemma]
  a  at most one neighbour of a pair-vertex in each quad on two other lines                            [paper lemma, any k]
  l  at least one such neighbour                                                                       [paper lemma, ONLY k = 14]
  s  symmetry break: X = {1,3} ~ {5,7}, {5,9}, {6,11}, {6,13}                                          [paper, k >= 14]
usage: f7.py K SOLVER FLAGS MODE [args]     FLAGS: any of a,l,s or '-'      SOLVER: cadical153 cadical195 glucose4 maplechrono lingeling
  MODE solve                 : plain solve; a model is checked as srg and (k = 4, 22) tested for isomorphism with the real graph
  MODE planted               : real graph (labelled to satisfy s if s in FLAGS) given completely as assumptions -> must be SAT;
                               then one free pair flipped -> must be UNSAT
  MODE hint P SEED           : a random fraction P of the free pairs of the real graph given as assumptions
  MODE cubes PART NPARTS     : complete case split WITHOUT any lemma on the 16 variables X - quad(2,t), t = 3..6 ("first true
                               variable or none" per quad: 5^4 = 625 cubes), every cube solved under assumptions"""
import sys, time, itertools, random, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import f7lib, part, stream, cert
from f7lib import line
from pysat.solvers import Solver
k, sname, flags, mode = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4]
GL = int(os.environ.get("GL", k//2))   # F_m frame: only lines 0..GL-1 are assumed to span grids pairwise; default k/2 = all-grids frame
assert 2 <= GL <= k//2; ing = lambda ls: max(ls) < GL
GP = os.environ.get("GRIDS")           # "01,02,12": explicit set of line pairs (0-based digits) that span grids; replaces the GL frame
if GP:
    GP = {frozenset(map(int, t)) for t in GP.split(",")}; assert all(len(g) == 2 and max(g) < k//2 for g in GP) and "s" not in flags, "no symmetry break is proved for a general pattern"
    ing = lambda ls: frozenset(ls) in GP
GPAIRS = [st for st in itertools.combinations(range(k//2), 2) if ing(st)]
pairs, pid, v = f7lib.vertices(k); known = {}
def K(a, b, val): known[min(a, b), max(a, b)] = val
for a in range(1, k+1):
    K(0, a, True)
    for b in range(a+1, k+1): K(a, b, line(a) == line(b))
    for p in pairs: K(a, pid[p], a in p)
for p in pairs: K(0, pid[p], False)
for p, q in itertools.combinations(pairs, 2):
    lp, lq = {line(p[0]), line(p[1])}, {line(q[0]), line(q[1])}
    if lp == lq:
        if ing(lp): K(pid[p], pid[q], len(set(p) & set(q)) == 1)
    elif lp & lq and (ing(lp) or ing(lq)): K(pid[p], pid[q], False)   # needs a grid on lp or on lq
nfold = 0
if mode == "fold":          # fold P SEED: a random fraction P of the free pairs is set to its value in the real graph BEFORE the build (constants, less memory)
    A = f7lib.real_graph(k); inv = f7lib.real_labelling(A, k, "s" in flags); random.seed(int(sys.argv[6])); nfree = v*(v-1)//2 - len(known)
    for i in range(v):
        for j in range(i+1, v):
            if (i, j) not in known and random.random() < float(sys.argv[5]): known[i, j] = bool(A[inv[i]][inv[j]]); nfold += 1
    print(f"   fold: given {nfold} of {nfree} free pairs ({100*nfold/nfree:.1f}%)", flush=True)
S = cert.solver(sname); stream.patch(part, S); t0 = time.time(); e, x = part.build(v, k, 1, 2, known)
def V(p, q): key = (min(pid[p], pid[q]), max(pid[p], pid[q])); return x[key] if key in x else known[key]
nx = 0; neg = lambda l: (not l) if isinstance(l, bool) else -l
def add(c):                 # constants occur only in mode fold
    global nx
    if not any(l is True for l in c): S.add_clause([l for l in c if l is not False]); nx += 1
if "l" in flags: assert v == 9 + 9*(k-4), "family l is valid only when a grid is a tight set (k = 4, 14)"
if "a" in flags or "l" in flags:
    for p in pairs:
        lp = {line(p[0]), line(p[1])}
        for s_, t_ in GPAIRS:
            if {s_, t_} & lp: continue
            L = [V(p, (a, b)) for a in (2*s_+1, 2*s_+2) for b in (2*t_+1, 2*t_+2)]
            if "a" in flags:
                for a_, b_ in itertools.combinations(L, 2): add([neg(a_), neg(b_)])
            if "l" in flags: add(L)
if "s" in flags:
    assert k >= 14 and GL >= 3 and (GL == k//2 or k == 14 or mode != "solve"), "break for GL < k/2 is proved only for k = 14"
    # GL = k/2, or k = 14 and GL = 6 (quad(2,6) then also holds exactly one neighbour of X): the four fixed neighbours.
    # otherwise: X ~ {5,7} (swaps 5-6, 7-8; GL = 3: lines 3.. are interchangeable), and for GL >= 5 the neighbour in quad(2,4) has b = 9 (swap 9-10)
    sbc = [[q] for q in f7lib.SB_PAIRS] if GL == k//2 or (k == 14 and GL == 6) else [[(5, 7)]] + ([[(5, 9), (6, 9)]] if GL >= 5 else [])
    for c in sbc: add([V((1, 3), q) for q in c])
def lit(s_):                # "1,3-5,7": pair-vertices {1,3} and {5,7} are adjacent; a leading "!" means not adjacent
    p, q = (tuple(sorted(map(int, t.split(",")))) for t in s_.lstrip("!").split("-")); l = V(p, q); return neg(l) if s_[0] == "!" else l
for s_ in os.environ.get("UNITS", "").split(): add([lit(s_)])      # one case of a case split, given as unit clauses (no symmetry argument)
print(f"A k={k} GL={GL} grids=[{os.environ.get('GRIDS', '')}] v={v} solver={sname} flags={flags} mode={mode} units=[{os.environ.get('UNITS', '')}]: free pairs {len(x)} of {v*(v-1)//2}, vars {e.n}, clauses {len(e.cl)}+{nx}, build {time.time()-t0:.0f}s", flush=True)
def stats():
    try: return S.accum_stats()
    except Exception: return {}
def model_graph():
    mod = set(l for l in S.get_model() if l > 0); G = [[0]*v for _ in range(v)]
    for i in range(v):
        for j in range(i+1, v):
            val = known.get((i, j)); val = (x[i, j] in mod) if val is None else val
            G[i][j] = G[j][i] = int(val)
    return G
def report_model(inv=None):
    G = model_graph(); ok = f7lib.is_srg(G, k); print(f"   independent check: model is srg({v},{k},1,2): {ok}", flush=True)
    if k in (4, 22):
        A = f7lib.real_graph(k)
        if inv is not None: print("   model equals the real graph in the given labelling:", all(G[i][j] == A[inv[i]][inv[j]] for i in range(v) for j in range(v)), flush=True)
        t1 = time.time(); print("   isomorphic to the real graph (line-by-line search):", f7lib.iso_to_real(G, A, k), f"{time.time()-t1:.0f}s", flush=True)
    elif ok: print("   A MODEL AT v=99: ASSUME A BUG, re-check everything", flush=True)
if mode == "solve":
    t0 = time.time(); r = S.solve(); print("RESULT", "SAT" if r else "UNSAT", f"{time.time()-t0:.1f}s", stats(), flush=True)
    if r: report_model()
    else: cert.finish(S)
elif mode == "fold":
    t0 = time.time(); r = S.solve(); print("RESULT fold", "SAT" if r else "UNSAT", f"{time.time()-t0:.1f}s", stats(), flush=True)
    if r: report_model(inv)
elif mode in ("planted", "hint"):
    A = f7lib.real_graph(k); inv = f7lib.real_labelling(A, k, "s" in flags)
    bad = sum(1 for (i, j), val in known.items() if bool(A[inv[i]][inv[j]]) != val); print("   frame constants vs real graph: mismatches", bad, flush=True)
    full = [(var if A[inv[i]][inv[j]] else -var) for (i, j), var in sorted(x.items())]
    if mode == "planted":
        t0 = time.time(); r = S.solve(assumptions=full); print("RESULT planted real graph accepted:", r, f"{time.time()-t0:.1f}s", flush=True)
        if full:
            random.seed(1); n = random.randrange(len(full)); alt = full[:]; alt[n] = -alt[n]
            print("RESULT planted graph with one free pair flipped accepted:", S.solve(assumptions=alt), flush=True)
    else:
        P, seed = float(sys.argv[5]), int(sys.argv[6]); random.seed(seed); given = [l for l in full if random.random() < P]
        t0 = time.time(); r = S.solve(assumptions=given)
        print(f"RESULT hint P={P} seed={seed}: given {len(given)} of {len(full)} free pairs ({100*len(given)/max(1,len(full)):.1f}%):", "SAT" if r else "UNSAT", f"{time.time()-t0:.1f}s", stats(), flush=True)
        if r: report_model(inv)
elif mode == "ladder":      # ladder SEED BUDGET P1 P2 ...: nested random hints from the real graph, conflict budget per step
    A = f7lib.real_graph(k); inv = f7lib.real_labelling(A, k, "s" in flags); random.seed(int(sys.argv[5])); budget = int(sys.argv[6])
    full = [((var if A[inv[i]][inv[j]] else -var), random.random()) for (i, j), var in sorted(x.items())]
    for P in map(float, sys.argv[7:]):
        given = [l for l, r_ in full if r_ < P]; S.conf_budget(budget); t0 = time.time(); r = S.solve_limited(assumptions=given)
        print(f"RESULT ladder P={P}: given {len(given)} of {len(full)} free pairs ({100*len(given)/len(full):.1f}%):", {True: "SAT", False: "UNSAT", None: f"no result in {budget} conflicts"}[r], f"{time.time()-t0:.1f}s", stats(), flush=True)
        if r: report_model(inv)
elif mode == "cubes":
    part_i, nparts = int(sys.argv[5]), int(sys.argv[6]); X = (1, 3); per = []
    for t_ in (3, 4, 5, 6):
        L = [V(X, (a, b)) for a in (5, 6) for b in (2*t_+1, 2*t_+2)]
        per.append([[-l for l in L]] + [[-l for l in L[:i]] + [L[i]] for i in range(4)])
    cubes = [sum(c, []) for c in itertools.product(*per)]; nsat = 0; tot = 0; hard = 0; conf0 = 0
    for n, c in enumerate(cubes):
        if n % nparts != part_i: continue
        t0 = time.time(); r = S.solve(assumptions=c); dt = time.time()-t0; tot += dt; nsat += bool(r); hard += dt > 1
        if r or dt > 1: print("  cube", n, "SAT" if r else "UNSAT", f"{dt:.1f}s", flush=True)
        if r: report_model()
    print(f"RESULT cubes part {part_i}/{nparts}: {len(cubes[part_i::nparts])} cubes, SAT {nsat}, nontrivial {hard}, total {tot:.0f}s", stats(), flush=True)
elif mode in ("cover", "ucubes"):   # cover FILE | ucubes FILE PART NPARTS BUDGET ; FILE: one cube per line, literals as in UNITS
    cubes = [[lit(s_) for s_ in row.split()] for row in open(sys.argv[5]) if row.strip()]; assert all(not isinstance(l, bool) for c in cubes for l in c)
    if mode == "cover":     # the cubes are exhaustive iff  formula + "every cube fails"  is UNSAT
        for c in cubes: add([-l for l in c])
        t0 = time.time(); r = S.solve(); print(f"RESULT cover of {len(cubes)} cubes:", "NOT COVERED (SAT)" if r else "covered (UNSAT)", f"{time.time()-t0:.1f}s", flush=True)
        if r: report_model()
    else:                   # every cube under assumptions with a conflict budget (0 = none); UNKNOWN is not a verdict
        part_i, nparts, budget = map(int, sys.argv[6:9]); cnt = {"SAT": 0, "UNSAT": 0, "UNKNOWN": 0}; tot = 0
        for n, c in enumerate(cubes):
            if n % nparts != part_i: continue
            if budget: S.conf_budget(budget)
            t0 = time.time(); r = S.solve_limited(assumptions=c) if budget else S.solve(assumptions=c); dt = time.time()-t0; tot += dt
            res = {True: "SAT", False: "UNSAT", None: "UNKNOWN"}[r]; cnt[res] += 1; print("  ucube", n, res, f"{dt:.1f}s", flush=True)
            if r: report_model()
        print(f"RESULT ucubes part {part_i}/{nparts} budget {budget}: {cnt}, total {tot:.0f}s", stats(), flush=True)
