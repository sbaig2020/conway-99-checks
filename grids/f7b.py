"""F_7 / all-grids frame, SECOND encoding B, written independently of part.py / srgsat.Enc / kt4*.py.
Differences from encoding A: own vertex numbering; adjacency oracle instead of a table of constants; cardinality by a truncated
totalizer tree (A: sequential counter); one constraint  sum_t [u~t][w~t] + [u~w] = mu  per pair (uses lam = mu - 1) instead of two
guarded ones; no redundant per-quad clauses; in frame 'm' ONLY the hypothesis is fixed (N[0] and the 4-cycle on every quad) and
pair-vertices sharing one line are left as variables (A fixes them by a paper lemma).
usage: f7b.py K SOLVER FRAME(m|f) SB(s|-) MODE [args]   MODE: solve | planted | hint P SEED | cubes PART NPARTS  (as in f7.py)"""
import sys, time, itertools, random, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pysat.solvers import Solver
k, sname, fr, sb, mode = int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
MU = 2; ln = lambda a: (a + 1) // 2            # labels 1..k, line number 1..k/2
GL = int(os.environ.get("GL", k//2)); assert 2 <= GL <= k//2   # F_m frame: only lines 1..GL span grids pairwise
GP = os.environ.get("GRIDS")           # "01,02,12": explicit set of line pairs (0-based digits, as in f7.py) that span grids; replaces the GL frame
if GP: GP = {frozenset(int(c) + 1 for c in t) for t in GP.split(",")}; assert all(len(g) == 2 and max(g) <= k//2 for g in GP) and sb != "s"
isg = lambda ls: (frozenset(ls) in GP) if GP else max(ls) <= GL
names = [("P", i, j) for i in range(1, k+1) for j in range(i+1, k+1) if ln(i) != ln(j)] + [("L", a) for a in range(1, k+1)] + [("O",)]
import cert; n = len(names); S = cert.solver(sname); top = [0]; ncl = [0]; var = {}
def new(): top[0] += 1; return top[0]
def add(c): S.add_clause(c); ncl[0] += 1
def oracle(u, w):
    """True / False if fixed by the hypothesis, else None."""
    a, b = names[u], names[w]
    if a[0] > b[0]: a, b = b, a                 # order of kinds: L < O < P
    if a[0] == "L" and b[0] == "O": return True
    if a[0] == "O" and b[0] == "P": return False
    if a[0] == "L" and b[0] == "L": return ln(a[1]) == ln(b[1])
    if a[0] == "L" and b[0] == "P": return a[1] in b[1:]
    la, lb = {ln(a[1]), ln(a[2])}, {ln(b[1]), ln(b[2])}
    if la == lb: return (len(set(a[1:]) & set(b[1:])) == 1) if isg(la) else None     # the quad is a 4-cycle (grid lines only)
    if fr == "f" and la & lb and (isg(la) or isg(lb)): return False             # paper lemma, only in frame 'f'
    return None
adj = [[None]*n for _ in range(n)]
for u in range(n):
    for w in range(u+1, n):
        o = oracle(u, w)
        if o is None: o = var[u, w] = new()
        adj[u][w] = adj[w][u] = o
def exactly(lits, m):
    """sum(lits) == m by a totalizer tree truncated at m+1."""
    if m < 0 or m > len(lits): z = new(); add([z]); add([-z]); return
    if not lits: return
    cap = m + 1
    def merge(A, B):
        p, q = len(A), len(B); r = min(p + q, cap); C = [new() for _ in range(r)]
        for i in range(p + 1):
            for j in range(q + 1):
                if i + j >= 1:                                  # a_i & b_j -> c_min(i+j, r)
                    add(([-A[i-1]] if i else []) + ([-B[j-1]] if j else []) + [C[min(i + j, r) - 1]])
                if i + j + 1 <= r:                              # -a_{i+1} & -b_{j+1} -> -c_{i+j+1}; a_{p+1} is false only if A is untruncated
                    if (i == p and p == cap) or (j == q and q == cap): continue
                    add(([A[i]] if i < p else []) + ([B[j]] if j < q else []) + [-C[i + j]])
        return C
    layer = [[l] for l in lits]
    while len(layer) > 1:
        layer = [merge(layer[i], layer[i+1]) if i + 1 < len(layer) else layer[i] for i in range(0, len(layer), 2)]
    out = layer[0]
    if m >= 1: add([out[m-1]])
    if m + 1 <= len(out): add([-out[m]])
t0 = time.time()
for u in range(n):
    exactly([adj[u][t] for t in range(n) if t != u and not isinstance(adj[u][t], bool)], k - sum(1 for t in range(n) if t != u and adj[u][t] is True))
for u in range(n):
    for w in range(u+1, n):
        c = 0; lits = []
        for t in range(n):
            if t == u or t == w: continue
            a, b = adj[u][t], adj[w][t]
            if a is False or b is False: continue
            if a is True and b is True: c += 1
            elif a is True: lits.append(b)
            elif b is True: lits.append(a)
            else: z = new(); add([-z, a]); add([-z, b]); add([z, -a, -b]); lits.append(z)
        e = adj[u][w]
        if e is True: exactly(lits, MU - 1 - c)
        elif e is False: exactly(lits, MU - c)
        else: exactly(lits + [e], MU - c)
ix = {nm: i for i, nm in enumerate(names)}; PV = lambda i, j: ix[("P", min(i, j), max(i, j))]
E = lambda p, q: var[min(PV(*p), PV(*q)), max(PV(*p), PV(*q))]
if sb == "s":
    assert k >= 14 and GL >= 3 and (GL == k//2 or k == 14 or mode != "solve")
    sbc = [[q] for q in ((5, 7), (5, 9), (6, 11), (6, 13))] if GL == k//2 or (k == 14 and GL == 6) else [[(5, 7)]] + ([[(5, 9), (6, 9)]] if GL >= 5 else [])
    for c in sbc: add([E((1, 3), q) for q in c])   # see f7.py for why each case is without loss of generality
def lit(s_):                # "1,3-5,7": pair-vertices {1,3} and {5,7} are adjacent; a leading "!" means not adjacent
    p, q = (tuple(map(int, t.split(","))) for t in s_.lstrip("!").split("-")); return -E(p, q) if s_[0] == "!" else E(p, q)
for s_ in os.environ.get("UNITS", "").split(): add([lit(s_)])      # one case of a case split, given as unit clauses (no symmetry argument)
print(f"B k={k} GL={GL} grids=[{os.environ.get('GRIDS', '')}] v={n} solver={sname} frame={fr} sb={sb} mode={mode} units=[{os.environ.get('UNITS', '')}]: free pairs {len(var)} of {n*(n-1)//2}, vars {top[0]}, clauses {ncl[0]}, build {time.time()-t0:.0f}s", flush=True)
def stats():
    try: return S.accum_stats()
    except Exception: return {}
def to_std():      # B index -> index of f7lib (0, labels, pairs)
    import f7lib; pairs, pid, v = f7lib.vertices(k)
    return [0 if nm[0] == "O" else nm[1] if nm[0] == "L" else pid[nm[1:]] for nm in names]
def report_model(inv=None):
    import f7lib; mod = set(l for l in S.get_model() if l > 0); std = to_std(); G = [[0]*n for _ in range(n)]
    for u in range(n):
        for w in range(u+1, n):
            val = adj[u][w]; val = (val in mod) if not isinstance(val, bool) else val
            G[std[u]][std[w]] = G[std[w]][std[u]] = int(val)
    ok = f7lib.is_srg(G, k); print(f"   independent check: model is srg({n},{k},1,2): {ok}", flush=True)
    if k in (4, 22):
        A = f7lib.real_graph(k)
        if inv is not None: print("   model equals the real graph in the given labelling:", all(G[i][j] == A[inv[i]][inv[j]] for i in range(n) for j in range(n)), flush=True)
        print("   isomorphic to the real graph (line-by-line search):", f7lib.iso_to_real(G, A, k), flush=True)
    elif ok: print("   A MODEL AT v=99: ASSUME A BUG, re-check everything", flush=True)
if mode == "solve":
    t0 = time.time(); r = S.solve(); print("RESULT", "SAT" if r else "UNSAT", f"{time.time()-t0:.1f}s", stats(), flush=True)
    if r: report_model()
    else: cert.finish(S)
elif mode in ("planted", "hint"):
    import f7lib; A = f7lib.real_graph(k); inv = f7lib.real_labelling(A, k, sb == "s"); std = to_std()
    bad = sum(1 for u in range(n) for w in range(u+1, n) if isinstance(adj[u][w], bool) and bool(A[inv[std[u]]][inv[std[w]]]) != adj[u][w])
    print("   fixed entries vs real graph: mismatches", bad, flush=True)
    full = [(x if A[inv[std[u]]][inv[std[w]]] else -x) for (u, w), x in sorted(var.items())]
    if mode == "planted":
        t0 = time.time(); print("RESULT planted real graph accepted:", S.solve(assumptions=full), f"{time.time()-t0:.1f}s", flush=True)
        if full:
            random.seed(1); i = random.randrange(len(full)); alt = full[:]; alt[i] = -alt[i]
            print("RESULT planted graph with one free pair flipped accepted:", S.solve(assumptions=alt), flush=True)
    else:
        P, seed = float(sys.argv[6]), int(sys.argv[7]); random.seed(seed); given = [l for l in full if random.random() < P]
        t0 = time.time(); r = S.solve(assumptions=given)
        print(f"RESULT hint P={P} seed={seed}: given {len(given)} of {len(full)} free pairs ({100*len(given)/max(1,len(full)):.1f}%):", "SAT" if r else "UNSAT", f"{time.time()-t0:.1f}s", stats(), flush=True)
        if r: report_model(inv)
elif mode == "ladder":      # ladder SEED BUDGET P1 P2 ...
    import f7lib; A = f7lib.real_graph(k); inv = f7lib.real_labelling(A, k, sb == "s"); std = to_std(); random.seed(int(sys.argv[6])); budget = int(sys.argv[7])
    full = [((x if A[inv[std[u]]][inv[std[w]]] else -x), random.random()) for (u, w), x in sorted(var.items())]
    for P in map(float, sys.argv[8:]):
        given = [l for l, r_ in full if r_ < P]; S.conf_budget(budget); t0 = time.time(); r = S.solve_limited(assumptions=given)
        print(f"RESULT ladder P={P}: given {len(given)} of {len(full)} free pairs ({100*len(given)/len(full):.1f}%):", {True: "SAT", False: "UNSAT", None: f"no result in {budget} conflicts"}[r], f"{time.time()-t0:.1f}s", stats(), flush=True)
        if r: report_model(inv)
elif mode == "cubes":
    part_i, nparts = int(sys.argv[6]), int(sys.argv[7]); per = []
    for t_ in (3, 4, 5, 6):
        L = [E((1, 3), (a, b)) for a in (5, 6) for b in (2*t_+1, 2*t_+2)]
        per.append([[-l for l in L]] + [[-l for l in L[:i]] + [L[i]] for i in range(4)])
    cubes = [sum(c, []) for c in itertools.product(*per)]; nsat = 0; tot = 0; hard = 0
    for i, c in enumerate(cubes):
        if i % nparts != part_i: continue
        t0 = time.time(); r = S.solve(assumptions=c); dt = time.time()-t0; tot += dt; nsat += bool(r); hard += dt > 1
        if r or dt > 1: print("  cube", i, "SAT" if r else "UNSAT", f"{dt:.1f}s", flush=True)
        if r: report_model()
    print(f"RESULT cubes part {part_i}/{nparts}: {len(cubes[part_i::nparts])} cubes, SAT {nsat}, nontrivial {hard}, total {tot:.0f}s", stats(), flush=True)
elif mode in ("cover", "ucubes"):   # cover FILE | ucubes FILE PART NPARTS BUDGET ; FILE: one cube per line, literals as in UNITS
    cubes = [[lit(s_) for s_ in row.split()] for row in open(sys.argv[6]) if row.strip()]
    if mode == "cover":     # the cubes are exhaustive iff  formula + "every cube fails"  is UNSAT
        for c in cubes: add([-l for l in c])
        t0 = time.time(); r = S.solve(); print(f"RESULT cover of {len(cubes)} cubes:", "NOT COVERED (SAT)" if r else "covered (UNSAT)", f"{time.time()-t0:.1f}s", flush=True)
        if r: report_model()
    else:                   # every cube under assumptions with a conflict budget (0 = none); UNKNOWN is not a verdict
        part_i, nparts, budget = map(int, sys.argv[7:10]); cnt = {"SAT": 0, "UNSAT": 0, "UNKNOWN": 0}; tot = 0
        for i, c in enumerate(cubes):
            if i % nparts != part_i: continue
            if budget: S.conf_budget(budget)
            t0 = time.time(); r = S.solve_limited(assumptions=c) if budget else S.solve(assumptions=c); dt = time.time()-t0; tot += dt
            res = {True: "SAT", False: "UNSAT", None: "UNKNOWN"}[r]; cnt[res] += 1; print("  ucube", i, res, f"{dt:.1f}s", flush=True)
            if r: report_model()
        print(f"RESULT ucubes part {part_i}/{nparts} budget {budget}: {cnt}, total {tot:.0f}s", stats(), flush=True)
