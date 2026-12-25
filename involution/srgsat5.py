r"""srg(v,k,1,2) with the forced involution sigma (see srgsat4.py) + extra structure:
 (1) units: a pair-vertex w is never adjacent to sigma(w)  (the triangle on such an edge would have a sigma-fixed apex = vertex 0);
 (2) lex-leader symmetry breaking for elements g of the label group G = 2^(k/2) x S_(k/2) (permutations of N(0) preserving the
     matching F). G commutes with sigma and preserves the forced structure, so it permutes the free variables; for every solution
     the lex-smallest member X of its G-orbit satisfies X <= g(X) for ALL g, so adding these constraints for any subset of G is sound.
     NOT combined with the line-1 case split of srgsat3 (two different symmetry-breaking conventions must not be mixed).
 Cubes (optional) are plain assignments, exhaustive by construction.
 mu_mode='none' drops the conditions on non-adjacent pairs (used only for the many-solution soundness test)."""
import sys, time, random, itertools
import srgsat2 as S
T, F = S.T, S.F

def labels(k):
    pairs = [(i, j) for i in range(1, k+1) for j in range(i+1, k+1) if (i-1)//2 != (j-1)//2]
    return pairs, {p: k+1+n for n, p in enumerate(pairs)}
mate = lambda i: i+1 if i % 2 else i-1
key = lambda i, j: (min(i, j), max(i, j))

def build(k, mu_mode='exact', lam=1, mu=2):
    pairs, pid = labels(k); v = 1 + k + len(pairs)
    sig = {0: 0}
    for i in range(1, k+1): sig[i] = mate(i)
    for (a, b), w in pid.items(): sig[w] = pid[tuple(sorted((mate(a), mate(b))))]
    e = S.Enc(); A = {}; rep = {}
    for j in range(1, k+1): A[key(0, j)] = T
    for j in range(k+1, v): A[key(0, j)] = F
    for i in range(1, k+1):
        for j in range(i+1, k+1): A[key(i, j)] = T if mate(i) == j else F
    for (a, b), w in pid.items():
        for i in range(1, k+1): A[key(i, w)] = T if i in (a, b) else F
    for p in range(k+1, v):
        for q in range(p+1, v):
            if key(p, q) in A: continue
            if sig[p] == q: A[key(p, q)] = F; continue           # (1)
            x = e.new(); A[key(p, q)] = x; A[key(sig[p], sig[q])] = x; rep[x] = (p, q)
    X = lambda i, j: A[key(i, j)]
    for i in range(v):
        ge = e.counter([X(i, j) for j in range(v) if j != i], k+1); e.eq(ge, k, [])
    cap = max(lam, mu) + 1; done = set()
    for i in range(v):
        for j in range(i+1, v):
            if key(sig[i], sig[j]) in done: continue
            done.add(key(i, j)); xv = X(i, j)
            if mu_mode == 'deg' or (mu_mode == 'n0' and i > k): continue
            if mu_mode == 'none' and xv is F: continue
            cs = [e.AND(X(i, t), X(j, t)) for t in range(v) if t not in (i, j)]
            ge = e.counter(cs, cap)
            e.eq(ge, lam, [xv])
            if mu_mode != 'none': e.eq(ge, mu, [F] if xv is T else [T] if xv is F else [-xv])
    return dict(k=k, v=v, e=e, A=A, sig=sig, rep=rep, pid=pid, nfree=len(rep))

# ---- label group ----
def g_identity(k): return {i: i for i in range(1, k+1)}
def g_flip(k, t):      # swap the two ends of F-edge t (t = 0..k/2-1)
    g = g_identity(k); g[2*t+1], g[2*t+2] = 2*t+2, 2*t+1; return g
def g_swap(k, s, t):   # exchange F-edges s and t
    g = g_identity(k); g[2*s+1], g[2*s+2], g[2*t+1], g[2*t+2] = 2*t+1, 2*t+2, 2*s+1, 2*s+2; return g
def g_mul(g, h): return {i: g[h[i]] for i in h}          # g after h
def g_random(k, rng):
    m = k//2; perm = list(range(m)); rng.shuffle(perm); g = {}
    for s in range(m):
        a, b = 2*perm[s]+1, 2*perm[s]+2
        if rng.random() < 0.5: a, b = b, a
        g[2*s+1], g[2*s+2] = a, b
    return g
def vertex_map(inst, g):
    k, pid = inst['k'], inst['pid']; gv = {0: 0}
    for i in range(1, k+1): gv[i] = g[i]
    for (a, b), w in pid.items(): gv[w] = pid[tuple(sorted((g[a], g[b])))]
    return gv
def var_perm(inst, g):   # image variable of each free variable
    gv = vertex_map(inst, g); A = inst['A']; out = {}
    for x, (p, q) in inst['rep'].items():
        y = A[key(gv[p], gv[q])]; assert y is not T and y is not F
        out[x] = y
    assert sorted(out.values()) == sorted(out.keys())
    return out
def group_elements(k, nrand, seed=1):
    m = k//2; els = [g_flip(k, t) for t in range(m)] + [g_swap(k, s, t) for s in range(m) for t in range(s+1, m)]
    els += [g_mul(g_flip(k, s), g_swap(k, s, t)) for s in range(m) for t in range(s+1, m)]
    els += [g_mul(g_swap(k, s, t), g_swap(k, t, u)) for s in range(m) for t in range(s+1, m) for u in range(t+1, m)]
    rng = random.Random(seed); els += [g_random(k, rng) for _ in range(nrand)]
    seen = set(); out = []
    for g in els:
        sgn = tuple(g[i] for i in range(1, k+1))
        if sgn in seen or g == g_identity(k): continue
        seen.add(sgn); out.append(g)
    return out
def lex_clauses(inst, perm, order):
    """clauses for  X <=_lex perm(X)  (False < True) over the variables in `order`; fresh aux vars from inst['e']."""
    e = inst['e']; cl = []; prev = None
    for x in order:
        y = perm[x]
        if y == x: continue
        base = [] if prev is None else [-prev]
        cl.append(base + [-x, y])
        z = e.new(); cl.append(base + [-x, -y, z]); cl.append(base + [x, y, z]); prev = z
    return cl
def add_symmetry_breaking(inst, nrand=0, seed=1, maxlen=None):
    order = sorted(inst['rep'])[:maxlen]; n = 0
    for g in group_elements(inst['k'], nrand, seed):
        inst['e'].cl += lex_clauses(inst, var_perm(inst, g), order); n += 1
    return n
def graph_of(inst, model):
    m = set(l for l in model if l > 0); v = inst['v']; G = [[0]*v for _ in range(v)]
    for (i, j), val in inst['A'].items():
        if val is T or (val is not F and val in m): G[i][j] = G[j][i] = 1
    return G
def check_graph(inst, G):
    v, k, sig = inst['v'], inst['k'], inst['sig']
    srg = all(sum(G[i]) == k and all(sum(G[i][t] & G[j][t] for t in range(v)) == (1 if G[i][j] else 2) for j in range(i+1, v)) for i in range(v))
    return srg, all(G[sig[i]][sig[j]] == G[i][j] for i in range(v) for j in range(v))
def write_cnf(inst, fn, extra=()):
    cl = inst['e'].cl + list(extra)
    with open(fn, 'w') as f:
        f.write(f"p cnf {inst['e'].n} {len(cl)}\n")
        for c in cl: f.write(" ".join(map(str, c)) + " 0\n")

if __name__ == "__main__":
    from pysat.solvers import Cadical195
    k = int(sys.argv[1]); nrand = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    t0 = time.time(); inst = build(k); nb = len(inst['e'].cl); ng = add_symmetry_breaking(inst, nrand) if nrand >= 0 else 0
    if len(sys.argv) > 3: write_cnf(inst, sys.argv[3]); print("wrote", sys.argv[3]); sys.exit()
    s = Cadical195(bootstrap_with=inst['e'].cl); r = s.solve(); ok = ""
    if r: ok = "srg=%s sigma-aut=%s" % check_graph(inst, graph_of(inst, s.get_model()))
    print(f"srg({inst['v']},{k},1,2)+involution, lex-leader for {ng} group elements: {'SAT' if r else 'UNSAT'} {time.time()-t0:.1f}s "
          f"free vars {inst['nfree']} base clauses {nb} total {len(inst['e'].cl)} {ok}", flush=True)
