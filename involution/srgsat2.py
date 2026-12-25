"""srg(v,k,1,2) SAT with forced layer structure (no loss of generality):
nbrs of 0 = 1..k matched as (1,2),(3,4),...; each non-nbr <-> a pair {i,j} of nbrs from different matching edges (bijection,
proof: mu=2 forces exactly 2 nbrs in N(0); both on one edge would break lam=1; two non-nbrs on same pair give i,j 3 common nbrs).
Free vars: adjacency inside layer 2 only. Constants folded in the counters."""
import sys, time, itertools
from pysat.solvers import Cadical153
T, F = True, False

class Enc:
    def __init__(s): s.n = 0; s.cl = []
    def new(s): s.n += 1; return s.n
    def AND(s, a, b):
        if a is F or b is F: return F
        if a is T: return b
        if b is T: return a
        z = s.new(); s.cl += [[-z, a], [-z, b], [z, -a, -b]]; return z
    def OR(s, a, b):
        if a is T or b is T: return T
        if a is F: return b
        if b is F: return a
        z = s.new(); s.cl += [[z, -a], [z, -b], [-z, a, b]]; return z
    def counter(s, lits, cap):
        prev = [T] + [F]*cap
        for x in lits:
            if x is F: continue
            cur = [T]
            for m in range(1, cap+1): cur.append(s.OR(prev[m], s.AND(prev[m-1], x)))
            prev = cur
        return prev
    def eq(s, ge, m, cond):   # cond: list of literals (all must hold) -> sum == m
        if any(c is F for c in cond): return
        cl = [-c for c in cond if c is not T]
        for val, idx in ((True, m), (False, m+1)):
            if idx >= len(ge): 
                if val and idx > 0 and idx >= len(ge): s.cl.append(cl + [])  # impossible: need >= idx but cap smaller
                continue
            g = ge[idx]
            if g is T: 
                if not val: s.cl.append(list(cl))
            elif g is F:
                if val: s.cl.append(list(cl))
            else: s.cl.append(cl + [g if val else -g])

def build(k, lam=1, mu=2):
    v = 1 + k + (k*(k-2)//2 + 0)  # filled below
    pairs = [(i, j) for i in range(1, k+1) for j in range(i+1, k+1) if (i-1)//2 != (j-1)//2]
    v = 1 + k + len(pairs)
    e = Enc(); A = {}
    def setA(i, j, val): A[min(i, j), max(i, j)] = val
    for j in range(1, k+1): setA(0, j, T)
    for j in range(k+1, v): setA(0, j, F)
    for i in range(1, k+1):
        for j in range(i+1, k+1): setA(i, j, T if (i-1)//2 == (j-1)//2 else F)
    for w, (a, b) in enumerate(pairs):
        for i in range(1, k+1): setA(i, k+1+w, T if i in (a, b) else F)
    for p in range(len(pairs)):
        for q in range(p+1, len(pairs)): setA(k+1+p, k+1+q, e.new())
    X = lambda i, j: A[min(i, j), max(i, j)]
    for i in range(v):
        ge = e.counter([X(i, j) for j in range(v) if j != i], k+1); e.eq(ge, k, [])
    cap = max(lam, mu) + 1
    for i in range(v):
        for j in range(i+1, v):
            cs = [e.AND(X(i, t), X(j, t)) for t in range(v) if t not in (i, j)]
            ge = e.counter(cs, cap)
            e.eq(ge, lam, [X(i, j)]); xv = X(i, j); e.eq(ge, mu, [F] if xv is T else [T] if xv is F else [-xv])
    return v, e, A

def run(k):
    t0 = time.time(); v, e, A = build(k)
    if any(c == [] for c in e.cl): return v, "UNSAT (static)", time.time()-t0, None, (e.n, len(e.cl))
    s = Cadical153(bootstrap_with=e.cl); r = s.solve(); dt = time.time()-t0
    G = None
    if r:
        m = set(l for l in s.get_model() if l > 0)
        G = [[0]*v for _ in range(v)]
        for (i, j), val in A.items():
            if val is T or (val is not F and val in m): G[i][j] = G[j][i] = 1
    return v, "SAT" if r else "UNSAT", dt, G, (e.n, len(e.cl))

if __name__ == "__main__":
    k = int(sys.argv[1]); v, r, dt, G, sz = run(k)
    ok = ""
    if G:
        ok = "verified" if all(sum(G[i]) == k and all(sum(G[i][t] & G[j][t] for t in range(v)) == (1 if G[i][j] else 2) for j in range(i+1, v)) for i in range(v)) else "BAD"
    print(f"srg({v},{k},1,2)", r, f"{dt:.1f}s", "vars/clauses", sz, ok)
