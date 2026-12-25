r"""srgsat2 + case split on the perfect matching induced on N(1) \ {0,2} = {(1,j): j=3..k}.
Up to the stabiliser (2^(m) x S_m, m = k/2-1, permuting/swapping the other matching edges of N(0)),
that matching is a 2-regular multigraph on m nodes = union of cycles -> one case per partition of m."""
import sys, time
from pysat.solvers import Cadical153
import srgsat2 as S
T, F = S.T, S.F

def partitions(n, mx=None):
    mx = mx or n
    if n == 0: yield []; return
    for p in range(min(n, mx), 0, -1):
        for rest in partitions(n-p, p): yield [p] + rest

def case_edges(part):
    E = []; t = 0
    for L in part:
        nodes = list(range(t, t+L)); t += L
        if L == 1: E.append((2*nodes[0]+3, 2*nodes[0]+4)); continue
        for i in range(L):
            a, b = nodes[i], nodes[(i+1) % L]
            E.append((2*a+4, 2*b+3))
    return E

def build_case(k, part):
    v, e, A = S.build(k)
    pairs = [(i, j) for i in range(1, k+1) for j in range(i+1, k+1) if (i-1)//2 != (j-1)//2]
    pid = {p: k+1+n for n, p in enumerate(pairs)}
    for (a, b) in case_edges(part):
        x = A[min(pid[1, a], pid[1, b]), max(pid[1, a], pid[1, b])]
        e.cl.append([x])
    return v, e, A

def cube_vars(k, A, d):
    # d free layer-2 variables (edges between line-1 and line-2 vertices); fixing all 2^d sign patterns covers every assignment
    pairs = [(i, j) for i in range(1, k+1) for j in range(i+1, k+1) if (i-1)//2 != (j-1)//2]
    pid = {p: k+1+n for n, p in enumerate(pairs)}
    out = []
    for a in range(3, k+1):
        for b in range(3, k+1):
            x = A[min(pid[1, a], pid[2, b]), max(pid[1, a], pid[2, b])]
            if x is not T and x is not F and x not in out: out.append(x)
            if len(out) == d: return out
    return out

def run_case(k, part, tl=None, cube=None):
    t0 = time.time(); v, e, A = build_case(k, part)
    if cube:
        d, idx = cube
        for n, x in enumerate(cube_vars(k, A, d)): e.cl.append([x if (idx >> n) & 1 else -x])
    s = Cadical153(bootstrap_with=e.cl); r = s.solve(); dt = time.time() - t0
    G = None
    if r:
        m = set(l for l in s.get_model() if l > 0)
        G = [[0]*v for _ in range(v)]
        for (i, j), val in A.items():
            if val is T or (val is not F and val in m): G[i][j] = G[j][i] = 1
    return r, dt, G, v

if __name__ == "__main__":
    k = int(sys.argv[1]); m = k//2 - 1
    parts = list(partitions(m)) if len(sys.argv) < 3 else [list(map(int, sys.argv[2].split(',')))]
    cube = tuple(map(int, sys.argv[3].split(':'))) if len(sys.argv) > 3 else None
    for p in parts:
        r, dt, G, v = run_case(k, p, cube=cube)
        ok = ""
        if G: ok = "verified" if all(sum(G[i]) == k and all(sum(G[i][t] & G[j][t] for t in range(v)) == (1 if G[i][j] else 2) for j in range(i+1, v)) for i in range(v)) else "BAD"
        print(f"srg({v},{k},1,2) case {p} cube {cube}:", "SAT" if r else "UNSAT", f"{dt:.1f}s", ok, flush=True)
