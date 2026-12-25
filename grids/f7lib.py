"""Shared helpers for the F_7 verification (no solver code here).
Pairs model: vertex 0; labels 1..k, mate(2t+1) = 2t+2, line(a) = (a-1)//2; pair-vertex {i,j} for i, j on different lines."""
import itertools, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
line = lambda a: (a-1)//2
def vertices(k):
    pairs = [(i, j) for i in range(1, k+1) for j in range(i+1, k+1) if line(i) != line(j)]
    pid = {p: k+1+n for n, p in enumerate(pairs)}
    return pairs, pid, 1 + k + len(pairs)
SB_PAIRS = ((5, 7), (5, 9), (6, 11), (6, 13))      # neighbours of X = {1,3} fixed by the symmetry break (needs k >= 14)
def real_graph(k):
    import graphs
    return graphs.rook()[0] if k == 4 else graphs.golay_graph()[0]
def real_labelling(A, k, sb):
    """inv[frame id] = vertex of the real graph, root 0. If sb: the labelling satisfies X={1,3} ~ {5,7},{5,9},{6,11},{6,13}."""
    v = len(A); N0 = [j for j in range(v) if A[0][j]]; mate = {a: next(z for z in N0 if A[a][z]) for a in N0}
    pv = lambda a, b: next(w for w in range(1, v) if A[w][a] and A[w][b])
    lab = []                      # lab[n] = real vertex with label n+1
    def put(a): lab.extend([a, mate[a]])
    put(N0[0]); put(next(a for a in N0 if a not in lab))
    if sb:
        X = pv(lab[0], lab[2]); c = next(a for a in N0 if a not in lab); put(c)
        other = lambda w, a: next(z for z in N0 if A[w][z] and z != a)
        for lbl in (c, mate[c]):
            ws = [w for w in range(1, v) if not A[0][w] and A[w][X] and A[w][lbl]]; assert len(ws) == 2, ws
            for w in ws:
                y = other(w, lbl); assert y not in lab, "symmetry-break premise fails on the real graph"; put(y)
    for a in N0:
        if a not in lab: put(a)
    pairs, pid, vv = vertices(k); assert vv == v
    inv = {0: 0}
    for n, a in enumerate(lab): inv[n+1] = a
    for p in pairs: inv[pid[p]] = pv(lab[p[0]-1], lab[p[1]-1])
    assert len(set(inv.values())) == v
    return inv
def is_srg(G, k, lam=1, mu=2):
    v = len(G)
    return all(sum(G[i]) == k and G[i][i] == 0 for i in range(v)) and all(G[i][j] == G[j][i] and sum(G[i][t] & G[j][t] for t in range(v)) == (lam if G[i][j] else mu) for i in range(v) for j in range(i+1, v))
def iso_to_real(G, A, k):
    """Search an isomorphism G -> A with 0 -> 0 (A is vertex-transitive). Lines are mapped one at a time. Returns True/False."""
    v = len(A); pairs, pid, _ = vertices(k); N0 = [j for j in range(v) if A[0][j]]; mate = {a: next(z for z in N0 if A[a][z]) for a in N0}
    pvr = {}
    for a in N0:
        for b in N0:
            if a < b and b != mate[a]:
                w = next(w for w in range(1, v) if A[w][a] and A[w][b]); pvr[a, b] = pvr[b, a] = w
    img = {}                      # label -> real vertex
    sys.setrecursionlimit(10000)
    def ok_new(t):
        new = [p for p in pairs if max(line(p[0]), line(p[1])) == t]
        old = [p for p in pairs if max(line(p[0]), line(p[1])) <= t]
        for p in new:
            wp = pvr[img[p[0]], img[p[1]]]
            for q in old:
                if q == p: continue
                if bool(G[pid[p]][pid[q]]) != bool(A[wp][pvr[img[q[0]], img[q[1]]]]): return False
        return True
    def rec(t):
        if t == k//2: return True
        for a in N0:
            if a in img.values(): continue
            img[2*t+1] = a; img[2*t+2] = mate[a]
            if ok_new(t) and rec(t+1): return True
            del img[2*t+1], img[2*t+2]
        return False
    return rec(0)
