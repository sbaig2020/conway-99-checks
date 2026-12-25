"""SAT encoding of srg(v,k,1,2)-type constraints with a partially known adjacency (constants folded).
known[(i,j)] (i<j) = True/False; every other pair is a variable. Exactly-constraints via srgsat.Enc counters."""
import sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from srgsat import Enc

def build(v, k, lam, mu, known):
    e = Enc(); x = {}
    T = [set() for _ in range(v)]; U = [set() for _ in range(v)]
    for i in range(v):
        for j in range(i+1, v):
            kn = known.get((i, j))
            if kn is None:
                x[i, j] = e.new(); U[i].add(j); U[j].add(i)
            elif kn: T[i].add(j); T[j].add(i)
    X = lambda i, j: x[min(i, j), max(i, j)]
    def exact(lits, m, cond=()):
        """cond (list of literals) implies sum(lits) == m."""
        neg = [-c for c in cond]
        if m < 0 or m > len(lits): e.cl.append(list(neg)); return
        if m == 0:
            for l in lits: e.cl.append(neg + [-l])
            return
        ge = e.counter(lits, m+1)
        for val, idx in ((True, m), (False, m+1)):
            g = ge[idx]
            if g is True:
                if not val: e.cl.append(list(neg))
            elif g is False:
                if val: e.cl.append(list(neg))
            else: e.cl.append(neg + [g if val else -g])
    for i in range(v): exact([X(i, j) for j in sorted(U[i])], k - len(T[i]))
    for i in range(v):
        for j in range(i+1, v):
            c = len(T[i] & T[j])
            lits = [X(j, t) for t in sorted(T[i] & U[j]) if t != i] + [X(i, t) for t in sorted(U[i] & T[j]) if t != j]
            both = sorted((U[i] & U[j]) - {i, j})
            kn = known.get((i, j))
            if kn is None and not lits and not both and c == lam == mu: continue
            lits += [e.AND(X(i, t), X(j, t)) for t in both]
            if kn is None:
                exact(lits, lam - c, [X(i, j)]); exact(lits, mu - c, [-X(i, j)])
            else: exact(lits, (lam if kn else mu) - c)
    return e, x
