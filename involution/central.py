"""Central involution of srg(v,k,1,2) (sigma fixes vertex 0 only): eigenspace (Gram) conditions on BOTH the sigma-even and the
sigma-odd part, relative to a known sub-structure.  [paper] below = proved on paper here, not machine-checked.

Pairs model: vertex 0; labels 1..k = N(0), mate(2t+1) = 2t+2; pair-vertex {i,j} (i, j in different F-edges) = the non-neighbour of 0
adjacent to labels i and j.  sigma: i -> mate(i), {i,j} -> {mate i, mate j}  (forced form, see srgsat4/5).

Lemma [paper]. Let A be the adjacency matrix, eigenvalues k, r > s (x^2 + x - (k-2) = 0), sigma an involutory automorphism.
For a sigma-orbit O put p_O = sum of e_x over O and, for |O| = 2, m_O = e_x - e_sigma(x) (x the representative).
  (r-s) * (projector on the r-eigenspace) = A - s I - ((k-s)/v) J,     (r-s) * (projector on s) = r I - A + ((k-r)/v) J.
So these four matrices are Gram matrices (positive semidefinite), of rank at most the multiplicity of the sigma-even / sigma-odd part:
  Gp_r[O,O'] = e(O,O') - s |O| [O=O'] - ((k-s)/v) |O||O'|        Gp_s[O,O'] = r |O| [O=O'] - e(O,O') + ((k-r)/v) |O||O'|
  Gm_r[O,O'] = 2 (a(x,x') - a(x,sigma x')) - 2 s [O=O']           Gm_s[O,O'] = 2 r [O=O'] - 2 (a(x,x') - a(x,sigma x'))
with e(O,O') = number of (ordered) adjacent pairs.  If sigma fixes one vertex and x ~ sigma(x) only for the k neighbours of 0, then the
character values are 0 and each rank bound is (multiplicity)/2  (27 and 22 for v = 99).
With a set K of known orbits: (i) the column of an unknown orbit lies in the column space of G[K,K]; (ii) the Schur complement on the
unknown orbits is positive semidefinite of rank <= bound - rank G[K,K].
"""
import sys, itertools
from fractions import Fraction as Fr

def mate(i): return i + 1 if i % 2 else i - 1
def params(k):
    v = 1 + k + k*(k-2)//2
    r = next(x for x in range(1, k) if x*x + x == k - 2); s = -r - 1
    g = Fr(k + (v-1)*r, r - s); f = v - 1 - g; assert f.denominator == 1 and g.denominator == 1 and f % 2 == 0 and g % 2 == 0
    return dict(k=k, v=v, r=r, s=s, f=int(f), g=int(g), Rr=int(f)//2, Rs=int(g)//2, cr=Fr(k - s, v), cs=Fr(k - r, v))
def model(k):
    pairs = [(i, j) for i in range(1, k+1) for j in range(i+1, k+1) if (i-1)//2 != (j-1)//2]
    pid = {p: k+1+n for n, p in enumerate(pairs)}; name = {0: 0}; sig = {0: 0}
    for i in range(1, k+1): name[i] = i; sig[i] = mate(i)
    for p, n in pid.items(): name[n] = p; sig[n] = pid[tuple(sorted((mate(p[0]), mate(p[1]))))]
    return dict(k=k, pairs=pairs, pid=pid, name=name, sig=sig, v=k+1+len(pairs))

class Space:
    """exact column space / Schur complement of a symmetric rational matrix G (expected PSD)"""
    def __init__(self, G):
        n = len(G); M = [row[:] for row in G]; self.I = []; self.psd = True
        for i in range(n):
            if M[i][i] < 0: self.psd = False; break
            if M[i][i] == 0: continue
            self.I.append(i); p = M[i][i]; col = [M[j][i] for j in range(n)]
            for j in range(n):
                if col[j] != 0:
                    f = col[j] / p
                    for l in range(n):
                        if col[l] != 0: M[j][l] -= f * col[l]
        if self.psd and any(x != 0 for row in M for x in row): self.psd = False
        self.rank = len(self.I); I = self.I; m = len(I)
        a = [[G[i][j] for j in I] + [Fr(int(t == u)) for u in range(m)] for t, i in enumerate(I)]          # inverse of G[I,I]
        for c in range(m):
            p = next(t for t in range(c, m) if a[t][c] != 0); a[c], a[p] = a[p], a[c]; d = a[c][c]; a[c] = [x / d for x in a[c]]
            for t in range(m):
                if t != c and a[t][c] != 0:
                    f = a[t][c]; a[t] = [x - f*y for x, y in zip(a[t], a[c])]
        self.inv = [row[m:] for row in a]; self.GI = [[G[j][i] for i in I] for j in range(n)]; self.n = n
    def coords(self, c): return [sum(self.inv[t][u] * c[self.I[u]] for u in range(len(self.I))) for t in range(len(self.I))]
    def in_range(self, c, y=None):
        y = y or self.coords(c); return all(sum(g*t for g, t in zip(self.GI[j], y)) == c[j] for j in range(self.n))
    def dot(self, y, c2): return sum(t * c2[i] for t, i in zip(y, self.I))        # c^T G^+ c2 with y = coords(c)

def psd_rank(M):
    sp = Space(M); return sp.psd, sp.rank

def known_orbits(sig, KV):
    seen = set(); out = []
    for x in KV:
        if x in seen: continue
        assert sig[x] in KV; out.append((x,) if sig[x] == x else (x, sig[x])); seen |= {x, sig[x]}
    return out
def grams_known(P, orbs, adj):
    """adj(x,y) -> 0/1 on known vertices. Returns dict name -> matrix; minus matrices are indexed by the size-2 orbits only."""
    r, s, cr, cs = P['r'], P['s'], P['cr'], P['cs']; n = len(orbs); two = [o for o in orbs if len(o) == 2]
    e = [[sum(adj(x, y) for x in o for y in o2) for o2 in orbs] for o in orbs]
    Gpr = [[Fr(e[i][j]) - (s*len(orbs[i]) if i == j else 0) - cr*len(orbs[i])*len(orbs[j]) for j in range(n)] for i in range(n)]
    Gps = [[-Fr(e[i][j]) + (r*len(orbs[i]) if i == j else 0) + cs*len(orbs[i])*len(orbs[j]) for j in range(n)] for i in range(n)]
    d = [[adj(o[0], o2[0]) - adj(o[0], o2[1]) for o2 in two] for o in two]
    Gmr = [[Fr(2*d[i][j] - (2*s if i == j else 0)) for j in range(len(two))] for i in range(len(two))]
    Gms = [[Fr(-2*d[i][j] + (2*r if i == j else 0)) for j in range(len(two))] for i in range(len(two))]
    return dict(pr=Gpr, ps=Gps, mr=Gmr, ms=Gms), two
NAMES = ('pr', 'ps', 'mr', 'ms')
def bound(P, nm): return P['R'][nm] if 'R' in P else (P['Rr'] if nm[1] == 'r' else P['Rs'])
def columns(P, orbs, two, sig, nb):
    """columns of an unknown size-2 orbit {w, sigma w} whose representative w has known-neighbour set nb (set of known vertices)"""
    r, s, cr, cs = P['r'], P['s'], P['cr'], P['cs']
    ew = [sum((x in nb) + (sig[x] in nb) for x in o) for o in orbs]            # a(x, sigma w) = a(sigma x, w)
    dw = [(o[0] in nb) - (o[1] in nb) for o in two]
    return dict(pr=[Fr(ew[i]) - cr*len(o)*2 for i, o in enumerate(orbs)], ps=[-Fr(ew[i]) + cs*len(o)*2 for i, o in enumerate(orbs)],
                mr=[Fr(2*x) for x in dw], ms=[Fr(-2*x) for x in dw])
def diag_unknown(P, loop=0):       # Gram norm of an unknown size-2 orbit; loop = a(w, sigma w)
    r, s, cr, cs = P['r'], P['s'], P['cr'], P['cs']
    return dict(pr=Fr(2*loop) - 2*s - 4*cr, ps=-Fr(2*loop) + 2*r + 4*cs, mr=Fr(-2*loop - 2*s), ms=Fr(2*r + 2*loop))
def offdiag(P, a1, a2):            # Gram entry of two unknown size-2 orbits; a1 = a(w,w'), a2 = a(w, sigma w')
    cr, cs = P['cr'], P['cs']; B = a1 + a2; C = a1 - a2
    return dict(pr=Fr(2*B) - 4*cr, ps=-Fr(2*B) + 4*cs, mr=Fr(2*C), ms=Fr(-2*C))

def verify_real(A, sg, KV, P, verbose=True):
    """lemma check on a real graph: A adjacency (list of lists), sg involution, KV known vertices (sigma-closed)."""
    v = len(A); sig = {i: sg[i] for i in range(v)}; KS = set(KV); orbs = known_orbits(sig, KV)
    G, two = grams_known(P, orbs, lambda x, y: A[x][y]); sp = {nm: Space(G[nm]) for nm in NAMES}
    res = {nm: bound(P, nm) - sp[nm].rank for nm in NAMES}; ok = all(sp[nm].psd for nm in NAMES)
    unk = [x for x in range(v) if x not in KS and x < sg[x]]; assert all(sg[x] != x for x in range(v) if x not in KS)
    cols = [];
    for w in unk:
        nb = {x for x in KV if A[w][x]}; c = columns(P, orbs, two, sig, nb); y = {nm: sp[nm].coords(c[nm]) for nm in NAMES}
        ok &= all(sp[nm].in_range(c[nm], y[nm]) for nm in NAMES); cols.append((c, y))
    ranks = {}
    for nm in NAMES:
        S = [[(diag_unknown(P, A[w][sg[w]])[nm] if i == j else offdiag(P, A[w][w2], A[w][sg[w2]])[nm]) - sp[nm].dot(cols[i][1][nm], cols[j][0][nm])
              for j, w2 in enumerate(unk)] for i, w in enumerate(unk)]
        p, rk = psd_rank(S); ok &= p and rk <= res[nm]; ranks[nm] = rk
    if verbose: print(f"  known orbits {len(orbs)} (size-2: {len(two)}), unknown {len(unk)}; rank G[K,K] {[sp[nm].rank for nm in NAMES]}"
                      f" residual bound {[res[nm] for nm in NAMES]} Schur rank {[ranks[nm] for nm in NAMES]} {'OK' if ok else 'VIOLATION'}", flush=True)
    return ok

def golay_forced(graphs_dir):
    """real srg(243,22,1,2) relabelled into the pairs model with sigma = forced involution (as planted243.py)"""
    sys.path.insert(0, graphs_dir); import graphs
    A, sg, _ = graphs.golay_graph(); v = 243; k = 22; N0 = [j for j in range(v) if A[0][j]]; order = []
    for a in N0:
        if a in order: continue
        b = next(x for x in N0 if A[a][x]); assert sg[a] == b; order += [a, b]
    Mo = model(k); lab = {0: 0}
    for n, a in enumerate(order): lab[a] = n + 1
    for w in range(v):
        if w == 0 or A[0][w]: continue
        lab[w] = Mo['pid'][tuple(sorted(lab[a] for a in N0 if A[w][a]))]
    inv = {n: o for o, n in lab.items()}; B = [[A[inv[i]][inv[j]] for j in range(v)] for i in range(v)]
    assert all(lab[sg[inv[i]]] == Mo['sig'][i] for i in range(v)); return B, Mo

if __name__ == "__main__":
    if sys.argv[1] == 'real243':            # lemma on the real graph, known = 0, N(0) and the lines of the first 2t labels
        B, Mo = golay_forced(sys.argv[2]); P = params(22); print(P); sg = [Mo['sig'][i] for i in range(243)]
        for t in (0, 1, 2, 3, 4):
            KV = [x for x in range(243) if x <= 22 or any(l <= 2*t for l in Mo['name'][x])]
            print(f"lines of labels 1..{2*t}:"); assert verify_real(B, sg, KV, P)
        print("ALL OK")

# ---------------------------------------------------------------- v = 1+k+k(k-2)/2 cubes: known = 0, N(0), lines 1 and 2 with (M, Psi)
def cube_known(Mo, M, Psi):
    """known vertices and adjacency for the cube (M, Psi) of srgsat6 (edges given as pairs of labels >= 3)"""
    k, pid = Mo['k'], Mo['pid']; KV = list(range(k+1)) + [pid[(1, c)] for c in range(3, k+1)] + [pid[(2, c)] for c in range(3, k+1)]
    E = set()
    def add(x, y): E.add((x, y)); E.add((y, x))
    for i in range(1, k+1):
        add(0, i)
        if i % 2: add(i, i+1)
    for c in range(3, k+1): add(1, pid[(1, c)]); add(c, pid[(1, c)]); add(2, pid[(2, c)]); add(c, pid[(2, c)])
    for c, d in M: add(pid[(1, c)], pid[(1, d)]); add(pid[(2, mate(c))], pid[(2, mate(d))])
    for c, d in Psi: add(pid[(1, d)], pid[(2, mate(c))]); add(pid[(1, c)], pid[(2, mate(d))])
    return KV, E
class Cube:
    def __init__(self, k, M, Psi):
        self.P = params(k); self.Mo = Mo = model(k); sig = Mo['sig']; pid = Mo['pid']
        self.KV, E = cube_known(Mo, M, Psi); KS = set(self.KV); self.adj = lambda x, y: int((x, y) in E)
        self.full = {0, 1, 2}                                                # vertices whose neighbourhood is known
        self.unk = [n for p, n in sorted(pid.items()) if n not in KS and n < sig[n]]
        self.line = [[pid[(l, c)] for c in range(3, k+1)] for l in (1, 2)]
        self._setup()
    @classmethod
    def general(cls, P, sig, KV, adj):
        """any graph with an involution: P = parameter dict (k, r, s, cr, cs, R = rank bounds per space), sig dict, KV known vertices"""
        Q = cls.__new__(cls); Q.P = P; Q.Mo = dict(sig=sig, k=P['k']); Q.KV = list(KV); Q.adj = adj; Q.full = set(); Q._setup(); return Q
    def _setup(self):
        P, sig, adj = self.P, self.Mo['sig'], self.adj
        self.orbs = orbs = known_orbits(sig, self.KV); G, self.two = grams_known(P, orbs, adj); two = self.two
        self.sp = sp = {nm: Space(G[nm]) for nm in NAMES}; self.psd = all(sp[nm].psd for nm in NAMES)
        self.res = {nm: bound(P, nm) - sp[nm].rank for nm in NAMES}
        if not self.psd or min(self.res.values()) < 0: return
        self.NK = {u: {x for x in self.KV if adj(u, x)} for u in self.KV}
        # affine tables: column(nb) = c0 + sum over x in nb of col_x
        c0 = columns(P, orbs, two, sig, set()); self.tab = {}
        for nm in NAMES:
            s = sp[nm]; cx = {x: [a - b for a, b in zip(columns(P, orbs, two, sig, {x})[nm], c0[nm])] for x in self.KV}
            y0 = s.coords(c0[nm]); yx = {x: s.coords(cx[x]) for x in self.KV}
            ker = []
            for j in range(s.n):
                if j in s.I: continue
                yy = s.coords([G[nm][t][j] for t in range(s.n)]); z = [Fr(0)]*s.n; z[j] = Fr(1)
                for t, i in zip(yy, s.I): z[i] -= t
                ker.append(z)
            self.tab[nm] = dict(t00=s.dot(y0, c0[nm]), t0={x: s.dot(y0, cx[x]) for x in self.KV},
                                T={x: {y: s.dot(yx[x], cx[y]) for y in self.KV} for x in self.KV},
                                k0=[sum(a*b for a, b in zip(z, c0[nm])) for z in ker], kx=[{x: sum(a*b for a, b in zip(z, cx[x])) for x in self.KV} for z in ker])
        self.dg = diag_unknown(P, 0); self.dg1 = diag_unknown(P, 1)
    def comb_ok(self, nb):
        sig = self.Mo['sig']; inter = sum(1 for x in nb if sig[x] in nb)
        if inter not in (0, 2): return False
        for u in self.KV:
            c = len(nb & self.NK[u])
            if u in nb:
                if c > 1 or (u in self.full and c != 1): return False
            elif c > 2 or (u in self.full and c != 2): return False
        return True
    def gram_ok(self, nb):
        for nm in NAMES:
            t = self.tab[nm]
            if any(k0 + sum(kx[x] for x in nb) != 0 for k0, kx in zip(t['k0'], t['kx'])): return False
            q = t['t00'] + 2*sum(t['t0'][x] for x in nb) + sum(t['T'][x][y] for x in nb for y in nb)
            if self.dg[nm] - q < 0 or (self.res[nm] == 0 and self.dg[nm] - q != 0): return False
        return True
    def types(self, w):
        i, j = self.Mo['name'][w]; out = [0, 0, []]
        for a in itertools.combinations(self.line[0], 2):
            for b in itertools.combinations(self.line[1], 2):
                nb = {i, j, *a, *b}; out[0] += 1
                if not self.comb_ok(nb): continue
                out[1] += 1
                if self.gram_ok(nb): out[2].append(frozenset(nb))
        return out
if __name__ == "__main__" and sys.argv[1] == 'cubeinfo':
    import pickle, time
    k = int(sys.argv[2]); cl = pickle.load(open(f'runs_gram/cubes{k}.pkl', 'rb'))
    for n in map(int, sys.argv[3:]):
        t0 = time.time(); part, M, Psi, st = cl[n]; C = Cube(k, M, Psi)
        print(f"cube {n} part {part} stab {st}: psd {C.psd} rank {[C.sp[nm].rank for nm in NAMES]} residual {[C.res[nm] for nm in NAMES]}", flush=True)
        if not C.psd: continue
        tc = [C.types(w) for w in C.unk]
        print("   types all/comb/gram per orbit:", [(a, b, len(c)) for a, b, c in tc][:6], "... gram counts:", sorted(len(c) for a, b, c in tc), f"{time.time()-t0:.0f}s", flush=True)

# ---------------------------------------------------------------- placement rules (shared by estimator / tests)
STATES = [(0, 0), (1, 0), (0, 1), (1, 1)]          # (a(w,w'), a(w, sigma w')) for representatives w, w'
def r_base(Q, nm, nb, nb2):
    t = Q.tab[nm]; return t['t00'] + sum(t['t0'][x] for x in nb) + sum(t['t0'][x] for x in nb2) + sum(t['T'][x][y] for x in nb for y in nb2)
def r_schur(Q, nbs, st, nm):
    m = len(nbs)
    return [[(Q.dg[nm] if i == j else offdiag(Q.P, *st[(min(i, j), max(i, j))])[nm]) - r_base(Q, nm, nbs[i], nbs[j]) for j in range(m)] for i in range(m)]
def r_psd_ok(Q, nbs, st):
    for nm in NAMES:
        p, rk = psd_rank(r_schur(Q, nbs, st, nm))
        if not p or rk > Q.res[nm]: return False
    return True
def r_pair_ok(Q, nb, nb2, a1, a2):
    sig = Q.Mo['sig']; return len(nb & nb2) <= (1 if a1 else 2) and len(nb & {sig[x] for x in nb2}) <= (1 if a2 else 2)
def r_nbhds(Q, ws, nbs, st):
    sig = Q.Mo['sig']; N = {x: set(Q.NK[x]) for x in Q.KV}
    for w, nb in zip(ws, nbs):
        N[w] = set(nb); N[sig[w]] = {sig[x] for x in nb}
        for x in nb: N[x].add(w); N[sig[x]].add(sig[w])
    for (i, j), (a1, a2) in st.items():
        wi, wj = ws[i], ws[j]
        if a1: N[wi].add(wj); N[wj].add(wi); N[sig[wi]].add(sig[wj]); N[sig[wj]].add(sig[wi])
        if a2: N[wi].add(sig[wj]); N[sig[wj]].add(wi); N[sig[wi]].add(wj); N[wj].add(sig[wi])
    return N
def r_vertex_ok(Q, N):
    V = list(N)
    for a in range(len(V)):
        for b in range(a):
            if len(N[V[a]] & N[V[b]]) > (1 if V[b] in N[V[a]] else 2): return False
    return all(len(N[x]) <= Q.P['k'] for x in V)

if __name__ == "__main__" and sys.argv[1] == 'sound243':
    # every rule must ACCEPT the real srg(243,22,1,2): cube read from the real graph, real types, real states, random sub-configurations
    import random
    B, Mo = golay_forced(sys.argv[2]); k = 22; pid = Mo['pid']; sig = Mo['sig']; rng = random.Random(1)
    M = [(c, d) for c in range(3, k+1) for d in range(c+1, k+1) if B[pid[(1, c)]][pid[(1, d)]]]
    Psi = sorted({tuple(sorted((c, d))) for c in range(3, k+1) for d in range(3, k+1) if c != d and B[pid[(1, d)]][pid[(2, mate(c))]]})
    print("M", len(M), "Psi", len(Psi)); Q = Cube(k, M, Psi)
    assert all(Q.adj(x, y) == B[x][y] for x in Q.KV for y in Q.KV), "cube_known differs from the real graph"
    print("psd", Q.psd, "rank", [Q.sp[nm].rank for nm in NAMES], "residual", [Q.res[nm] for nm in NAMES])
    real = {w: frozenset(x for x in Q.KV if B[w][x]) for w in Q.unk}
    assert all(Q.comb_ok(set(real[w])) for w in Q.unk), "comb_ok rejects a real type"
    assert all(Q.gram_ok(real[w]) for w in Q.unk), "gram_ok rejects a real type"
    print("real types accepted for", len(Q.unk), "orbits")
    for trial in range(int(sys.argv[3])):
        ws = rng.sample(Q.unk, rng.randint(2, 7)); nbs = [real[w] for w in ws]
        st = {(i, j): (B[ws[i]][ws[j]], B[ws[i]][sig[ws[j]]]) for i in range(len(ws)) for j in range(i+1, len(ws))}
        assert all(r_pair_ok(Q, nbs[i], nbs[j], *st[(i, j)]) for (i, j) in st), "pair_ok rejects real"
        assert r_vertex_ok(Q, r_nbhds(Q, ws, nbs, st)), "vertex_ok rejects real"
        assert r_psd_ok(Q, nbs, st), "psd_ok rejects real"
        # negative: a wrong state on one pair should usually be rejected by some rule
    print("sound243: all rules accept the real graph on", sys.argv[3], "random sub-configurations")

def known_bad(Mo, M, Psi, lam=1, mu=2):
    """first pair of KNOWN vertices of the cube with too many common known neighbours (or a vertex of too high degree), else None.
    Such a cube has no completion at all [exact, elementary]."""
    KV, E = cube_known(Mo, M, Psi); N = {x: {y for y in KV if (x, y) in E} for x in KV}
    for i, x in enumerate(KV):
        if len(N[x]) > Mo['k']: return (Mo['name'][x], 'degree', len(N[x]))
        for y in KV[:i]:
            c = len(N[x] & N[y])
            if c > (lam if y in N[x] else mu): return (Mo['name'][x], Mo['name'][y], c)
    return None
