"""Independent second implementation (checker) for the central-involution search on srg(v,k,1,2).

Written from the mathematics only (M3/central.py docstring + RESEARCH_LOG.md), without reading the C engine or gramdfs.
Pure Python, exact arithmetic (int / Fraction).  Nothing here claims anything about Conway's 99-graph problem itself.

Mathematics used (each item is a NECESSARY condition for a partial structure to extend to a real graph):

 pairs model   vertex 0; labels 1..k = N(0), mate(2t+1) = 2t+2 (lambda = 1: N(0) is a perfect matching); every other vertex w is
               non-adjacent to 0, has mu = 2 neighbours i, j in N(0), not mates (else edge ij would lie in two triangles), and the map
               w -> {i,j} is a bijection onto non-mate pairs (each such pair has common neighbours 0 and exactly one more).
 sigma         involution fixing only 0.  sigma(i) = mate(i): otherwise the pair-vertex {i, sigma i} would be fixed.
               So sigma{i,j} = {mate i, mate j}.  w !~ sigma(w) for pair-vertices: the unique common neighbour of an edge
               {w, sigma w} would be a fixed vertex, i.e. 0, and 0 !~ w.  Hence #{x : x ~ sigma x} = k.
 projectors    (r-s) E_r = A - s I - ((k-s)/v) J,  (r-s) E_s = r I - A + ((k-r)/v) J.   trace(sigma E_r) = (n1 - k)/(r-s) = 0
               with n1 = #{x ~ sigma x}; so the sigma-even and sigma-odd parts of each eigenspace have dimension f/2 resp. g/2.
 Gram          for sigma-orbits O: p_O = sum of e_x, m_O = e_x - e_sigma(x) (x = representative).  The matrices
               <p_O, (r-s)E_r p_O'>, <p_O, (r-s)E_s p_O'>, <m_O, (r-s)E_r m_O'>, <m_O, (r-s)E_s m_O'> are Gram matrices of vectors
               in spaces of dimension f/2, g/2, f/2, g/2: positive semidefinite, rank <= that dimension.  So is every principal
               submatrix (any set of orbits whose mutual adjacencies are all known).
 graph         in a sub-structure every pair of vertices has at most lambda (adjacent) or mu (non-adjacent) common neighbours and
               every vertex has degree <= k.

Rule sets for a partial assignment (known part + d placed orbits with types and pair states):
   S ("strong") : graph rule on ALL vertices in play  +  PSD and rank <= residual bound in all four spaces (whole Schur matrix).
   W ("weak")   : the engine's stated rules at a node: graph rule on all vertices in play (V), pair rule (2x2 Schur minors in all
                  four spaces, P), exact PSD + rank only in ps and ms (E).
S implies W.  Any structure accepted by S and rejected by the engine is a soundness problem of the engine.
"""
import math, itertools
from fractions import Fraction as Fr

NAMES = ('pr', 'ps', 'mr', 'ms')
STATES = ((0, 0), (1, 0), (0, 1), (1, 1))      # (a(w,w'), a(w, sigma w')), index = a1 + 2*a2


def mate(i):
    return i + 1 if i & 1 else i - 1


def psd_rank(M):
    """exact test of a symmetric matrix (int / Fraction entries): returns (is_psd, rank or None).
    Symmetric elimination; a zero pivot needs a zero row in the current Schur complement."""
    n = len(M)
    A = [[Fr(x) for x in row] for row in M]
    rank = 0
    for i in range(n):
        p = A[i][i]
        if p < 0:
            return False, None
        if p == 0:
            if any(A[i][j] != 0 for j in range(i + 1, n)):
                return False, None
            continue
        rank += 1
        Ai = A[i]
        for j in range(i + 1, n):
            if A[j][i] != 0:
                f = A[j][i] / p
                Aj = A[j]
                for l in range(i + 1, n):
                    if Ai[l] != 0:
                        Aj[l] -= f * Ai[l]
    return True, rank


def psd_rank_int(M):
    """same test for integer matrices, fraction-free: each step replaces the trailing block by p * (Schur complement), p > 0"""
    n = len(M)
    A = [row[:] for row in M]
    rank = 0
    for i in range(n):
        p = A[i][i]
        if p < 0:
            return False, None
        Ai = A[i]
        if p == 0:
            if any(Ai[j] for j in range(i + 1, n)):
                return False, None
            continue
        rank += 1
        for j in range(i + 1, n):
            Aj = A[j]
            f = Aj[i]
            for l in range(i + 1, n):
                Aj[l] = p * Aj[l] - f * Ai[l]
    return True, rank


class Model:
    def __init__(self, k):
        self.k = k
        self.v = v = 1 + k + k * (k - 2) // 2
        r = (math.isqrt(4 * k - 7) - 1) // 2
        assert r * r + r == k - 2
        self.r, self.s = r, -r - 1
        s = self.s
        f = Fr(-k - (v - 1) * s, r - s)
        g = v - 1 - f
        assert f.denominator == 1 and int(f) % 2 == 0 and int(g) % 2 == 0
        self.f, self.g = int(f), int(g)
        self.bound = {'pr': self.f // 2, 'ps': self.g // 2, 'mr': self.f // 2, 'ms': self.g // 2}
        self.cr, self.cs = Fr(k - s, v), Fr(k - r, v)
        self.pairs = [(i, j) for i in range(1, k + 1) for j in range(i + 1, k + 1) if mate(i) != j]
        self.names = [0] + list(range(1, k + 1)) + self.pairs
        assert len(self.names) == v
        self.idx = {x: n for n, x in enumerate(self.names)}       # my own global vertex numbering (bit positions)

    def sig(self, x):
        if x == 0:
            return 0
        if isinstance(x, int):
            return mate(x)
        a, b = mate(x[0]), mate(x[1])
        return (a, b) if a < b else (b, a)

    # Gram entries --------------------------------------------------------------------------------------------------------
    def diag_unknown(self):
        """orbit {w, sigma w}, w !~ sigma w"""
        r, s, cr, cs = self.r, self.s, self.cr, self.cs
        return {'pr': -2 * s - 4 * cr, 'ps': 2 * r + 4 * cs, 'mr': Fr(-2 * s), 'ms': Fr(2 * r)}

    def offdiag(self, a1, a2):
        """two different size-2 orbits with representatives w, w': a1 = a(w,w'), a2 = a(w, sigma w')"""
        cr, cs = self.cr, self.cs
        return {'pr': 2 * (a1 + a2) - 4 * cr, 'ps': -2 * (a1 + a2) + 4 * cs, 'mr': Fr(2 * (a1 - a2)), 'ms': Fr(-2 * (a1 - a2))}


def gram_direct(mo, orbits, adj):
    """the four Gram matrices of a list of sigma-orbits (tuples, representative first) from the definition.
    adj(x, y) -> 0/1.  Minus matrices are indexed by the size-2 orbits only (returned as second value)."""
    r, s, cr, cs = mo.r, mo.s, mo.cr, mo.cs
    n = len(orbits)
    two = [o for o in orbits if len(o) == 2]
    e = [[sum(adj(x, y) for x in o for y in o2) for o2 in orbits] for o in orbits]
    G = {}
    G['pr'] = [[Fr(e[i][j]) - (s * len(orbits[i]) if i == j else 0) - cr * len(orbits[i]) * len(orbits[j]) for j in range(n)] for i in range(n)]
    G['ps'] = [[(r * len(orbits[i]) if i == j else 0) - Fr(e[i][j]) + cs * len(orbits[i]) * len(orbits[j]) for j in range(n)] for i in range(n)]
    m = len(two)
    d = [[adj(o[0], o2[0]) - adj(o[0], o2[1]) for o2 in two] for o in two]
    G['mr'] = [[Fr(2 * d[i][j] - (2 * s if i == j else 0)) for j in range(m)] for i in range(m)]
    G['ms'] = [[Fr((2 * r if i == j else 0) - 2 * d[i][j]) for j in range(m)] for i in range(m)]
    return G, two


class Space:
    """column space of a PSD rational matrix G; pivots chosen in the given elimination order (mine: reversed index order)."""

    def __init__(self, G, order=None):
        n = self.n = len(G)
        order = list(range(n - 1, -1, -1)) if order is None else list(order)
        A = [[Fr(x) for x in row] for row in G]
        self.psd = True
        I = []
        for i in order:
            p = A[i][i]
            if p < 0:
                self.psd = False
                break
            if p == 0:
                if any(A[i][j] != 0 for j in range(n)):
                    self.psd = False
                    break
                continue
            I.append(i)
            col = [A[j][i] for j in range(n)]
            for j in range(n):
                if col[j] != 0:
                    f = col[j] / p
                    Aj = A[j]
                    for l in range(n):
                        if col[l] != 0:
                            Aj[l] -= f * col[l]
        self.I = I
        self.rank = len(I)
        if not self.psd:
            return
        m = len(I)
        a = [[Fr(G[i][j]) for j in I] + [Fr(int(t == u)) for u in range(m)] for t, i in enumerate(I)]
        for c in range(m):
            p = next(t for t in range(c, m) if a[t][c] != 0)
            a[c], a[p] = a[p], a[c]
            dd = a[c][c]
            a[c] = [x / dd for x in a[c]]
            for t in range(m):
                if t != c and a[t][c] != 0:
                    f = a[t][c]
                    a[t] = [x - f * y for x, y in zip(a[t], a[c])]
        self.W = [row[m:] for row in a]                               # inverse of G[I,I]
        self.GI = [[Fr(G[j][i]) for i in I] for j in range(n)]

    def coords(self, c):
        I, W = self.I, self.W
        cI = [c[i] for i in I]
        return [sum(W[t][u] * cI[u] for u in range(len(I))) for t in range(len(I))]

    def resid(self, c):
        y = self.coords(c)
        return [c[j] - sum(g * t for g, t in zip(self.GI[j], y)) for j in range(self.n)]

    def form(self, c, c2):
        y = self.coords(c)
        return sum(t * c2[i] for t, i in zip(y, self.I))


class Known:
    """A known sigma-closed part: KV = list of vertex names, nbr = dict name -> set of known neighbours.
    Unknown orbits {w, sigma w} are described by a type = set of known neighbours of the representative w."""

    def __init__(self, mo, KV, nbr, bound=None):
        self.mo = mo
        self.KV = list(KV)
        self.KS = set(KV)
        self.nbr = nbr
        sig = mo.sig
        seen = set()
        orbs = []
        for x in KV:
            if x in seen:
                continue
            y = sig(x)
            assert y in self.KS
            orbs.append((x,) if y == x else (x, y))
            seen |= {x, y}
        self.orbs = orbs
        G, self.two = gram_direct(mo, orbs, lambda x, y: int(y in nbr[x]))
        self.G = G
        self.sp = {nm: Space(G[nm]) for nm in NAMES}
        self.psd = all(self.sp[nm].psd for nm in NAMES)
        self.bound = dict(bound or mo.bound)
        self.rank = {nm: self.sp[nm].rank for nm in NAMES}
        self.res = {nm: self.bound[nm] - self.rank[nm] for nm in NAMES}
        if not self.psd:
            return
        self.kidx = {x: n for n, x in enumerate(self.KV)}
        self.sigk = [self.kidx[sig(x)] for x in self.KV]
        # affine description of the column of an unknown orbit:  col(nb) = c0 + sum_{x in nb} cx
        r, s, cr, cs = mo.r, mo.s, mo.cr, mo.cs
        norb, ntwo = len(orbs), len(self.two)
        oi = {}
        for n, o in enumerate(orbs):
            for x in o:
                oi[x] = n
        ti = {}
        for n, o in enumerate(self.two):
            ti[o[0]] = (n, 1)
            ti[o[1]] = (n, -1)
        c0 = {'pr': [-2 * cr * len(o) for o in orbs], 'ps': [2 * cs * len(o) for o in orbs], 'mr': [Fr(0)] * ntwo, 'ms': [Fr(0)] * ntwo}
        cx = {nm: [] for nm in NAMES}
        for x in self.KV:
            e = [Fr(0)] * norb
            e[oi[x]] = Fr(2)                                          # e(O,O') = 2 |nb cap O'|
            cx['pr'].append(e)
            cx['ps'].append([-t for t in e])
            d = [Fr(0)] * ntwo
            if x in ti:
                d[ti[x][0]] = Fr(2 * ti[x][1])                        # 2 (a(w,y) - a(w, sigma y)), y = representative
            cx['mr'].append(d)
            cx['ms'].append([-t for t in d])
        self.c0, self.cx = c0, cx
        nk = len(self.KV)
        dg = mo.diag_unknown()
        self.L, self.B00, self.B0, self.B, self.K0, self.Kx, self.dg, self.off = {}, {}, {}, {}, {}, {}, {}, {}
        for nm in NAMES:
            sp = self.sp[nm]
            y0 = sp.coords(c0[nm])
            yx = [sp.coords(c) for c in cx[nm]]
            I = sp.I
            b00 = sum(t * c0[nm][i] for t, i in zip(y0, I))
            b0 = [sum(t * cx[nm][x][i] for t, i in zip(y0, I)) for x in range(nk)]
            bb = [[sum(t * cx[nm][y][i] for t, i in zip(yx[x], I)) for y in range(nk)] for x in range(nk)]
            nonpiv = [j for j in range(sp.n) if j not in I]
            k0 = [sp.resid(c0[nm])[j] for j in nonpiv]
            rx = [sp.resid(c) for c in cx[nm]]
            kx = [[rx[x][j] for j in nonpiv] for x in range(nk)]
            offs = [mo.offdiag(*st)[nm] for st in STATES]
            L = 1
            for val in [b00] + b0 + [t for row in bb for t in row] + [dg[nm]] + offs:
                L = L * val.denominator // math.gcd(L, val.denominator)
            self.L[nm] = L
            self.B00[nm] = int(b00 * L)
            self.B0[nm] = [int(t * L) for t in b0]
            self.B[nm] = [[int(t * L) for t in row] for row in bb]
            self.K0[nm] = k0
            self.Kx[nm] = kx
            self.dg[nm] = int(dg[nm] * L)
            self.off[nm] = [int(t * L) for t in offs]

    # ---- single-type quantities (all scaled by L[nm]) --------------------------------------------------------------------
    def tidx(self, nb):
        return tuple(sorted(self.kidx[x] for x in nb))

    def in_range(self, nm, ti):
        k0, kx = self.K0[nm], self.Kx[nm]
        return all(k0[j] + sum(kx[x][j] for x in ti) == 0 for j in range(len(k0)))

    def base(self, nm, ti, tj):
        B = self.B[nm]
        B0 = self.B0[nm]
        t = self.B00[nm]
        for x in ti:
            t += B0[x]
            Bx = B[x]
            for y in tj:
                t += Bx[y]
        for y in tj:
            t += B0[y]
        return t

    def rho(self, nm, ti):
        return self.dg[nm] - self.base(nm, ti, ti)

    def gram_type_ok(self, ti):
        """Schur form of: Gram(known + this orbit) is PSD with rank <= bound, in all four spaces"""
        for nm in NAMES:
            if not self.in_range(nm, ti):
                return False
            q = self.rho(nm, ti)
            if q < 0 or (q > 0 and self.res[nm] < 1):
                return False
        return True

    def gram_type_direct(self, w, nb):
        """the same statement without any shortcut: build Gram(known orbits + {w, sigma w}) from the definition and test it"""
        mo = self.mo
        sw = mo.sig(w)
        snb = {mo.sig(x) for x in nb}

        def adj(x, y):
            if x in self.KS and y in self.KS:
                return int(y in self.nbr[x])
            if x in self.KS:
                x, y = y, x
            if y in (w, sw):
                return 0                                              # w !~ sigma w, no loops
            return int(y in (nb if x == w else snb))
        G, two = gram_direct(mo, self.orbs + [(w, sw)], adj)
        for nm in NAMES:
            p, rk = psd_rank(G[nm])
            if not p or rk > self.bound[nm]:
                return False
        return True

    # ---- graph rule ------------------------------------------------------------------------------------------------------
    def base_masks(self):
        idx = self.mo.idx
        return {idx[x]: sum(1 << idx[y] for y in self.nbr[x]) for x in self.KV}


def graph_ok(N, k, lam=1, mu=2):
    """N: dict vertex index -> neighbour bitmask (restricted to the vertices in play).  All pairs, all degrees."""
    vs = list(N)
    for a in range(len(vs)):
        Na = N[vs[a]]
        if Na.bit_count() > k:
            return False
        for b in range(a):
            c = (Na & N[vs[b]]).bit_count()
            if c > (lam if (Na >> vs[b]) & 1 else mu):
                return False
    return True


def add_orbit(mo, N, w, nb, links):
    """new dict: N plus the orbit {w, sigma w} with known neighbours nb of w; links = [(w', a1, a2)] to placed representatives"""
    idx, sig = mo.idx, mo.sig
    N = dict(N)
    iw, isw = idx[w], idx[sig(w)]
    N[iw] = 0
    N[isw] = 0

    def edge(a, b):
        N[a] |= 1 << b
        N[b] |= 1 << a
    for x in nb:
        edge(iw, idx[x])
        edge(isw, idx[sig(x)])
    for w2, a1, a2 in links:
        i2, is2 = idx[w2], idx[sig(w2)]
        if a1:
            edge(iw, i2)
            edge(isw, is2)
        if a2:
            edge(iw, is2)
            edge(isw, i2)
    return N


class Inst:
    """sub-instance: Known + ordered unknown orbits (representatives) + candidate types per orbit (lists of frozensets of names)"""

    def __init__(self, Q, orbits, types):
        self.Q, self.orbits, self.types = Q, list(orbits), [list(t) for t in types]
        mo = Q.mo
        self.ti = [[Q.tidx(nb) for nb in tl] for tl in self.types]
        self.sti = [[tuple(sorted(Q.sigk[x] for x in t)) for t in tl] for tl in self.ti]
        self.rho = [[{nm: Q.rho(nm, t) for nm in NAMES} for t in tl] for tl in self.ti]
        self.N0 = Q.base_masks()
        self._pair = {}
        self._base = {}

    def base(self, e, te, d, td):
        key = (e, te, d, td)
        v = self._base.get(key)
        if v is None:
            Q = self.Q
            v = self._base[key] = tuple(Q.base(nm, self.ti[e][te], self.ti[d][td]) for nm in NAMES)
        return v

    def sval(self, e, te, d, td, s):
        b = self.base(e, te, d, td)
        Q = self.Q
        return tuple(Q.off[nm][s] - b[n] for n, nm in enumerate(NAMES))

    def pair_states(self, e, te, d, td):
        """states allowed by the pair rule P: common known neighbours + 2x2 Schur minor >= 0 in all four spaces"""
        key = (e, te, d, td)
        v = self._pair.get(key)
        if v is None:
            Q = self.Q
            A, B, SB = set(self.ti[e][te]), set(self.ti[d][td]), set(self.sti[d][td])
            c1, c2 = len(A & B), len(A & SB)
            b = self.base(e, te, d, td)
            re_, rd = self.rho[e][te], self.rho[d][td]
            out = []
            for s, (a1, a2) in enumerate(STATES):
                if c1 > (1 if a1 else 2) or c2 > (1 if a2 else 2):
                    continue
                ok = True
                for n, nm in enumerate(NAMES):
                    x = Q.off[nm][s] - b[n]
                    if x * x > re_[nm] * rd[nm]:
                        ok = False
                        break
                if ok:
                    out.append(s)
            v = self._pair[key] = tuple(out)
        return v

    def schur(self, nm, sel, st):
        """Schur matrix (scaled by L) of the placed orbits sel = [(orbit, type)], st[(i,j)] = state index for positions i<j"""
        Q = self.Q
        n = NAMES.index(nm)
        m = len(sel)
        S = [[0] * m for _ in range(m)]
        for i in range(m):
            S[i][i] = self.rho[sel[i][0]][sel[i][1]][nm]
            for j in range(i):
                S[i][j] = S[j][i] = Q.off[nm][st[(j, i)]] - self.base(sel[j][0], sel[j][1], sel[i][0], sel[i][1])[n]
        return S

    def gram_ok(self, sel, st, spaces):
        for nm in spaces:
            p, rk = psd_rank_int(self.schur(nm, sel, st))
            if not p or rk > self.Q.res[nm]:
                return False
        return True

    def masks(self, sel, st):
        mo = self.Q.mo
        N = self.N0
        for i, (o, t) in enumerate(sel):
            links = [(self.orbits[sel[j][0]], *STATES[st[(j, i)]]) for j in range(i)]
            N = add_orbit(mo, N, self.orbits[o], self.types[o][t], links)
        return N

    def search(self, rule='S', maxdepth=None, order=None):
        """exhaustive DFS in the given orbit order.  Returns (levels, leaves): levels[d-1] = number of accepted nodes with d
        placed orbits; leaves = set of full-depth nodes as (types tuple by orbit index, states tuple for orbit pairs i<j)."""
        order = list(range(len(self.orbits))) if order is None else list(order)
        m = len(order) if maxdepth is None else min(maxdepth, len(order))
        spaces = NAMES if rule == 'S' else ('ps', 'ms')
        levels = [0] * m
        leaves = set()
        mo = self.Q.mo
        k = mo.k

        def rec(d, sel, st, N):
            o = order[d]
            w = self.orbits[o]
            for t in range(len(self.types[o])):
                per = []
                for j in range(d):
                    ps = self.pair_states(sel[j][0], sel[j][1], o, t)
                    if not ps:
                        break
                    per.append(ps)
                else:
                    sel2 = sel + [(o, t)]
                    for ss in itertools.product(*per):
                        st2 = dict(st)
                        for j in range(d):
                            st2[(j, d)] = ss[j]
                        links = [(self.orbits[sel[j][0]], *STATES[ss[j]]) for j in range(d)]
                        N2 = add_orbit(mo, N, w, self.types[o][t], links)
                        if not graph_ok(N2, k):
                            continue
                        if not self.gram_ok(sel2, st2, spaces):
                            continue
                        if rule == 'W' and any(self.rho[o][t][nm] < 0 for nm in NAMES):
                            continue
                        levels[d] += 1
                        if d + 1 == m:
                            if m == len(order):
                                leaves.add(self.canon(sel2, st2))
                        else:
                            rec(d + 1, sel2, st2, N2)
        rec(0, [], {}, self.N0)
        return levels, leaves

    def search_fc(self, rule='S', limit=None):
        """exhaustive enumeration of the full-depth nodes (leaves) with candidate lists: for every unplaced orbit keep the list of
        (type, states to the placed orbits) such that  placed + that one orbit  passes the rule set.  Complete because both rule
        sets are monotone: every sub-structure of an accepted structure is accepted.  Returns (nodes per depth, leaves)."""
        m = len(self.orbits)
        spaces = ('ps', 'ms', 'pr', 'mr') if rule == 'S' else ('ps', 'ms')
        mo = self.Q.mo
        k = mo.k
        nodes = [0] * (m + 1)
        leaves = set()
        work = [0]

        def ok(sel, st, N, x, tz, sz):
            d = len(sel)
            sel2 = sel + [(x, tz)]
            st2 = dict(st)
            for j in range(d):
                st2[(j, d)] = sz[j]
            work[0] += 1
            if not self.gram_ok(sel2, st2, spaces):
                return False
            links = [(self.orbits[sel[j][0]], *STATES[sz[j]]) for j in range(d)]
            return graph_ok(add_orbit(mo, N, self.orbits[x], self.types[x][tz], links), k)

        def rec(sel, st, N, cand):
            d = len(sel)
            nodes[d] += 1
            if d == m:
                leaves.add(self.canon(sel, st))
                return
            if limit is not None and work[0] > limit:
                raise TimeoutError
            u = min(cand, key=lambda x: (len(cand[x]), x))
            for t, ss in cand[u]:
                sel2 = sel + [(u, t)]
                st2 = dict(st)
                for j in range(d):
                    st2[(j, d)] = ss[j]
                links = [(self.orbits[sel[j][0]], *STATES[ss[j]]) for j in range(d)]
                N2 = add_orbit(mo, N, self.orbits[u], self.types[u][t], links)
                cand2 = {}
                for x in cand:
                    if x == u:
                        continue
                    lst = []
                    for tz, sz in cand[x]:
                        for s in self.pair_states(u, t, x, tz):
                            if ok(sel2, st2, N2, x, tz, sz + (s,)):
                                lst.append((tz, sz + (s,)))
                    if not lst:
                        break
                    cand2[x] = lst
                else:
                    rec(sel2, st2, N2, cand2)
        cand = {}
        for x in range(m):
            cand[x] = [(t, ()) for t in range(len(self.types[x])) if ok([], {}, self.N0, x, t, ())]
            if rule == 'W':
                cand[x] = [(t, ss) for t, ss in cand[x] if all(self.rho[x][t][nm] >= 0 for nm in NAMES)]
        if all(cand.values()):
            rec([], {}, self.N0, cand)
        return nodes, leaves

    def canon(self, sel, st):
        m = len(self.orbits)
        typ = [None] * m
        for o, t in sel:
            typ[o] = t
        pos = {o: i for i, (o, t) in enumerate(sel)}
        states = []
        for a in range(m):
            for b in range(a + 1, m):
                if a in pos and b in pos:
                    i, j = sorted((pos[a], pos[b]))
                    states.append(st[(i, j)])
        return tuple(typ), tuple(states)


# ---------------------------------------------------------------------------------------------------- v = 99 cubes
def cube_known(mo, M, Psi):
    """known part of a cube (M, Psi): vertex 0, labels, line 1 = {(1,c)}, line 2 = {(2,c)}, c = 3..k.
    Data semantics of (M, Psi) as in the project's cube list: (c,d) in M: (1,c) ~ (1,d); (c,d) in Psi: (1,d) ~ (2, mate c) and
    (1,c) ~ (2, mate d).  Everything else is forced by sigma and by the pairs model."""
    k = mo.k
    KV = [0] + list(range(1, k + 1)) + [(1, c) for c in range(3, k + 1)] + [(2, c) for c in range(3, k + 1)]
    nbr = {x: set() for x in KV}

    def edge(x, y):
        assert x != y
        nbr[x].add(y)
        nbr[y].add(x)
    for i in range(1, k + 1):
        edge(0, i)
        if i & 1:
            edge(i, i + 1)
    for c in range(3, k + 1):
        edge(1, (1, c))
        edge(c, (1, c))
        edge(2, (2, c))
        edge(c, (2, c))
    for c, d in M:
        edge((1, c), (1, d))
        edge((2, mate(c)), (2, mate(d)))
    for c, d in Psi:
        edge((1, d), (2, mate(c)))
        edge((1, c), (2, mate(d)))
    return KV, nbr


def known_violation(mo, KV, nbr, lam=1, mu=2):
    """first pair of known vertices with too many common known neighbours (or a degree above k), else None"""
    for a, x in enumerate(KV):
        if len(nbr[x]) > mo.k:
            return (x, 'degree', len(nbr[x]))
        for y in KV[:a]:
            c = len(nbr[x] & nbr[y])
            if c > (lam if y in nbr[x] else mu):
                return (x, y, c)
    return None


def check_cube_structure(mo, KV, nbr):
    """structural facts the known part must have (independent of the Gram method)"""
    k, sig = mo.k, mo.sig
    assert all((sig(y) in nbr[sig(x)]) for x in KV for y in nbr[x]), "sigma is not an automorphism of the known part"
    assert nbr[0] == set(range(1, k + 1))
    l1 = [(1, c) for c in range(3, k + 1)]
    l2 = [(2, c) for c in range(3, k + 1)]
    assert nbr[1] == {0, 2} | set(l1) and nbr[2] == {0, 1} | set(l2)
    for x in l1:
        assert len(nbr[x] & set(l1)) == 1 and len(nbr[x] & set(l2)) == 1, "line 1 vertex: matching / cross matching not perfect"
        assert nbr[x] & set(range(1, k + 1)) == {1, x[1]}
    for x in l2:
        assert len(nbr[x] & set(l2)) == 1 and len(nbr[x] & set(l1)) == 1
        assert nbr[x] & set(range(1, k + 1)) == {2, x[1]}


def unknown_reps(mo, KS):
    """one representative per unknown orbit (the lexicographically smaller pair)"""
    out = []
    for p in mo.pairs:
        if p in KS:
            continue
        q = mo.sig(p)
        assert q not in KS and q != p
        if p < q:
            out.append(p)
    return out


def cube_types(Q, w, direct_check=None):
    """all admissible types of the unknown orbit with representative w = (i,j) in a v = 99 style cube (known = 0, labels, lines 1, 2).
    Type = {i, j} + 2 vertices of line 1 + 2 of line 2 (w is non-adjacent to labels 1, 2, whose neighbourhoods are fully known).
    Admissible = graph rule on known + {w, sigma w}  and  |nb cap sigma nb| in {0, 2}  and  Gram(known + orbit) PSD of rank <= bound.
    Returns (list of frozensets, stats)."""
    mo = Q.mo
    k, sig, idx = mo.k, mo.sig, mo.idx
    i, j = w
    assert i >= 3 and j >= 3
    l1 = [(1, c) for c in range(3, k + 1)]
    l2 = [(2, c) for c in range(3, k + 1)]
    N0 = Q.base_masks()
    out = []
    stats = dict(raw=0, graph=0, gram=0)
    for a in itertools.combinations(l1, 2):
        for b in itertools.combinations(l2, 2):
            nb = frozenset((i, j) + a + b)
            stats['raw'] += 1
            common = sum(1 for x in nb if sig(x) in nb)           # known common neighbours of w and sigma w: a sigma-closed set
            if common not in (0, 2):
                continue
            N = add_orbit(mo, N0, w, nb, [])
            if not graph_ok(N, k):
                continue
            stats['graph'] += 1
            if not Q.gram_type_ok(Q.tidx(nb)):
                continue
            stats['gram'] += 1
            out.append(nb)
    return out, stats
