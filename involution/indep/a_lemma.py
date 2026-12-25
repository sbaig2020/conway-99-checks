"""Part A: the Four-Gram statement and my rule code on REAL graphs with a central involution (exact arithmetic).
  srg(9,4,1,2) (3x3 rook) and srg(243,22,1,2) (ternary Golay cosets), sigma = x -> -x.
My code must never reject the true structure.  usage: a_lemma.py [ntrials]"""
import sys, random, time
from fractions import Fraction as Fr
from core import Model, Known, Inst, NAMES, STATES, psd_rank, gram_direct, graph_ok, add_orbit, unknown_reps
import graphs_real as GR

rng = random.Random(12345)
ntr = int(sys.argv[1]) if len(sys.argv) > 1 else 200


def matmul(X, Y):
    Yt = list(zip(*Y))
    return [[sum(a * b for a, b in zip(row, col)) for col in Yt] for row in X]


def lemma(tag, els, ix, nb):
    t0 = time.time()
    mo, nbr, neg = GR.to_pairs_model(els, ix, nb)
    v, k, r, s = mo.v, mo.k, mo.r, mo.s
    assert all(neg[x] == mo.sig(x) for x in mo.names), "x -> -x is not the model's sigma"
    assert sum(1 for x in mo.names if neg[x] == x) == 1
    n1 = sum(1 for x in mo.names if neg[x] in nbr[x])
    assert n1 == k and all(not (mo.sig(p) in nbr[p]) for p in mo.pairs)
    names = mo.names
    A = [[int(y in nbr[x]) for y in names] for x in names]
    # projector identities, scaled by v:  Pr = v(A - sI) - (k-s)J,  Ps = v(rI - A) + (k-r)J
    Pr = [[v * (A[i][j] - (s if i == j else 0)) - (k - s) for j in range(v)] for i in range(v)]
    Ps = [[v * ((r if i == j else 0) - A[i][j]) + (k - r) for j in range(v)] for i in range(v)]
    c = v * (r - s)
    PP = matmul(Pr, Pr)
    assert all(PP[i][j] == c * Pr[i][j] for i in range(v) for j in range(v))
    PP = matmul(Ps, Ps)
    assert all(PP[i][j] == c * Ps[i][j] for i in range(v) for j in range(v))
    PP = matmul(Pr, Ps)
    assert all(x == 0 for row in PP for x in row)
    assert sum(Pr[i][i] for i in range(v)) == c * mo.f and sum(Ps[i][i] for i in range(v)) == c * mo.g
    si = [mo.idx[mo.sig(x)] for x in names]
    assert sum(Pr[i][si[i]] for i in range(v)) == 0 and sum(Ps[i][si[i]] for i in range(v)) == 0, "character of sigma not 0"
    print(f"{tag}: srg({v},{k},1,2) r={r} s={s} f={mo.f} g={mo.g}; (r-s)E_r, (r-s)E_s idempotent up to the factor, E_r E_s = 0, "
          f"traces f, g, trace(sigma E) = 0, n1 = k  [machine-checked]", flush=True)
    # orbit Gram matrices over ALL orbits: formula = direct, PSD, rank = bound
    orbs = []
    seen = set()
    for x in names:
        if x in seen:
            continue
        y = mo.sig(x)
        orbs.append((x,) if x == y else (x, y))
        seen |= {x, y}
    G, two = gram_direct(mo, orbs, lambda x, y: int(y in nbr[x]))
    idx = mo.idx
    for nm, P in (('pr', Pr), ('ps', Ps)):
        for a in rng.sample(range(len(orbs)), min(len(orbs), 25)):
            for b in range(len(orbs)):
                d = sum(P[idx[x]][idx[y]] for x in orbs[a] for y in orbs[b])
                assert Fr(d, v) == G[nm][a][b]
    for nm, P in (('mr', Pr), ('ms', Ps)):
        for a in rng.sample(range(len(two)), min(len(two), 25)):
            for b in range(len(two)):
                (x, sx), (y, sy) = two[a], two[b]
                d = P[idx[x]][idx[y]] - P[idx[x]][idx[sy]] - P[idx[sx]][idx[y]] + P[idx[sx]][idx[sy]]
                assert Fr(d, v) == G[nm][a][b]
    rk = {}
    for nm in NAMES:
        p, rk[nm] = psd_rank(G[nm])
        assert p and rk[nm] == mo.bound[nm], (nm, p, rk[nm], mo.bound[nm])
    print(f"   all {len(orbs)} orbits: Gram formulas = direct <p,(r-s)E p'> / <m,(r-s)E m'>; PSD; ranks {rk} = bounds {mo.bound}  "
          f"[machine-checked]  {time.time()-t0:.0f}s", flush=True)
    return mo, nbr


def rules_on_real(mo, nbr, t, ntr):
    """known = 0, labels, lines of labels 1..2t.  Real types / states must pass every rule of core.py."""
    t0 = time.time()
    k = mo.k
    KV = [x for x in mo.names if x == 0 or isinstance(x, int) or any(l <= 2 * t for l in x)]
    KS = set(KV)
    Q = Known(mo, KV, {x: nbr[x] & KS for x in KV})
    assert Q.psd and min(Q.res.values()) >= 0
    reps = unknown_reps(mo, KS)
    real = {w: frozenset(nbr[w] & KS) for w in reps}
    N0 = Q.base_masks()
    for w in reps:
        ti = Q.tidx(real[w])
        assert sum(1 for x in real[w] if mo.sig(x) in real[w]) in (0, 2)
        assert graph_ok(add_orbit(mo, N0, w, real[w], []), k), "graph rule rejects a real type"
        assert Q.gram_type_ok(ti), "Gram type test rejects a real type"
    for w in rng.sample(reps, min(len(reps), 12)):
        assert Q.gram_type_direct(w, real[w]), "direct Gram type test rejects a real type"
    print(f"   t={t}: known {len(KV)} vertices, rank {Q.rank}, residual {Q.res}, unknown orbits {len(reps)}: all real types pass "
          f"the single-type tests ({time.time()-t0:.0f}s)", flush=True)
    # single-type test has teeth: random wrong types (same size) are mostly rejected; shortcut = direct on a sample
    rejected = agree = tried = 0
    for _ in range(60):
        w = rng.choice(reps)
        nb = set(real[w])
        out = rng.choice(sorted(nb, key=str))
        cand = [x for x in KV if x not in nb and not isinstance(x, int)]
        if not cand or isinstance(out, int):
            continue
        nb.discard(out)
        nb.add(rng.choice(cand))
        nb = frozenset(nb)
        a = Q.gram_type_ok(Q.tidx(nb))
        b = Q.gram_type_direct(w, nb)
        tried += 1
        agree += (a == b)
        rejected += (not a)
    assert agree == tried, "Schur shortcut differs from the direct Gram test"
    print(f"         wrong types (one neighbour moved): {rejected}/{tried} rejected by the Gram type test; shortcut = direct test on all {tried}", flush=True)

    def realst(a, b):
        return int(b in nbr[a]) + 2 * int(mo.sig(b) in nbr[a])
    nrej = nneg = 0
    for trial in range(ntr):
        m = rng.randint(2, 7)
        ws = rng.sample(reps, m)
        # instance with the real type first plus two decoys per orbit
        types = []
        for w in ws:
            tl = [real[w]]
            for _ in range(2):
                nb = set(real[w])
                pool = [x for x in nb if not isinstance(x, int)]
                if pool:
                    nb.discard(rng.choice(sorted(pool, key=str)))
                    nb.add(rng.choice([x for x in KV if not isinstance(x, int) and x != 0]))
                if frozenset(nb) not in tl:
                    tl.append(frozenset(nb))
            types.append(tl)
        I = Inst(Q, ws, types)
        sel = [(o, 0) for o in range(m)]
        st = {(i, j): realst(ws[i], ws[j]) for i in range(m) for j in range(i + 1, m)}
        assert graph_ok(I.masks(sel, st), k), "graph rule rejects the real graph"
        assert I.gram_ok(sel, st, NAMES), "Gram rule (S) rejects the real graph"
        for i in range(m):
            for j in range(i + 1, m):
                assert st[(i, j)] in I.pair_states(i, 0, j, 0), "pair rule rejects the real graph"
        # direct Gram of known + these orbits, no Schur shortcut (first 40 trials)
        if trial < 40:
            vs = KS | set(ws) | {mo.sig(w) for w in ws}
            G, _ = gram_direct(mo, Q.orbs + [(w, mo.sig(w)) for w in ws], lambda x, y: int(y in nbr[x]))
            for nm in NAMES:
                p, rk = psd_rank(G[nm])
                ps, rs = psd_rank(I.schur(nm, sel, st))
                assert p and ps and rk == Q.rank[nm] + rs and rk <= mo.bound[nm], "direct Gram differs from Schur form"
        if m <= (5 if max(Q.res.values()) <= 6 else 3):
            for rule in ('S', 'W'):
                lv, leaves = I.search(rule)
                assert I.canon(sel, st) in leaves, f"search({rule}) loses the real graph"
        # negative control: one wrong state
        i, j = sorted(rng.sample(range(m), 2))
        st2 = dict(st)
        st2[(i, j)] = rng.choice([x for x in range(4) if x != st[(i, j)]])
        nneg += 1
        nrej += not (graph_ok(I.masks(sel, st2), k) and I.gram_ok(sel, st2, NAMES))
    print(f"         {ntr} random sub-configurations (2-7 orbits, real types + decoys): rules P, V, Gram (S and W) and the DFS all "
          f"accept the real graph; one wrong state rejected in {nrej}/{nneg}  ({time.time()-t0:.0f}s)", flush=True)
    return Q, reps, real


def tight(mo, nbr, Q, reps, real):
    """all unknown orbits at once: Schur rank against the residual bound; with the bound lowered by 1 the rule must reject"""
    m = len(reps)
    I = Inst(Q, reps, [[real[w]] for w in reps])
    sel = [(o, 0) for o in range(m)]
    st = {(i, j): int(reps[j] in nbr[reps[i]]) + 2 * int(mo.sig(reps[j]) in nbr[reps[i]]) for i in range(m) for j in range(i + 1, m)}
    out = {}
    for nm in NAMES:
        p, rk = psd_rank(I.schur(nm, sel, st))
        assert p and rk <= Q.res[nm]
        out[nm] = (rk, Q.res[nm])
    print(f"         all {m} unknown orbits: Schur (rank, residual bound) {out}"
          f" -> {'EQUAL in all four spaces: a bound lowered by 1 would reject the real graph' if all(a == b for a, b in out.values()) else 'not all equal'}", flush=True)


if __name__ == "__main__":
    lemma("rook", *GR.rook9())
    mo, nbr = lemma("golay", *GR.golay243())
    for t in (1, 2, 4):
        Q, reps, real = rules_on_real(mo, nbr, t, ntr if t == 1 else max(20, ntr // 5))
        if len(reps) <= 100:
            tight(mo, nbr, Q, reps, real)
    print("PART A: ALL OK")
