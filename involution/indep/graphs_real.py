"""Real graphs srg(9,4,1,2) and srg(243,22,1,2), built here from scratch, verified by brute force, relabelled into the pairs model."""
import itertools
from core import Model, mate


def cayley(n, S):
    """Cayley graph on F_3^n with connection set S (tuples); returns elements, neighbour sets (by index)"""
    els = list(itertools.product(range(3), repeat=n))
    ix = {e: i for i, e in enumerate(els)}
    nb = [set(ix[tuple((a + b) % 3 for a, b in zip(e, s))] for s in S) for e in els]
    return els, ix, nb


def rook9():
    S = [(1, 0), (2, 0), (0, 1), (0, 2)]
    return cayley(2, S)


def golay243():
    """Berlekamp - van Lint - Seidel graph: cosets of the ternary Golay code, syndromes x^j mod g(x), j = 0..10"""
    for g in ([2, 0, 1, 2, 1, 1], [2, 2, 1, 2, 0, 1]):              # low -> high coefficients of two candidate generators mod 3
        cols = []
        cur = [1, 0, 0, 0, 0]
        for j in range(11):
            cols.append(tuple(cur))
            top = cur[4]
            cur = [0] + cur[:4]                                      # multiply by x
            cur = [(c - top * gc) % 3 for c, gc in zip(cur, g[:5])]  # x^5 = -(g0 + g1 x + ... + g4 x^4)
        S = cols + [tuple((-c) % 3 for c in col) for col in cols]
        if len(set(S)) == 22 and tuple(cur) == (1, 0, 0, 0, 0):      # x^11 = 1 mod g
            els, ix, nb = cayley(5, S)
            if is_srg(nb, 22, 1, 2):
                return els, ix, nb
    raise SystemExit("no generator gave srg(243,22,1,2)")


def is_srg(nb, k, lam, mu):
    n = len(nb)
    for x in range(n):
        if len(nb[x]) != k or x in nb[x]:
            return False
        for y in range(x):
            if len(nb[x] & nb[y]) != (lam if y in nb[x] else mu):
                return False
    return all((x in nb[y]) for x in range(n) for y in nb[x])


def to_pairs_model(els, ix, nb):
    """relabel: vertex 0 = zero vector, labels = N(0) with mates adjacent, pair-vertex {i,j} = non-neighbour adjacent to labels i, j.
    Returns Model, name list per old index, adjacency as dict name -> set of names, and the involution x -> -x as a dict on names."""
    v = len(els)
    z = ix[tuple([0] * len(els[0]))]
    k = len(nb[z])
    mo = Model(k)
    assert mo.v == v
    name = {z: 0}
    lab = 0
    for a in sorted(nb[z]):
        if a in name:
            continue
        b = next(iter(nb[a] & nb[z]))
        assert len(nb[a] & nb[z]) == 1
        name[a] = lab + 1
        name[b] = lab + 2
        lab += 2
    for w in range(v):
        if w == z or w in nb[z]:
            continue
        p = tuple(sorted(name[a] for a in nb[w] & nb[z]))
        assert len(p) == 2 and mate(p[0]) != p[1]
        name[w] = p
    assert len(set(name.values())) == v
    nbr = {name[x]: {name[y] for y in nb[x]} for x in range(v)}
    neg = {name[x]: name[ix[tuple((-c) % 3 for c in els[x])]] for x in range(v)}
    return mo, nbr, neg
