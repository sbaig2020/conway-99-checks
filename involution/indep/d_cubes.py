"""Part D: is the cube list (runs_gram/cubes14.pkl, 3,580 pairs (M, Psi)) a complete set of representatives?  Own code, only the
pickle is read.

Setting (see core.cube_known): M and Psi are perfect matchings of the labels 3..14.  The group H = 2^6 : S_6 (all permutations of
3..14 that commute with mate) relabels solutions into solutions and fixes labels 1, 2.  Two matchings M, M' are H-equivalent iff the
2-coloured graphs (mate edges + M edges) are isomorphic, i.e. iff they have the same cycle type (partition of 6)  [paper, elementary].
So it is enough to show, for each partition: all listed cubes share one M of that type, and their Psi are a transversal of the
orbits of Stab_H(M) on the 10,395 perfect matchings.  Shown by: (a) the Psi are pairwise inequivalent under Stab_H(M) (canonical
forms), (b) their number equals the Burnside orbit count  (1/|Stab|) sum_g fix(g)."""
import sys, os, pickle, itertools, collections
HERE = os.path.dirname(os.path.abspath(__file__))
M3DIR = os.environ.get('M3DIR') or os.path.dirname(HERE)
PTS = list(range(3, 15))


def mate(i):
    return i + 1 if i & 1 else i - 1


def H_elements():
    for perm in itertools.permutations(range(6)):
        for flips in itertools.product((0, 1), repeat=6):
            g = [0] * 15
            for s in range(6):
                a, b = 2 * perm[s] + 3, 2 * perm[s] + 4
                if flips[s]:
                    a, b = b, a
                g[2 * s + 3], g[2 * s + 4] = a, b
            yield g


def act(g, P):
    return frozenset(frozenset((g[c], g[d])) for c, d in P)


def matchings(pts):
    if not pts:
        yield frozenset()
        return
    a = pts[0]
    for i in range(1, len(pts)):
        for mm in matchings(pts[1:i] + pts[i + 1:]):
            yield mm | {frozenset((a, pts[i]))}


def cycle_type_of_matching(M):
    """cycles of (mate edges + M edges), counted in mate edges"""
    nxt = {}
    for e in M:
        c, d = tuple(e)
        nxt[c], nxt[d] = d, c
    seen, parts = set(), []
    for p in PTS:
        if p in seen:
            continue
        n, x = 0, p
        while x not in seen:
            seen |= {x, mate(x)}
            n += 1
            x = nxt[mate(x)]
        parts.append(n)
    return tuple(sorted(parts, reverse=True))


def perm_type(g):
    seen, t = set(), []
    for p in PTS:
        if p in seen:
            continue
        n, x = 0, p
        while x not in seen:
            seen.add(x)
            x = g[x]
            n += 1
        t.append(n)
    return tuple(sorted(t))


if __name__ == "__main__":
    cl = pickle.load(open(os.path.join(M3DIR, 'runs_gram', 'cubes14.pkl'), 'rb'))
    allM = list(matchings(PTS))
    assert len(allM) == 10395
    H = list(H_elements())
    assert len(H) == 46080 and all(g[mate(p)] == mate(g[p]) for g in H[:2000] for p in PTS)
    by = collections.defaultdict(list)
    for n, (part, M, Psi, stab) in enumerate(cl):
        M = frozenset(frozenset(e) for e in M)
        Psi = frozenset(frozenset(e) for e in Psi)
        assert M in set(allM[:0]) or (len(M) == 6 and set().union(*M) == set(PTS))
        assert len(Psi) == 6 and set().union(*Psi) == set(PTS)
        assert cycle_type_of_matching(M) == tuple(sorted(part, reverse=True)), (n, part)
        by[tuple(sorted(part, reverse=True))].append((n, M, Psi, stab))
    # every cycle type occurs (all partitions of 6), and the cycle types of all 10395 matchings are covered
    types_all = collections.Counter(cycle_type_of_matching(M) for M in allM)
    assert set(types_all) == set(by), "a cycle type of M is missing from the list"
    fixcache = {}
    total, ok = 0, True
    for part in sorted(by, reverse=True):
        rows = by[part]
        M0 = rows[0][1]
        assert all(r[1] == M0 for r in rows), "cubes of one partition use different M"
        stabM = [g for g in H if act(g, M0) == M0]
        assert len(H) % len(stabM) == 0 and len(H) // len(stabM) == types_all[part], "orbit-stabiliser: M-orbit is not the whole cycle type"
        fixsum = 0
        for g in stabM:
            t = perm_type(g)
            if t not in fixcache:
                fixcache[t] = sum(1 for P in allM if act(g, P) == P)
            fixsum += fixcache[t]
        assert fixsum % len(stabM) == 0
        norb = fixsum // len(stabM)
        canon = {}
        stab_bad = 0
        for n, M, Psi, stab in rows:
            imgs = [tuple(sorted(tuple(sorted(e)) for e in act(g, Psi))) for g in stabM]
            c = min(imgs)
            me = tuple(sorted(tuple(sorted(e)) for e in Psi))
            stab_bad += (imgs.count(me) != stab)
            canon.setdefault(c, []).append(n)
        dup = [v for v in canon.values() if len(v) > 1]
        good = (len(canon) == norb == len(rows)) and not dup
        ok &= good
        total += len(rows)
        print(f"partition {part}: M-orbit {types_all[part]} matchings, |Stab_H(M)| {len(stabM)}, Burnside orbits on Psi {norb}, "
              f"listed {len(rows)}, distinct classes {len(canon)}, stabiliser sizes differing from the list {stab_bad} "
              f"-> {'complete transversal' if good else 'PROBLEM'}", flush=True)
    print(f"total listed {total} of {len(cl)}; {'ALL PARTITIONS: complete, no duplicates' if ok and total == len(cl) else 'PROBLEM'}")
