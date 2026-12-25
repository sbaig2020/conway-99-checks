r"""srg(v,k,1,2) with the forced involution sigma: exhaustive split by the pair (M, Psi), up to relabelling.
 Notation as srgsat5 (labels 1..k = N(0), mate(2t+1)=2t+2, pair-vertices {i,j}, sigma = 'prime every label').
 M   = matching on line 1:   {c,d} in M   <=>  {1,c} ~ {1,d}.           Perfect matching of the labels 3..k (layer lemma).
 Psi = cross matching:       {c,d} in Psi <=>  {1,d} ~ {2,c'}  (and by sigma {1,c} ~ {2,d'}).
       Claim [paper]: Psi is a perfect matching of 3..k. Proof: vertex 2 and {1,c} are non-adjacent (mate(2)=1 is in {1,c}); their two
       common neighbours are 1 and exactly one pair {2,e}. So each line-1 vertex has exactly one line-2 neighbour and vice versa (same
       argument from line 2): c -> psi(c) with {1,psi(c)} ~ {2,c'} is a bijection. Applying sigma to that edge gives {2,psi(c)'} ~ {1,c},
       i.e. psi(psi(c)) = c. psi(c) != c because {1,c} is not adjacent to its sigma-image {2,c'}.
 Group H = 2^m x S_m (m = k/2-1) permutes the F-edges {3,4},{5,6},.. and swaps ends; it fixes labels 1,2, commutes with sigma and
 preserves the forced structure. Every solution can be relabelled by H so that (M, Psi) is one of the representatives listed by
 `cubes(k)`: M = the canonical matching of its cycle type (srgsat3.case_edges), Psi = one representative per orbit of (a subset of)
 Stab_H(M) on perfect matchings. Using only a subset of the stabiliser can only produce MORE representatives, never lose a case.
 Inside a cube, lex-leader clauses for elements of Stab_H(M, Psi) are sound (they map solutions of the cube to solutions of the cube).
 CLI: srgsat6.py k list | srgsat6.py k <cube index> [nsb]"""
import sys, time, random, itertools
import srgsat3 as S3, srgsat5 as S5
T, F = S5.T, S5.F; mate = S5.mate
def H_elements(k):
    m = k//2 - 1
    for perm in itertools.permutations(range(m)):
        for flips in itertools.product([0, 1], repeat=m):
            g = {1: 1, 2: 2}
            for s in range(m):
                a, b = 2*perm[s]+3, 2*perm[s]+4
                if flips[s]: a, b = b, a
                g[2*s+3], g[2*s+4] = a, b
            yield g
def gm(g, M): return frozenset(frozenset((g[c], g[d])) for c, d in map(tuple, M))
def matchings(pts):
    if not pts: yield frozenset(); return
    a = pts[0]
    for i in range(1, len(pts)):
        rest = pts[1:i] + pts[i+1:]
        for mm in matchings(rest): yield mm | {frozenset((a, pts[i]))}
def cubes(k, max_gens=400, seed=1):
    """list of (part, M, Psi, stab) ; stab = list of elements of Stab_H(M,Psi) (possibly a subset)"""
    m = k//2 - 1; pts = list(range(3, k+1)); allH = list(H_elements(k)); allM = list(matchings(pts)); rng = random.Random(seed); out = []
    for part in S3.partitions(m):
        M = frozenset(frozenset(e) for e in S3.case_edges(part)); assert len(M) == m and set().union(*M) == set(pts)
        stabM = [g for g in allH if gm(g, M) == M]
        gens = stabM if len(stabM) <= max_gens else rng.sample(stabM, max_gens)
        seen = set()
        for P0 in allM:
            if P0 in seen: continue
            orb = {P0}; todo = [P0]
            while todo:
                P = todo.pop()
                for g in gens:
                    Q = gm(g, P)
                    if Q not in orb: orb.add(Q); todo.append(Q)
            seen |= orb; rep = min(orb, key=lambda P: sorted(tuple(sorted(e)) for e in P))
            out.append((part, M, rep, [g for g in stabM if gm(g, rep) == rep]))
    return out
def locate(k, M, Psi, cl=None):
    """for any (M,Psi): (index of its cube, element g of H with g(M,Psi) = the cube's pair). Brute force; used by the tests."""
    cl = cl or cubes(k); idx = {(c[1], c[2]): n for n, c in enumerate(cl)}
    for g in H_elements(k):
        key = (gm(g, M), gm(g, Psi))
        if key in idx: return idx[key], g
    raise AssertionError("pair (M,Psi) is in no cube: the split is NOT exhaustive")
def cube_units(inst, M, Psi):
    k, pid, A = inst['k'], inst['pid'], inst['A']; pts = list(range(3, k+1)); units = []
    P = lambda i, c: pid[tuple(sorted((i, c)))]
    for c in pts:
        for d in pts:
            if c < d:                                            # line 1: exactly the edges of M
                x = A[S5.key(P(1, c), P(1, d))]; want = frozenset((c, d)) in M
                if x is T or x is F: assert (x is T) == want, "cube contradicts a forced entry"
                else: units.append([x if want else -x])
            x = A[S5.key(P(1, d), P(2, mate(c)))]; want = frozenset((c, d)) in Psi      # line 1 - line 2: exactly the edges of Psi
            if x is T or x is F: assert (x is T) == want, "cube contradicts a forced entry"
            else: units.append([x if want else -x])
    return units
def read_pair(inst, G):
    """(M, Psi) of a graph G given in the forced labelling"""
    k, pid = inst['k'], inst['pid']; pts = list(range(3, k+1)); P = lambda i, c: pid[tuple(sorted((i, c)))]
    M = frozenset(frozenset((c, d)) for c in pts for d in pts if c < d and G[P(1, c)][P(1, d)])
    Psi = frozenset(frozenset((c, d)) for c in pts for d in pts if c != d and G[P(1, d)][P(2, mate(c))])
    return M, Psi
def make(k, cube, nsb=200, seed=1, mu_mode='exact'):
    part, M, Psi, stab = cube; inst = S5.build(k, mu_mode=mu_mode); units = cube_units(inst, M, Psi)
    inst['e'].cl += units; els = [g for g in stab if any(g[i] != i for i in g)]
    if len(els) > nsb: els = random.Random(seed).sample(els, nsb)
    order = sorted(inst['rep'])
    for g in els:
        gg = dict(g); inst['e'].cl += S5.lex_clauses(inst, S5.var_perm(inst, gg), order)
    inst['nsb'] = len(els); return inst
if __name__ == "__main__":
    from pysat.solvers import Cadical195
    k = int(sys.argv[1]); cl = cubes(k)
    if sys.argv[2] == 'list':
        import collections
        print(f"k={k}: {len(cl)} cubes; per case:", dict(collections.Counter(",".join(map(str, c[0])) for c in cl)))
        print("stabiliser sizes:", sorted(collections.Counter(len(c[3]) for c in cl).items())); sys.exit()
    n = int(sys.argv[2]); nsb = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    t0 = time.time(); inst = make(k, cl[n], nsb); s = Cadical195(bootstrap_with=inst['e'].cl); r = s.solve(); ok = ""
    if r: ok = "srg=%s sigma-aut=%s" % S5.check_graph(inst, S5.graph_of(inst, s.get_model()))
    print(f"srg({inst['v']},{k},1,2)+involution cube {n}/{len(cl)} case {cl[n][0]} |stab|={len(cl[n][3])} sb={inst['nsb']}: {'SAT' if r else 'UNSAT'} {time.time()-t0:.1f}s {ok}", flush=True)
