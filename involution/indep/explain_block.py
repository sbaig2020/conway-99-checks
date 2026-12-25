"""engine leaves of the full block instance of a cube (10 orbits, all types, flags 0), each judged by my rules, rule by rule.
usage: explain_block.py <cube> <block> [tmax]"""
import sys, os, time, collections
import c_search as CS, instfile as IF
from core import NAMES, psd_rank_int, graph_ok
n, bl = int(sys.argv[1]), int(sys.argv[2]); ctx = CS.Ctx(n, bl); nb = ctx.F['hdr'][2]
sel = [(o, list(range(len(ctx.types[o])))) for o in range(nb)]
I, fs = ctx.inst(sel); path = os.path.join(CS.HERE, 'work', f'eb_{n}_{os.getpid()}.txt'); IF.write_sub(ctx.F, path, fs)
t0 = time.time(); info, sols = IF.run(CS.BINS[0], path, tmax=float(sys.argv[3]) if len(sys.argv) > 3 else 3000, flags=0); os.remove(path)
print("cube", n, "block", bl, "residual bounds", I.Q.res, "engine:", info['line'][:230], f"{time.time()-t0:.0f}s")
L = set(IF.canon_solution(s, nb) for s in sols); c = collections.Counter(); m = nb
for typ, states in sorted(L):
    s2 = [(o, typ[o]) for o in range(m)]; it = iter(states); st = {(a, b): next(it) for a in range(m) for b in range(a + 1, m)}
    g = graph_ok(I.masks(s2, st), 14); p = all(st[(a, b)] in I.pair_states(a, typ[a], b, typ[b]) for a in range(m) for b in range(a + 1, m))
    rk = tuple(psd_rank_int(I.schur(nm, s2, st)) for nm in NAMES)
    W = g and p and all(rk[i][0] and rk[i][1] <= I.Q.res[NAMES[i]] for i in (1, 3)); S = W and all(rk[i][0] and rk[i][1] <= I.Q.res[NAMES[i]] for i in (0, 2))
    c[(f"graph {g}", f"pair {p}", "(psd,rank) pr/ps/mr/ms " + str(rk), f"my W {W}", f"my S {S}")] += 1
for k, v in c.items(): print(v, "leaves:", *k)
