import sys, os, time, pickle
import c_search as CS, instfile as IF
n, bl = int(sys.argv[1]), int(sys.argv[2]); ctx = CS.Ctx(n, bl); nb = ctx.F['hdr'][2]
sel = [(o, list(range(len(ctx.types[o])))) for o in range(nb)]
I, fs = ctx.inst(sel); path = os.path.join(CS.HERE, 'work', f'hint_{n}.txt'); IF.write_sub(ctx.F, path, fs)
t0 = time.time(); info, sols = IF.run(CS.BINS[0], path, tmax=float(sys.argv[3]), flags=0)
print(info['line'][:400]); print("solutions", len(sols), f"{time.time()-t0:.0f}s")
L = set(IF.canon_solution(s, nb) for s in sols)
pickle.dump((n, bl, sorted(L)), open(os.path.join(CS.HERE, 'work', f'hint_{n}_{bl}.pkl'), 'wb'))
LS = CS.S_filter(I, L)
# W check of each engine leaf with my rules
m = nb; okW = 0
for typ, states in L:
    s2 = [(o, typ[o]) for o in range(m)]; it = iter(states); st = {(a, b): next(it) for a in range(m) for b in range(a + 1, m)}
    okW += CS.graph_ok(I.masks(s2, st), 14) and I.gram_ok(s2, st, ('ps', 'ms')) and all(st[(a, b)] in I.pair_states(a, typ[a], b, typ[b]) for a in range(m) for b in range(a + 1, m))
print(f"engine depth-{m} leaves {len(L)}: accepted by my W {okW}, by my S {len(LS)}")
if len(sys.argv) > 4:   # maxdepth semantics
    info, sols = IF.run(CS.BINS[0], path, tmax=float(sys.argv[3]), maxdepth=int(sys.argv[4]), flags=0); print("maxdepth", sys.argv[4], info['line'][:300], "solutions", len(sols))
