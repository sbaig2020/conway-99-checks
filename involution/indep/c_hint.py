"""Part C, 'hint' mode: block instances with 10 orbits.  The engine's own depth-10 leaves of the full block instance are used ONLY as a
hint for which types to keep in 3 or 4 'prefix' orbits (plus random decoys); the other orbits keep their FULL type lists.  My
search (core.Inst.search_fc, rule set W, then S filter) enumerates that sub-instance exhaustively and independently; the engine
must report every S-leaf, and its leaf set is compared with my W-leaves.
usage: c_hint.py <outfile> <seed> <ncases> <cube:block> [...]"""
import sys, os, time, pickle, random
import c_search as CS, instfile as IF

if __name__ == "__main__":
    out, seed, ncases = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); rng = random.Random(seed)
    with open(out, "a") as log:
        for n, bl in [tuple(map(int, x.split(":"))) for x in sys.argv[4:]]:
            try:
                ctx = CS.Ctx(n, bl); nb = ctx.F['hdr'][2]
                full = [(o, list(range(len(ctx.types[o])))) for o in range(nb)]
                I, fs = ctx.inst(full); path = os.path.join(CS.HERE, 'work', f'hint_{n}_{os.getpid()}.txt'); IF.write_sub(ctx.F, path, fs)
                t0 = time.time(); info, sols = IF.run(CS.BINS[0], path, tmax=float(os.environ.get('HINTTMAX', 3000)), flags=0); os.remove(path)
                hints = sorted(set(IF.canon_solution(s, nb) for s in sols))
                print(f"hint cube {n} block {bl}: engine block instance complete={info['complete']} leaves {len(hints)} levels {info['levels']} {time.time()-t0:.0f}s", file=log, flush=True)
                if not hints: continue
            except Exception as ex:
                print(f"hint cube {n} block {bl} SETUP ERROR {type(ex).__name__} {ex}", file=log, flush=True); continue
            for case in range(ncases):
                try:
                    npre = rng.choice([3, 3, 4]); pre = rng.sample(range(nb), npre); tp = rng.choice(CS.TPRE)
                    hs = rng.sample(hints, min(len(hints), 3))
                    sel = []
                    for o in range(nb):
                        if o in pre:
                            tl = set(h[0][o] for h in hs)
                            while len(tl) < tp: tl.add(rng.randrange(len(ctx.types[o])))
                            sel.append((o, sorted(tl)))
                        else: sel.append(full[o])
                    rng.shuffle(sel)
                    CS.compare(ctx, sel, f"hint seed {seed} case {case} prefix {sorted(pre)}", log, False)
                except Exception as ex:
                    import traceback
                    print(f"hint seed {seed} case {case} cube {n} ERROR {type(ex).__name__} {ex} | {traceback.format_exc().splitlines()[-3:]}", file=log, flush=True)
