"""Part C: my own exhaustive search (core.py) against the C engine on sub-instances of production cubes.
The engine reads a filtered copy of the production instance file (known part + tables written by the project's cinvpy = shared code,
checked separately in Part B); my search uses only cubes14.pkl and core.py.

  static : m block orbits, T random types each.  Compares levels (engine flags=3) with my DFS under rule set W, and the sets of
           full-depth nodes (leaves) of the engine (flags 0 / 3 / 16, worker slices) with mine:  S-leaves  subset  engine  subset  W-leaves.
  deep   : 3 "prefix" orbits with few types (seeded by my own random descents so that depth-3 nodes exist) + 2 or 3 orbits with
           their FULL type lists.  Leaves need 5 / 6 orbits inside the rank bounds, i.e. the regime where the engine's look-ahead
           (lists, join, partner test, signature) decides.  Same comparison of leaf sets.

DANGEROUS = a leaf accepted by my strong rule set S that the engine does not report.
usage: c_search.py <outfile> static|deep <seed> <ncases> <cube:block> [<cube:block> ...]"""
import sys, os, pickle, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
M3DIR = os.environ.get('M3DIR') or os.path.dirname(HERE)
sys.path.insert(0, M3DIR)
from core import Model, Known, Inst, NAMES, STATES, cube_known, known_violation, graph_ok
import instfile as IF

K = 14
BINS = [b for b in os.environ.get('CINVBINS', os.path.join(HERE, 'cinv_v5')).split(',') if b]
TMAX = float(os.environ.get('CTMAX', 600))
FLAGS = tuple(map(int, os.environ.get('CFLAGS', '0,3,16').split(',')))
WLIMIT = int(float(os.environ.get('CWLIMIT', 2e6)))
TPRE = list(map(int, os.environ.get('CTPRE', '3,4,6').split(',')))


class Ctx:
    def __init__(self, n, bl):
        self.n, self.bl = n, bl
        part, M, Psi, stab = pickle.load(open(os.path.join(M3DIR, 'runs_gram', 'cubes14.pkl'), 'rb'))[n]
        self.mo = mo = Model(K)
        KV, nbr = cube_known(mo, M, Psi)
        assert known_violation(mo, KV, nbr) is None
        self.Q = Known(mo, KV, nbr)
        path = os.path.join(HERE, 'work', f"c_cube{n}_b{bl}_{os.getpid()}.txt")
        import cinvpy                                          # shared: writes the engine's input
        Qa, T, part = cinvpy.cube_base(n)
        cinvpy.cube_export(Qa, T, bl, path)
        self.F = F = IF.read(path)
        os.remove(path)
        names = self.Q.KV
        assert F['adj'] == [[int(y in nbr[x]) for y in names] for x in names] and F['hdr'][6:] == [self.Q.res['ps'], self.Q.res['ms']]
        self.rep, self.types = [], []
        for loops, ftypes in F['orbits']:
            labs = set.intersection(*[set(x for x in t if 1 <= x <= K) for t in ftypes])
            assert len(labs) == 2 and loops == 0
            self.rep.append(tuple(sorted(labs)))
            self.types.append([frozenset(names[x] for x in t) for t in ftypes])

    def inst(self, sel):
        """sel = [(file orbit, [type indices in the file list])] -> my Inst and the list for write_sub"""
        I = Inst(self.Q, [self.rep[o] for o, tl in sel], [[self.types[o][t] for t in tl] for o, tl in sel])
        fs = [(o, [self.F['orbits'][o][1][t] for t in tl]) for o, tl in sel]
        return I, fs


def engine_leaves(binary, path, m, flags, worker=None):
    info, sols = IF.run(binary, path, tmax=TMAX, flags=flags, worker=worker)
    L = set(IF.canon_solution(s, m) for s in sols)
    assert len(L) == len(sols), "engine printed a leaf twice"
    return info, L


def S_filter(I, leaves):
    """leaves accepted by the strong rule set S (whole structure: graph rule + PSD and rank in all four spaces)"""
    out = set()
    m = len(I.orbits)
    for typ, states in leaves:
        sel = [(o, typ[o]) for o in range(m)]
        it = iter(states)
        st = {(a, b): next(it) for a in range(m) for b in range(a + 1, m)}
        if graph_ok(I.masks(sel, st), K) and I.gram_ok(sel, st, NAMES):
            out.add((typ, states))
    return out


def compare(ctx, sel, tag, log, static_levels):
    t0 = time.time()
    I, fs = ctx.inst(sel)
    m = len(sel)
    path = os.path.join(HERE, 'work', f"c_sub_{ctx.n}_{os.getpid()}.txt")
    IF.write_sub(ctx.F, path, fs)
    try:
        if static_levels:
            lvW, LW = I.search('W')
            lvS, LS2 = I.search('S')
        else:
            ndW, LW = I.search_fc('W', limit=WLIMIT)
            lvW, lvS = ndW, None
        LS = S_filter(I, LW)
        if static_levels:
            assert LS == LS2, "my two S computations differ"
        tmine = time.time() - t0
        res = dict(S=len(LS), W=len(LW))
        notes = []
        danger = 0
        eng0 = ''
        for b in BINS:
            bn = os.path.basename(b)
            runs = {}
            for fl in FLAGS:
                info, L = engine_leaves(b, path, m, fl)
                runs[fl] = (info, L)
                if info['complete'] != '1':
                    notes.append(f"{bn} flags {fl} incomplete")
                    continue
                if int(info['leaves']) != len(L):
                    notes.append(f"{bn} flags {fl}: leaves={info['leaves']} but {len(L)} SOLUTION lines")
                miss = LS - L
                if miss:
                    danger += len(miss)
                    notes.append(f"DANGEROUS {bn} flags {fl}: {len(miss)} S-leaves not reported by the engine, e.g. {sorted(miss)[0]}")
                if L - LW:
                    notes.append(f"{bn} flags {fl}: {len(L - LW)} engine leaves outside my W set (engine weaker than stated), e.g. {sorted(L - LW)[0]}")
                if LW - L:
                    notes.append(f"{bn} flags {fl}: {len(LW - L)} W-leaves (not S) missing in engine (engine stronger than stated W)")
            if static_levels and runs[3][0]['complete'] == '1':
                el = runs[3][0]['levels']
                if el != [x for x in lvW][:len(el)] or any(lvW[len(el):]):
                    notes.append(f"{bn} flags 3 levels {el} != my W levels {lvW}")
            # worker slices: union must be the unsliced leaf set
            nw = 3
            U = set()
            okw = True
            for wk in range(nw):
                info, L = engine_leaves(b, path, m, 0, worker=(wk, nw))
                okw &= info['complete'] == '1'
                U |= L
            if okw and runs[0][0]['complete'] == '1' and U != runs[0][1]:
                notes.append(f"{bn}: union of {nw} worker slices has {len(U)} leaves, unsliced run {len(runs[0][1])}")
                if LS - U:
                    danger += len(LS - U)
                    notes.append(f"DANGEROUS {bn}: {len(LS - U)} S-leaves missing from the worker slices")
            res[bn] = len(runs[0][1])
            if b == BINS[0]:
                eng0 = runs[0][0]['line'].split('fk:')[1].strip() if runs[0][0] else ''
                # same instance with a smaller "block" (first nb orbits are placed first): the leaf set must not change
                nbv = max(1, m // 2)
                IF.write_sub(ctx.F, path, fs, nb=nbv)
                info, L = engine_leaves(b, path, m, 0)
                if info['complete'] == '1' and runs[0][0]['complete'] == '1' and L != runs[0][1]:
                    notes.append(f"{bn}: block size {nbv} gives {len(L)} leaves, block size {m} gives {len(runs[0][1])}")
                    if LS - L:
                        danger += len(LS - L)
                        notes.append(f"DANGEROUS {bn} block size {nbv}: {len(LS - L)} S-leaves not reported")
                IF.write_sub(ctx.F, path, fs)
        line = (f"{tag} cube {ctx.n} block {ctx.bl} orbits {[o for o, tl in sel]} ntypes {[len(tl) for o, tl in sel]} "
                f"myS {len(LS)} myW {len(LW)} engine {[res[os.path.basename(b)] for b in BINS]} "
                f"levelsW {lvW} levelsS {lvS} danger {danger} notes {len(notes)} tmine {tmine:.0f}s ttotal {time.time()-t0:.0f}s | fk: {eng0}")
        print(line, file=log, flush=True)
        for x in notes:
            print("   " + x, file=log, flush=True)
        if danger:
            keep = os.path.join(HERE, 'out', f"DANGER_{ctx.n}_{ctx.bl}_{os.getpid()}_{int(time.time())}.txt")
            os.makedirs(os.path.dirname(keep), exist_ok=True)
            os.replace(path, keep)
            pickle.dump((sel, sorted(LS), sorted(LW)), open(keep + '.pkl', 'wb'))
            print("   reproduction file " + keep, file=log, flush=True)
    finally:
        if os.path.exists(path):
            os.remove(path)


def descents(ctx, orbs, rng, want, tries):
    """my own random descents: type triples (one per prefix orbit) that form an S-accepted depth-3 node"""
    I, _ = ctx.inst([(o, list(range(len(ctx.types[o])))) for o in orbs])
    found = []
    for _ in range(tries):
        if len(found) >= want:
            break
        sel, st = [], {}
        for d, o in enumerate(orbs):
            ok = False
            for _ in range(40):
                t = rng.randrange(len(I.types[d]))
                per = [I.pair_states(j, sel[j][1], d, t) for j in range(d)]
                if any(not p for p in per):
                    continue
                ss = [rng.choice(p) for p in per]
                sel2 = sel + [(d, t)]
                st2 = dict(st)
                for j in range(d):
                    st2[(j, d)] = ss[j]
                if I.gram_ok(sel2, st2, NAMES) and graph_ok(I.masks(sel2, st2), K):
                    sel, st, ok = sel2, st2, True
                    break
            if not ok:
                break
        else:
            found.append([t for _, t in sel])
    return found


if __name__ == "__main__":
    out, mode, seed, ncases = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    rng = random.Random(seed)
    os.makedirs(os.path.join(HERE, 'work'), exist_ok=True)
    cubes = [tuple(map(int, x.split(":"))) for x in sys.argv[5:]]
    with open(out, "a") as log:
        for n, bl in cubes:
            try:
                ctx = Ctx(n, bl)
            except Exception as ex:
                print(f"cube {n} block {bl} SETUP ERROR {type(ex).__name__} {ex}", file=log, flush=True)
                continue
            nb = ctx.F['hdr'][2]
            for case in range(ncases):
                try:
                    if mode == 'static':
                        m = rng.choice([3, 4, 4, 5])
                        T = {3: rng.choice([40, 80]), 4: rng.choice([20, 30, 45]), 5: rng.choice([12, 18])}[m]
                        orbs = rng.sample(range(nb), m) if rng.random() < 0.7 else rng.sample(range(len(ctx.rep)), m)
                        sel = [(o, sorted(rng.sample(range(len(ctx.types[o])), min(T, len(ctx.types[o]))))) for o in orbs]
                        compare(ctx, sel, f"static seed {seed} case {case}", log, True)
                    elif mode == 'hint2':
                        # the engine's PLAIN static path (flags 3: no join, no look-ahead) is used only to find a prefix triple and two
                        # orbits u, v with a depth-5 leaf; the test instance built around it is then enumerated exhaustively by my code
                        found = None
                        for attempt in range(int(os.environ.get('CH2TRIES', 12))):
                            pre = rng.sample(range(nb), 3) if rng.random() < 0.7 else rng.sample(range(len(ctx.rep)), 3)
                            seeds = descents(ctx, pre, rng, 1, 30)
                            if not seeds:
                                continue
                            for _ in range(10):
                                pool = [o for o in (range(nb) if rng.random() < 0.7 else range(len(ctx.rep))) if o not in pre]
                                uv = rng.sample(pool, 2)
                                sel0 = [(o, [seeds[0][d]]) for d, o in enumerate(pre)] + [(o, list(range(len(ctx.types[o])))) for o in uv]
                                fs0 = [(o, [ctx.F['orbits'][o][1][t] for t in tl]) for o, tl in sel0]
                                p0 = os.path.join(HERE, 'work', f"c_h2_{ctx.n}_{os.getpid()}.txt")
                                IF.write_sub(ctx.F, p0, fs0)
                                info, L0 = engine_leaves(BINS[0], p0, 5, 3)
                                os.remove(p0)
                                if L0:
                                    found = (pre, seeds[0], uv, len(L0))
                                    break
                            if found:
                                break
                        if not found:
                            print(f"hint2 seed {seed} case {case} cube {n}: no depth-5 leaf found by the plain path in this budget", file=log, flush=True)
                            continue
                        pre, sd, uv, nl = found
                        tp = rng.choice(TPRE)
                        sel = []
                        for d, o in enumerate(pre):
                            tl = {sd[d]}
                            while len(tl) < tp:
                                tl.add(rng.randrange(len(ctx.types[o])))
                            sel.append((o, sorted(tl)))
                        extra = []
                        if rng.random() < 0.15:
                            extra = [rng.choice([o for o in range(nb) if o not in pre and o not in uv])]
                        for o in uv + extra:
                            sel.append((o, list(range(len(ctx.types[o])))))
                        rng.shuffle(sel)
                        compare(ctx, sel, f"hint2 seed {seed} case {case} plainleaves {nl}", log, False)
                    else:
                        m = rng.choice([5, 5, 6])
                        orbs = rng.sample(range(nb), m) if rng.random() < 0.7 else rng.sample(range(len(ctx.rep)), m)
                        pre = orbs[:3]
                        tp = rng.choice(TPRE)
                        seeds = descents(ctx, pre, rng, 2, 30)
                        sel = []
                        for d, o in enumerate(pre):
                            tl = set(sd[d] for sd in seeds)
                            while len(tl) < tp:
                                tl.add(rng.randrange(len(ctx.types[o])))
                            sel.append((o, sorted(tl)))
                        for o in orbs[3:]:
                            sel.append((o, list(range(len(ctx.types[o])))))
                        rng.shuffle(sel)                       # file order of the orbits is arbitrary
                        compare(ctx, sel, f"deep seed {seed} case {case} seeds {len(seeds)}", log, False)
                except Exception as ex:
                    import traceback
                    print(f"{mode} seed {seed} case {case} cube {n} ERROR {type(ex).__name__} {ex} | {traceback.format_exc().splitlines()[-4:]}", file=log, flush=True)
