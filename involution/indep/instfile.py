"""Reader / writer for the engine's instance file (format learned from cinvpy.export) and a black-box runner of the engine."""
import subprocess, os
from fractions import Fraction as Fr

FILE_SPACES = ('ps', 'ms', 'pr', 'mr')          # order in the file when exact = (ps, ms)


def read(path):
    L = open(path).read().split("\n")
    p = 0
    hdr = list(map(int, L[p].split())); p += 1
    nk, norb, nb, lam, mu, k, res0, res1 = hdr
    sig = list(map(int, L[p].split())); p += 1
    adj = [list(map(int, L[p + i].split())) for i in range(nk)]; p += nk
    tabs = {}
    raw_tab_lines = []
    for nm in FILE_SPACES:
        start = p
        h = list(map(int, L[p].split())); p += 1
        t0 = list(map(int, L[p].split())); p += 1
        T = [list(map(int, L[p + i].split())) for i in range(nk)]; p += nk
        tabs[nm] = dict(dg=h[0], dg1=h[1], off=h[2:6], t00=h[6], t0=t0, T=T)
        raw_tab_lines += L[start:p]
    orbits = []
    for o in range(norb):
        loops, nt = map(int, L[p].split()); p += 1
        types = []
        for t in range(nt):
            a = list(map(int, L[p].split())); p += 1
            assert a[0] == len(a) - 1
            types.append(tuple(a[1:]))
        orbits.append((loops, types))
    assert all(x == "" for x in L[p:])
    return dict(hdr=hdr, sig=sig, adj=adj, tabs=tabs, orbits=orbits, head_lines=L[1:2 + nk], tab_lines=raw_tab_lines)


def write_sub(F, path, sel, nb=None):
    """sub-instance: sel = list of (orbit index in F, list of type tuples) in the wanted order; same known part and tables"""
    nk, norb, nb0, lam, mu, k, res0, res1 = F['hdr']
    out = [f"{nk} {len(sel)} {len(sel) if nb is None else nb} {lam} {mu} {k} {res0} {res1}"] + F['head_lines'] + F['tab_lines']
    for o, types in sel:
        out.append(f"{F['orbits'][o][0]} {len(types)}")
        for t in types:
            out.append(f"{len(t)} " + " ".join(map(str, t)))
    open(path, "w").write("\n".join(out) + "\n")


def file_base(F, nm, ti, tj):
    t = F['tabs'][nm]
    return t['t00'] + sum(t['t0'][x] for x in ti) + sum(t['t0'][y] for y in tj) + sum(t['T'][x][y] for x in ti for y in tj)


def run(binary, path, tmax=1e9, maxdepth=99, flags=0, worker=None, timeout=None):
    cmd = [binary, path, str(tmax), str(maxdepth), str(flags)] + ([str(worker[0]), str(worker[1])] if worker else [])
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0:
        raise RuntimeError(f"engine rc={r.returncode}: {r.stderr[:300]}")
    sols, info = [], None
    for line in r.stdout.splitlines():
        if line.startswith("SOLUTION"):
            sols.append([list(map(int, part.split())) for part in line.split("|")[1:]])
        if line.startswith("RESULT"):
            info = dict(kv.split("=") for kv in line.split() if "=" in kv)
            info['levels'] = list(map(int, line.split("levels:")[1].split("fk:")[0].split()))
            info['line'] = line
    return info, sols


def canon_solution(sol, m):
    """engine SOLUTION -> (types by orbit index, states for orbit pairs i<j); entry = [orbit, type, state vs each earlier entry]"""
    typ = [None] * m
    st = {}
    for e, ent in enumerate(sol):
        o, t, sts = ent[0], ent[1], ent[2:]
        typ[o] = t
        assert len(sts) == e, "unexpected SOLUTION entry length"
        for f, sv in enumerate(sts):
            a, b = sorted((o, sol[f][0]))
            st[(a, b)] = sv
    return tuple(typ), tuple(st[(a, b)] for a in range(m) for b in range(a + 1, m) if (a, b) in st)
