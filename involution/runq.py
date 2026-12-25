"""Production queue for the central-involution search (run on the box).
   runq.py plan <probes file> <tasks file> [slice_seconds [exclude tasks file ...]]   -> tasks 'cube block wk nwk' in random order (unbiased
      progress -> cost); cubes that already occur in an excluded tasks file are left out
   runq.py run <tasks file> <results file> <workdir> <nproc> [tmax_cpu_s]
   runq.py status <tasks file> <results file>
A cube is done when every one of its nwk slices has a RESULT line with complete=1. Each slice = every nwk-th type of the first orbit."""
import sys, os, re, random, subprocess, fcntl, time, collections
HERE = os.path.dirname(os.path.abspath(__file__)); BIN = os.path.join(HERE, 'cinv')
def read_probes(path):
    P = {}
    for l in open(path):
        m = re.match(r'probe (\d+) .* best (\d+) est ([\d.]+)', l)
        if m: P[int(m.group(1))] = (int(m.group(2)), float(m.group(3)))
    return P
def done_slices(results):
    D = set(); sol = []
    if os.path.exists(results):
        for l in open(results):
            m = re.match(r'slice (\d+) (\d+) (\d+) (\d+) RESULT .*leaves=(\d+) complete=(\d)', l)
            if m and m.group(6) == '1': D.add(tuple(map(int, m.group(1, 2, 3, 4))))
            if 'SOLUTION' in l: sol.append(l)
    return D, sol
def work(task, wd, results, tmax):
    n, bl, wk, nwk = task; path = os.path.join(wd, f"cube{n}_b{bl}.txt")
    with open(path + ".lock", "w") as lk:                # one process exports, the others wait
        fcntl.flock(lk, fcntl.LOCK_EX)
        if not os.path.exists(path):
            import cinvpy as X
            Q, T, part = X.cube_base(n); X.cube_export(Q, T, bl, path + ".tmp"); os.rename(path + ".tmp", path)
    r = subprocess.run([BIN, path, str(tmax), "99", "0", str(wk), str(nwk)], capture_output=True, text=True)
    out = [f"slice {n} {bl} {wk} {nwk} {l}" for l in r.stdout.splitlines() if l.startswith(("RESULT", "SOLUTION"))] or [f"slice {n} {bl} {wk} {nwk} ERROR rc={r.returncode} {r.stderr[:200]!r}"]
    with open(results, "a") as f:
        fcntl.flock(f, fcntl.LOCK_EX); f.write("\n".join(out) + "\n")
def lambda_work(a): return work(*a)
if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "plan":
        P = read_probes(sys.argv[2]); sl = float(sys.argv[4]) if len(sys.argv) > 4 else 1200.0; tasks = []
        for ex in sys.argv[5:]:
            for l in open(ex): P.pop(int(l.split()[0]), None)
        for n, (bl, est) in P.items():
            nwk = max(1, min(64, int(est / sl + 0.999)))
            tasks += [(n, bl, w, nwk) for w in range(nwk)]
        random.Random(7).shuffle(tasks); open(sys.argv[3], "w").write("".join("%d %d %d %d\n" % t for t in tasks))
        print("cubes", len(P), "slices", len(tasks), "estimated CPU hours %.0f" % (sum(e for b, e in P.values()) / 3600))
    if mode == "run":
        tasks = [tuple(map(int, l.split())) for l in open(sys.argv[2])]; results, wd, nproc = sys.argv[3], sys.argv[4], int(sys.argv[5]); tmax = float(sys.argv[6]) if len(sys.argv) > 6 else 1e9
        import multiprocessing as mp
        tried = set()
        while True:                                      # the tasks file may grow while running: re-read it after every pass
            tasks = [tuple(map(int, l.split())) for l in open(sys.argv[2]) if l.strip()]; D, _ = done_slices(results)
            todo = [t for t in tasks if t not in D and t not in tried]; print("slices", len(tasks), "done", len(D), "to do", len(todo), flush=True)
            if not todo: break
            tried |= set(todo)                           # a slice that ends incomplete or with an error is not retried here: it stays reported
            with mp.Pool(nproc) as pool:
                for _ in pool.imap_unordered(lambda_work, [(t, wd, results, tmax) for t in todo], chunksize=1): pass
        print("RUNQ_DONE", flush=True)
    if mode == "status":
        tasks = [tuple(map(int, l.split())) for l in open(sys.argv[2])]; D, sol = done_slices(sys.argv[3]); cpu = 0.0; lv = collections.Counter(); bad = 0
        for l in open(sys.argv[3]):
            m = re.search(r'RESULT .*leaves=(\d+) complete=(\d) .*seconds=([\d.]+)', l)
            if m: cpu += float(m.group(3)); lv[m.group(1)] += 1; bad += m.group(2) != '1'
            bad += 'ERROR' in l
        need = collections.Counter(t[0] for t in tasks); got = collections.Counter(t[0] for t in tasks if t in D)
        print(f"slices {len(D & set(tasks))}/{len(tasks)}  cubes complete {sum(got[n] == need[n] for n in need)}/{len(need)}  CPU hours {cpu/3600:.1f}  leaves {dict(lv)}  incomplete-or-error lines {bad}  SOLUTION lines {len(sol)}")
