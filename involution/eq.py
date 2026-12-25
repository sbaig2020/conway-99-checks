"""Two engine builds must search the same tree: eq.py <binA> <binB> <workdir> <nproc> <seed> <ncubes> <slices-per-cube>.
Compares the whole RESULT line (all search counters) except version, seconds and the number of cached rows, and the SOLUTION lines, on random slices of random cubes."""
import sys, os, re, random, subprocess, pickle, multiprocessing as mp
def one(a):
    A, B, n, bl, wk, wd = a
    import cinvpy as X
    Q, T, part = X.cube_base(n); path = os.path.join(wd, f"eq{n}_{bl}_{wk}.txt"); X.cube_export(Q, T, bl, path); out = []
    for b in (A, B):
        r = subprocess.run([b, path, "6000", "99", "0", str(wk), "600"], capture_output=True, text=True)
        L = [re.sub(r"ver=\S+ |seconds=\S+ |rows=\S+ ", "", l) for l in r.stdout.splitlines() if l.startswith(("RESULT", "SOLUTION"))]; out.append(L)
    os.remove(path); m = re.search(r"levels:(.*?) fk:", out[0][-1])
    return f"eq cube {n} block {bl} root {wk} levels{m.group(1)} lines {len(out[0])} -> {'SAME' if out[0] == out[1] and out[0] else 'DIFFERENT'}"
if __name__ == "__main__":
    A, B, wd, nproc, seed, nc, ns = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
    bad = set(pickle.load(open("runs_gram/knownbad14.pkl", "rb"))); rng = random.Random(seed); cubes = rng.sample([n for n in range(3580) if n not in bad], nc)
    jobs = [(A, B, n, rng.choice([3, 5, 7, 9, 11, 13]), rng.randrange(300), wd) for n in cubes for _ in range(ns)]
    with mp.Pool(nproc) as p:
        for line in p.imap_unordered(one, jobs): print(line, flush=True)
    print("EQ_DONE")
