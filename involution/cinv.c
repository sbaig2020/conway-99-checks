/* cinv.c -- exact placement search for the completion of a strongly regular graph with an involution, relative to a known part.
   See central.py for the lemma [paper] and the instance format (central.py export).

   Unknown sigma-orbits {w, sigma w} are placed one at a time. A placed orbit has a TYPE (set of known neighbours of w) and a STATE
   s = a(w,w') + 2 a(w, sigma w') towards every earlier orbit. A partial placement is kept only if
     (P) pair rule: common known neighbours of (w,w') and (w, sigma w') within lambda/mu, and the 2x2 Schur minors of all four
         Gram matrices are >= 0                                        (pre-computed lazily as bitset rows);
     (V) vertex rule: no two vertices in play get more than lambda (adjacent) / mu (non-adjacent) common neighbours, degree <= k;
     (E) exact spaces 0 and 1: the Schur complement is positive semidefinite of rank <= res[X]. Kept as a set of independent
         "pivot" orbits with Gram matrix G (adjugate and determinant exact, __int128); a new vector v with products c to the
         pivots and norm n has  n*det - c.adj.c  >= 0, = 0 when the rank is full, and for every placed non-pivot u
         S(u,v)*det = (adj c_u).c  -- so the state towards a non-pivot is determined (unique or none).
         At most RS pivots are kept per space; when res[X] > RS further independent orbits are marked "free" (isp = 2): only the
         tests against the kept pivots are made for them (weaker, still necessary conditions).
   All tests are necessary conditions: every pruned branch contains no completion. "complete=1 leaves=0" = no completion.
   Spaces 2 and 3 are used at pair level only (weaker, still sound).
   usage: cinv file [tmax_s [maxdepth [flags [worker nworkers]]]]     flags: 1 = static orbit order, 2 = no forward check, 4 = no partner test,
   16 = no fast path but the same orbit choice (regression), 32 = fast path with fully tested partner candidates (regression) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef __int128 i128; typedef long long ll; typedef unsigned long long u64;
#define MK 64
#define MO 30
#define MT 4096
#define MW (MT / 64)
#define RS 4
#define PC(x) __builtin_popcountll(x)
typedef struct { i128 hi; u64 lo; } w192;                                 /* value = hi * 2^64 + lo */
static inline void w_addmul(w192 *acc, i128 a, ll h) {                    /* acc += a * h ; needs |a| < 2^126, |h| < 2^62 */
    u64 al = (u64)a; i128 ah = a >> 64;
    unsigned __int128 t = (unsigned __int128)al * (unsigned __int128)(h < 0 ? -h : h); i128 p0 = h < 0 ? -(i128)t : (i128)t;
    u64 p0lo = (u64)p0; i128 p0hi = p0 >> 64; u64 nl = acc->lo + p0lo; int carry = nl < acc->lo;
    acc->lo = nl; acc->hi += p0hi + carry + ah * (i128)h;
}
static inline int w_sign(const w192 *x) { return x->hi < 0 ? -1 : (x->hi > 0 || x->lo > 0) ? 1 : 0; }
static inline int w_eq(const w192 *x, const w192 *y) { return x->hi == y->hi && x->lo == y->lo; }

static int nk, no, nb, lam, mu, kdeg, res[2], sg[MK];
static u64 NK0[MK]; static unsigned char K2[MK][MK];
static ll dg[4][2], off[4][4], t00[4], t0[4][MK], T[4][MK][MK];
static int nt[MO], lp[MO], nw[MO];
static u64 *tm[MO], *stm[MO]; static ll *selfc[4][MO], *D[4][MO];
static u64 ***rows[MO];                                                   /* rows[o][t][c] -> nw[c] words (bitset: some state allowed) + nt[c] bytes (4-bit state mask) */
static int ord[MO], typ[MO], placed[MO]; static signed char stt[MO][MO];
static ll *ulev[MO][2], scl[MO][2]; static ll *ucache[2][MO];
#define CD 6
static ll *bcv[CD][MO]; static unsigned *bcs[CD][MO], stamp[CD];      /* base values towards the orbit placed at depth e < CD */
static u64 VK[MO + 1][MK + 2 * MO], VU[MO + 1][MK + 2 * MO];
static u64 via[MO + 1][MO][MW];
typedef struct { int np; int pd[RS]; ll G[RS][RS]; i128 adj[RS][RS]; i128 det; double Gi[RS][RS]; char isp[MO]; ll c[MO][RS]; i128 z[MO][RS]; } Sp;
static Sp sp[MO + 1][2];
static u64 nodes[MO + 2], fkill[MO + 2], leaves, tick, nrows, cT[MO], cC[MO], cE[MO], cN[MO];
#define QD 8
#define NQ 4
typedef struct { int t; signed char st[QD]; double rho[2], y[2][RS], c[2][RS]; float nq[2][NQ], cq[2][RS][NQ]; } Cd;   /* collected candidate: type, states, Schur norm, G^-1 c, c */
static Cd **col_list; static int *col_n, *col_cap;                        /* where cand(mode 1) appends */
static Cd *qlist[MO + 1][2], *vtmp; static int qn[MO + 1][2], qcap[MO + 1][2], qorb[MO + 1][2], qfast[MO + 1], vn, vcap;
typedef struct { Cd *a; int s; double St[2], eS[2], r3[2], er[2]; unsigned char sig, wild; } Fe;
typedef double v4d __attribute__((vector_size(32))); typedef long long v4di __attribute__((vector_size(32)));
typedef struct { double St0, r30; long zi; double St1, r31; long sg; } Jz;
#ifdef __AVX__
#include <immintrin.h>
#define MM4(k) ((unsigned)_mm256_movemask_pd((__m256d)(k)))
#else
#define MM4(k) ((unsigned)(((k)[0] & 1) | ((k)[1] & 2) | ((k)[2] & 4) | ((k)[3] & 8)))
#endif
static Jz *jz[MO + 1]; static int jcap[MO + 1];
/* Square-class signature [exact]. With pivots x1..xn, x (Gram determinants det2 without x, det3 with x), every candidate y has the integers
   N2_y = det2 * rho_y,  I2 = det2 * (off_s - b(x,y)) - c_x^T adj2 c_y,  M_y = det3 * N2_y - I2^2 = det2 * N3_y,  N3_y = det3 * rho3_y   (Sylvester),
   and for two candidates I3 = det3 * S3(y,z) is an integer. Cauchy-Schwarz with equality, S3^2 = rho3_y rho3_z, is I3^2 = N3_y N3_z, so
   M_y M_z = (det2 I3)^2 is a perfect square. Hence for every prime q the quadratic characters of M_y and M_z mod q agree unless one of
   them is 0 mod q. The characters for NQ primes in both spaces form the signature; only candidates with equal signatures (or with a zero
   residue: "wild") can be partners. Everything is computed exactly, mod q, in doubles (all intermediate values < 2^30). */
typedef float v4fu __attribute__((vector_size(16), aligned(4)));
static const int QP[NQ] = {4093, 4091, 4079, 4073};
static unsigned char QRT[NQ][4096]; static v4d QV, QI, OFQ[2][4]; static int col_sig = 0; static u64 sgviol, sgwild, sgpairs;
static v4d sq_d2[MO + 1][2], sq_K[MO + 1][2][4], sq_adj[MO + 1][2][RS][RS];
static inline int mq(i128 x, int q) { int r = (int)(x % q); return r < 0 ? r + q : r; }
static inline int wmq(const w192 *x, int q) { int t64 = (int)((((unsigned __int128)1) << 64) % (unsigned)q); return (int)(((ll)mq(x->hi, q) * t64 + (ll)(x->lo % (u64)q)) % q); }
static inline v4d vmod(v4d x) { v4d t = (x * QI + 6755399441055744.0) - 6755399441055744.0, r = x - t * QV; r += (v4d)((v4di)(r < 0) & (v4di)QV); return r; }   /* |x| < 2^40, integer-valued: x mod q in [0, q) */
static unsigned char *ptm[MO + 1]; static double *ptv[MO + 1], *ptw[MO + 1], *pte[MO + 1]; static int ptcap[MO + 1], pecap[MO + 1];
/* parent pair table: ptm = state mask (first of a row 255 = row not computed), ptv / ptw = b + proj in space 0 / 1 (NaN in ptv when the mask is 0),
   pte = per row and space an upper bound of the error of these values */
static Fe *Fl[MO + 1][2]; static int Fn[MO + 1][2], Fcap[MO + 1][2]; static u64 f3nodes, f3kill0, f3kill1, f3pass;
static Cd *plist[MO + 1]; static int pn[MO + 1], pcap[MO + 1], pmode[MO + 1], porb[MO + 1], pthr = 1; static u64 pkill[MO + 2];
static inline double w2d(const w192 *x) { return (double)x->hi * 18446744073709551616.0 + (double)x->lo; }
/* sampling estimator (CINVSAMPLE=n,seed[,seconds]): n times, a uniform random type of the first orbit, then a uniform random accepted child at
   depth 1 whose whole subtree is searched and timed (row-table building excluded: it is shared by the whole tree in a real run).
   root * mean(children * subtree time) is an unbiased estimate of the time spent below depth 2. Estimation only: no result is claimed. */
static int smode = 0, s_choice, s_count; static double s_rowt, s_sub; static u64 s_rng = 88172645463325252ull, s_n3;
static inline u64 rnd64(void) { s_rng ^= s_rng << 13; s_rng ^= s_rng >> 7; s_rng ^= s_rng << 17; return s_rng; }
static inline double cpunow(void) { struct timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static int maxdepth = 99, flags = 0, wk = 0, nwk = 1, incomplete = 0, deepest = 0; static double tmax = 1e18; static clock_t tstart;

static inline u64 smask(u64 m) { u64 r = 0; while (m) { int x = __builtin_ctzll(m); m &= m - 1; r |= 1ull << sg[x]; } return r; }
static inline u64 swp(u64 x) { return ((x & 0x5555555555555555ull) << 1) | ((x >> 1) & 0x5555555555555555ull); }
static i128 detn(int n, ll A[RS][RS], int *r, int *c) {
    if (n == 0) return 1; if (n == 1) return A[r[0]][c[0]];
    if (n == 2) return (i128)A[r[0]][c[0]] * A[r[1]][c[1]] - (i128)A[r[0]][c[1]] * A[r[1]][c[0]];
    i128 s = 0; int c2[RS];
    for (int j = 0; j < n; j++) { int m = 0; for (int t = 0; t < n; t++) if (t != j) c2[m++] = c[t];
        s += ((j & 1) ? -1 : 1) * (i128)A[r[0]][c[j]] * detn(n - 1, A, r + 1, c2); }
    return s;
}
static void mkadj(Sp *q) {
    int n = q->np, idx[RS], r2[RS], c2[RS]; for (int i = 0; i < n; i++) idx[i] = i;
    q->det = detn(n, q->G, idx, idx);
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { int a = 0, b = 0;
        for (int t = 0; t < n; t++) { if (t != j) r2[a++] = t; if (t != i) c2[b++] = t; }
        q->adj[i][j] = (((i + j) & 1) ? -1 : 1) * detn(n - 1, q->G, r2, c2); }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) q->Gi[i][j] = (double)q->adj[i][j] / (double)q->det;
}
static u64 *getrow(int o, int t, int c) {
    if (!rows[o][t]) rows[o][t] = calloc(no, sizeof(u64 *));
    u64 *r = rows[o][t][c]; if (r) return r;
    double tr0 = smode ? cpunow() : 0; int W = nw[c]; r = calloc(W * 8 + nt[c] + 8, 1); nrows++; unsigned char *rb = (unsigned char *)(r + W); u64 m = tm[o][t]; static ll u[4][MK];
    for (int X = 0; X < 4; X++) for (int y = 0; y < nk; y++) { ll s = 0; u64 mm = m; while (mm) { int x = __builtin_ctzll(mm); mm &= mm - 1; s += T[X][x][y]; } u[X][y] = s; }
    for (int t2 = 0; t2 < nt[c]; t2++) {
        u64 m2 = tm[c][t2]; int c1 = PC(m & m2), c2 = PC(m & stm[c][t2]); unsigned mask = 0;
        for (int s = 0; s < 4; s++) if (c1 <= ((s & 1) ? lam : mu) && c2 <= ((s & 2) ? lam : mu)) mask |= 1u << s;
        for (int X = 0; X < 4 && mask; X++) {
            ll b = t00[X] + selfc[X][o][t] + selfc[X][c][t2]; u64 mm = m2; while (mm) { int y = __builtin_ctzll(mm); mm &= mm - 1; b += u[X][y]; }
            i128 dd = (i128)D[X][o][t] * D[X][c][t2];
            for (int s = 0; s < 4; s++) if (mask >> s & 1) { ll S = off[X][s] - b; if ((i128)S * S > dd) mask &= ~(1u << s); }
        }
        if (mask) { r[t2 >> 6] |= 1ull << (t2 & 63); rb[t2] = (unsigned char)mask; }
    }
    rows[o][t][c] = r; if (smode) s_rowt += cpunow() - tr0; return r;
}
static void dfs(int d);
static ll SS[MO][2][MO][4]; static unsigned M4[MO][MO]; static unsigned char *rpb[MO][MO];   /* rpb[d][e]: state masks of the orbit being tried at depth d towards placed e */
static int vialazy[MO + 2];                        /* via[d] not yet computed from via[d - 1] and the orbit placed at depth d - 1 */
static int fwd(int d, int o, int t) {              /* candidate sets of the unplaced orbits after placing (o, t) at depth d; 0 = one of them is empty */
    for (int cc = 0; cc < no; cc++) { if (placed[cc] || cc == o) continue; if (d + 1 < nb && cc >= nb) continue;
        int W = nw[cc]; u64 any = 0;
        if (d + 1 == nb && cc >= nb) {
            for (int w = 0; w < W; w++) via[d + 1][cc][w] = ~0ull; if (nt[cc] & 63) via[d + 1][cc][W - 1] = (1ull << (nt[cc] & 63)) - 1;
            for (int e = 0; e <= d; e++) { u64 *r = e < d ? getrow(ord[e], typ[e], cc) : getrow(o, t, cc); for (int w = 0; w < W; w++) via[d + 1][cc][w] &= r[w]; }
            for (int w = 0; w < W; w++) any |= via[d + 1][cc][w];
        } else { u64 *r = getrow(o, t, cc); for (int w = 0; w < W; w++) any |= (via[d + 1][cc][w] = via[d][cc][w] & r[w]); }
        if (!any && !(flags & 2)) { fkill[d + 1]++; return 0; } }
    return 1;
}
static void cand(int d, int o, int t, int *st, int mode) {       /* states towards pivot depths are set in st; -1 elsewhere */
    cC[d]++; u64 m = tm[o][t], sm = stm[o][t]; ll c[2][RS]; i128 zc[2][RS]; int sgn[2]; double rho[2]; w192 vals[2]; ll (*S)[MO][4] = SS[d]; unsigned *m4 = M4[d];
    for (int X = 0; X < 2; X++) { Sp *q = &sp[d][X]; int n = q->np; double qf = 0, aq = 0, nD = (double)D[X][o][t];
        for (int j = 0; j < n; j++) c[X][j] = S[X][q->pd[j]][st[q->pd[j]]];
        /* rounding error of qf is below 1e-14 * aq (all inputs are exact integers < 2^53 or correctly rounded quotients) */
        for (int l = 0; l < n; l++) for (int j = 0; j < n; j++) { double tr = (double)c[X][l] * q->Gi[l][j] * (double)c[X][j]; qf += tr; aq += tr < 0 ? -tr : tr; }
        double rf = nD - qf, tol = 1e-9 * (nD + aq) + 1e-30; if (rf < -tol || (n >= res[X] && rf > tol)) return; }
    for (int X = 0; X < 2; X++) { Sp *q = &sp[d][X]; int n = q->np;
        w192 val = {0, 0}; w_addmul(&val, q->det, D[X][o][t]);
        for (int l = 0; l < n; l++) { i128 x = 0; for (int j = 0; j < n; j++) x += q->adj[l][j] * c[X][j]; zc[X][l] = x; w_addmul(&val, x, -c[X][l]); }
        sgn[X] = w_sign(&val); if (sgn[X] < 0 || (sgn[X] > 0 && n >= res[X])) return; rho[X] = w2d(&val) / (double)q->det; vals[X] = val; }
    cE[d]++; int s2[MO];
    for (int e = 0; e < d; e++) {
        w192 x[2]; int need[2];
        for (int X = 0; X < 2; X++) { Sp *q = &sp[d][X]; need[X] = !q->isp[e]; x[X].hi = 0; x[X].lo = 0;
            if (need[X]) for (int l = 0; l < q->np; l++) w_addmul(&x[X], q->z[e][l], c[X][l]); }
        if (st[e] >= 0) { s2[e] = st[e];
            for (int X = 0; X < 2; X++) if (need[X]) { w192 y = {0, 0}; w_addmul(&y, sp[d][X].det, S[X][e][st[e]]); if (!w_eq(&x[X], &y)) return; } }
        else { int found = -1;
            for (int s = 0; s < 4; s++) if (m4[e] >> s & 1) { int ok = 1;
                for (int X = 0; X < 2 && ok; X++) { w192 y = {0, 0}; w_addmul(&y, sp[d][X].det, S[X][e][s]); ok = w_eq(&x[X], &y); }
                if (ok) found = s; }
            if (found < 0) return; s2[e] = found; }
    }
    cN[d]++;
    /* vertex rule */
    u64 Uw = 0, bw = 1ull << (2 * o), bs = 2ull << (2 * o);
    for (int e = 0; e < d; e++) { if (s2[e] & 1) Uw |= 1ull << (2 * ord[e]); if (s2[e] & 2) Uw |= 2ull << (2 * ord[e]); }
    u64 Uo = Uw; if (lp[o]) Uw |= bs;
    if (PC(m) + PC(Uw) > kdeg) return;
    if (PC(m & sm) + PC(Uo & swp(Uo)) > (lp[o] ? lam : mu)) return;
    int lst[MK + 2 * MO], nl = 0;
    if (Uo) for (int x = 0; x < nk; x++) { u64 uu = VU[d][x] & Uo; if (!uu) continue; int a = m >> x & 1; int cm = PC(VK[d][x] & m) + PC(uu) + (lp[o] && (m >> sg[x] & 1));
        if (cm > (a ? lam : mu)) return; }
    { u64 mm = m; while (mm) { int x = __builtin_ctzll(mm); mm &= mm - 1; lst[nl++] = x; } }
    for (int e = 0; e < d; e++) for (int h = 0; h < 2; h++) { int b = 2 * ord[e] + h, v = nk + b; int a = Uo >> b & 1;
        int cm = PC(VK[d][v] & m) + PC(VU[d][v] & Uo) + (lp[o] && (Uo >> (b ^ 1) & 1));
        if (cm > (a ? lam : mu)) return; if (a) lst[nl++] = v; }
    for (int i = 0; i < nl; i++) { int x = lst[i]; int sx = x < nk ? (int)(m >> sg[x] & 1) : (int)(Uo >> ((x - nk) ^ 1) & 1);
        if (PC(VK[d][x]) + PC(VU[d][x]) + 1 + sx > kdeg) return; }
    for (int i = 0; i < nl; i++) for (int j = 0; j < i; j++) { int x = lst[i], y = lst[j];
        int cnt = (x < nk && y < nk ? K2[x][y] : PC(VK[d][x] & VK[d][y])) + PC(VU[d][x] & VU[d][y]) + 1;
        int sx = x < nk ? (int)(m >> sg[x] & 1) : (int)(Uo >> ((x - nk) ^ 1) & 1), sy = y < nk ? (int)(m >> sg[y] & 1) : (int)(Uo >> ((y - nk) ^ 1) & 1);
        if (sx && sy) cnt++;
        int a = y < nk ? (int)(VK[d][x] >> y & 1) : (int)(VU[d][x] >> (y - nk) & 1);
        if (cnt > (a ? lam : mu)) return; }
    if (mode == 1) {                                    /* collect: candidate of the partner orbit */
        if (*col_n == *col_cap) { *col_cap = *col_cap ? 2 * *col_cap : 64; *col_list = realloc(*col_list, *col_cap * sizeof(Cd)); }
        Cd *a = &(*col_list)[(*col_n)++]; a->t = t; for (int e = 0; e < d && e < QD; e++) a->st[e] = (signed char)s2[e];
        for (int X = 0; X < 2; X++) { Sp *q = &sp[d][X]; a->rho[X] = rho[X]; for (int l = 0; l < q->np; l++) { a->c[X][l] = (double)c[X][l]; a->y[X][l] = (double)zc[X][l] / (double)q->det; }
            if (col_sig) for (int i = 0; i < NQ; i++) { a->nq[X][i] = (float)wmq(&vals[X], QP[i]); for (int l = 0; l < q->np; l++) a->cq[X][l][i] = (float)mq(c[X][l], QP[i]); } }
        return; }
    nodes[d + 1]++; if (d + 1 > deepest) deepest = d + 1;
    if (pmode[d]) {
        /* partner test [paper]: in a completion the partner orbit c2 is one of the collected candidates a, with a state s allowed by the pair
           rule, and the Schur complement over the current pivots satisfies St^2 <= rho_p * rho_a (Cauchy-Schwarz), with equality when at
           most one dimension is left. Evaluated in doubles from exact integers; the tolerance exceeds the rounding error by many orders,
           so a true completion is never rejected; anything that passes is still decided by the exact tests after the descent. */
        int c2 = porb[d], W = nw[c2], alive = 0; u64 *r = getrow(o, t, c2); double yp[2][RS];
        for (int X = 0; X < 2; X++) { Sp *q = &sp[d][X]; for (int l = 0; l < q->np; l++) yp[X][l] = (double)zc[X][l] / (double)q->det; }
        unsigned char *rb = (unsigned char *)(r + W);
        for (int i = 0; i < pn[d] && !alive; i++) { Cd *a = &plist[d][i]; int t2 = a->t; unsigned mask = rb[t2]; if (!mask) continue;
            for (int X = 0; X < 2 && mask; X++) { Sp *q = &sp[d][X];
                ll bi = t00[X] + selfc[X][o][t] + selfc[X][c2][t2]; ll *up = ucache[X][o] + (size_t)t * nk; u64 mm = tm[c2][t2]; while (mm) { int y = __builtin_ctzll(mm); mm &= mm - 1; bi += up[y]; }
                double b = (double)bi;
                double proj = 0, aproj = 0; for (int l = 0; l < q->np; l++) { double pr = yp[X][l] * a->c[X][l]; proj += pr; aproj += pr < 0 ? -pr : pr; }
                double rhs = rho[X] * a->rho[X]; int eq = res[X] - q->np <= 1;
                for (int s = 0; s < 4; s++) if (mask >> s & 1) { double Sx = (double)off[X][s] - b, St = Sx - proj, aS = St < 0 ? -St : St;
                    double err = 1e-12 * ((Sx < 0 ? -Sx : Sx) + (b < 0 ? -b : b) + aproj) + 1e-30, tol = 2 * aS * err + err * err + 1e-9 * (rhs < 0 ? -rhs : rhs), df = St * St - rhs;
                    if (df > tol || (eq && df < -tol)) mask &= ~(1u << s); } }
            if (mask) alive = 1; }
        if (!alive) { pkill[d + 1]++; return; } }
    if (d + 1 >= maxdepth && d + 1 < no) return;
    /* forward check; deferred when the next level is decided by the list join (it is then made only for nodes that survive the join) */
    vialazy[d + 1] = 0;
    if (qfast[d] && d + 1 < QD && d + 1 != nb && !(flags & 64)) vialazy[d + 1] = 1; else if (!fwd(d, o, t)) return;
    if (smode && d == 1 && s_count++ != s_choice) return;      /* sampling: count the children, descend into the chosen one only */
    /* commit */
    ord[d] = o; typ[d] = t; for (int e = 0; e < d; e++) stt[d][e] = s2[e]; if (d < CD) stamp[d]++;
    for (int X = 0; X < 2; X++) { scl[d][X] = selfc[X][o][t]; ulev[d][X] = ucache[X][o] + (size_t)t * nk;
        Sp *p = &sp[d][X], *q = &sp[d + 1][X]; *q = *p; int n = p->np;
        if (sgn[X] > 0 && n >= RS) q->isp[d] = 2;      /* bound above RS: independent but not kept as a pivot ("free"); no test refers to it */
        else if (sgn[X] > 0) { for (int l = 0; l < n; l++) q->G[l][n] = q->G[n][l] = c[X][l]; q->G[n][n] = D[X][o][t]; q->pd[n] = d; q->np = n + 1; q->isp[d] = 1; mkadj(q);
            for (int e = 0; e < d; e++) if (!q->isp[e]) { q->c[e][n] = S[X][e][s2[e]];
                for (int l = 0; l <= n; l++) { i128 x = 0; for (int j = 0; j <= n; j++) x += q->adj[l][j] * q->c[e][j]; q->z[e][l] = x; } } }
        else { q->isp[d] = 0; for (int l = 0; l < n; l++) { q->c[d][l] = c[X][l]; q->z[d][l] = zc[X][l]; } } }
    int nv = nk + 2 * no; memcpy(VK[d + 1], VK[d], nv * 8); memcpy(VU[d + 1], VU[d], nv * 8);
    int wv = nk + 2 * o, sv = wv + 1; VK[d + 1][wv] = m; VK[d + 1][sv] = sm; VU[d + 1][wv] = Uw; VU[d + 1][sv] = swp(Uo) | (lp[o] ? bw : 0);
    { u64 mm = m; while (mm) { int x = __builtin_ctzll(mm); mm &= mm - 1; VU[d + 1][x] |= bw; }
      mm = sm; while (mm) { int x = __builtin_ctzll(mm); mm &= mm - 1; VU[d + 1][x] |= bs; }
      mm = Uo; while (mm) { int b = __builtin_ctzll(mm); mm &= mm - 1; VU[d + 1][nk + b] |= bw; VU[d + 1][nk + (b ^ 1)] |= bs; } }
    if (smode && d == 1) { double t0 = cpunow(), r0 = s_rowt; u64 n0 = nodes[3]; placed[o] = 1; dfs(d + 1); placed[o] = 0; s_sub = cpunow() - t0 - (s_rowt - r0); s_n3 = nodes[3] - n0; return; }
    placed[o] = 1; dfs(d + 1); placed[o] = 0;
}
static int prep(int d, int o, int t) {               /* pair masks and Schur entries of (o, t) towards every placed orbit; 0 = incompatible */
    u64 m = tm[o][t]; ll (*S)[MO][4] = SS[d]; unsigned *m4 = M4[d];
    for (int e = 0; e < d; e++) { unsigned k = rpb[d][e][t];
        if (!k) return 0; m4[e] = k;
        ll bb[2];
        if (e < CD && bcs[e][o][t] == stamp[e]) { bb[0] = bcv[e][o][2 * t]; bb[1] = bcv[e][o][2 * t + 1]; }
        else { for (int X = 0; X < 2; X++) { ll b = t00[X] + scl[e][X] + selfc[X][o][t]; u64 mm = m; while (mm) { int y = __builtin_ctzll(mm); mm &= mm - 1; b += ulev[e][X][y]; } bb[X] = b; }
            if (e < CD) { bcs[e][o][t] = stamp[e]; bcv[e][o][2 * t] = bb[0]; bcv[e][o][2 * t + 1] = bb[1]; } }
        for (int X = 0; X < 2; X++) for (int s = 0; s < 4; s++) S[X][e][s] = off[X][s] - bb[X]; }
    return 1;
}
static void try_type(int d, int o, int t, int mode) {
    cT[d]++; if (!prep(d, o, t)) return; unsigned *m4 = M4[d];
    int pv[MO], npv = 0, st[MO];
    for (int e = 0; e < d; e++) { st[e] = -1; if (sp[d][0].isp[e] || sp[d][1].isp[e]) pv[npv++] = e; }
    int cur[MO]; int i = 0; if (npv == 0) { cand(d, o, t, st, mode); return; }
    cur[0] = -1;
    while (i >= 0) {                                    /* odometer over the states towards pivot orbits */
        int e = pv[i], s = cur[i] + 1; while (s < 4 && !(m4[e] >> s & 1)) s++;
        if (s == 4) { st[e] = -1; i--; continue; }
        cur[i] = s; st[e] = s;
        if (i == npv - 1) { int st2[MO]; memcpy(st2, st, sizeof(int) * d); cand(d, o, t, st2, mode); }
        else { i++; cur[i] = -1; }
    }
}
static inline double dabs(double x) { return x < 0 ? -x : x; }
/* Fast handling of the level where one dimension is left in both exact spaces [paper]. The parent (depth p = d-1) collected, with all
   tests, the candidates of two unplaced orbits B and C. Here the orbit x just placed at depth p is a new pivot in both spaces, so
   (i)  a parent candidate y survives only with a state s towards x for which its Schur norm stays >= 0:  rho_y - St^2 / rho_x >= 0;
   (ii) residuals now live on a line, so a B-candidate y needs a C-candidate z with  S3(y,z)^2 = rho3_y * rho3_z  (Cauchy-Schwarz with
        equality) in both spaces for one pair-rule state.
   Both are evaluated in doubles from exact integers with tolerances far above the rounding error (and the path is not used when rho_x
   is tiny), so nothing that can be completed is dropped; survivors then go through the exact tests of cand() as usual.
   probe = 1: only say whether the fast path applies. Returns 1 when it handled the node. */
static int fast3(int d, int probe) {
    /* per space: newp = x is a new pivot there; eqm = and exactly one dimension is left after it (Cauchy-Schwarz with equality).
       In a space where x is a new pivot but more dimensions are left only the inequality is used; where x is no new pivot the
       parent quantities are used unchanged (inequality). At least one space must be in the equality mode. */
    int p = d - 1, xo = ord[p], xt = typ[p], n0[2], newp[2], eqm[2]; double rx[2] = {1, 1}, cx[2][RS];
    for (int X = 0; X < 2; X++) { Sp *q = &sp[d][X], *q0 = &sp[p][X]; n0[X] = q0->np; newp[X] = q->np == q0->np + 1; eqm[X] = newp[X] && res[X] - q->np == 1;
        if (newp[X]) { rx[X] = (double)q->det / (double)q0->det; if (!(rx[X] > 1e-9 * dabs((double)dg[X][0]))) return 0;
            for (int l = 0; l < n0[X]; l++) cx[X][l] = (double)q->G[l][n0[X]]; } }
    if ((!eqm[0] && !eqm[1]) || ((flags & 1024) && !(eqm[0] && eqm[1]))) return 0;
    if (probe) return 1;
    f3nodes++; double ix[2] = {newp[0] ? 1.0 / rx[0] : 0.0, newp[1] ? 1.0 / rx[1] : 0.0}; v4d d3q[2], zxq[2][RS];
    for (int X = 0; X < 2; X++) if (eqm[X]) { Sp *q = &sp[d][X]; v4d cj[RS]; for (int i = 0; i < NQ; i++) { d3q[X][i] = mq(q->det, QP[i]); for (int j = 0; j < n0[X]; j++) cj[j][i] = mq(q->G[j][n0[X]], QP[i]); }
        for (int l = 0; l < n0[X]; l++) { v4d acc = {0, 0, 0, 0}; for (int j = 0; j < n0[X]; j++) acc += sq_adj[p][X][l][j] * cj[j]; zxq[X][l] = vmod(acc); } }
    for (int k = 0; k < 2; k++) { int c = qorb[p][k]; u64 *r = getrow(xo, xt, c); unsigned char *rb = (unsigned char *)(r + nw[c]); Fn[d][k] = 0;
        for (int i = 0; i < qn[p][k]; i++) { Cd *a = &qlist[p][k][i]; unsigned mask = rb[a->t]; if (!mask) continue;
            double St[2][4], eS[2][4], r3[2][4], er[2][4]; ll bix[2];
            for (int X = 0; X < 2 && mask; X++) {
                if (!newp[X]) { for (int s = 0; s < 4; s++) { St[X][s] = 0; eS[X][s] = 0; r3[X][s] = a->rho[X]; er[X][s] = 1e-12 * a->rho[X] + 1e-30; } continue; }
                ll bi = t00[X] + selfc[X][xo][xt] + selfc[X][c][a->t]; ll *up = ucache[X][xo] + (size_t)xt * nk; u64 mm = tm[c][a->t]; while (mm) { int y = __builtin_ctzll(mm); mm &= mm - 1; bi += up[y]; } bix[X] = bi;
                double proj = 0, aproj = 0; for (int l = 0; l < n0[X]; l++) { double pr = cx[X][l] * a->y[X][l]; proj += pr; aproj += dabs(pr); }
                for (int s = 0; s < 4; s++) if (mask >> s & 1) { double v = (double)(off[X][s] - bi) - proj, e = 1e-12 * (dabs((double)off[X][s]) + dabs((double)bi) + aproj) + 1e-30, q = v * v * ix[X];
                    double rr = a->rho[X] - q, ee = 1e-12 * a->rho[X] + (2 * dabs(v) * e + e * e) * ix[X] + 1e-9 * (a->rho[X] + q) + 1e-30;
                    if (rr < -ee) mask &= ~(1u << s); else { St[X][s] = v; eS[X][s] = e; r3[X][s] = rr > 0 ? rr : 0; er[X][s] = ee; } } }
            if (!mask) continue;
            v4d bsq[2], dnq[2];                               /* per candidate: I2 = bsq + K_s (mod q), M = dnq - I2^2 */
            if (!(flags & 256)) for (int X = 0; X < 2; X++) if (eqm[X]) { v4d b = {(double)-bix[X], (double)-bix[X], (double)-bix[X], (double)-bix[X]}, acc = sq_d2[p][X] * vmod(b);
                for (int l = 0; l < n0[X]; l++) acc -= zxq[X][l] * __builtin_convertvector(*(v4fu *)a->cq[X][l], v4d);
                bsq[X] = vmod(acc); dnq[X] = vmod(d3q[X] * __builtin_convertvector(*(v4fu *)a->nq[X], v4d)); }
            for (int s = 0; s < 4; s++) if (mask >> s & 1) {
                if (Fn[d][k] == Fcap[d][k]) { Fcap[d][k] = Fcap[d][k] ? 2 * Fcap[d][k] : 64; Fl[d][k] = realloc(Fl[d][k], Fcap[d][k] * sizeof(Fe)); }
                Fe *f = &Fl[d][k][Fn[d][k]++]; f->a = a; f->s = s; for (int X = 0; X < 2; X++) { f->St[X] = St[X][s]; f->eS[X] = eS[X][s]; f->r3[X] = r3[X][s]; f->er[X] = er[X][s]; }
                unsigned sig = 0, wild = 0;
                if (!(flags & 256)) for (int X = 0; X < 2; X++) if (eqm[X]) { v4d I2 = bsq[X] + sq_K[p][X][s], M = vmod(dnq[X] - I2 * I2);
                    for (int i = 0; i < NQ; i++) { unsigned ch = QRT[i][(int)M[i]]; wild |= !ch; sig |= (ch >> 1) << (X * NQ + i); } }
                f->sig = (unsigned char)sig; f->wild = (unsigned char)wild; } }
        if (Fn[d][k] == 0) { f3kill0++; return 1; } }
    int ob = qorb[p][0], oc = qorb[p][1], st2[MO];
    if (flags & 32) {                                   /* check mode: keep only C-candidates that pass every test of cand() */
        int m = 0; for (int e = 0; e < d; e++) rpb[d][e] = (unsigned char *)(getrow(ord[e], typ[e], oc) + nw[oc]);
        for (int j = 0; j < Fn[d][1]; j++) { Fe *z = &Fl[d][1][j]; if (!prep(d, oc, z->a->t)) continue;
            for (int e = 0; e < p; e++) st2[e] = z->a->st[e]; st2[p] = z->s; vn = 0; col_list = &vtmp; col_n = &vn; col_cap = &vcap; cand(d, oc, z->a->t, st2, 1);
            if (vn) Fl[d][1][m++] = *z; }
        Fn[d][1] = m; if (!m) { f3kill0++; return 1; } }
    for (int e = 0; e < d; e++) rpb[d][e] = (unsigned char *)(getrow(ord[e], typ[e], ob) + nw[ob]);
    pmode[d] = 0;
    /* join. For a pair (y, z) and a state s allowed by the pair rule, with S3 = off[s] - (b + proj) - St_y St_z / rho_x computed with absolute
       error <= e and rhs = rho3_y rho3_z with absolute error <= er2, a completion needs |S3^2 - rhs| <= 2 |S3| e + e^2 + er2. Here e and er2 are
       replaced by upper bounds (maxima over the C list), so the test only gets weaker; the four states are the four lanes of a vector. */
    int q1 = qn[p][1], n1 = Fn[d][1], fa = eqm[0] ? 0 : 1, ga = 1 - fa; double irx[2] = {ix[0], ix[1]}, eSm[2] = {0, 0}, Stm[2] = {0, 0}, erm[2] = {0, 0}, r3m[2] = {0, 0}, offm[2]; v4d OFFv[2];
    if (n1 > jcap[d]) { jcap[d] = 2 * n1; jz[d] = realloc(jz[d], jcap[d] * sizeof(Jz)); }
    Jz *J = jz[d];
    int bst[258], nn = 0, nosig = (flags & 768) != 0; memset(bst, 0, sizeof bst);
    for (int j = 0; j < n1; j++) { Fe *z = &Fl[d][1][j]; if (!z->wild) { bst[z->sig + 2]++; nn++; } }
    for (int b = 2; b < 258; b++) bst[b] += bst[b - 1];                 /* bucket b occupies [bst[b + 1] - count, ...): filled through bst[b + 1] as a cursor below */
    int wpos = nn; sgwild += n1 - nn;
    for (int j0 = 0; j0 < n1; j0++) { Fe *z = &Fl[d][1][j0]; int j = z->wild ? wpos++ : bst[z->sig + 1]++; J[j].zi = (long)(z->a - qlist[p][1]); J[j].St0 = z->St[fa]; J[j].r30 = z->r3[fa]; J[j].St1 = z->St[ga]; J[j].r31 = z->r3[ga]; J[j].sg = z->wild ? 256 : z->sig;
        for (int X = 0; X < 2; X++) { if (dabs(z->St[X]) > Stm[X]) Stm[X] = dabs(z->St[X]); if (z->eS[X] > eSm[X]) eSm[X] = z->eS[X]; if (z->er[X] > erm[X]) erm[X] = z->er[X]; if (z->r3[X] > r3m[X]) r3m[X] = z->r3[X]; } }
    for (int X = 0; X < 2; X++) { offm[X] = 0; for (int s = 0; s < 4; s++) { OFFv[X][s] = (double)off[X][s]; if (dabs((double)off[X][s]) > offm[X]) offm[X] = dabs((double)off[X][s]); } }
    const v4di ABSM = {0x7fffffffffffffffll, 0x7fffffffffffffffll, 0x7fffffffffffffffll, 0x7fffffffffffffffll}; const v4d OFF0 = OFFv[fa], OFF1 = OFFv[ga]; const v4di LE1 = eqm[ga] ? (v4di){0, 0, 0, 0} : (v4di){-1, -1, -1, -1};   /* second space: inequality only unless it is tight too */
    for (int i = 0; i < Fn[d][0]; i++) { Fe *y = &Fl[d][0][i]; int ty = y->a->t, alive = 0; size_t yi = (size_t)(y->a - qlist[p][0]), rowi = yi * q1; unsigned char *mrow = ptm[p] + rowi; double *rw0 = ptv[p] + rowi, *rw1 = ptw[p] + rowi, *row0 = fa ? rw1 : rw0, *row1 = fa ? rw0 : rw1;
        if (mrow[0] == 255) {                               /* first use of this parent candidate: its row of b + proj towards every parent C candidate */
            unsigned char *rb = (unsigned char *)(getrow(ob, ty, oc) + nw[oc]); double em[2] = {0, 0};
            for (int j = 0; j < q1; j++) { Cd *zc = &qlist[p][1][j]; int tz = zc->t; unsigned mask = rb[tz]; double val[2] = {__builtin_nan(""), __builtin_nan("")};
                if (mask) for (int X = 0; X < 2; X++) {
                    ll bi = t00[X] + selfc[X][ob][ty] + selfc[X][oc][tz]; ll *up = ucache[X][ob] + (size_t)ty * nk; u64 mm = tm[oc][tz]; while (mm) { int yy = __builtin_ctzll(mm); mm &= mm - 1; bi += up[yy]; }
                    double proj = 0, aproj = 0; for (int l = 0; l < n0[X]; l++) { double pr = y->a->c[X][l] * zc->y[X][l]; proj += pr; aproj += dabs(pr); }
                    val[X] = (double)bi + proj; double er = 1e-12 * (dabs((double)bi) + aproj) + 1e-30; if (er > em[X]) em[X] = er; }
                rw0[j] = val[0]; rw1[j] = val[1]; mrow[j] = (unsigned char)mask; }
            pte[p][2 * yi] = em[0]; pte[p][2 * yi + 1] = em[1]; }
        double cy[2], eb[2], cst[2];
        for (int X = 0; X < 2; X++) { double aS = dabs(y->St[X]) * irx[X], eY = y->eS[X] * irx[X]; cy[X] = y->St[X] * irx[X];
            eb[X] = pte[p][2 * yi + X] + aS * eSm[X] + Stm[X] * eY + eY * eSm[X] + 1e-9 * aS * Stm[X] + 1e-12 * offm[X];
            cst[X] = eb[X] * eb[X] + y->r3[X] * erm[X] + r3m[X] * y->er[X] + y->er[X] * erm[X]; }
        const double cy0 = cy[fa], r3y0 = y->r3[fa], eb0 = 2 * eb[fa], cst0 = cst[fa], cy1 = cy[ga], r3y1 = y->r3[ga], eb1 = 2 * eb[ga], cst1 = cst[ga];
        for (int rg = 0; rg < 2 && !alive; rg++) { int ja, jb;             /* after the cursor pass bst[b] is the start of bucket b, bst[b + 1] its end */
            if (y->wild || nosig) { if (rg) break; ja = 0; jb = n1; } else if (rg == 0) { ja = bst[y->sig]; jb = bst[y->sig + 1]; } else { ja = nn; jb = n1; }
            sgpairs += jb - ja;
        for (int j = ja; j < jb; j++) { Jz *z = &J[j];
            double base = row0[z->zi] + cy0 * z->St0, rhs = r3y0 * z->r30;        /* NaN (pair rule allows no state) fails every comparison */
            v4d S3 = OFF0 - base, lhs = S3 * S3, df = lhs - rhs, tol = (v4d)((v4di)S3 & ABSM) * eb0 + cst0 + 1e-9 * (lhs + rhs);
            unsigned mask = MM4((df <= tol) & (-df <= tol)); if (!mask) continue;
            mask &= mrow[z->zi]; if (!mask) continue;
            base = row1[z->zi] + cy1 * z->St1; rhs = r3y1 * z->r31;
            S3 = OFF1 - base; lhs = S3 * S3; df = lhs - rhs; tol = (v4d)((v4di)S3 & ABSM) * eb1 + cst1 + 1e-9 * (lhs + rhs);
            mask &= MM4((df <= tol) & ((-df <= tol) | LE1));
            if (mask) { if ((flags & 512) && !y->wild && z->sg != 256 && z->sg != y->sig) { sgviol++; continue; } alive = 1; break; } } }
        if (!alive) { f3kill1++; continue; }
        f3pass++;
        if (vialazy[d]) { vialazy[d] = 0; placed[xo] = 0; int ok = fwd(p, xo, xt); placed[xo] = 1; if (!ok) return 1; }
        if (!prep(d, ob, ty)) continue;
        for (int e = 0; e < p; e++) st2[e] = y->a->st[e]; st2[p] = y->s; cand(d, ob, ty, st2, 0); if (incomplete) return 1; }
    return 1;
}
static void dfs(int d) {
    if (d == no) { leaves++; printf("SOLUTION");
        for (int e = 0; e < no; e++) { printf(" | %d %d", ord[e], typ[e]); for (int f = 0; f < e; f++) printf(" %d", stt[e][f]); } printf("\n"); fflush(stdout); return; }
    if (incomplete) return;
    if ((++tick & 0x3fff) == 0 && (double)(clock() - tstart) / CLOCKS_PER_SEC > tmax) { incomplete = 1; return; }
    qfast[d] = 0; int forced = 0;
    if (d > 0 && d < QD && qfast[d - 1] && fast3(d, 1)) { if (flags & 16) forced = 1; else if (fast3(d, 0)) return; }
    if (vialazy[d]) { vialazy[d] = 0; placed[ord[d - 1]] = 0; int ok = fwd(d - 1, ord[d - 1], typ[d - 1]); placed[ord[d - 1]] = 1; if (!ok) return; }
    int o = -1, best = 1 << 30, o2 = -1, best2 = 1 << 30, o3 = -1, best3 = 1 << 30;
    for (int c = 0; c < no; c++) { if (placed[c]) continue; if (d < nb && c >= nb) continue;
        if (flags & 1) { o = c; break; }
        int cnt = 0; for (int w = 0; w < nw[c]; w++) cnt += PC(via[d][c][w]);
        if (cnt < best) { best3 = best2; o3 = o2; best2 = best; o2 = o; best = cnt; o = c; } else if (cnt < best2) { best3 = best2; o3 = o2; best2 = cnt; o2 = c; } else if (cnt < best3) { best3 = cnt; o3 = c; } }
    if (forced) { o = qorb[d - 1][0]; o2 = qorb[d - 1][1]; }
    pmode[d] = 0;
    int lf0 = res[0] - sp[d][0].np, lf1 = res[1] - sp[d][1].np;
    if (!(flags & 5) && d + 1 < QD && o3 >= 0 && lf0 >= 2 && lf1 >= 2 && (lf0 == 2 || lf1 == 2) && (!(flags & 1024) || lf0 + lf1 == 4)) {     /* lists for the join one level down */
        col_sig = 1;
        for (int k = 0; k < 2; k++) { int c = k ? o3 : o2; qn[d][k] = 0; col_list = &qlist[d][k]; col_n = &qn[d][k]; col_cap = &qcap[d][k];
            for (int e = 0; e < d; e++) rpb[d][e] = (unsigned char *)(getrow(ord[e], typ[e], c) + nw[c]);
            for (int w = 0; w < nw[c]; w++) { u64 x = via[d][c][w]; while (x) { int t = w * 64 + __builtin_ctzll(x); x &= x - 1; try_type(d, c, t, 1); } }
            if (qn[d][k] == 0) { col_sig = 0; pkill[d]++; return; } }        /* an unplaced orbit without any admissible candidate */
        col_sig = 0;
        for (int X = 0; X < 2; X++) { Sp *q = &sp[d][X];
            for (int i = 0; i < NQ; i++) { sq_d2[d][X][i] = mq(q->det, QP[i]); for (int l = 0; l < q->np; l++) for (int j = 0; j < q->np; j++) sq_adj[d][X][l][j][i] = mq(q->adj[l][j], QP[i]); }
            for (int s = 0; s < 4; s++) sq_K[d][X][s] = vmod(sq_d2[d][X] * OFQ[X][s]); }
        { int need = qn[d][0] * qn[d][1]; if (need > ptcap[d]) { ptcap[d] = 2 * need; ptm[d] = realloc(ptm[d], ptcap[d]); ptv[d] = realloc(ptv[d], (size_t)ptcap[d] * 8); ptw[d] = realloc(ptw[d], (size_t)ptcap[d] * 8); }
          if (qn[d][0] > pecap[d]) { pecap[d] = 2 * qn[d][0]; pte[d] = realloc(pte[d], (size_t)pecap[d] * 16); } memset(ptm[d], 255, need); }
        qorb[d][0] = o2; qorb[d][1] = o3; qfast[d] = 1; }
    if (!(flags & 5) && o2 >= 0 && !qfast[d] && (res[0] - sp[d][0].np <= pthr || res[1] - sp[d][1].np <= pthr || (flags & 128))) {   /* partner list: Cauchy-Schwarz, with equality in a space with at most one dimension left */
        pn[d] = 0; col_list = &plist[d]; col_n = &pn[d]; col_cap = &pcap[d]; for (int e = 0; e < d; e++) rpb[d][e] = (unsigned char *)(getrow(ord[e], typ[e], o2) + nw[o2]);
        for (int w = 0; w < nw[o2]; w++) { u64 x = via[d][o2][w]; while (x) { int t = w * 64 + __builtin_ctzll(x); x &= x - 1; try_type(d, o2, t, 1); } }
        if (pn[d] == 0) { pkill[d]++; return; }           /* the partner orbit has no admissible candidate at all */
        pmode[d] = 1; porb[d] = o2; }
    int idx = 0; for (int e = 0; e < d; e++) rpb[d][e] = (unsigned char *)(getrow(ord[e], typ[e], o) + nw[o]);
    if (smode && d == 0) { int pick = (int)(rnd64() % (u64)best), i = 0;
        for (int w = 0; w < nw[o]; w++) { u64 x = via[d][o][w]; while (x) { int t = w * 64 + __builtin_ctzll(x); x &= x - 1; if (i++ == pick) try_type(d, o, t, 0); } }
        return; }
    if (smode && d == 1) { s_choice = -1; s_count = 0;                 /* pass 1 counts the accepted children, pass 2 descends into one */
        for (int w = 0; w < nw[o]; w++) { u64 x = via[d][o][w]; while (x) { int t = w * 64 + __builtin_ctzll(x); x &= x - 1; try_type(d, o, t, 0); } }
        int n2 = s_count; s_count = 0; if (!n2) return; s_choice = (int)(rnd64() % (u64)n2);
        for (int w = 0; w < nw[o] && s_count <= s_choice; w++) { u64 x = via[d][o][w]; while (x && s_count <= s_choice) { int t = w * 64 + __builtin_ctzll(x); x &= x - 1; try_type(d, o, t, 0); } }
        s_count = n2; return; }
    for (int w = 0; w < nw[o]; w++) { u64 x = via[d][o][w]; while (x) { int t = w * 64 + __builtin_ctzll(x); x &= x - 1;
        if (d == 0 && (idx++ % nwk) != wk) continue;
        try_type(d, o, t, 0); if (incomplete) return; } }
}
#define RD(x) if (fscanf(f, "%lld", &tmp) != 1) { fprintf(stderr, "bad file\n"); return 2; } x = tmp;
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); if (!f) { fprintf(stderr, "no file\n"); return 2; } ll tmp;
    if (argc > 2) tmax = atof(argv[2]); if (argc > 3) maxdepth = atoi(argv[3]); if (argc > 4) flags = atoi(argv[4]);
    if (argc > 6) { wk = atoi(argv[5]); nwk = atoi(argv[6]); } if (getenv("CINVPTHR")) pthr = atoi(getenv("CINVPTHR"));
    RD(nk) RD(no) RD(nb) RD(lam) RD(mu) RD(kdeg) RD(res[0]) RD(res[1])
    if (nk > MK || no > MO) { fprintf(stderr, "limits\n"); return 2; }
    for (int x = 0; x < nk; x++) { RD(sg[x]) }
    for (int x = 0; x < nk; x++) { NK0[x] = 0; for (int y = 0; y < nk; y++) { int a; RD(a) if (a) NK0[x] |= 1ull << y; } }
    for (int X = 0; X < 4; X++) { RD(dg[X][0]) RD(dg[X][1]) for (int s = 0; s < 4; s++) { RD(off[X][s]) } RD(t00[X])
        for (int x = 0; x < nk; x++) { RD(t0[X][x]) } for (int x = 0; x < nk; x++) for (int y = 0; y < nk; y++) { RD(T[X][x][y]) } }
    for (int o = 0; o < no; o++) { RD(lp[o]) RD(nt[o]) if (nt[o] > MT) { fprintf(stderr, "too many types\n"); return 2; }
        nw[o] = (nt[o] + 63) / 64; tm[o] = malloc(8 * nt[o] + 8); stm[o] = malloc(8 * nt[o] + 8); rows[o] = calloc(nt[o] + 1, sizeof(u64 **));
        for (int X = 0; X < 4; X++) { selfc[X][o] = malloc(8 * nt[o] + 8); D[X][o] = malloc(8 * nt[o] + 8); }
        for (int t = 0; t < nt[o]; t++) { u64 m = 0; int cntb; RD(cntb) for (int i = 0; i < cntb; i++) { int x; RD(x) m |= 1ull << x; }
            tm[o][t] = m; stm[o][t] = smask(m);
            for (int X = 0; X < 4; X++) { ll s1 = 0, s2 = 0; u64 a = m; while (a) { int x = __builtin_ctzll(a); a &= a - 1; s1 += t0[X][x];
                    u64 b = m; while (b) { int y = __builtin_ctzll(b); b &= b - 1; s2 += T[X][x][y]; } }
                selfc[X][o][t] = s1; D[X][o][t] = dg[X][lp[o]] - (t00[X] + 2 * s1 + s2); } }
        for (int X = 0; X < 2; X++) { ucache[X][o] = malloc((size_t)(nt[o] + 1) * nk * 8);
            for (int t = 0; t < nt[o]; t++) for (int y = 0; y < nk; y++) { ll sm2 = 0; u64 a = tm[o][t]; while (a) { int x = __builtin_ctzll(a); a &= a - 1; sm2 += T[X][x][y]; } ucache[X][o][(size_t)t * nk + y] = sm2; } } }
    fclose(f);
    for (int x = 0; x < nk; x++) { VK[0][x] = NK0[x]; VU[0][x] = 0; for (int y = 0; y < nk; y++) K2[x][y] = PC(NK0[x] & NK0[y]); }
    for (int e = 0; e < CD; e++) for (int o = 0; o < no; o++) { bcv[e][o] = malloc(16 * (nt[o] + 1)); bcs[e][o] = calloc(nt[o] + 1, 4); stamp[e] = 1; }
    for (int X = 0; X < 2; X++) { sp[0][X].np = 0; sp[0][X].det = 1; }
    for (int i = 0; i < NQ; i++) { int q = QP[i]; for (int f = 2; f * f <= q; f++) if (q % f == 0) { fprintf(stderr, "not prime\n"); return 2; }
        memset(QRT[i], 2, sizeof QRT[i]); for (int a = 1; a < q; a++) QRT[i][a * a % q] = 1; QRT[i][0] = 0; QV[i] = q; QI[i] = 1.0 / q;
        for (int X = 0; X < 2; X++) for (int s = 0; s < 4; s++) OFQ[X][s][i] = mq(off[X][s], q); }
    for (int o = 0; o < no; o++) { for (int w = 0; w < nw[o]; w++) via[0][o][w] = 0;
        for (int t = 0; t < nt[o]; t++) { int ok = 1; for (int X = 0; X < 4; X++) if (D[X][o][t] < 0) ok = 0;
            for (int X = 0; X < 2; X++) if (res[X] == 0 && D[X][o][t] != 0) ok = 0;
            u64 m = tm[o][t], sm = stm[o][t];
            if (PC(m) + lp[o] > kdeg || PC(m & sm) > (lp[o] ? lam : mu)) ok = 0;
            for (int x = 0; x < nk && ok; x++) { int a = m >> x & 1; if (PC(NK0[x] & m) + (lp[o] && (m >> sg[x] & 1)) > (a ? lam : mu)) ok = 0;
                if (a && PC(NK0[x]) + 1 + (int)(m >> sg[x] & 1) > kdeg) ok = 0;
                if (a) for (int y = 0; y < x && ok; y++) if (m >> y & 1) { int cnt = K2[x][y] + 1 + ((m >> sg[x] & 1) && (m >> sg[y] & 1)); if (cnt > ((NK0[x] >> y & 1) ? lam : mu)) ok = 0; } }
            if (ok) via[0][o][t >> 6] |= 1ull << (t & 63); } }
    int root = 1 << 30; for (int c = 0; c < (nb ? nb : no); c++) { int cnt = 0; for (int w = 0; w < nw[c]; w++) cnt += PC(via[0][c][w]); if (cnt < root) root = cnt; }
    tstart = clock(); nodes[0] = 1;
    if (getenv("CINVSAMPLE")) { int n = 0; unsigned long long seed = 1; double tbud = 1e18; sscanf(getenv("CINVSAMPLE"), "%d,%llu,%lf", &n, &seed, &tbud); s_rng ^= seed * 0x9E3779B97F4A7C15ull; for (int i = 0; i < 20; i++) rnd64();
        double sum = 0, sum2 = 0, sn3 = 0, sn2 = 0; smode = 1; int i;
        for (i = 0; i < n && !leaves; i++) { s_count = 0; s_sub = 0; s_n3 = 0; dfs(0); double v = (double)s_count * s_sub; sum += v; sum2 += v * v; sn3 += (double)s_count * (double)s_n3; sn2 += s_count;
            if ((double)(clock() - tstart) / CLOCKS_PER_SEC > tbud || incomplete) { i++; break; } }
        double mean = sum / i, var = i > 1 ? (sum2 / i - mean * mean) / (i - 1) : 0;
        printf("SAMPLE root=%d n=%d leaves=%llu est_seconds=%.1f se=%.1f est_level2=%.3g est_level3=%.3g\n", root, i, leaves, root * mean, root * __builtin_sqrt(var > 0 ? var : 0), root * sn2 / i, root * sn3 / i); return 0; }
    dfs(0);
    printf("RESULT ver=3 root=%d leaves=%llu complete=%d deepest=%d seconds=%.1f rows=%llu levels:", root, leaves, !incomplete, deepest, (double)(clock() - tstart) / CLOCKS_PER_SEC, nrows);
    for (int d = 1; d <= deepest; d++) printf(" %llu", nodes[d]); printf(" fk:"); for (int d = 1; d <= deepest; d++) printf(" %llu", fkill[d]); printf(" pk:"); for (int d = 1; d <= deepest + 1; d++) printf(" %llu", pkill[d]); printf(" f3: nodes %llu dead-list %llu no-partner %llu passed %llu sig: pairs %llu wild %llu viol %llu\n", f3nodes, f3kill0, f3kill1, f3pass, sgpairs, sgwild, sgviol);
    if (getenv("CINVPROF")) for (int d = 0; d <= deepest; d++) printf("PROF depth %d: types tried %llu, candidates %llu, pass exact-sign %llu, pass non-pivot %llu, accepted %llu\n", d, cT[d], cC[d], cE[d], cN[d], nodes[d + 1]);
    return 0;
}
