# A computer search finds no srg(99,14,1,2) with an involution fixing exactly one vertex

**Status: computation plus hand arguments. Not refereed. Not machine-checked. Not a new claim (Section 8).**
**This does not decide Conway's 99-graph problem.** The existence of a strongly regular graph with parameters
(99,14,1,2) is open. The case of a graph without non-trivial automorphisms is not touched here.

Labels used below: [paper] = proved by hand here, not machine-checked; [computed] = output of a program.

## 1. Statement

**Claim** [computed + paper]. No strongly regular graph with parameters (99,14,1,2) has an automorphism of order 2
that fixes exactly one vertex.

The claim rests on the hand arguments of Sections 2 to 4 and on one exhaustive computer search (Section 5), run with a
single C program. Section 7 lists what was and was not checked independently.

## 2. Coordinates

Let G be a srg(v,k,1,2) with k = 14, v = 99 (the arguments of this section hold for any k). Eigenvalues: k, r = 3,
s = -4 with multiplicities 1, 54, 44.

Fix a vertex 0. Its 14 neighbours carry labels 1..14. Since lambda = 1, they form 7 disjoint edges; we label so that
mate(2t+1) = 2t+2. A non-neighbour w of 0 has exactly two common neighbours i, j with 0 (mu = 2). They are not mates: two mates are
adjacent, so their only common neighbour is 0. Conversely two non-adjacent labels i, j have exactly two common
neighbours: 0 and one other vertex. So the 84 non-neighbours of 0
are exactly the "pair-vertices" {i,j}, i and j not mates, and {i,j} is adjacent to labels i and j only [paper].

## 3. The involution is forced

Let sigma be an automorphism of order 2 whose only fixed vertex is 0 [paper]:

- sigma permutes the labels without fixed point. If sigma(i) = j with i, j non-adjacent, then sigma swaps i and j,
  so it fixes their common-neighbour set {0, w} and, as 0 is fixed, it fixes w. Contradiction. So sigma(i) = mate(i).
- Hence sigma({i,j}) = {mate(i), mate(j)}.

Orbits: {0}, 7 label orbits, 42 orbits of size 2 on pair-vertices. A vertex x is adjacent to sigma(x) exactly for the
14 labels.

## 4. Four Gram matrices

Let A be the adjacency matrix. The projections on the eigenspaces satisfy

    (r - s) E_r = A - s I - ((k - s)/v) J,        (r - s) E_s = r I - A + ((k - r)/v) J.

sigma commutes with A. Its trace is 1 (one fixed vertex) and trace(A sigma) = 14 (vertices adjacent to their image).
Writing a, b for the traces of sigma on the eigenspaces of r and s: 1 + a + b = 1 and 14 + 3a - 4b = 14, so a = b = 0.
So the sigma-even and sigma-odd parts of the two eigenspaces have dimensions 27, 27 (for r) and 22, 22 (for s) [paper].

For an orbit O let p_O be the sum of its basis vectors and, for |O| = 2 with representative x,
m_O = e_x - e_sigma(x). The Gram matrices of the projections of the p_O and of the m_O on the two eigenspaces are
explicit in the adjacency data (`central.py`, top of file). Each of the four matrices is positive semidefinite, of rank
at most 27, 22, 27, 22 [paper].

With a set K of orbits whose adjacencies are known: the column of any other orbit lies in the column space of the
known block, and the Schur complement on the unknown orbits is positive semidefinite of rank at most the bound minus the
rank of the known block [paper].

Check on a real graph [computed]: for the srg(243,22,1,2) (which exists, and has such an involution) all four conditions
hold and the ranks equal the bounds.

## 5. The search

**Case split.** Call the 12 pair-vertices containing label a the *row* of a. Two matchings of the labels 3..14 are
defined by M: {c,d} with {1,c} ~ {1,d}, and Psi: {c,d} with {1,d} ~ {2,mate(c)}. Both are perfect matchings [paper;
`srgsat6.py`, top of file]. Up to the relabellings that fix labels 1, 2 and commute with sigma there are 3,580 pairs
(M, Psi) ("cubes"). A pair (M, Psi) fixes all adjacencies among 0, the 14 labels and the rows of 1 and 2: 39 vertices.
In 272 cubes these 39 vertices already contain two vertices with three common neighbours; those cubes have no completion.
3,308 cubes remain.

**Unknowns.** The other 60 vertices form 30 orbits. An orbit has a *type* (the known neighbours of its representative).
The program places orbits one at a time and keeps a partial placement only if it passes tests that every real completion
passes:

- pair rule: lambda / mu counts on known common neighbours; 2x2 Schur minors of all four Gram matrices non-negative;
- vertex rule: no pair of vertices in play exceeds lambda / mu; degrees at most k;
- exact rule in the two s-spaces: Schur complement positive semidefinite, of rank at most the residual bound, with exact
  integer arithmetic (128 / 192 bit);
- a partner test from the Cauchy-Schwarz inequality in the Schur complement (equality when one dimension is left),
  with a filter by quadratic characters modulo four primes that can only remove pairs that cannot give equality.

All tests are necessary conditions. A cube is closed when the tree is exhausted with no full placement
("complete=1 leaves=0"). The program is `cinv.c` (version 3) and `cinv_v5.c` (version 5, same tests, faster join);
the driver is `cinvpy.py`.

**Run** [computed]. 2026-12-23, six cloud machines (x86-64, 1,024 vCPUs). Each cube was split into slices by the type
of the first orbit. 17,422 of 17,422 planned slices finished: every one complete, every one with 0 leaves, no solution
line, no error line. 5,810 CPU hours. The audit script (`audit.py`) reports

    cubes: 3308 feasible + 272 known-bad = 3580; clean (all slices complete, leaves 0, roots add up): 3308; not clean: 0
    result lines: 18102 RESULT (engine versions {5: 17012, 3: 1090}), duplicates 680, SOLUTION 0, other 0; CPU h 5810

"Clean" means: one full split planned, every slice present and complete with 0 leaves, the same root count in all
slices of the cube, and the root nodes of the slices add up to that count. 666 slices ran more than once, on different
machines (680 extra lines); the repeated results agree in all 666.

## 6. Controls [computed]

- Planted solutions. Real Cayley graphs srg(81,.,.,.) with sigma = -1, a random known part and decoy types: the program
  must find the real graph, and must not find it when one rank bound is lowered by 1. Version 3: 591 pass, 0 fail,
  11 undecided (time limit). Version 5: 312 pass, 0 fail, 8 undecided.
- Real srg(243,22,1,2) fed through an independent exporter into the program: the real structure is found in 80 of 80
  cases.
- Version 5 against version 3: identical search counters on 120 random slices.
- Generic path against the fast path of the program: 48 + 32 slices, same verdicts.

## 7. Independent check, and what is NOT checked

A second implementation in Python (folder `indep/`), written from the statement of Section 4 without reading the C
source, was run on parts of the problem [computed]:

- the four-Gram conditions hold on srg(9,4,1,2) and on a srg(243,22,1,2); ranks equal the bounds;
- the list of 3,580 cubes is a complete set of representatives without duplicates (given an elementary hand claim on
  cycle types);
- for all 3,580 cubes: every orbit type admitted by the independent code is in the type list the C program starts from
  (104,942,290 types, 0 missing);
- on small sub-instances (up to 10 orbits; 367 cases on one machine and 1,121 on another, possibly overlapping) the C program never lost a placement that the
  independent exhaustive search found (0 cases); 32 further cases gave no comparison (time limit or a harness error).

**Not checked:**

1. No hand argument in Sections 2 to 5 is machine-checked.
2. There is no second implementation of the full search. No cube was replicated at its full depth of 30 orbits by
   independent code. A pruning fault that shows only beyond 10 orbits would escape the checks above.
3. There is no positive control at the exact size: no srg(99,14,1,2) is known. The controls use other parameter sets.
4. The production machines were x86-64; some of the comparison runs used an arm64 build.
5. The search leaves no certificate that a third party can check without re-running it. The result files record
   counters per slice only.

So the claim is evidence from one code base with controls, not a proof.

## 8. Relation to other work

The claim is **not new**. Djematene (Zenodo, record 10.5281/zenodo.23305122 and later versions, 2026; unrefereed)
states that a Conway 99-graph has no automorphism of order two, by a different method: a frame of 51 vectors in the odd
unimodular lattices of rank 24, with computer parts that were not public when we looked. We did not verify that work.
Our earlier attempt to replicate its public part left 103 of 156 lattices undecided, which is why the search above was
written. This note is therefore an independent computational confirmation of the one-fixed-vertex case by another
method, not a first proof.

Known restrictions on the automorphism group from the refereed literature (Behbahani and Lam 2011; Cesarz and Woldar
2025, among others) are not repeated here.

## 9. Reproduction

Everything is in the folder `involution/`.

    python3 audit.py                      # re-counts the 18,102 result lines; prints the lines quoted in Section 5
    cc -O3 -o cinv cinv_v5.c              # the search program (needs __int128; gcc or clang)
    python3 cinvpy.py ctl <graph> <seed>  # a planted-solution control
    python3 cinvpy.py cube <n> <dir>      # one cube, n in 0..3579 (minutes to hours of CPU each)

A full re-run costs about 5,800 CPU hours.
