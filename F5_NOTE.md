# No vertex of a srg(99,14,1,2) has five lines that pairwise span 3×3 grids

**Version of 2026-12-25. Not refereed. Not reviewed by anyone else.**
**Not a new result: Section 7 shows it follows from earlier work of Davis, and from a stronger claim of Zhang.
This is an independent confirmation.**
Prepared with AI assistance (Claude). Every statement carries a label:
[paper] = argued by hand here, [computed] = output of a program, [checked] = accepted by the proof checker drat-trim,
[lit] = stated in a cited source and not verified by us.

This note does **not** decide Conway's 99-graph problem. It restricts the local structure of a hypothetical graph.

## 1. Statement

Let Γ be a strongly regular graph with parameters (99,14,1,2): 99 vertices, degree 14, adjacent vertices have exactly
one common neighbour, non-adjacent vertices have exactly two. Whether Γ exists is open.

Every edge lies in exactly one triangle. We call a triangle a *line*. Each vertex p lies on 7 lines.
Two lines through p *span a grid* if the 9 vertices they determine (p, the 4 other points of the two lines, and the 4
further common neighbours of one point on each line) induce a 3×3 rook graph K3□K3.
The *axis graph* D_p has the 7 lines through p as vertices; two lines are adjacent when they span a grid.

**Claim (F_5).** For every vertex p of Γ, no five lines through p pairwise span grids. Equivalently, D_p contains no K5.

Status of the claim: **[computed + paper], with the SAT part [checked]**. It is not a machine-checked theorem. Section 6
lists exactly what is checked and what is not.

Consequence: no vertex has six or seven such lines (F_6, F_7), because five of them would already be excluded.

## 2. Coordinates at a vertex [paper]

Fix p and call it 0. Label its neighbours 1..14 so that the lines through 0 are {0, 2t+1, 2t+2}, t = 0..6.
We say label a is on line t when a ∈ {2t+1, 2t+2}.

A non-neighbour u of 0 has exactly two common neighbours a, b with 0. They are non-adjacent: if a ~ b, then a and b
would have the two common neighbours 0 and u, against λ = 1. So a and b are on different lines. Conversely, two labels
a, b on different lines are non-adjacent and have exactly two common neighbours: 0 and one further vertex.
This gives a bijection between the 84 non-neighbours of 0 and the 84 pairs {a, b} of labels on different lines
(14·12/2 = 84 = 99 − 15). We call them *pair-vertices*. The pair-vertex {a, b} is adjacent to the labels a and b and to
no other label.

Lines s and t span a grid exactly when the four pair-vertices {a, b}, a on line s, b on line t, form an induced 4-cycle
in which two of them are adjacent when they share one label. We call these four pair-vertices quad(s, t).

So the hypothesis "lines 0..4 pairwise span grids" fixes the adjacencies inside the ten quads quad(s, t), 0 ≤ s < t ≤ 4.
Everything else among the pair-vertices is unknown.

## 3. Two lemmas [paper]

**Lemma a (any srg(v,k,1,2)).** A vertex outside an induced 3×3 grid G has at most one neighbour in G.
*Proof.* Let w ∉ G have two neighbours x, y ∈ G. If x ~ y, their common neighbour inside G and w are two common
neighbours, against λ = 1. If x ≁ y, they have two common neighbours inside G, and w is a third, against μ = 2. ∎

**Lemma l (only for k = 14, v = 99).** A vertex outside an induced 3×3 grid G has exactly one neighbour in G.
*Proof.* Each vertex of G has 14 − 4 = 10 neighbours outside G, so 90 edges leave G. There are 99 − 9 = 90 vertices
outside G, and each receives at most one of these edges by Lemma a. ∎

The same statement and the same counting argument appear in Davis [lit, D].

**Frame lemma.** Let lines s, t span a grid, and let u ∈ quad(s, t). Let w be a pair-vertex on lines s and r, r ≠ t.
Then u ≁ w. *Proof.* w lies outside the grid of s, t and is adjacent to its own label on line s, which is in the grid.
By Lemma a it has no second neighbour there. ∎

## 4. Case split [paper]

Assume lines 0..4 pairwise span grids. Take the pair-vertex X = {1, 3} (lines 0 and 1).
X lies outside the grid of lines 2, 3 and outside the grid of lines 2, 4. By Lemma l, X has exactly one neighbour in
each. That neighbour is not 0 and not a label (X is adjacent only to the labels 1 and 3). So:

- X is adjacent to exactly one of {5,7}, {5,8}, {6,7}, {6,8}, and
- X is adjacent to exactly one of {5,9}, {5,10}, {6,9}, {6,10}.

This gives 4 × 4 = 16 cases. In each case two unit clauses are added. No symmetry (relabelling) argument is used.
In encoding A, where Lemma l is a clause family, the program mode `cover` confirms that the 16 cases are exhaustive
[computed]. In encoding B exhaustiveness rests on Lemma l alone.

## 5. Computation

**Formula.** Boolean variables: the adjacencies between pair-vertices not fixed by the hypothesis. Constraints: every
vertex has degree 14; every adjacent pair has exactly 1 common neighbour, every non-adjacent pair exactly 2.
A satisfying assignment would be a srg(99,14,1,2) in which lines 0..4 of vertex 0 pairwise span grids, in the given case.

**Two encoders, written independently** (`grids/f7.py` = A, `grids/f7b.py` = B; environment `GL=5`).

| configuration | fixed besides the hypothesis | extra clause families | cardinality encoding |
|---|---|---|---|
| A al | frame lemma | Lemma a, Lemma l (pair-vertices against quads on two other lines) | sequential counter |
| B f − | frame lemma | none | truncated totalizer |
| B m − | nothing (hypothesis only) | none | truncated totalizer |

B m uses no lemma inside the formula. It depends on Lemma l only through the exhaustiveness of the 16 cases.

**Controls on a real graph** [computed]. The Berlekamp–van Lint–Seidel graph srg(243,22,1,2) has all 11 lines at every
vertex pairwise spanning grids. With k = 22 and the same code:
- the real graph, given completely, is accepted by A and B; with one adjacency flipped it is rejected;
- with the unit clauses of the case the labelled real graph lies in, it is accepted; with those of another case, rejected;
- with 60 % of the free adjacencies given and the right case, both encoders find a model; it equals the real graph.

So neither encoder excludes a graph that exists. A cold, unassisted search for the 243 graph did not finish; that is a
solver-strength limit, not a soundness test.

**Results at k = 14** [computed], box f2, 2026-12-25. Logs: `grids/logs_f5/box/`.

| configuration | solver | cases UNSAT | sum of times | slowest case |
|---|---|---|---|---|
| A al | CaDiCaL 1.5.3 | 16 / 16 | 14,476 s | 1,114 s |
| A al | CaDiCaL 1.9.5 | 16 / 16 | 16,786 s | 1,381 s |
| B f − | CaDiCaL 1.5.3 | 16 / 16 | 30,757 s | 2,188 s |
| B m − | CaDiCaL 1.5.3 | 16 / 16 | 41,099 s | 3,877 s |

No log contains a SAT verdict or a model.

**Certificates** [checked], box f3, 2026-12-25. Logs and SHA-256 of every formula and proof: `grids/logs_cert/`.
Each run wrote its formula (DIMACS) and a DRAT proof; drat-trim (github.com/marijnheule/drat-trim, commit 2e3b2dc,
sha256 of `drat-trim.c` = d834b649…c2ee) checked the proof against the formula.

| configuration | formula size (case 0) | `s VERIFIED` | slowest check |
|---|---|---|---|
| A al | 1,059,224 variables, 3,208,500 clauses | 16 / 16 | 1,119 s |
| B f − | 490,220 variables, 2,072,846 clauses | 16 / 16 | 698 s |
| B m − | 999,940 variables, 4,220,766 clauses | 16 / 16 | 1,722 s |

48 of 48 verified, none rejected, no timeout; all proofs are plain RUP (0 RAT lemmas).
Checker controls: a known-UNSAT instance verified; the same proof against a formula with four clauses removed was
rejected; a proof cut in half was rejected.
The formulas and proofs (13.3 GB) were not kept. They are regenerated by the commands in Section 8; the SHA-256 files
allow a comparison.

## 6. What is checked and what is not

Checked by drat-trim: each of the 48 formulas is unsatisfiable. drat-trim is not a formally verified checker.

Not machine-checked:
1. That each formula says what Section 5 describes (correctness of `f7.py`, `f7b.py`). Support: two independent
   encoders, three configurations, the controls on the real 243 graph.
2. Section 2 (the pair-vertex coordinates) and Lemma l with the 16-case split. These are short hand arguments.
3. For A al and B f −: Lemma a and the frame lemma. B m − does not use them.

So the claim holds if items 1 and 2 are right. Nobody other than the author of this draft has reviewed them.

## 7. Relation to other work

**The claim is not new.** It follows from results in Davis's repository and from a stronger claim in Zhang's
repository. Both predate this computation.
All 2026 items below are unrefereed preprints or repositories, several AI-assisted. We did not verify them.

- [D] Davis, github.com/1337isnot1337/conway-99, branch `research/root-grid-defect` (last update 18 Dec 2026;
  its per-vertex bound of 10 is already cited in [HG] on 13 Dec 2026), folder `research/grids-and-triangles/`:
  * `grid_intersections.md`: Lemma l; no line lies in exactly 5 grids; the "signless incidence" condition on the
    graph of non-grid pairs;
  * `central-grid-neighborhood.md`: "A rooted grid cannot have grids on all ten disjoint pairs" (exact integer
    computation, no symmetry assumption);
  * `ten-grid-bound.md`: every vertex lies on at most ten grids (hand argument plus an integer checker), with four
    surviving ten-grid patterns.
- [Z] Zhang, github.com/mxym/math, branch `research/conway99-grid-bound-12`, file
  `research/conway-99/unpublished-neighbor-sieve/grid-bound-12.md` (commit f3c75aa, 12 Dec 2026): "At every root the
  clean graph contains no K4", with no symmetry or rank assumption (exhaustive computation; statement read, code not
  read). This is the stronger statement F_4: no four lines at a vertex pairwise span grids. It implies the claim of
  this note directly. Our own attempt at F_4 gave no verdict (Section 9).
- [WP] Wu and Peng, Zenodo 10.5281/zenodo.24834120 (5 Dec 2026): no line lies in 6 grids (computation); hence every
  line lies in at most 4 grids; the axis type K5 ⊔ 2K1 is excluded by a linear relation.
- [K] Koval, Zenodo 10.5281/zenodo.23281435 (10 Oct 2026): a vertex with all 7 lines pairwise in grids
  ("grid-closed") has no such vertex at distance 2; cites Makhnev (1988) for "not every vertex is grid-closed".
- [HG] Healy-Gardner, Zenodo 10.5281/zenodo.25149753 (13 Dec 2026): survey of the December preprints; own results
  under the extra assumption that the 7-rank is 36.

How the claim follows from [D] [paper, here]. Let five lines S at p pairwise span grids, and let a, b be the other two.
- If a, b span a grid, that grid has grids on all ten pairs of the other five lines. Excluded by
  `central-grid-neighborhood.md`.
- If a, b do not span a grid: p lies on at most ten grids, and S already gives ten, so D_p = K5 ⊔ 2K1. This type fails
  the signless-incidence condition of [D] (equivalently the linear relation (4.1) of [WP]).

F_6 and F_7 follow as well (and also from "no line in 5 grids" [D] plus "no line in 6 grids" [WP]).

What this computation adds: an independent confirmation by a different method (two SAT encodings of the whole graph at
the root, DRAT proofs checked by drat-trim) of one consequence of [D]. It does not use the eigenvector or Gram
arguments of [D] and [WP]. Nothing found in the literature contradicts it.
The literature search was not exhaustive. See Section 9.

## 8. Reproduction

Python 3 with `python-sat`; `drat-trim` built from the commit above. From `grids/`:

```bash
python fcases.py f5 > f5cases.txt
```

For each of the 16 lines U of `f5cases.txt` (for example `1,3-5,7 1,3-5,9`):

```bash
CNF=cert/A_0 UNITS="1,3-5,7 1,3-5,9" GL=5 python f7.py 14 cadical153 al solve
```

```bash
CNF=cert/Bf_0 UNITS="1,3-5,7 1,3-5,9" GL=5 python f7b.py 14 cadical153 f - solve
```

```bash
CNF=cert/Bm_0 UNITS="1,3-5,7 1,3-5,9" GL=5 python f7b.py 14 cadical153 m - solve
```

```bash
drat-trim cert/A_0.cnf cert/A_0.drat
```

Exhaustiveness of the cases in encoding A:

```bash
GL=5 python f7.py 14 cadical153 al cover f5cases.txt
```

One case takes 5 to 65 minutes on one core and up to 1.4 GB of memory.

## 9. Open points

- Review of Sections 2–4 and of the two encoders by a second person.
- A machine-checked version of Lemma l and of the translation to clauses.
- F_4 (four lines pairwise in grids): no verdict by this method; claimed excluded in [Z]. 80 jobs of 2.7–3.4 hours each did not finish; the case split tried
  (bijections between opposite quads) does not make it tractable.
- Literature: Section 7 lists what was read. Archives inside Zhang's repository and most of its `progress` folder were not read.
