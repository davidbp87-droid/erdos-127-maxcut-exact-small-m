# Erdős Problem #127 — finite partial: exact g(m) for m ≤ 62

**Bottom line: finite partial result only. Erdős Problem #127 is already
proved in substance (Alon), and this exact finite table is not a
complete solution and is not prize-eligible.**

## Claim

Let g(m) = min MaxCut(G) over all simple graphs G with m edges, where
MaxCut(G) is the largest number of edges in a bipartite subgraph
(equivalently the maximum cut). Then g(m) is exact for every m ≤ 62:

m = 1..62:
g = 1, 2, 2, 3, 4, 4, 5, 6, 6, 6, 7, 8, 8, 9, 9, 10, 11, 11, 12, 12,
12, 13, 14, 14, 15, 16, 16, 16, 17, 18, 18, 19, 20, 20, 20, 20, 21, 22,
22, 23, 24, 24, 25, 25, 25, 26, 27, 27, 28, 29, 29, 30, 30, 30, 30,
31, 32, 32, 33, 34, 34, 35.

Explicit graphs attaining g(m) are in `data.json`. In terms of the
problem's f(m) (maximal correction to the Edwards bound
m/2 + (√(8m+1) − 1)/8, integral convention), this says
g(m) − ⌈m/2 + (√(8m+1) − 1)/8⌉ is 0 or 1 for m ≤ 62, equal to 1
exactly at m ∈ {8, 17, 19, 26, 30, 32, 33, 34, 41, 43, 47, 49, 50, 51,
52, 53, 60, 62}.

## Problem and prior work (declared)

Erdős Problem #127 asks whether f(m) is unbounded along a subsequence,
where every graph with m edges has a bipartite subgraph with at least
m/2 + (√(8m+1) − 1)/8 + f(m) edges.

- Edwards proved the baseline bound; complete graphs show it is sharp
  at triangular edge counts m = C(n, 2).
- Alon proved the answer is yes (f(m) is unbounded); the problem is
  recorded PROVED (LEAN) in the sources checked 2026-12-26.
- Bollobás–Scott and related work determine the precise value for many
  m and give stronger bounds; the exact values here may overlap that
  literature and no priority over it is claimed.
- December 2026 Lean formalisations of the Edwards/Alon bounds were
  located (Palomar registry entry dated 2026-12-07; an openagentswarms
  Edwards formalisation). Declared; not relied upon.

## Novelty checks (dated, not a priority proof)

Searched 2026-12-26, before computing: OEIS by description and by the
value sequence (including b-files/Links of returned entries; no OEIS
sequence for exact g(m)/f(m) was located); Zenodo/DataCite (no specific
#127 finite-table record located; top hits were #128 and unrelated
problems); Erdős Problem a Day (no #127 submission located); December
2026 claims (the Lean formalisations above). Negative searches are
dated evidence only. The problem is solved in substance and heavily
worked; it is not untouched, and no novelty beyond the explicit
verified table is claimed.

## Method

Upper bounds g(m) ≤ U: explicit constructions from searched families
(cliques with pendant edges or a partial-degree vertex; cliques minus a
matching/star/path/cycle/complete-bipartite/clique/triangles removal
graph; a clique with an attached clique or triangles sharing a core
vertex, plus independent vertices joined to the core; complete
multipartite graphs; disjoint unions of cliques; circulants), with
MaxCut evaluated exactly by Gray-code enumeration (`mc_eval.c`).

Lower bounds: the Edwards bound gives g(m) ≥ ⌈m/2 + (√(8m+1) − 1)/8⌉.
Where the construction meets it, g(m) is exact. At the 18 values listed
above the construction is bound + 1, and g(m) ≥ bound + 1 is proved by
MILP infeasibility (HiGHS via scipy; solver-trusted): there is no graph
with m edges and MaxCut ≤ bound. The MILP uses edge variables on N
labelled vertices, every cut constrained to at most `bound` chosen
edges, degree ordering, and degrees 0 or ≥ 2. Two reductions justify
the finite model, applied inductively in increasing m:

- *Leaf exclusion.* If G has a leaf, MaxCut(G) = MaxCut(G − leaf) + 1
  ≥ g(m−1) + 1. At each of the 18 values, the already-proved g(m−1)
  is at least the Edwards bound for m, so a graph with MaxCut ≤ bound
  has no leaves.
- *Vertex bound.* A leafless graph with MaxCut ≤ T and m edges has at
  most N non-isolated vertices, where N is computed by DP over
  components: a component with n_i vertices and m_i edges has excess
  MaxCut − m_i/2 at least max(1/2, (n_i−1)/4, g(m_i) − m_i/2 for
  m_i < m) — the middle term is Edwards' component lemma
  MaxCut(H) ≥ |E(H)|/2 + (|V(H)|−1)/4 for connected H, cited as known
  prior work — excesses sum to at most T − m/2, and n_i ≤ m_i since
  minimum degree is at least 2. The DP maximises total vertices
  subject to these constraints; N ranges from 5 to 13 at the 18 values.

**Solver trust:** the 18 infeasibility results are HiGHS-trusted. The
second implementation (`alt127.py`) recomputes every certificate
MaxCut by a MILP encoding and re-derives infeasibility at
m ∈ {8, 17, 19, 26, 30} by a cutting-plane encoding with brute-force
separation.

## Verification

`./run.sh` runs, under `nice -n 10`: `solve127.py` (regenerates
`data.json`; compiles `mc_eval.c` with gcc; MILP steps take a few
minutes in total), `alt127.py` (second implementation), and
`verify.py` (pure-Python Gray-code MaxCut of every certificate, exact
integer Edwards bound, exact-value logic, and negative controls:
deflated exact value, deflated certificate MaxCut, removed certificate
edge, and weakened MILP status must all be rejected). Clean-copy
reproduction was checked before packaging.

## Repository and authorship

Intended repository:
https://github.com/davidbp87-droid/erdos-127-maxcut-exact-small-m

Signed David Balsa <davidbp87@gmail.com>. Publication consent: yes.
The work was carried out by an AI agent (Muse (Meta) Spark 1.3) at
David Balsa's direction; he authorised it and its publication but has
not personally checked the mathematics. Not human peer reviewed.

## Reviewer note (Erdős Problem a Day review, 2026-12-27, submission 8kia4y: VERIFIED)

All 62 graphs have the stated maximum cut. The reviewer identifies the
weak point, already declared above: the 18 lower bounds trust a
floating-point solver (HiGHS MILP infeasibility, status 2). SAT
infeasibility proofs with a checked certificate would make them solid
where the instances are small enough; no such certificates are claimed
here. Still finite/partial, no prize.
