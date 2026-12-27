# Submission — Erdős Problem #127 (partial: exact g(m) for m ≤ 62)

**Claim.** For g(m) = min MaxCut(G) over graphs G with m edges, g(m) is
exact for all m ≤ 62: g = 1, 2, 2, 3, 4, 4, 5, 6, 6, 6, 7, 8, 8, 9, 9,
10, 11, 11, 12, 12, 12, 13, 14, 14, 15, 16, 16, 16, 17, 18, 18, 19, 20,
20, 20, 20, 21, 22, 22, 23, 24, 24, 25, 25, 25, 26, 27, 27, 28, 29, 29,
30, 30, 30, 30, 31, 32, 32, 33, 34, 34, 35 (m = 1..62). Certificates in
`data.json`. Finite partial result only; the problem is already proved
in substance (Edwards' bound, Alon's unboundedness, Bollobás–Scott
exact determinations for many m) and no prize is claimed.

**Method.** Constructions from explicit families with exact Gray-code
MaxCut evaluation. Where a construction meets the Edwards bound
⌈m/2 + (√(8m+1) − 1)/8⌉, g(m) is exact. At the remaining 18 values
(m ∈ {8, 17, 19, 26, 30, 32, 33, 34, 41, 43, 47, 49, 50, 51, 52, 53,
60, 62}) the construction is bound + 1 and MILP infeasibility
(HiGHS, solver-trusted) excludes a graph with m edges and
MaxCut ≤ bound, using leaf exclusion via the inductively proved
g(m−1) and a component-excess DP vertex bound (Edwards' component
lemma cited as prior work).

**Verification.** Second implementation recomputes certificate MaxCut
values by MILP encoding and re-derives infeasibility at
m ∈ {8, 17, 19, 26, 30} by cutting planes; literal certificate
verification with exact integer Edwards bound; negative controls
rejected; clean-copy `./run.sh` reproduction passed before publication.

**Prior record / December disclosure.** Edwards, Alon, Bollobás–Scott
as above; December 2026 Lean formalisations of Edwards/Alon declared
and not relied upon. OEIS (description and value sequence, incl.
b-files/Links), Zenodo/DataCite, Erdős Problem a Day and
December-2026 searches on 2026-12-26 located no exact g(m) table;
dated search, not a priority proof, and values may overlap
Bollobás–Scott. Problem solved in substance, not untouched.

**Repository.** https://github.com/davidbp87-droid/erdos-127-maxcut-exact-small-m
(code, data, logs, `./run.sh`).

**Authorship / AI disclosure.** Signed David Balsa <davidbp87@gmail.com>.
Publication consent: yes. The work was carried out by an AI agent
(Muse (Meta) Spark 1.3) at David Balsa's direction; he authorised it and
its publication but has not personally checked the mathematics. Not human
peer reviewed.
