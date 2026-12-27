#!/usr/bin/env python3
"""Erdos #127 finite table: g(m)=min_{|E(G)|=m} MaxCut(G), m<=62.

Constructions from explicit families (MaxCut evaluated by the bundled C
Gray-code evaluator).  Where the best construction meets the Edwards lower
bound, g(m) is exact.  For the remaining m (construction = bound+1) we prove
g(m) >= bound+1 by a MILP whose dual bound shows that no graph with m edges
has MaxCut <= bound; see README.md for the vertex bound and leaf exclusion.
The MILP optimality/dual bound is solver-trusted (HiGHS via scipy).
"""
import itertools, json, math, os, subprocess, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy import sparse

HERE = os.path.dirname(os.path.abspath(__file__))
MMAX = 62

def edwards_lb(m):
    return math.ceil(m/2 + (math.sqrt(8*m+1)-1)/8 - 1e-12)

def candidates():
    cands = []
    def cons(n, edges, label):
        edges = tuple(sorted(set(tuple(sorted(e)) for e in edges if e[0] != e[1])))
        if 0 < len(edges) <= MMAX and n <= 22:
            cands.append((n, edges, label))
    for n in range(2, 17):
        E = [(i, j) for i in range(n) for j in range(i+1, n)]
        for p in range(0, 16):
            cons(n+p, E+[(0, n+i) for i in range(p)], f"K{n}+{p}pend")
        for r in range(1, n+1):
            for p in range(0, 10):
                cons(n+1+p, E+[(i, n) for i in range(r)]+[(0, n+1+i) for i in range(p)],
                     f"K{n}+vdeg{r}+{p}pend")
        Hs = {}
        for k in range(1, 13):
            if 2*k <= n: Hs[f"matching{k}"] = [(2*i, 2*i+1) for i in range(k)]
            if k < n: Hs[f"star{k}"] = [(0, i) for i in range(1, k+1)]
            if k < n: Hs[f"path{k}"] = [(i, i+1) for i in range(k)]
            if 3 <= k <= n: Hs[f"cycle{k}"] = [(i, (i+1) % k) for i in range(k)]
        for a in range(1, 7):
            for b in range(1, 7):
                if a+b <= n: Hs[f"K{a},{b}rem"] = [(i, a+j) for i in range(a) for j in range(b)]
        for t in range(3, 9):
            if t <= n: Hs[f"K{t}rem"] = [(i, j) for i in range(t) for j in range(i+1, t)]
        for t in range(1, 5):
            if 3*t <= n:
                H = []
                for s in range(t):
                    b = 3*s; H += [(b, b+1), (b+1, b+2), (b, b+2)]
                Hs[f"{t}trianglesrem"] = H
        for label, H in Hs.items():
            Hset = set(tuple(sorted(e)) for e in H)
            base = [e for e in E if e not in Hset]
            cons(n, base, f"K{n}-{label}")
            for p in range(1, 5):
                cons(n+p, base+[(0, n+i) for i in range(p)], f"K{n}-{label}+{p}pend")
    # clique with an attached clique sharing a core vertex; join independent
    # vertices to the core; pendant edges at vertex 0
    for q in range(3, 13):
        core = [(i, j) for i in range(q) for j in range(i+1, q)]
        for t in range(2, 7):
            E = list(core); nxt = q
            verts = [0] + list(range(nxt, nxt+t-1)); nxt += t-1
            E += [(verts[i], verts[j]) for i in range(t) for j in range(i+1, t)
                  if not (verts[i] < q and verts[j] < q)]
            for mm in range(0, 8):
                E2 = list(E) + [(i, nxt+j) for i in range(q) for j in range(mm)]
                for p in range(0, 6):
                    cons(nxt+mm+p, E2+[(0, nxt+mm+i) for i in range(p)],
                         f"K{q}+attachK{t}+join{mm}K1+{p}pend")
        for s_ in range(1, 5):
            if s_ > q: continue
            E = list(core); nxt = q
            for a in range(s_):
                E += [(a, nxt), (a, nxt+1), (nxt, nxt+1)]; nxt += 2
            for mm in range(0, 6):
                E2 = list(E) + [(i, nxt+j) for i in range(q) for j in range(mm)]
                for p in range(0, 5):
                    cons(nxt+mm+p, E2+[(0, nxt+mm+i) for i in range(p)],
                         f"K{q}+{s_}attachTri+join{mm}K1+{p}pend")
    for parts in itertools.combinations_with_replacement(range(1, 9), 4):
        if sum(parts) > 16: continue
        part_of = []
        for idx, s in enumerate(parts): part_of += [idx]*s
        o = sum(parts)
        E = [(i, j) for i in range(o) for j in range(i+1, o) if part_of[i] != part_of[j]]
        cons(o, E, f"multipartite{parts}")
        for p in range(1, 5):
            cons(o+p, E+[(0, o+i) for i in range(p)], f"multipartite{parts}+{p}pend")
    for parts in itertools.combinations_with_replacement(range(2, 13), 4):
        E = []; o = 0
        for s in parts:
            E += [(o+i, o+j) for i in range(s) for j in range(i+1, s)]; o += s
        if o > 20: continue
        for p in range(0, 6):
            cons(o+p, E+[(0, o+i) for i in range(p)], f"cliques{parts}+{p}pend")
    for n in range(5, 19):
        jumps = list(range(1, n//2+1))
        for r in range(1, 5):
            for S in itertools.combinations(jumps, r):
                E = set()
                for i in range(n):
                    for d in S: E.add(tuple(sorted((i, (i+d) % n))))
                cons(n, sorted(E), f"circulant{n}{S}")
    return cands

def evaluate(cands):
    exe = "/tmp/mc_eval_127"
    subprocess.check_call(["gcc", "-O2", "-o", exe, os.path.join(HERE, "mc_eval.c")],
                          stderr=subprocess.DEVNULL)
    inp = []
    for n, E, label in cands:
        inp.append(f"{n} {len(E)}")
        inp += [f"{i} {j}" for i, j in E]
    out = subprocess.check_output([exe], input="\n".join(inp).encode()).decode().split()
    assert len(out) == len(cands)
    best = {}
    for (n, E, label), v in zip(cands, out):
        v = int(v); m = len(E)
        if m not in best or v < best[m]["maxcut"]:
            best[m] = {"m": m, "maxcut": v, "label": label, "n": n,
                       "edges": [list(e) for e in E]}
    return best

def vertex_bound(m, T, g_lower):
    """Max non-isolated vertices in a leafless graph with m edges, MaxCut<=T.

    Components (min degree>=2, so n_i<=m_i, m_i>=3) have excess
    mc_i-m_i/2 >= max(1/2,(n_i-1)/4, g(m_i)-m_i/2 if m_i<m); excesses sum
    to <= T-m/2.  DP over component types; costs scaled by 4 (ceil is valid
    since 4*excess is an integer).  Uses Edwards' component lemma.
    """
    E = T - m/2
    budget = int(math.floor(4*E + 1e-9))
    types = []
    for mi in range(3, m+1):
        excess_g = (g_lower[mi] - mi/2) if mi < m else 0.0
        for ni in range(2, mi+1):
            if mi > ni*(ni-1)//2: continue
            cost = max(0.5, (ni-1)/4, excess_g)
            c4 = int(math.ceil(4*cost - 1e-9))
            if c4 <= budget:
                types.append((mi, ni, c4))
    dp = {(0, 0): 0}
    changed = True
    while changed:
        changed = False
        for (e, c), n in list(dp.items()):
            for mi, ni, c4 in types:
                if e+mi <= m and c+c4 <= budget:
                    key = (e+mi, c+c4)
                    if dp.get(key, -1) < n+ni:
                        dp[key] = n+ni; changed = True
    return max([n for (e, c), n in dp.items() if e == m], default=0)

def milp_no_graph(m, T, N, time_limit):
    """Decision: graph with exactly m edges, every cut <=T, on N labelled
    vertices, degrees 0 or >=2 (leaf exclusion), degree ordering.
    Returns (proved, dual_bound, status); proved iff solver reports
    infeasible (status 2)."""
    edges = [(i, j) for i in range(N) for j in range(i+1, N)]
    nv = len(edges) + N
    rows = []; cols = []; data = []; lo = []; hi = []; r = 0
    def add(coeffs, l, h):
        nonlocal r
        for k, c in coeffs:
            rows.append(r); cols.append(k); data.append(float(c))
        lo.append(l); hi.append(h); r += 1
    add([(k, 1) for k in range(len(edges))], m, m)
    for mask in range(1 << (N-1)):
        side = [0] + [(mask >> (i-1)) & 1 for i in range(1, N)]
        add([(k, 1) for k, (i, j) in enumerate(edges) if side[i] != side[j]], -np.inf, T)
    for v in range(N-1):
        coeffs = []
        for k, (i, j) in enumerate(edges):
            coeff = (1 if v in (i, j) else 0) - (1 if v+1 in (i, j) else 0)
            if coeff: coeffs.append((k, coeff))
        add(coeffs, 0, np.inf)
    base = len(edges)
    for v in range(N):
        inc = [k for k, (i, j) in enumerate(edges) if v in (i, j)]
        add([(k, 1) for k in inc] + [(base+v, -2)], 0, np.inf)
        add([(k, 1) for k in inc] + [(base+v, -(N-1))], -np.inf, 0)
    for v in range(N-1):
        add([(base+v, 1), (base+v+1, -1)], 0, np.inf)
    nmin = math.ceil((1 + math.sqrt(8*m+1))/2)
    add([(base+v, 1) for v in range(N)], nmin, N)
    A = sparse.csr_matrix((data, (rows, cols)), shape=(r, nv))
    c = np.zeros(nv)
    res = milp(c=c, integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, lo, hi),
               options={"time_limit": time_limit, "mip_rel_gap": 0})
    dual = getattr(res, "mip_dual_bound", None)
    proved = (res.status == 2)
    return proved, dual, int(res.status)

def main():
    t0 = time.time()
    cands = candidates()
    print(f"candidates {len(cands)}", flush=True)
    best = evaluate(cands)
    rows = []
    g_exact = {}
    g_lower = {}
    for m in range(1, MMAX+1):
        lb = edwards_lb(m)
        row = dict(best[m])
        row["edwards_lb"] = lb
        if row["maxcut"] == lb:
            row["status"] = "exact (construction meets Edwards bound)"
            row["g"] = lb
        elif row["maxcut"] == lb + 1:
            # leaf exclusion needs g(m-1) >= lb, exact by induction
            assert g_lower[m-1] >= lb, (m, g_lower.get(m-1), lb)
            N = vertex_bound(m, lb, g_lower)
            limit = {50: 300, 52: 120, 63: 300}.get(m, 90)
            proved, dual, status = milp_no_graph(m, lb, N, limit)
            row["milp"] = {"T": lb, "N": N, "dual_bound": dual,
                           "solver_status": status, "time_limit": limit}
            print(f"m={m} lb={lb} construction={row['maxcut']} N={N} "
                  f"dual={dual} proved={proved} t={time.time()-t0:.0f}s", flush=True)
            if proved:
                row["status"] = "exact (MILP infeasibility excludes MaxCut<=lb)"
                row["g"] = lb + 1
            else:
                row["status"] = "bracket"
                row["g"] = None
                row["bracket"] = [lb, lb+1]
        else:
            row["status"] = "bracket"
            row["g"] = None
            row["bracket"] = [lb, row["maxcut"]]
        if row["g"] is not None:
            g_exact[m] = row["g"]
            g_lower[m] = row["g"]
        else:
            g_lower[m] = row["bracket"][0]
        rows.append(row)
    data = {"problem": 127, "quantity": "g(m)=min_{|E(G)|=m} MaxCut(G)",
            "m_max": MMAX, "rows": rows}
    with open(os.path.join(HERE, "data.json"), "w") as f:
        json.dump(data, f, indent=1, sort_keys=True)
    exact = [r["m"] for r in rows if r["g"] is not None]
    brackets = [(r["m"], r["bracket"]) for r in rows if r["g"] is None]
    print("exact m:", exact)
    print("g values:", [r["g"] for r in rows])
    print("brackets:", brackets)
    print(f"total time {time.time()-t0:.0f}s")

if __name__ == "__main__":
    main()
