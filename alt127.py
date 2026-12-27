#!/usr/bin/env python3
"""Adversarial second implementation for Erdos #127.

1. MaxCut of every certificate graph recomputed by a MILP encoding
   (side variables + linearised cut variables), independent of both the
   C Gray-code evaluator and the Python Gray-code verifier.
2. For a subset of the gap values m, the non-existence of a graph with
   m edges and MaxCut <= Edwards bound is re-derived with a cutting-plane
   encoding (separation by brute-force MaxCut partition), different from
   the solver's all-cuts maximisation encoding.  Same vertex bound and
   leaf exclusion as the solver (see README.md).
"""
import json, math, os, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy import sparse

HERE = os.path.dirname(os.path.abspath(__file__))

def maxcut_milp(n, edges):
    # variables: side x_v (v=1..n-1; x_0=0), cut y_e
    m = len(edges); nv = (n-1) + m
    rows = []; cols = []; data = []; lo = []; hi = []; r = 0
    def add(coeffs, l, h):
        nonlocal r
        for k, c in coeffs:
            rows.append(r); cols.append(k); data.append(float(c))
        lo.append(l); hi.append(h); r += 1
    for e, (i, j) in enumerate(edges):
        y = (n-1) + e
        xi = [(i-1, 1)] if i > 0 else []
        xj = [(j-1, 1)] if j > 0 else []
        add([(y, 1)] + [(k, -c) for k, c in xi] + [(k, -c) for k, c in xj], -np.inf, 0)
        add([(y, 1)] + [(k, c) for k, c in xi] + [(k, c) for k, c in xj], -np.inf, 2)
        add([(y, -1)] + [(k, c) for k, c in xi] + [(k, -c) for k, c in xj], -np.inf, 0)
        add([(y, -1)] + [(k, -c) for k, c in xi] + [(k, c) for k, c in xj], -np.inf, 0)
    A = sparse.csr_matrix((data, (rows, cols)), shape=(r, nv))
    c = np.array([0.0]*(n-1) + [-1.0]*m)
    res = milp(c=c, integrality=np.ones(nv), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, lo, hi),
               options={"time_limit": 30, "mip_rel_gap": 0})
    assert res.status == 0, res.message
    return int(round(-res.fun))

def brute_partition(N, edges, chosen):
    best = -1; bestmask = 0
    for mask in range(1 << (N-1)):
        side = [0] + [(mask >> (i-1)) & 1 for i in range(1, N)]
        cut = sum(1 for k in chosen if side[edges[k][0]] != side[edges[k][1]])
        if cut > best: best, bestmask = cut, mask
    return best, bestmask

def cutting_plane_infeasible(m, T, N, time_limit=60):
    edges = [(i, j) for i in range(N) for j in range(i+1, N)]
    nv = len(edges) + N
    cuts = []; t0 = time.time()
    for it in range(1000):
        rows = []; cols = []; data = []; lo = []; hi = []; r = 0
        def add(coeffs, l, h):
            nonlocal r
            for k, c in coeffs:
                rows.append(r); cols.append(k); data.append(float(c))
            lo.append(l); hi.append(h); r += 1
        add([(k, 1) for k in range(len(edges))], m, m)
        for mask in cuts:
            side = [0] + [(mask >> (i-1)) & 1 for i in range(1, N)]
            add([(k, 1) for k, (i, j) in enumerate(edges) if side[i] != side[j]],
                -np.inf, T)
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
        A = sparse.csr_matrix((data, (rows, cols)), shape=(r, nv))
        remaining = time_limit - (time.time()-t0)
        assert remaining > 0, f"cutting plane timeout at m={m}"
        res = milp(c=np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A, lo, hi),
                   options={"time_limit": remaining, "mip_rel_gap": 0})
        if res.status == 2:
            return it, len(cuts)
        assert res.x is not None, (m, res.status, res.message)
        chosen = [k for k in range(len(edges)) if res.x[k] > 0.5]
        mc, mask = brute_partition(N, edges, chosen)
        assert mc > T, (m, mc, T)
        cuts.append(mask)
    raise AssertionError("too many iterations")

def main():
    with open(os.path.join(HERE, "data.json")) as f:
        data = json.load(f)
    for row in data["rows"]:
        mc = maxcut_milp(row["n"], [tuple(e) for e in row["edges"]])
        assert mc == row["maxcut"], (row["m"], mc, row["maxcut"])
    print("MILP MaxCut agrees on all", len(data["rows"]), "certificates")
    for m in (8, 17, 19, 26, 30):
        row = data["rows"][m-1]
        it, ncuts = cutting_plane_infeasible(m, row["milp"]["T"], row["milp"]["N"])
        print(f"m={m}: cutting-plane infeasibility confirmed "
              f"({it} iterations, {ncuts} cuts)")
    print("PASS")

if __name__ == "__main__":
    main()
