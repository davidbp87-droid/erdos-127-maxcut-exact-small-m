#!/usr/bin/env python3
"""Literal verification of data.json for Erdos #127, with negative controls.

Recomputes MaxCut of every certificate graph by pure-Python Gray-code
enumeration (independent of the C evaluator), checks the Edwards lower
bound by exact integer arithmetic, and checks the exact/bracket logic.
MILP infeasibility is solver-trusted and is only checked for consistency
(status == 2), not re-derived here; alt127.py re-derives a subset with a
different encoding.
"""
import copy, json, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))

def maxcut(n, edges):
    adj = [0]*n
    for i, j in edges:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    side = 0; cut = 0; best = 0
    for t in range(1, 1 << (n-1)):
        v = (t & -t).bit_length()  # ctz(t)+1
        inc = (adj[v] & side).bit_count()
        deg = adj[v].bit_count()
        if (side >> v) & 1:
            cut += 2*inc - deg; side &= ~(1 << v)
        else:
            cut += deg - 2*inc; side |= (1 << v)
        if cut > best: best = cut
    return best

def edwards_lb(m):
    # smallest integer T with T >= m/2 + (sqrt(8m+1)-1)/8, exact arithmetic:
    # T >= bound  <=>  8T-4m+1 >= sqrt(8m+1) and LHS>=0, square both sides.
    T = 0
    while True:
        lhs = 8*T - 4*m + 1
        if lhs >= 0 and lhs*lhs >= 8*m + 1:
            return T
        T += 1

def check(data):
    assert data["problem"] == 127
    rows = data["rows"]
    assert [r["m"] for r in rows] == list(range(1, data["m_max"]+1))
    g = {}
    g_lower = {}
    for r in rows:
        m = r["m"]; edges = [tuple(e) for e in r["edges"]]
        assert len(edges) == m, (m, len(edges))
        assert len(set(edges)) == m
        assert all(0 <= i < j < r["n"] for i, j in edges)
        mc = maxcut(r["n"], edges)
        assert mc == r["maxcut"], (m, mc, r["maxcut"])
        lb = edwards_lb(m)
        assert lb == r["edwards_lb"], (m, lb)
        assert mc >= lb
        if r["g"] is not None:
            assert r["g"] == mc, (m, r["g"], mc)
            if mc == lb:
                pass  # exact by Edwards
            else:
                assert mc == lb + 1
                assert g_lower[m-1] >= lb, (m, "leaf exclusion premise")
                milp = r["milp"]
                assert milp["T"] == lb and milp["solver_status"] == 2, (m, milp)
            g[m] = r["g"]
            g_lower[m] = r["g"]
        else:
            assert r["bracket"] == [lb, mc] and lb < mc
            g_lower[m] = lb
    return g

def main():
    with open(os.path.join(HERE, "data.json")) as f:
        data = json.load(f)
    g = check(data)
    print("certificate graphs verified; exact g(m) for m =", sorted(g))
    print("g =", [g[m] for m in sorted(g)])
    # negative controls: each tampering must be rejected
    def expect_reject(mut, name):
        bad = copy.deepcopy(data)
        mut(bad)
        try:
            check(bad)
        except AssertionError:
            print(f"negative control rejected: {name}")
            return
        raise SystemExit(f"FAIL: negative control accepted: {name}")
    expect_reject(lambda d: d["rows"][7].update(g=d["rows"][7]["g"]-1),
                  "deflated exact value at m=8")
    expect_reject(lambda d: d["rows"][9].update(maxcut=d["rows"][9]["maxcut"]-1),
                  "deflated certificate MaxCut at m=10")
    expect_reject(lambda d: d["rows"][5]["edges"].pop(),
                  "removed certificate edge at m=6")
    expect_reject(lambda d: d["rows"][16]["milp"].update(solver_status=1),
                  "weakened MILP infeasibility status at m=17")
    print("PASS")

if __name__ == "__main__":
    main()
