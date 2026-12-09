#!/usr/bin/env python3
"""Exact primal-dual certificate for the Boyd-Sebo weighted 4-donut.

Proves that the LP with
  * 40 degree equations,
  * 0 <= x_e <= 1 for all 780 metric edges, and
  * the two generalized 3-tooth-comb orbits (32 combs total)
has value exactly 56.

The primal point is also checked against every SEC by an exact integer
Stoer-Wagner global min-cut calculation.  The dual certificate is checked
edge-by-edge with fractions.

Only the Python standard library is required.
"""
from fractions import Fraction as F
from itertools import combinations
from heapq import heappush, heappop

K = 4
N = 2 * K * (K + 1)  # 40
FULL = (1 << N) - 1


def build_support(k=K):
    """Return weighted support edges, shortest-path metric, and path IDs."""
    n = 2 * k * (k + 1)
    path_id = {}
    nxt = 4 * k
    for i in range(k):
        for layer in (0, 1):  # 0 outer, 1 inner
            for t in range(1, k):
                path_id[(layer, i, t)] = nxt
                nxt += 1
    assert nxt == n

    support = []
    x0 = {}

    def add(u, v, cost, xvalue):
        if u > v:
            u, v = v, u
        support.append((u, v, cost))
        x0[(u, v)] = F(xvalue)

    for i in range(k):
        OL, OR, IL, IR = 4*i, 4*i+1, 4*i+2, 4*i+3
        # Two cost-k half-square edges, each with x=1/2.
        add(OL, OR, k, F(1, 2))
        add(IL, IR, k, F(1, 2))
        # Two radial cost-1 half-edges, each with x=1/2.
        add(OL, IL, 1, F(1, 2))
        add(OR, IR, 1, F(1, 2))
        j = (i + 1) % k
        outer = [OR] + [path_id[(0, i, t)] for t in range(1, k)] + [4*j]
        inner = [IR] + [path_id[(1, i, t)] for t in range(1, k)] + [4*j+2]
        for seq in (outer, inner):
            for u, v in zip(seq, seq[1:]):
                add(u, v, 1, 1)

    assert len(support) == 4*k + 2*k*k

    adj = [[] for _ in range(n)]
    for u, v, cost in support:
        adj[u].append((v, cost))
        adj[v].append((u, cost))
    metric = [[10**9]*n for _ in range(n)]
    for s in range(n):
        metric[s][s] = 0
        pq = [(0, s)]
        while pq:
            du, u = heappop(pq)
            if du != metric[s][u]:
                continue
            for v, w in adj[u]:
                nd = du + w
                if nd < metric[s][v]:
                    metric[s][v] = nd
                    heappush(pq, (nd, v))
    assert all(metric[i][j] < 10**9 for i in range(n) for j in range(n))
    return n, support, metric, x0, path_id


def automorphisms(k, n, path_id):
    """D_k acting on the square ring, times outer/inner interchange."""
    maps = []
    for reflect in (False, True):
        for swap in (False, True):
            for shift in range(k):
                p = [None]*n
                for i in range(k):
                    j = (shift-i) % k if reflect else (i+shift) % k
                    for role in range(4):  # OL, OR, IL, IR
                        role2 = role
                        if reflect:
                            role2 = {0:1, 1:0, 2:3, 3:2}[role2]
                        if swap:
                            role2 = {0:2, 1:3, 2:0, 3:1}[role2]
                        p[4*i+role] = 4*j+role2
                    for layer in (0, 1):
                        if reflect:
                            jpath = (shift-i-1) % k
                            for t in range(1, k):
                                t2 = k-t
                                layer2 = 1-layer if swap else layer
                                p[path_id[(layer, i, t)]] = path_id[(layer2, jpath, t2)]
                        else:
                            jpath = (i+shift) % k
                            for t in range(1, k):
                                layer2 = 1-layer if swap else layer
                                p[path_id[(layer, i, t)]] = path_id[(layer2, jpath, t)]
                maps.append(tuple(p))
    maps = sorted(set(maps))
    assert len(maps) == 4*k
    return maps


def mask_of(vertices):
    out = 0
    for v in vertices:
        out |= 1 << v
    return out


def transform_mask(mask, p):
    out = 0
    while mask:
        bit = mask & -mask
        v = bit.bit_length()-1
        out |= 1 << p[v]
        mask -= bit
    return out


def base_combs(k, n, path_id):
    """The two k=3 base comb templates, extended to path length k."""
    def square(i):
        return {4*i+r for r in range(4)}

    # Orbit A: a local comb around square 1 and the next outer path.
    H_A = {4, 5, path_id[(0, 1, 1)]}
    T_A1 = {4, path_id[(0, 0, k-1)]}
    T_A2 = {5, 7}
    T_A3 = {path_id[(0, 1, 1)], path_id[(0, 1, 2)]}
    A = tuple(mask_of(S) for S in (H_A, T_A1, T_A2, T_A3))

    # Orbit B: a larger handle and a large third tooth.
    H_B = {1, 3} | square(1)
    H_B |= {path_id[(layer, 0, t)]
            for layer in (0, 1) for t in range(1, k)}
    T_B1 = {7, path_id[(1, 1, 1)]}
    T_B2 = {5, path_id[(0, 1, 1)]}
    excluded = {5, 7, 8, 10}
    excluded |= {path_id[(layer, 1, t)]
                 for layer in (0, 1) for t in range(1, k)}
    T_B3 = set(range(n)) - excluded
    B = tuple(mask_of(S) for S in (H_B, T_B1, T_B2, T_B3))
    return A, B


def comb_valid(comb, n):
    H, *teeth = comb
    if len(teeth) != 3:
        return False
    for i in range(3):
        for j in range(i):
            if teeth[i] & teeth[j]:
                return False
    for T in teeth:
        if not (T & H) or not (T & (FULL ^ H)):
            return False
    return True


def cut_indicator(mask, i, j):
    return ((mask >> i) ^ (mask >> j)) & 1


def comb_edge_coefficient(comb, i, j):
    return sum(cut_indicator(S, i, j) for S in comb)


def edge_orbits(n, maps):
    unseen = set(combinations(range(n), 2))
    orbs = []
    while unseen:
        e = min(unseen)
        orb = set()
        for p in maps:
            a, b = sorted((p[e[0]], p[e[1]]))
            orb.add((a, b))
        assert orb <= unseen
        O = sorted(orb)
        orbs.append(O)
        unseen -= orb
    return orbs


def stoer_wagner_min_cut_int(vertices, weighted_edges):
    """Exact Stoer-Wagner global min-cut for nonnegative integer capacities."""
    n = len(vertices)
    w = [[0]*n for _ in range(n)]
    for u, v, cap in weighted_edges:
        w[u][v] += cap
        w[v][u] += cap
    active = list(range(n))
    best = 10**30
    while len(active) > 1:
        used = set()
        weights = [0]*n
        prev = None
        for phase in range(len(active)):
            sel = max((v for v in active if v not in used), key=lambda v: weights[v])
            if phase == len(active)-1:
                best = min(best, weights[sel])
                if prev is not None:
                    for v in active:
                        if v != prev and v != sel:
                            w[prev][v] += w[sel][v]
                            w[v][prev] = w[prev][v]
                    active.remove(sel)
            else:
                used.add(sel)
                prev = sel
                for v in active:
                    if v not in used:
                        weights[v] += w[sel][v]
    return best


def main():
    n, support, metric, x0, path_id = build_support(K)
    maps = automorphisms(K, n, path_id)
    support_cost = {(u, v): c for u, v, c in support}
    support_edges = set(support_cost)
    # Check all 16 maps preserve the weighted support graph.
    for p in maps:
        for (u, v), c in support_cost.items():
            a, b = sorted((p[u], p[v]))
            assert support_cost.get((a, b)) == c

    # The two generalized comb orbits.
    A, B = base_combs(K, n, path_id)
    all_combs = sorted(set(
        tuple(transform_mask(m, p) for m in C)
        for C in (A, B) for p in maps
    ))
    assert len(all_combs) == 32
    assert sum(1 for c in all_combs if c[0] == A[0]) <= 1  # deterministic masks only
    assert all(comb_valid(c, n) for c in all_combs)

    edges = list(combinations(range(n), 2))
    orbs = edge_orbits(n, maps)
    assert len(orbs) == 63
    size_hist = {s: sum(len(O) == s for O in orbs) for s in (4, 8, 16)}
    assert size_hist == {4: 3, 8: 24, 16: 36}

    # Exact symmetric primal point: four active edge orbits.
    representative_values = {
        (0, 1): F(2, 3),
        (0, 2): F(1, 3),
        (0, 36): F(1),
        (16, 17): F(1),
    }
    rep_to_orbit = {O[0]: O for O in orbs}
    x = {e: F(0) for e in edges}
    active_orbit_data = []
    for rep, val in representative_values.items():
        O = rep_to_orbit[rep]
        active_orbit_data.append((rep, len(O), metric[rep[0]][rep[1]], val))
        for e in O:
            x[e] = val

    degrees = [F(0)]*n
    for (i, j), value in x.items():
        degrees[i] += value
        degrees[j] += value
    assert degrees == [F(2)]*n
    primal_obj = sum(F(metric[i][j])*x[(i, j)] for i, j in edges)
    assert primal_obj == 56

    comb_lhs = []
    for comb in all_combs:
        lhs = sum(F(comb_edge_coefficient(comb, i, j))*x[(i, j)]
                  for i, j in edges)
        assert lhs >= 10
        comb_lhs.append(lhs)
    assert set(comb_lhs) == {F(10)}

    # All SEC are satisfied: scaled capacities 3*x have exact global min-cut 6.
    cap_edges = [(i, j, int(3*value)) for (i, j), value in x.items() if value]
    assert all(F(cap) == 3*x[(i, j)] for i, j, cap in cap_edges)
    mincut_scaled = stoer_wagner_min_cut_int(range(n), cap_edges)
    assert mincut_scaled == 6, mincut_scaled
    mincut_x = F(mincut_scaled, 3)
    assert mincut_x == 2

    # Exact dual certificate for degree + 32 combs + 0<=x<=1.
    y = [F(0)]*n
    y_nonzero = {
        16:F(1,2), 17:F(1), 18:F(1,2), 19:F(1,2),
        21:F(1,2), 22:F(1,2), 24:F(1,2), 25:F(1,2),
        26:F(1), 27:F(1,2), 28:F(1,2), 29:F(1),
        30:F(1,2), 31:F(1,2), 33:F(1,2), 34:F(1,2),
        35:F(1), 36:F(1,2), 37:F(1,2), 39:F(1,2),
    }
    for v, value in y_nonzero.items():
        y[v] = value

    lambda_by_index = {i:F(1,2) for i in (4, 6, 12, 14, 20, 22, 28, 30)}
    upper = {
        (16,17):F(-1), (17,18):F(-1),
        (25,26):F(-1), (26,27):F(-1),
        (28,29):F(-1), (29,30):F(-1),
        (34,35):F(-1), (35,36):F(-1),
    }

    reduced = []
    for i, j in edges:
        comb_part = sum(
            lam * comb_edge_coefficient(all_combs[q], i, j)
            for q, lam in lambda_by_index.items()
        )
        r = F(metric[i][j]) - y[i] - y[j] - comb_part - upper.get((i,j), F(0))
        assert r >= 0, ((i,j), r)
        if x[(i,j)] > 0:
            assert r == 0, ((i,j), r, x[(i,j)])
        if x[(i,j)] < 1:
            assert upper.get((i,j), F(0)) == 0
        reduced.append(r)

    dual_degree = 2*sum(y)
    dual_combs = 10*sum(lambda_by_index.values())
    dual_upper = sum(upper.values())
    dual_obj = dual_degree + dual_combs + dual_upper
    assert (dual_degree, dual_combs, dual_upper, dual_obj) == (24, 40, -8, 56)

    print(f"k={K}, n={n}, metric edges={len(edges)}, support edges={len(support)}")
    print(f"automorphism group size={len(maps)}")
    print(f"edge orbits={len(orbs)}, size distribution={size_hist}")
    print("two generalized 3-tooth comb orbits:", len(all_combs), "(16 + 16)")
    print("all comb LHS values:", sorted(set(comb_lhs)))
    print("active primal edge orbits:")
    for row in active_orbit_data:
        print("  representative, size, metric_cost, x =", row)
    print("primal degrees:", sorted(set(degrees)))
    print("primal objective:", primal_obj)
    print("exact SEC global min-cut:", mincut_x)
    print("dual parts (degree, comb, upper):", dual_degree, dual_combs, dual_upper)
    print("dual objective:", dual_obj)
    print("minimum reduced cost:", min(reduced))
    print("strictly positive reduced costs:", sum(r > 0 for r in reduced))
    print("EXACT CERTIFICATE: LP(degrees + 32 3-combs + bounds) = 56.")
    print("The same value holds with all SEC added, because this primal satisfies all SEC.")


if __name__ == '__main__':
    main()
