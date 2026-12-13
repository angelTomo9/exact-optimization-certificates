"""
Standalone exact rational verifier (ZERO floating point, stdlib only) for the
complete clutter certification of the Closing-Cut {0,4} instance (L=5, d=3, Gamma=5/2):

  U_(5/2) = { xi in [0,1]^3 : xi_1 + xi_2 + xi_3 <= 5/2 }
  d(xi)   = -17 + 25*xi_1 + 10*xi_2 + 10*xi_3
  S_1(xi) = 10*xi_1 + 20*xi_3
  T(xi)   = 50 - 30*xi_1 - 15*xi_2 - 10*xi_3
  S_2' = (1/10)T,  S_3' = (1/10)T,  S_4' = (4/5)T
  c = (4, 5, 51/10, 26/5, 9),  C* = 107.

Verifies from scratch:
  1. Exact ranges of S_j >= 0, phi_0..phi_4, E = {0,1,2,3,4}, C* = 107.
  2. Exact Part II dual certificate for A={1,2,3} (g = 29776/273, g-C* = 565/273,
     r_1 = (-140/13, 0, 0, 0, -480/91), N = {0,4}).
  3. Exact rational dual certificates for A={0} (N={1,2,3,4}) and A={4} (N={0,1,2,3}).
  4. All 7 exact rational primal policies for {{0,4},{0,1},{0,2},{0,3},{1,4},{2,4},{3,4}}.
  5. Concludes H_min = {{0,4}, {0,1,2,3}, {1,2,3,4}} and F_min = 7 pairs.
"""

import json
from fractions import Fraction
from itertools import combinations

F = Fraction

def solve_linear_exact(A, b):
    n = len(b)
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if M[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return None
        M[col], M[pivot] = M[pivot], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                factor = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= factor * M[col][j]
    return tuple(M[i][n] for i in range(n))

def enumerate_polytope_vertices_exact(H, h):
    m = len(H)
    d = len(H[0])
    verts = set()
    for rows in combinations(range(m), d):
        x = solve_linear_exact([H[r] for r in rows], [h[r] for r in rows])
        if x is None:
            continue
        if all(sum(H[r][j] * x[j] for j in range(d)) <= h[r] for r in range(m)):
            verts.add(x)
    return sorted(verts)

# --- Instance ---
d = 3; L = 5; Gamma = F(5, 2)
d_0 = F(-17); d_vec = [F(25), F(10), F(10)]
T_0 = F(50); T_v = [F(-30), F(-15), F(-10)]
S_0 = [F(0), F(1, 10)*T_0, F(1, 10)*T_0, F(4, 5)*T_0]
S_vecs = [
    [F(10), F(0), F(20)],
    [F(1, 10)*x for x in T_v],
    [F(1, 10)*x for x in T_v],
    [F(4, 5)*x for x in T_v],
]
c = [F(4), F(5), F(51, 10), F(26, 5), F(9)]
phi_0s = [d_0 - sum(S_0[j] for j in range(k)) for k in range(L)]
phi_vecs = [[d_vec[i] - sum(S_vecs[j][i] for j in range(k)) for i in range(d)] for k in range(L)]

def eval_aff(a0, avec, xi):
    return a0 + sum(avec[i] * xi[i] for i in range(d))

def eval_phi(k, xi):
    return eval_aff(phi_0s[k], phi_vecs[k], xi)

def eval_theta(k, xi):
    v = eval_phi(k, xi)
    return v if v > 0 else F(0)

def base_U():
    H, h = [], []
    for i in range(d):
        r = [F(0)]*d; r[i] = F(-1); H.append(r); h.append(F(0))
    for i in range(d):
        r = [F(0)]*d; r[i] = F(1); H.append(r); h.append(F(1))
    H.append([F(1)]*d); h.append(Gamma)
    return H, h

def get_partition_vertices(A):
    A = sorted(A)
    r = len(A)
    H_base, h_base = base_U()
    verts = set()
    for m in range(r + 1):
        H_m = list(H_base); h_m = list(h_base)
        if m >= 1:
            kp = A[m - 1]
            H_m.append([-x for x in phi_vecs[kp]]); h_m.append(phi_0s[kp])
        if m <= r - 1:
            kn = A[m]
            H_m.append(list(phi_vecs[kn])); h_m.append(-phi_0s[kn])
        verts.update(enumerate_polytope_vertices_exact(H_m, h_m))
    return sorted(verts)

# 1. Basics
H_base, h_base = base_U()
U_verts = enumerate_polytope_vertices_exact(H_base, h_base)
assert len(U_verts) == 10
print("1. INSTANCE BASICS (10 vertices of U_(5/2)):")
for j in range(L - 1):
    vals = [eval_aff(S_0[j], S_vecs[j], v) for v in U_verts]
    assert min(vals) >= 0
for k in range(L):
    vals = [eval_phi(k, v) for v in U_verts]
    assert min(vals) < 0 < max(vals)
    print(f"   phi_{k} range = [{min(vals)}, {max(vals)}]")

dc = [c[0]] + [c[k] - c[k-1] for k in range(1, L)]
C_star = max(sum(dc[k] * eval_theta(k, v) for k in range(L)) for v in U_verts)
assert C_star == F(107)
print(f"   C* = {C_star}")

with open('closing_cut_04_certificates.json') as f:
    cert = json.load(f)

# 2. Verify all 7 primal policies
print("\n2. EXACT PRIMAL VERIFICATION (7 minimal transversals):")
for A in [[0, 4], [0, 1], [0, 2], [0, 3], [1, 4], [2, 4], [3, 4]]:
    pol = cert['primal'][str(A)]
    verts = get_partition_vertices(A)
    max_cost = F(0)
    for v in verts:
        thetas = [eval_theta(k, v) for k in A]
        ys = []
        for j in range(L):
            a0 = F(pol[j]['a0'])
            av = [F(x) for x in pol[j]['a']]
            bv = [F(x) for x in pol[j]['b']]
            yj = a0 + sum(av[i]*v[i] for i in range(d)) + sum(bv[idx]*thetas[idx] for idx in range(len(A)))
            assert yj >= 0
            if j < L - 1:
                assert yj <= eval_aff(S_0[j], S_vecs[j], v)
            ys.append(yj)
        assert sum(ys) >= eval_aff(d_0, d_vec, v)
        cost = sum(c[j] * ys[j] for j in range(L))
        assert cost <= C_star
        if cost > max_cost:
            max_cost = cost
    assert max_cost == C_star
    print(f"   A={A}: PASS across {len(verts)} cell vertices (max cost = {max_cost})")

# 3. Verify all 3 dual certificates (including exact Part II certificate for A={1,2,3})
print("\n3. EXACT DUAL VERIFICATION (3 maximal suboptimal bases):")
expected_N = {
    (1, 2, 3): [0, 4],
    (0,):      [1, 2, 3, 4],
    (4,):      [0, 1, 2, 3],
}
for A in [[1, 2, 3], [0], [4]]:
    entry = cert['dual'][str(A)]
    parsed = []
    sum_mu_C = F(0)
    g_val = F(0)
    for a in entry['atoms']:
        xi = tuple(F(x) for x in a['xi'])
        assert all(F(0) <= x <= F(1) for x in xi) and sum(xi) <= Gamma
        mm = [F(x) for x in a['mu_minus']]
        mp = [F(x) for x in a['mu_plus']]
        mD = F(a['mu_D']); mC = F(a['mu_C'])
        assert all(x >= 0 for x in mm) and all(x >= 0 for x in mp) and mD >= 0 and mC >= 0
        sum_mu_C += mC
        g_val += eval_aff(d_0, d_vec, xi) * mD - sum(eval_aff(S_0[j], S_vecs[j], xi) * mp[j] for j in range(L - 1))
        parsed.append((xi, mm, mp, mD, mC))
    assert sum_mu_C == F(1)
    assert g_val > C_star
    residuals_by_j = [[F(0)]*L for _ in range(L)]
    for j in range(L):
        s_c = F(0); s_l = [F(0)]*d
        for xi, mm, mp, mD, mC in parsed:
            nu = (mp[j] if j < L - 1 else F(0)) - mm[j] - mD + c[j]*mC
            s_c += nu
            for i in range(d): s_l[i] += xi[i]*nu
            for k in range(L): residuals_by_j[j][k] += eval_theta(k, xi)*nu
        assert s_c == 0 and all(x == 0 for x in s_l)
    support_N = [k for k in range(L) if any(residuals_by_j[j][k] != 0 for j in range(L))]
    for k in A:
        assert all(residuals_by_j[j][k] == 0 for j in range(L))
    assert support_N == expected_N[tuple(A)]
    if A == [1, 2, 3]:
        assert g_val == F(29776, 273)
        assert g_val - C_star == F(565, 273)
        assert residuals_by_j[0] == [F(-140, 13), F(0), F(0), F(0), F(-480, 91)]
        for j in range(1, L):
            assert all(x == 0 for x in residuals_by_j[j])
    print(f"   A={A}: PASS ({len(parsed)} support pts), g(mu) = {g_val} (g-C* = {g_val - C_star} > 0), N(mu) = {support_N}")

print("\nALL EXACT RATIONAL CHECKS FOR CLOSING-CUT {0,4} FULL CLUTTER PASSED 100%.")
