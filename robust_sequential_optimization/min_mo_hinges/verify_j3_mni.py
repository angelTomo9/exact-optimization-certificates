"""
Standalone exact rational verifier (ZERO floating point, stdlib only) for the
L=4, d=3, Gamma=5/2 realization of the Minimally Non-Ideal (MNI) degenerate
projective plane J_3 = {{0,1}, {0,2}, {0,3}, {1,2,3}} in MIN-MO-HINGES.

Instance (all-integer demand, capacities, and costs; Gamma = 5/2):
  U_(5/2) = { xi in [0,1]^3 : xi_1 + xi_2 + xi_3 <= 5/2 }
  d(xi)   = -17 + 25*xi_1 + 10*xi_2 + 10*xi_3
  S_1(xi) = 10*xi_1 + 20*xi_3
  S_2(xi) = 3 - xi_1 - 2*xi_2
  S_3(xi) = 43 - 27*xi_1 - 10*xi_2 - 11*xi_3
  c       = (8, 10, 11, 18)

Verifies:
  1. S_j >= 0 on all 10 vertices of U_(5/2), E = A_act = {0,1,2,3}, and C* = 421/2.
  2. 4 exact rational primal policies for F_min = {{0,1}, {0,2}, {0,3}, {1,2,3}} at ALL cell vertices.
  3. 4 exact rational dual atomic certificates for A = {2,3}, {1,3}, {1,2}, {0} with g(mu) > 421/2
     and exact residual supports N(mu) = {0,1}, {0,2}, {0,3}, {1,2,3}.
  4. Exact vertex enumeration of Q(J_3) confirming fractional vertex (2/3, 1/3, 1/3, 1/3),
     LP value 5/3 vs integer optimum 2, integrality gap 6/5, and |det M(J_3)| = 3.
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

def det_exact(A):
    n = len(A)
    M = [[A[i][j] for j in range(n)] for i in range(n)]
    det = F(1)
    for col in range(n):
        pivot = None
        for r in range(col, n):
            if M[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            return F(0)
        if pivot != col:
            M[col], M[pivot] = M[pivot], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            factor = M[r][col] / pv
            for j in range(col, n):
                M[r][j] -= factor * M[col][j]
    return det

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
d = 3
L = 4
Gamma = F(5, 2)
d_0 = F(-17)
d_vec = [F(25), F(10), F(10)]
S_0 = [F(0), F(3), F(43)]
S_vecs = [
    [F(10), F(0), F(20)],
    [F(-1), F(-2), F(0)],
    [F(-27), F(-10), F(-11)],
]
c = [F(8), F(10), F(11), F(18)]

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
        H_m = list(H_base)
        h_m = list(h_base)
        if m >= 1:
            kp = A[m - 1]
            H_m.append([-x for x in phi_vecs[kp]])
            h_m.append(phi_0s[kp])
        if m <= r - 1:
            kn = A[m]
            H_m.append(list(phi_vecs[kn]))
            h_m.append(-phi_0s[kn])
        verts.update(enumerate_polytope_vertices_exact(H_m, h_m))
    return sorted(verts)

# 1. Verify U_(5/2), S_j >= 0, active hinges, and C*
H_base, h_base = base_U()
U_verts = enumerate_polytope_vertices_exact(H_base, h_base)
assert len(U_verts) == 10

print("1. INSTANCE BASICS (exact over all 10 vertices of U_(5/2)):")
for j in range(L - 1):
    vals = [eval_aff(S_0[j], S_vecs[j], v) for v in U_verts]
    assert min(vals) >= 0
    print(f"   S_{j+1} range = [{min(vals)}, {max(vals)}] (>= 0 PASS)")

for k in range(L):
    vals = [eval_phi(k, v) for v in U_verts]
    assert min(vals) < 0 < max(vals)
    print(f"   phi_{k} range = [{min(vals)}, {max(vals)}] (active PASS)")

dc = [c[0]] + [c[k] - c[k-1] for k in range(1, L)]
best_C = F(0)
arg_max = []
for v in U_verts:
    cost = sum(dc[k] * eval_theta(k, v) for k in range(L))
    if cost > best_C:
        best_C = cost; arg_max = [v]
    elif cost == best_C:
        arg_max.append(v)

assert best_C == F(421, 2)
print(f"   C* = {best_C}, attained at {arg_max}")

with open('j3_certificates.json') as f:
    cert = json.load(f)

# 2. Verify 4 primal policies
print("\n2. EXACT PRIMAL VERIFICATION (Fraction only):")
for A in [[0, 1], [0, 2], [0, 3], [1, 2, 3]]:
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
            assert yj >= 0, f"y_{j+1} < 0 at {v} for A={A}"
            if j < L - 1:
                assert yj <= eval_aff(S_0[j], S_vecs[j], v), f"y_{j+1} > S_{j+1} at {v} for A={A}"
            ys.append(yj)
        assert sum(ys) >= eval_aff(d_0, d_vec, v), f"coverage failed at {v} for A={A}"
        cost = sum(c[j] * ys[j] for j in range(L))
        assert cost <= best_C, f"cost {cost} > {best_C} at {v} for A={A}"
        if cost > max_cost:
            max_cost = cost
    assert max_cost == best_C
    print(f"   A={A}: PASS across all {len(verts)} cell vertices (max cost = {max_cost} == C*)")

# 3. Verify 4 dual certificates
print("\n3. EXACT DUAL VERIFICATION (Fraction only):")
expected_N = {
    (2, 3): [0, 1],
    (1, 3): [0, 2],
    (1, 2): [0, 3],
    (0,):   [1, 2, 3],
}
for A in [[2, 3], [1, 3], [1, 2], [0]]:
    entry = cert['dual'][str(A)]
    parsed = []
    sum_mu_C = F(0)
    g_val = F(0)
    n_mult = 0
    for a in entry['atoms']:
        xi = tuple(F(x) for x in a['xi'])
        assert all(F(0) <= x <= F(1) for x in xi) and sum(xi) <= Gamma
        mm = [F(x) for x in a['mu_minus']]
        mp = [F(x) for x in a['mu_plus']]
        mD = F(a['mu_D'])
        mC = F(a['mu_C'])
        assert all(x >= 0 for x in mm) and all(x >= 0 for x in mp) and mD >= 0 and mC >= 0
        n_mult += sum(1 for x in mm if x > 0) + sum(1 for x in mp if x > 0) + (1 if mD > 0 else 0) + (1 if mC > 0 else 0)
        sum_mu_C += mC
        g_val += eval_aff(d_0, d_vec, xi) * mD - sum(eval_aff(S_0[j], S_vecs[j], xi) * mp[j] for j in range(L - 1))
        parsed.append((xi, mm, mp, mD, mC))
    assert sum_mu_C == F(1)
    assert g_val > best_C
    support_N = []
    for k in range(L):
        res_k = []
        for j in range(L):
            s_c = F(0); s_l = [F(0)]*d; s_h = F(0)
            for xi, mm, mp, mD, mC in parsed:
                nu = (mp[j] if j < L - 1 else F(0)) - mm[j] - mD + c[j]*mC
                s_c += nu
                for i in range(d): s_l[i] += xi[i]*nu
                s_h += eval_theta(k, xi)*nu
            assert s_c == 0 and all(x == 0 for x in s_l)
            res_k.append(s_h)
        if k in A:
            assert all(x == 0 for x in res_k)
        if any(x != 0 for x in res_k):
            support_N.append(k)
    assert support_N == expected_N[tuple(A)]
    print(f"   A={A}: PASS ({len(parsed)} support pts, {n_mult} nonzero multipliers), g(mu)={g_val} > {best_C}, N(mu)={support_N}")

# 4. Verify Q(J_3), fractional vertex, integrality gap, and |det M(J_3)| = 3
M_J3 = [
    [F(1), F(1), F(0), F(0)],
    [F(1), F(0), F(1), F(0)],
    [F(1), F(0), F(0), F(1)],
    [F(0), F(1), F(1), F(1)],
]
det_val = det_exact(M_J3)
assert abs(det_val) == F(3)

H_Q = [[-x for x in row] for row in M_J3] + [[-F(1) if i == j else F(0) for j in range(4)] for i in range(4)]
h_Q = [F(-1)]*4 + [F(0)]*4
Q_verts = enumerate_polytope_vertices_exact(H_Q, h_Q)
frac_verts = [v for v in Q_verts if any(x.denominator != 1 for x in v)]
min_lp = min(sum(v) for v in Q_verts)
min_int = min(sum(v) for v in Q_verts if all(x.denominator == 1 for x in v))
gap = min_int / min_lp

print(f"\n4. COVERING POLYHEDRON Q(J_3):")
print(f"   det(M(J_3)) = {det_val} (|det| = {abs(det_val)})")
print(f"   Fractional vertices = {frac_verts}")
print(f"   LP opt = {min_lp}, Integer opt = {min_int}, Integrality gap = {gap}")
assert frac_verts == [(F(2, 3), F(1, 3), F(1, 3), F(1, 3))]
assert min_lp == F(5, 3) and min_int == F(2) and gap == F(6, 5)
print("\nALL EXACT RATIONAL CHECKS FOR J_3 PASSED 100%.")