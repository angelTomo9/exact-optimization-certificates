r"""
Standalone exact rational verifier (ZERO floating point, stdlib only) for the
uniform clutter T_5 = C([5], 4) in MIN-MO-HINGES (L=5, d=3, Gamma=5/2, C*=217):

  U_(5/2) = { xi in [0,1]^3 : xi_1 + xi_2 + xi_3 <= 5/2 }
  d(xi)   = -17 + 25*xi_1 + 10*xi_2 + 10*xi_3
  S_1(xi) = 10*xi_1 + 20*xi_3
  T(xi)   = 50 - 30*xi_1 - 15*xi_2 - 10*xi_3
  S_2(xi) = (1/2) * T(xi)  = 25 - 15*xi_1 - (15/2)*xi_2 - 5*xi_3
  S_3(xi) = (3/10) * T(xi) = 15 - 9*xi_1 - (9/2)*xi_2 - 3*xi_3
  S_4(xi) = (1/5) * T(xi)  = 10 - 6*xi_1 - 3*xi_2 - 2*xi_3
  c       = (8, 10, 21/2, 11, 19),  C* = 217.

Verifies from scratch:
  1. S_j >= 0 on all 10 vertices of U_(5/2), E = {0,1,2,3,4}, C* = 217.
  2. All 10 exact rational primal policies for F_min = C([5], 2).
  3. All 5 exact rational dual certificates for {0}, {1}, {2}, {3}, {4} with g(mu) > 217
     and exact residual supports N(mu) = E \ {i}.
  4. Covering polyhedron Q(T_5): det(J_5 - I_5) = +4 (|det| = 4), unique LP minimizer
     z* = (1/4, 1/4, 1/4, 1/4, 1/4) with LP opt = 5/4 (certified by dual y* = (1/4)*1),
     integer opt tau(T_5) = 2, exact integrality gap = 8/5 = 1.6.
"""

import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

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
    dim = len(H[0])
    verts = set()
    for rows in combinations(range(m), dim):
        x = solve_linear_exact([H[r] for r in rows], [h[r] for r in rows])
        if x is None:
            continue
        if all(sum(H[r][j] * x[j] for j in range(dim)) <= h[r] for r in range(m)):
            verts.add(x)
    return sorted(verts)


# --- Instance ---
d = 3
L = 5
Gamma = F(5, 2)
d_0 = F(-17)
d_vec = [F(25), F(10), F(10)]
S_0 = [F(0), F(25), F(15), F(10)]
S_vecs = [
    [F(10), F(0), F(20)],
    [F(-15), F(-15, 2), F(-5)],
    [F(-9), F(-9, 2), F(-3)],
    [F(-6), F(-3), F(-2)],
]
c = [F(8), F(10), F(21, 2), F(11), F(19)]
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
        r = [F(0)] * d
        r[i] = F(-1)
        H.append(r)
        h.append(F(0))
    for i in range(d):
        r = [F(0)] * d
        r[i] = F(1)
        H.append(r)
        h.append(F(1))
    H.append([F(1)] * d)
    h.append(Gamma)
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


def main():
    # 1. Basics
    H_base, h_base = base_U()
    U_verts = enumerate_polytope_vertices_exact(H_base, h_base)
    assert len(U_verts) == 10
    print("1. INSTANCE BASICS (10 vertices of U_(5/2)):")
    for j in range(L - 1):
        vals = [eval_aff(S_0[j], S_vecs[j], v) for v in U_verts]
        assert min(vals) >= 0
        print(f"   S_{j+1} range = [{min(vals)}, {max(vals)}] (>= 0 PASS)")
    for k in range(L):
        vals = [eval_phi(k, v) for v in U_verts]
        assert min(vals) < 0 < max(vals)
        print(f"   phi_{k} range = [{min(vals)}, {max(vals)}] (active PASS)")

    dc = [c[0]] + [c[k] - c[k - 1] for k in range(1, L)]
    assert all(x > 0 for x in dc)
    # Evaluar C* sobre TODOS los vértices de la partición completa {0,1,2,3,4}
    all_verts = get_partition_vertices([0, 1, 2, 3, 4])
    C_star = max(sum(dc[k] * eval_theta(k, v) for k in range(L)) for v in all_verts)
    assert C_star == F(217)
    max_pts = [v for v in all_verts if sum(dc[k] * eval_theta(k, v) for k in range(L)) == C_star]
    print(f"   C* = {C_star} (attained at {max_pts}, checked across {len(all_verts)} full-partition vertices)")

    cert_path = Path(__file__).resolve().parent / "t5_uniform_certificates.json"
    with open(cert_path, encoding="utf-8") as f:
        cert = json.load(f)

    # 2. Verify all 10 primal policies
    print("\n2. EXACT PRIMAL VERIFICATION (10 pairs in C([5], 2)):")
    for pair in combinations(range(L), 2):
        A = list(pair)
        pol = cert["primal"][str(A)]
        verts = get_partition_vertices(A)
        max_cost = F(0)
        for v in verts:
            thetas = [eval_theta(k, v) for k in A]
            ys = []
            for j in range(L):
                a0 = F(pol[j]["a0"])
                av = [F(x) for x in pol[j]["a"]]
                bv = [F(x) for x in pol[j]["b"]]
                yj = a0 + sum(av[i] * v[i] for i in range(d)) + sum(bv[idx] * thetas[idx] for idx in range(len(A)))
                assert yj >= 0, f"A={A}, v={v}, j={j}: yj={yj} < 0"
                if j < L - 1:
                    assert yj <= eval_aff(S_0[j], S_vecs[j], v), f"A={A}, v={v}, j={j}: yj > S_j"
                ys.append(yj)
            assert sum(ys) >= eval_aff(d_0, d_vec, v), f"A={A}, v={v}: demand fail"
            cost = sum(c[j] * ys[j] for j in range(L))
            assert cost <= C_star, f"A={A}, v={v}: cost={cost} > C*"
            if cost > max_cost:
                max_cost = cost
        assert max_cost == C_star
        print(f"   A={A}: PASS across {len(verts)} cell vertices (max cost = {max_cost})")

    # 3. Verify all 5 dual certificates
    print("\n3. EXACT DUAL VERIFICATION (5 singletons):")
    for i in range(L):
        A = [i]
        entry = cert["dual"][str(A)]
        parsed = []
        sum_mu_C = F(0)
        g_val = F(0)
        n_mult = 0
        for a in entry["atoms"]:
            xi = tuple(F(x) for x in a["xi"])
            assert all(F(0) <= x <= F(1) for x in xi) and sum(xi) <= Gamma
            mm = [F(x) for x in a["mu_minus"]]
            mp = [F(x) for x in a["mu_plus"]]
            mD = F(a["mu_D"])
            mC = F(a["mu_C"])
            assert all(x >= 0 for x in mm) and all(x >= 0 for x in mp) and mD >= 0 and mC >= 0
            n_mult += sum(1 for x in mm if x > 0) + sum(1 for x in mp if x > 0) + (1 if mD > 0 else 0) + (1 if mC > 0 else 0)
            sum_mu_C += mC
            g_val += eval_aff(d_0, d_vec, xi) * mD - sum(eval_aff(S_0[j], S_vecs[j], xi) * mp[j] for j in range(L - 1))
            parsed.append((xi, mm, mp, mD, mC))
        assert sum_mu_C == F(1)
        assert g_val > C_star
        assert g_val == F(entry["g_mu"])
        support_N = []
        for k in range(L):
            res_k = []
            for j in range(L):
                s_c = F(0)
                s_l = [F(0)] * d
                s_h = F(0)
                for xi, mm, mp, mD, mC in parsed:
                    nu = (mp[j] if j < L - 1 else F(0)) - mm[j] - mD + c[j] * mC
                    s_c += nu
                    for dim in range(d):
                        s_l[dim] += xi[dim] * nu
                    s_h += eval_theta(k, xi) * nu
                assert s_c == 0 and all(x == 0 for x in s_l)
                res_k.append(s_h)
            if k == i:
                assert all(x == 0 for x in res_k)
            if any(x != 0 for x in res_k):
                support_N.append(k)
        expected = [k for k in range(L) if k != i]
        assert support_N == expected, f"A={A}: N(mu)={support_N} != {expected}"
        margin = g_val - C_star
        print(
            f"   A={A}: PASS ({len(parsed)} support pts, {n_mult} mults>0), "
            f"g(mu)={g_val} (g-C*={margin} ~ {float(margin):.6f} > 0), N(mu)={support_N}"
        )

    # 4. Exact polyhedron Q(T_5) and integrality gap 8/5 = 1.6
    M = [[F(0) if row == col else F(1) for col in range(L)] for row in range(L)]
    det_val = det_exact(M)
    assert det_val == F(4) and abs(det_val) == F(4)

    y_dual = [F(1, 4)] * L
    for col in range(L):
        assert sum(M[row][col] * y_dual[row] for row in range(L)) == F(1)
    lp_dual_val = sum(y_dual)
    assert lp_dual_val == F(5, 4)

    z_star = tuple(F(1, 4) for _ in range(L))
    for row in range(L):
        assert sum(M[row][col] * z_star[col] for col in range(L)) == F(1)
    assert sum(z_star) == F(5, 4)

    H_Q = [[-x for x in row] for row in M] + [[-F(1) if i == j else F(0) for j in range(L)] for i in range(L)]
    h_Q = [F(-1)] * L + [F(0)] * L
    Q_verts = enumerate_polytope_vertices_exact(H_Q, h_Q)
    frac_verts = [v for v in Q_verts if any(x.denominator != 1 for x in v)]
    assert z_star in frac_verts
    min_lp_verts = [v for v in Q_verts if sum(v) == lp_dual_val]
    assert min_lp_verts == [z_star]
    min_int = min(sum(v) for v in Q_verts if all(x.denominator == 1 for x in v))
    assert min_int == F(2)
    gap = min_int / lp_dual_val
    assert gap == F(8, 5)

    print("\n4. COVERING POLYHEDRON Q(T_5):")
    print(f"   det(J_5 - I_5) = {det_val} (|det| = {abs(det_val)})")
    print(f"   Total vertices of Q(T_5) = {len(Q_verts)} ({len(frac_verts)} fractional)")
    print(f"   Unique LP minimizer z* = {z_star}")
    print(f"   LP opt = {lp_dual_val} (certified by dual y=(1/4,1/4,1/4,1/4,1/4))")
    print(f"   Integer opt tau(T_5) = {min_int}, Integrality gap = {gap} ({float(gap):.4f})")
    print("\nALL EXACT RATIONAL CHECKS FOR T_5 = C([5], 4) PASSED 100%.")


if __name__ == "__main__":
    main()
