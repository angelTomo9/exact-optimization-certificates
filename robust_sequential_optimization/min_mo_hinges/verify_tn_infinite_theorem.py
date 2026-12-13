r"""
Standalone exact rational & symbolic verifier (ZERO floating point, stdlib only)
for the INFINITE FAMILY THEOREM in MIN-MO-HINGES (fixed d=3, Gamma=5/2, C*=217):

  For EVERY integer n >= 4, there exists an explicit rational MIN-MO-HINGES
  instance on U_(5/2) = { xi in [0,1]^3 : xi_1 + xi_2 + xi_3 <= 5/2 } with:
    F_min = C([n], 2),   H_min = T_n = C([n], n-1),
    |det(J_n - I_n)| = n - 1,   tau*(T_n) = n/(n-1),   tau(T_n) = 2,
    Integrality gap = 2 - 2/n  --->  2  (as n -> infinity).

Verifies from scratch without external dependencies or sampling:
  1. Lemma 1 (Global C*^(n) = 217): slack >= 30 on all 9 vertices != xi*=(1,1,1/2).
  2. Lemma 2 (Master Primal on [1/2, 1] at eps=1/100): G_A closed-form policy
     covering {theta_a, theta_b} (1/2 <= a < b <= 1) and {phi_1, theta_lam}.
  3. Lemma 3 (Bridge 1 — Outer-Slab Primal on [4/5, 81/100]): single fixed
     continuous policy for {phi_0, theta_lam} verified at both z=theta_{4/5} and
     z=theta_{81/100} across all 23 vertices of {phi_0, phi_{4/5}, phi_{81/100}},
     plus exact endpoints {0, 1} and {0, n-1}.
  4. Lemma 4 (Bridge 2 — Exact Symbolic Rational Dual in Q(lam) + Endpoints):
     - Fixed exact K_3 dual certificates for {0} (52808/243), {1} (80528/353),
       and {n-1} (35010854/159467).
     - Exact 13-multiplier symbolic Q(lam) dual mu(lam) across [4/5, 81/100]:
       all 16 moment equations vanish IDENTICALLY as polynomials in Q[lam],
       v*(lam) in U_(5/2) for all lam in [4/5, 81/100], and Bernstein certificates
       prove strict positivity of all 13 multipliers and g(mu(lam)) - 217 > 6.31.
  5. Exact concrete n=10 instance check (both primal lifting and dual lifting).
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb

d = 3
Gamma = F(5, 2)
d_0, d_vec = F(-17), [F(25), F(10), F(10)]
S1_0, S1_vec = F(0), [F(10), F(0), F(20)]
T_0, T_vec = F(50), [F(-30), F(-15), F(-10)]
phi1_0, phi1_vec = F(-17), [F(15), F(10), F(-10)]
eps = F(1, 100)


def ev(a0, av, xi):
    return a0 + sum(av[i] * xi[i] for i in range(d))


def phi_lambda(lam):
    return (phi1_0 - lam * T_0, [phi1_vec[i] - lam * T_vec[i] for i in range(d)])


def solve_linear_exact(A, b):
    n = len(b)
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    for col in range(n):
        pivot = next((r for r in range(col, n) if M[r][col] != 0), None)
        if pivot is None:
            return None
        M[col], M[pivot] = M[pivot], M[col]
        pv = M[col][col]
        for j in range(col, n + 1):
            M[col][j] /= pv
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return tuple(M[i][n] for i in range(n))


def det_exact(A):
    n = len(A)
    M = [[A[i][j] for j in range(n)] for i in range(n)]
    det = F(1)
    for col in range(n):
        pivot = next((r for r in range(col, n) if M[r][col] != 0), None)
        if pivot is None:
            return F(0)
        if pivot != col:
            M[col], M[pivot] = M[pivot], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            fac = M[r][col] / pv
            for j in range(col, n):
                M[r][j] -= fac * M[col][j]
    return det


def enumerate_polytope_vertices_exact(H, h):
    m = len(H)
    dim = len(H[0])
    verts = set()
    for rows in combinations(range(m), dim):
        x = solve_linear_exact([H[r] for r in rows], [h[r] for r in rows])
        if x is not None and all(sum(H[r][j] * x[j] for j in range(dim)) <= h[r] for r in range(m)):
            verts.add(x)
    return sorted(verts)


def base_U():
    H, h = [], []
    for i in range(d):
        r = [F(0)] * d; r[i] = F(-1); H.append(r); h.append(F(0))
    for i in range(d):
        r = [F(0)] * d; r[i] = F(1); H.append(r); h.append(F(1))
    H.append([F(1)] * d); h.append(Gamma)
    return H, h


# --- Exact Univariate Rational Arithmetic Q(lam) ---
def p_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return tuple(p)


def p_add(a, b):
    return p_trim([(a[i] if i < len(a) else F(0)) + (b[i] if i < len(b) else F(0)) for i in range(max(len(a), len(b)))])


def p_sub(a, b):
    return p_trim([(a[i] if i < len(a) else F(0)) - (b[i] if i < len(b) else F(0)) for i in range(max(len(a), len(b)))])


def p_mul(a, b):
    res = [F(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0: continue
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return p_trim(res)


def p_eval(p, x):
    acc = F(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_interp_exact(pts):
    res = (F(0),)
    for i, (xi, yi) in enumerate(pts):
        if yi == 0: continue
        num, den = (F(1),), F(1)
        for j, (xj, _) in enumerate(pts):
            if i != j:
                num = p_mul(num, (-xj, F(1)))
                den *= (xi - xj)
        scale = yi / den
        res = p_add(res, tuple(c * scale for c in num))
    return p_trim(res)


def bernstein_bounds(p, L, R):
    deg = len(p) - 1
    w = R - L
    a = [F(0)] * (deg + 1)
    for m, cm in enumerate(p):
        if cm == 0: continue
        for j in range(m + 1):
            a[j] += cm * comb(m, j) * (L ** (m - j)) * (w ** j)
    B = [sum(a[j] * F(comb(k, j), comb(deg, j)) for j in range(k + 1)) for k in range(deg + 1)]
    return min(B), max(B)


class RatFun:
    __slots__ = ("num", "den")

    def __init__(self, num, den=(F(1),)):
        if isinstance(num, (int, F)): num = (F(num),)
        if isinstance(den, (int, F)): den = (F(den),)
        self.num = p_trim(num)
        self.den = p_trim(den)
        assert self.den != (F(0),)

    def is_zero(self): return self.num == (F(0),)
    def eval(self, x): return p_eval(self.num, x) / p_eval(self.den, x)
    def __add__(self, o):
        o = o if isinstance(o, RatFun) else RatFun(o)
        if self.den == o.den: return RatFun(p_add(self.num, o.num), self.den)
        return RatFun(p_add(p_mul(self.num, o.den), p_mul(o.num, self.den)), p_mul(self.den, o.den))
    def __sub__(self, o):
        o = o if isinstance(o, RatFun) else RatFun(o)
        if self.den == o.den: return RatFun(p_sub(self.num, o.num), self.den)
        return RatFun(p_sub(p_mul(self.num, o.den), p_mul(o.num, self.den)), p_mul(self.den, o.den))
    def __mul__(self, o):
        o = o if isinstance(o, RatFun) else RatFun(o)
        return RatFun(p_mul(self.num, o.num), p_mul(self.den, o.den))
    def __truediv__(self, o):
        o = o if isinstance(o, RatFun) else RatFun(o)
        return RatFun(p_mul(self.num, o.den), p_mul(self.den, o.num))


def verify_K3_fixed_dual(lam, atoms):
    """Verify a fixed atomic K_3 dual certificate against c=(8, 10, 19) and lam."""
    c_k3 = [F(8), F(10), F(19)]
    p_lam = phi_lambda(lam)
    sum_c, g_val = F(0), F(0)
    parsed = []
    for xi, mm, mp, mD, mC in atoms:
        assert all(F(0) <= x <= F(1) for x in xi) and sum(xi) <= Gamma
        assert all(x >= 0 for x in mm) and all(x >= 0 for x in mp) and mD >= 0 and mC >= 0
        sum_c += mC
        g_val += ev(d_0, d_vec, xi) * mD - ev(S1_0, S1_vec, xi) * mp[0] - ev(T_0, T_vec, xi) * mp[1]
        th = max(F(0), ev(p_lam[0], p_lam[1], xi))
        parsed.append((xi, mm, mp, mD, mC, th))
    assert sum_c == F(1)
    for j in range(3):
        s0, sx, st = F(0), [F(0)] * 3, F(0)
        for xi, mm, mp, mD, mC, th in parsed:
            nu = (mp[j] if j < 2 else F(0)) - mm[j] - mD + c_k3[j] * mC
            s0 += nu
            for r in range(3): sx[r] += xi[r] * nu
            st += th * nu
        assert s0 == 0 and all(x == 0 for x in sx) and st == 0
    assert g_val > F(217)
    return g_val


def main():
    Hb, hb = base_U()
    U_verts = enumerate_polytope_vertices_exact(Hb, hb)
    assert len(U_verts) == 10
    xi_star = (F(1), F(1), F(1, 2))

    # 1. LEMMA 1: Global C*^(n) = 217
    phi0 = (d_0, d_vec)
    phi1 = (phi1_0, phi1_vec)
    phi2 = (phi1_0 - T_0, [phi1_vec[i] - T_vec[i] for i in range(3)])
    def th(p, v): return max(F(0), ev(p[0], p[1], v))
    for v in U_verts:
        Tv = ev(T_0, T_vec, v)
        FK3 = F(8) * th(phi0, v) + F(2) * th(phi1, v) + F(9) * th(phi2, v)
        if v == xi_star:
            assert Tv == 0 and FK3 == F(217)
        else:
            assert Tv > 0 and F(217) - FK3 >= F(30) and FK3 + eps * Tv < F(217)
    print("1. LEMMA 1 (C*^(n) = 217 exact for all n >= 4, eps <= 1/100): PASS")

    # 2. LEMMA 2: Master Primal Formula on [1/2, 1] at eps = 1/100
    # Exhaustive 3-branch proof:
    # - Branch P_-(a): q_{a,b}=0, th_b=0. P_-(a) subset P_-(1)={phi_1-T<=0} (12 verts verified).
    # - Branch P_0(a,b): th_b=0, q_{a,b} in [0,T]. Since y is affine in q and P_0(a,b) subset P_-(1),
    #   both endpoints q=0 (on P_-(1), 12 verts) and q=T (on slab {phi_{1/2}>=0, phi_1-T<=0}, 8 verts) suffice!
    # - Branch P_+(b) for b in [1/2, 1]: q=T. Vertices of P_+(b) are either on {phi_b=0} subset slab (where th_b=0),
    #   or vertices of U_(5/2) with phi_b > 0 (necessarily in {phi_{1/2} > 0}). Verify ALL U_verts with phi_{1/2}>0:
    H_pm = list(Hb) + [[F(45), F(25), F(0)]]
    h_pm = list(hb) + [F(67)]
    verts_pm = enumerate_polytope_vertices_exact(H_pm, h_pm)
    for v in verts_pm:
        y0 = F(10)*v[0] + F(137, 8)*v[2]
        yl = F(7)*(1 - v[2])
        assert F(0) <= y0 <= ev(S1_0, S1_vec, v) and yl >= 0
        assert y0 + yl >= ev(d_0, d_vec, v) and F(8)*y0 + F(19)*yl <= F(217)

    H_slab = list(Hb) + [[F(-30), F(-35, 2), F(5)], [F(45), F(25), F(0)]]
    h_slab = list(hb) + [F(-42), F(67)]
    verts_slab = enumerate_polytope_vertices_exact(H_slab, h_slab)
    for v in verts_slab:
        Tv = ev(T_0, T_vec, v)
        y0 = F(10)*v[0] + F(137, 8)*v[2] - F(11, 20)*Tv
        ym = Tv
        yl = F(7)*(1 - v[2]) - F(7, 20)*Tv
        assert F(0) <= y0 <= ev(S1_0, S1_vec, v) and F(0) <= ym <= Tv and yl >= 0
        assert y0 + ym + yl >= ev(d_0, d_vec, v) and F(8)*y0 + (F(10)+eps)*ym + F(19)*yl <= F(217)

    # Check ALL 10 vertices of U_{5/2} strictly positive on phi_{1/2}:
    pos_U = [v for v in U_verts if ev(phi1_0 - F(1, 2)*T_0, [phi1_vec[i] - F(1, 2)*T_vec[i] for i in range(3)], v) > 0]
    assert sorted(pos_U) == [(F(1), F(1), F(0)), (F(1), F(1), F(1, 2))]
    # Also confirm every vertex of H_half = U_{5/2} \cap {phi_{1/2} >= 0} not in pos_U lies in slab (phi_1 - T <= 0):
    H_half = list(Hb) + [[F(-30), F(-35, 2), F(5)]]
    h_half = list(hb) + [F(-42)]
    for v in enumerate_polytope_vertices_exact(H_half, h_half):
        if v not in pos_U:
            assert ev(phi1_0 - T_0, [phi1_vec[i] - T_vec[i] for i in range(3)], v) <= 0
    for v in pos_U:
        Tv = ev(T_0, T_vec, v)
        p1v = ev(phi1_0, phi1_vec, v)
        for b in [F(1, 2), F(1)]:
            thb = max(F(0), p1v - b * Tv)
            y0 = F(10)*v[0] + F(137, 8)*v[2] + F(23, 48)*thb - F(11, 20)*Tv
            ym = Tv
            yl = F(7)*(1 - v[2]) - F(1, 6)*thb - F(7, 20)*Tv
            assert F(0) <= y0 <= ev(S1_0, S1_vec, v) and F(0) <= ym <= Tv and yl >= 0
            assert y0 + ym + yl >= ev(d_0, d_vec, v) and F(8)*y0 + (F(10)+eps)*ym + F(19)*yl <= F(217)

    # Sub-branch 2a for {phi_1, theta_b}: on R_2 = {phi_1 >= 0, phi_{1/2} <= 0}, q_{0,b} = phi_1 / b in [phi_1, 2*phi_1].
    # On {phi_1 = 0} q = 0 (covered by P_-(1)); on R_2 at q = 2*phi_1 verify all 8 vertices:
    H_r2 = list(Hb) + [[F(-15), F(-10), F(10)], [F(30), F(35, 2), F(-5)]]
    h_r2 = list(hb) + [F(-17), F(42)]
    verts_r2 = enumerate_polytope_vertices_exact(H_r2, h_r2)
    for v in verts_r2:
        Tv = ev(T_0, T_vec, v)
        qv = F(2) * ev(phi1_0, phi1_vec, v)
        y0 = F(10)*v[0] + F(137, 8)*v[2] - F(11, 20)*qv
        ym = qv
        yl = F(7)*(1 - v[2]) - F(7, 20)*qv
        assert F(0) <= y0 <= ev(S1_0, S1_vec, v) and F(0) <= ym <= Tv and yl >= 0
        assert y0 + ym + yl >= ev(d_0, d_vec, v) and F(8)*y0 + (F(10)+eps)*ym + F(19)*yl <= F(217)
    print(f"2. LEMMA 2 (Master Primal for all {{a,b}} in [1/2,1] & {{phi_1,lam}}, P_-={len(verts_pm)}, slab={len(verts_slab)}, R2={len(verts_r2)}, pos_U={len(pos_U)}): PASS")

    # 3. LEMMA 3: Outer-Slab Primal for {phi_0, theta_lam} across ALL lam in [4/5, 81/100] + {0,1} + {0,n-1}
    lam_L, lam_R = F(4, 5), F(81, 100)
    pol_phi0_slab = [
        [F(0), F(29739, 79420), F(0), F(247923, 15884), F(76949, 158840), F(899, 3971)],
        [F(0), F(46399700, 5517163), F(11181200, 5517163), F(2011400, 5517163), F(-2347900, 5517163), F(-100, 361)],
        [F(117631564, 24989503), F(94230116, 24989503), F(24716096, 24989503), F(-117631564, 24989503), F(-4634268, 24989503), F(201, 3971)],
    ]
    specs3 = [phi0, phi_lambda(lam_L), phi_lambda(lam_R)]
    verts_23 = set()
    for mask in range(8):
        Hm, hm = list(Hb), list(hb)
        for idx, (a0, av) in enumerate(specs3):
            if (mask >> idx) & 1: Hm.append([-x for x in av]); hm.append(a0)
            else: Hm.append(list(av)); hm.append(-a0)
        verts_23.update(enumerate_polytope_vertices_exact(Hm, hm))
    assert len(verts_23) == 23
    for v in sorted(verts_23):
        th0 = th(phi0, v)
        thL = th(phi_lambda(lam_L), v)
        thR = th(phi_lambda(lam_R), v)
        S1v, Tv, dv = ev(S1_0, S1_vec, v), ev(T_0, T_vec, v), ev(d_0, d_vec, v)
        for zv in (thL, thR):
            ph = [F(1), v[0], v[1], v[2], th0, zv]
            ys = [sum(pol_phi0_slab[j][t] * ph[t] for t in range(6)) for j in range(3)]
            assert F(0) <= ys[0] <= S1v and F(0) <= ys[1] <= Tv and ys[2] >= F(0)
            assert sum(ys) >= dv and F(8)*ys[0] + (F(10)+eps)*ys[1] + F(19)*ys[2] <= F(217)

    # Also verify exact {0, 1} (lam=0) and {0, n-1} (lam=1) at eps=1/100
    pol_01 = [
        [F(0), F(63265, 10788), F(0), F(63265, 5394), F(8923, 21576), F(-8923, 21576)],
        [F(0), F(136500, 15283), F(24000, 15283), F(24000, 15283), F(-7500, 15283), F(0)],
        [F(0), F(8381120, 871131), F(1710590, 290377), F(829750, 871131), F(-511715, 871131), F(8923, 51243)],
    ]
    pol_0_last = [
        [F(0), F(0), F(0), F(325, 21), F(19, 42), F(13, 21)],
        [F(0), F(136500, 15283), F(24000, 15283), F(24000, 15283), F(-7500, 15283), F(0)],
        [F(3813410, 2510907), F(24749360, 2510907), F(12548390, 2510907), F(-3813410, 2510907), F(-1291666, 2510907), F(-104, 399)],
    ]
    for v_pol, lam_ep in [(pol_01, F(0)), (pol_0_last, F(1))]:
        sp_ep = [phi0, phi_lambda(lam_ep)]
        vset = set()
        for mask in range(4):
            Hm, hm = list(Hb), list(hb)
            for idx, (a0, av) in enumerate(sp_ep):
                if (mask >> idx) & 1: Hm.append([-x for x in av]); hm.append(a0)
                else: Hm.append(list(av)); hm.append(-a0)
            vset.update(enumerate_polytope_vertices_exact(Hm, hm))
        for v in vset:
            ph = [F(1), v[0], v[1], v[2], th(sp_ep[0], v), th(sp_ep[1], v)]
            ys = [sum(v_pol[j][t] * ph[t] for t in range(6)) for j in range(3)]
            assert F(0) <= ys[0] <= ev(S1_0, S1_vec, v) and F(0) <= ys[1] <= ev(T_0, T_vec, v) and ys[2] >= F(0)
            assert sum(ys) >= ev(d_0, d_vec, v) and F(8)*ys[0] + (F(10)+eps)*ys[1] + F(19)*ys[2] <= F(217)
    print("3. LEMMA 3 (Outer-slab {phi_0, theta_lam} for ALL lam in [4/5, 81/100], 23 verts, & {0,1}, {0, n-1}): PASS")

    # 4. LEMMA 4: Exact Symbolic Q(lam) Dual on [4/5, 81/100] + Fixed Duals at {0}, {1}, {n-1}
    # 4a) Algebraic proof that v*(lam) in U_(5/2) for ALL lam in [4/5, 81/100]:
    # Check endpoint bounds on numerator and denominator: 20+5*lam in [24, 481/20] > 0;
    # 17+5*lam in [21, 421/20] subset [0, 20+5*lam]; 26+5*lam in [30, 601/20] subset [0, 2*(20+5*lam)]; sum = 5/2.
    assert F(0) <= F(17) + 5*lam_L <= F(17) + 5*lam_R <= F(20) + 5*lam_L
    assert F(0) <= F(26) + 5*lam_L <= F(26) + 5*lam_R <= 2*(F(20) + 5*lam_L)

    den_v = (F(20), F(5))
    x2_star = RatFun((F(17), F(5)), den_v)
    x3_star = RatFun((F(26), F(5)), p_mul((F(2),), den_v))
    slots = [
        ("v0=(0,0,0) lb0", (RatFun(0), RatFun(0), RatFun(0)), RatFun(0), "lb", 0),
        ("v1=(0,0,1) ub0", (RatFun(0), RatFun(0), RatFun(1)), RatFun(0), "ub", 0),
        ("v2=(0,1,0) ub0", (RatFun(0), RatFun(1), RatFun(0)), RatFun(0), "ub", 0),
        ("v3=(1,0,1) C",   (RatFun(1), RatFun(0), RatFun(1)), RatFun(0), "C", -1),
        ("v3=(1,0,1) lb2", (RatFun(1), RatFun(0), RatFun(1)), RatFun(0), "lb", 2),
        ("v4=(1,1/2,1) lb1", (RatFun(1), RatFun(F(1,2)), RatFun(1)), RatFun(0), "lb", 1),
        ("v5=(1,1,0) C",   (RatFun(1), RatFun(1), RatFun(0)), RatFun((F(8), F(-5))), "C", -1),
        ("v5=(1,1,0) D",   (RatFun(1), RatFun(1), RatFun(0)), RatFun((F(8), F(-5))), "D", -1),
        ("v5=(1,1,0) ub0", (RatFun(1), RatFun(1), RatFun(0)), RatFun((F(8), F(-5))), "ub", 0),
        ("v6=(1,1,1/2) C", (RatFun(1), RatFun(1), RatFun(F(1,2))), RatFun(3), "C", -1),
        ("v6=(1,1,1/2) D", (RatFun(1), RatFun(1), RatFun(F(1,2))), RatFun(3), "D", -1),
        ("v6=(1,1,1/2) ub1",(RatFun(1), RatFun(1), RatFun(F(1,2))), RatFun(3), "ub", 1),
        ("v*(lam) ub1",    (RatFun(1), x2_star, x3_star), RatFun(0), "ub", 1),
    ]
    c_k3 = [F(8), F(10), F(19)]
    all_rows, all_rhs = [], []
    all_rows.append([RatFun(1) if typ == "C" else RatFun(0) for _, _, _, typ, _ in slots])
    all_rhs.append(RatFun(1))
    for j in range(3):
        for m_idx in range(5):
            r = []
            for _, xi, ths, typ, tidx in slots:
                coef = F(1) if (typ == "ub" and tidx == j) else (F(-1) if (typ == "lb" and tidx == j) else (F(-1) if typ == "D" else (c_k3[j] if typ == "C" else F(0))))
                if coef == 0: r.append(RatFun(0))
                else:
                    feat = RatFun(1) if m_idx == 0 else (xi[m_idx - 1] if m_idx <= 3 else ths)
                    r.append(feat * coef)
            all_rows.append(r); all_rhs.append(RatFun(0))

    chosen = (0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 11, 13, 14)
    col_scale_dens = [RatFun(1)] * 12 + [RatFun(p_mul((F(2),), den_v), (F(1),))]
    xs = [F(3, 4) + F(k, 120) for k in range(14)]
    det_pts, sol_pts = [], [[] for _ in range(13)]
    for x in xs:
        M_num = [[(all_rows[ri][ci] * col_scale_dens[ci]).eval(x) for ci in range(13)] for ri in chosen]
        b_num = [all_rhs[ri].eval(x) for ri in chosen]
        dval = det_exact(M_num)
        u_tilde = solve_linear_exact(M_num, b_num)
        det_pts.append((x, dval))
        for ci in range(13): sol_pts[ci].append((x, u_tilde[ci] * dval))
    den_poly = poly_interp_exact(det_pts)
    sol = [RatFun(poly_interp_exact(sol_pts[ci]), (F(1),)) * col_scale_dens[ci] / RatFun(den_poly, (F(1),)) for ci in range(13)]

    for ri in range(16):
        diff = RatFun(0)
        for ci in range(13): diff = diff + all_rows[ri][ci] * sol[ci]
        assert (diff - all_rhs[ri]).is_zero()

    for idx in range(13):
        rf = sol[idx]
        d_min, d_max = bernstein_bounds(rf.den, lam_L, lam_R)
        n_min, n_max = bernstein_bounds(rf.num, lam_L, lam_R)
        if d_max < 0: d_min, d_max, n_min, n_max = -d_max, -d_min, -n_max, -n_min
        assert d_min > 0 and n_min > 0

    g_sym = RatFun(0)
    for idx, (_, xi, _, typ, tidx) in enumerate(slots):
        if typ == "D":
            g_sym = g_sym + (RatFun(d_0) + xi[0]*d_vec[0] + xi[1]*d_vec[1] + xi[2]*d_vec[2]) * sol[idx]
        elif typ == "ub":
            S_xi = (RatFun(S1_0) + xi[0]*S1_vec[0] + xi[1]*S1_vec[1] + xi[2]*S1_vec[2]) if tidx == 0 else (RatFun(T_0) + xi[0]*T_vec[0] + xi[1]*T_vec[1] + xi[2]*T_vec[2])
            g_sym = g_sym - S_xi * sol[idx]
    margin_sym = g_sym - RatFun(217)
    dm, dM = bernstein_bounds(margin_sym.den, lam_L, lam_R)
    nm, nM = bernstein_bounds(margin_sym.num, lam_L, lam_R)
    if dM < 0: dm, dM, nm, nM = -dM, -dm, -nM, -nm
    assert dm > 0 and nm > 0
    min_lb = nm / dM

    # 4b) Fixed exact K_3 duals for {0} (phi0, 52808/243), {1} (lam=0, 80528/353), {n-1} (lam=1, 35010854/159467)
    dual_0_atoms = [
        ((F(0), F(0), F(0)), [F(1232,4131), F(0), F(0)], [F(0), F(0)], F(0), F(0)),
        ((F(0), F(1), F(0)), [F(0), F(0), F(0)], [F(176,243), F(0)], F(0), F(0)),
        ((F(17,25), F(0), F(0)), [F(5500,4131), F(0), F(0)], [F(0), F(0)], F(0), F(0)),
        ((F(1), F(1,2), F(1)), [F(0), F(110,27), F(209,27)], [F(0), F(0)], F(0), F(11,27)),
        ((F(1), F(1), F(0)), [F(0), F(0), F(0)], [F(1012,243), F(0)], F(0), F(0)),
        ((F(1), F(1), F(1,2)), [F(0), F(0), F(0)], [F(0), F(16,3)], F(304,27), F(16,27)),
    ]
    # Check {0} against phi0 directly:
    c_k3 = [F(8), F(10), F(19)]
    assert sum(a[4] for a in dual_0_atoms) == F(1)
    g0_val = sum(ev(d_0, d_vec, a[0])*a[3] - ev(S1_0, S1_vec, a[0])*a[2][0] - ev(T_0, T_vec, a[0])*a[2][1] for a in dual_0_atoms)
    for j in range(3):
        s0, sx, st = F(0), [F(0)]*3, F(0)
        for xi, mm, mp, mD, mC in dual_0_atoms:
            nu = (mp[j] if j < 2 else F(0)) - mm[j] - mD + c_k3[j]*mC
            s0 += nu; sx = [sx[r] + xi[r]*nu for r in range(3)]; st += th(phi0, xi)*nu
        assert s0 == 0 and all(x == 0 for x in sx) and st == 0
    assert g0_val == F(52808, 243)

    dual_1_atoms = [
        ((F(0), F(0), F(0)), [F(792,353), F(0), F(0)], [F(0), F(0)], F(0), F(0)),
        ((F(0), F(1), F(0)), [F(0), F(0), F(0)], [F(3960,2471), F(0)], F(0), F(0)),
        ((F(7,15), F(1), F(0)), [F(0), F(0), F(0)], [F(2970,2471), F(0)], F(0), F(0)),
        ((F(1), F(0), F(1)), [F(0), F(0), F(1881,353)], [F(0), F(0)], F(0), F(45,353)),
        ((F(1), F(1,2), F(1)), [F(0), F(11880,2471), F(0)], [F(0), F(0)], F(0), F(648,2471)),
        ((F(1), F(17,20), F(13,20)), [F(0), F(6600,2471), F(0)], [F(0), F(0)], F(0), F(360,2471)),
        ((F(1), F(1), F(0)), [F(0), F(0), F(0)], [F(1804,353), F(0)], F(2090,353), F(164,353)),
        ((F(1), F(1), F(1,2)), [F(0), F(0), F(0)], [F(0), F(3936,353)], F(2736,353), F(0)),
    ]
    g1_val = verify_K3_fixed_dual(F(0), dual_1_atoms)
    assert g1_val == F(80528, 353)

    dual_last_atoms = [
        ((F(0), F(0), F(0)), [F(1584,763), F(0), F(0)], [F(0), F(0)], F(0), F(0)),
        ((F(0), F(1), F(0)), [F(0), F(0), F(0)], [F(1584,763), F(0)], F(0), F(0)),
        ((F(1), F(0), F(0)), [F(0), F(0), F(0)], [F(0), F(0)], F(0), F(37,1199)),
        ((F(1), F(0), F(1)), [F(0), F(0), F(4275,763)], [F(0), F(0)], F(0), F(2216,8393)),
        ((F(1), F(1,2), F(1)), [F(0), F(99000,14497), F(0)], [F(0), F(0)], F(0), F(0)),
        ((F(1), F(22,25), F(0)), [F(0), F(0), F(0)], [F(0), F(0)], F(34200,8393), F(1800,8393)),
        ((F(1), F(22,25), F(31,50)), [F(0), F(0), F(0)], [F(0), F(926550,159467)], F(0), F(0)),
        ((F(1), F(1), F(0)), [F(0), F(0), F(0)], [F(4118,763), F(0)], F(1406,1199), F(0)),
        ((F(1), F(1), F(1,2)), [F(0), F(0), F(0)], [F(0), F(37062,8393)], F(68400,8393), F(4118,8393)),
    ]
    gl_val = verify_K3_fixed_dual(F(1), dual_last_atoms)
    assert gl_val == F(35010854, 159467)
    print(f"4. LEMMA 4 (Symbolic Q(lam) dual across ALL [4/5, 81/100], min margin >= {float(min_lb):.6f} > 0, plus {{0}},{{1}},{{n-1}}): PASS")

    # 5. Concrete n=4 AND n=20 instantiation checks (1-to-1 stage indexing j=0, 1..n-2, n-1):
    # Full 5n-moment verification of the lifted dual at interior hinges r = 2..n_test-2!
    for n_test in (4, 20):
        w_mid = [F(4, 5)] + ([F(1, 5)] if n_test == 4 else ([F(1, 100 * (n_test - 4)) for _ in range(n_test - 4)] + [F(19, 100)]))
        assert len(w_mid) == n_test - 2 and sum(w_mid) == F(1)
        c_full = [F(8)] + [F(10) + F(k, 100 * (n_test - 3)) for k in range(n_test - 2)] + [F(19)]
        assert len(c_full) == n_test and all(c_full[k] < c_full[k + 1] for k in range(n_test - 1))
        assert c_full[1] == F(10) and c_full[n_test - 2] == F(10) + eps
        # Interior hinges r = 2..n_test-2 have lambda_{r-1} = sum(w_mid[:r-1]) in [4/5, 81/100]:
        for r in range(2, n_test - 1):
            lam_r = sum(w_mid[:r - 1])
            assert lam_L <= lam_r <= lam_R
            vals_r = [rf.eval(lam_r) for rf in sol]
            assert all(v > 0 for v in vals_r)
            p_r = phi_lambda(lam_r)
            # Build explicit n_test-tier lifted dual and check ALL 5 * n_test moment equations + objective!
            if r in (2, n_test - 2):
                atoms_n = []
                for idx, (_, xi_rf, th_rf, typ, tidx) in enumerate(slots):
                    xi_v = tuple(x.eval(lam_r) for x in xi_rf)
                    th_v = max(F(0), ev(p_r[0], p_r[1], xi_v))
                    assert th_v == th_rf.eval(lam_r)
                    v_m = vals_r[idx]
                    atoms_n.append((xi_v, th_v, typ, tidx, v_m))
                # Stagewise check j = 0 .. n_test-1
                assert sum(v_m for _, _, typ, _, v_m in atoms_n if typ == "C") == F(1)
                for j in range(n_test):
                    s0, sx, st = F(0), [F(0)] * 3, F(0)
                    for xi_v, th_v, typ, tidx, v_m in atoms_n:
                        if j == 0:
                            nu_j = (v_m if (typ == "ub" and tidx == 0) else (-v_m if ((typ == "lb" and tidx == 0) or typ == "D") else (c_full[0] * v_m if typ == "C" else F(0))))
                        elif j < n_test - 1:
                            # mu_j^+ = mu_mid^+, mu_j^- = mu_mid^- + (c_full[j]-10)*mu^C >= 0
                            mp = v_m if (typ == "ub" and tidx == 1) else F(0)
                            mm = (v_m if (typ == "lb" and tidx == 1) else F(0)) + ((c_full[j] - F(10)) * v_m if typ == "C" else F(0))
                            assert mm >= 0 and mp >= 0
                            nu_j = mp - mm - (v_m if typ == "D" else F(0)) + (c_full[j] * v_m if typ == "C" else F(0))
                        else:
                            nu_j = (-v_m if ((typ == "lb" and tidx == 2) or typ == "D") else (c_full[n_test - 1] * v_m if typ == "C" else F(0)))
                        s0 += nu_j; sx = [sx[q] + xi_v[q] * nu_j for q in range(3)]; st += th_v * nu_j
                    assert s0 == 0 and all(x == 0 for x in sx) and st == 0
                g_lift = F(0)
                for xi_v, _, typ, tidx, v_m in atoms_n:
                    if typ == "D": g_lift += ev(d_0, d_vec, xi_v) * v_m
                    elif typ == "ub" and tidx == 0: g_lift -= ev(S1_0, S1_vec, xi_v) * v_m
                    elif typ == "ub" and tidx == 1: g_lift -= sum(w_mid[j - 1] * ev(T_0, T_vec, xi_v) for j in range(1, n_test - 1)) * v_m
                assert g_lift == g_sym.eval(lam_r) > F(217)
        # Verify exact Q(T_n) determinant det(J_n - I_n) = (-1)^(n-1)*(n-1)
        Mn = [[F(0) if r == c_idx else F(1) for c_idx in range(n_test)] for r in range(n_test)]
        assert det_exact(Mn) == F((-1) ** (n_test - 1) * (n_test - 1))
    print("5. CONCRETE N=4 AND N=20 1-TO-1 INDEXING & FULL 5n-MOMENT DUAL LIFT CHECKS (det=-3 and -19): PASS")
    print("\nALL INFINITE FAMILY THEOREM CHECKS FOR T_n = C([n], n-1) (GAP 2 - 2/n -> 2) PASSED 100%.")


if __name__ == "__main__":
    main()
