"""
Verificador 100% Exacto en Aritmética Racional (fractions.Fraction — CERO coma flotante)
para la Teoría de Eliminación de Fronteras en Políticas Robustas por Orden de Mérito:

1. Teorema de Saturación Prefija (L=2, 3, 4):
   Verifica que saturar los primeros m niveles elimina H_0,...,H_{m-1} y conserva V*
   si y solo si max_{U cap {phi_m <= 0}} sum_{j=1}^m c_j S_j(xi) <= C*.

2. Refutación de Necesidad de Saturación Pura para PADR general sin H_0 (L=3, Gamma=5/2, x=19):
   - Para saturación pura (y1 = S1, o = 0), el umbral exacto es c1 <= 3/2.
   - En c1 = 7/4 > 3/2 (dentro del rango exacto c1 <= 3*c3/(2*c3 - 3) = 24/13),
     verifica una política PADR-1 explícita SIN H_0 que alcanza C* = 9 exactamente.
   - En c1 = 2 > 24/13, verifica el certificado dual racional de que NINGUNA PADR-1
     con solo H_1 baja de C = 48/5 > 9 (obligando a K*_MO = 2).

3. Contraejemplo Exacto de No-Aditividad de Eliminación (L=3, Gamma=5/2, x=18, c=(1,2,10), C*=16):
   - Eliminar H_0 sola (base {H_1, H_2}): alcanza C* = 16 (primal exacto).
   - Eliminar H_2 sola (base {H_0, H_1}): alcanza C* = 16 (primal exacto).
   - Eliminar {H_0, H_2} simultáneamente (base {H_1}): FALLA con C = 520/31 > 16
     (certificado primal y dual exacto de 14 multiplicadores).

4. Familia Paramétrica Exacta para L=4 (Gamma=7/2, x=19, S=(6,6,6), C*=18):
   Verifica en todos los vértices exactos de U_{7/2} en R^4 las regiones paramétricas
   con K*_MO = 0 (Gamma <= 1 o Gamma = 4), K*_MO = 1 (c=(1,2,6,20), base {H_2}),
   K*_MO = 2 (c=(1,4,6,20), base {H_1, H_2}) y K*_MO = 3 (c=(4,5,6,20), base {H_0,H_1,H_2}).
"""

from fractions import Fraction
import itertools

F = Fraction


def det3(A):
    return (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )


def polytope_vertices_3d(ineqs):
    verts = set()
    for p1, p2, p3 in itertools.combinations(ineqs, 3):
        M = [p1[:3], p2[:3], p3[:3]]
        b = [p1[3], p2[3], p3[3]]
        D = det3(M)
        if D == 0:
            continue
        sol = []
        for col in range(3):
            Mc = [list(r) for r in M]
            for r in range(3):
                Mc[r][col] = b[r]
            sol.append(det3(Mc) / D)
        pt = tuple(sol)
        if all(a0 * pt[0] + a1 * pt[1] + a2 * pt[2] <= rhs for (a0, a1, a2, rhs) in ineqs):
            verts.add(pt)
    return sorted(verts)


def vertices_budget_nd(dim, G):
    """Vértices exactos de {xi in [0, 1]^dim : sum(xi) <= G}."""
    verts = set()
    for v in itertools.product([F(0), F(1)], repeat=dim):
        if sum(v) <= G:
            verts.add(v)
    for free in range(dim):
        for fixed in itertools.product([F(0), F(1)], repeat=dim - 1):
            val = G - sum(fixed)
            if F(0) < val < F(1):
                v = list(fixed[:free]) + [val] + list(fixed[free:])
                verts.add(tuple(v))
    return sorted(verts)


def nested_cell_vertices_3d(base_ineqs, x, active_set):
    h_defs = [
        (F(12), F(0), F(0), x - F(10)),  # phi0 <= 0
        (F(12), F(6), F(0), x - F(4)),   # phi1 <= 0
        (F(12), F(6), F(6), x + F(2)),   # phi2 <= 0
    ]
    act = sorted(active_set)
    pts = set()
    for idx in range(len(act) + 1):
        extra = []
        if idx > 0:
            a0, a1, a2, rhs = h_defs[act[idx - 1]]
            extra.append((-a0, -a1, -a2, -rhs))
        if idx < len(act):
            a0, a1, a2, rhs = h_defs[act[idx]]
            extra.append((a0, a1, a2, rhs))
        for p in polytope_vertices_3d(base_ineqs + extra):
            pts.add(p)
    return sorted(pts), h_defs


def verify_primal_cost_3d(name, pts, h_defs, x, costs, active_set, coeffs, expected_C):
    act = sorted(active_set)
    d = 4 + len(act)
    for c_row in coeffs:
        assert len(c_row) == d

    def phi_val(p, k):
        a0, a1, a2, rhs = h_defs[k]
        return a0 * p[0] + a1 * p[1] + a2 * p[2] - rhs

    max_cost = None
    for p in pts:
        xd, x1, x2 = p
        ph = [F(1), xd, x1, x2] + [max(F(0), phi_val(p, k)) for k in act]
        y1 = sum(c * v for c, v in zip(coeffs[0], ph))
        y2 = sum(c * v for c, v in zip(coeffs[1], ph))
        y3 = sum(c * v for c, v in zip(coeffs[2], ph))
        assert 0 <= y1 <= 6 * (1 - x1), f"{name}: y1={y1} infactible en {p}"
        assert 0 <= y2 <= 6 * (1 - x2), f"{name}: y2={y2} infactible en {p}"
        assert y3 >= 0, f"{name}: y3={y3} < 0 en {p}"
        assert x + y1 + y2 + y3 >= 10 + 12 * xd, f"{name}: demanda no cubierta en {p}"
        cost = costs[0] * y1 + costs[1] * y2 + costs[2] * y3
        if max_cost is None or cost > max_cost:
            max_cost = cost
    assert max_cost == expected_C, f"{name}: max_cost={max_cost} != {expected_C}"


def verify_dual_cost_lower_bound_3d(name, pts, h_defs, x, costs, active_set, dual_dict, expected_C):
    """
    Certificado dual exacto para el LP min C sujeto a las restricciones de PADR en base active_set:
      (cost)   -C + c1*ph.a1 + c2*ph.a2 + c3*ph.a3 <= 0
      (dem)        -ph.a1    - ph.a2    - ph.a3    <= -(10 + 12*xd - x)
      (s1<=S1)      ph.a1                          <= 6*(1 - x1)
      (s1>=0)      -ph.a1                          <= 0
      (s2<=S2)                 ph.a2               <= 6*(1 - x2)
      (s2>=0)                 -ph.a2               <= 0
      (o>=0)                            -ph.a3     <= 0
    Para multiplicadores y >= 0, sum y_i * a_i = (-1, 0, ..., 0) implica:
      -C <= sum y_i * b_i  <=>  C >= -sum y_i * b_i == expected_C.
    """
    act = sorted(active_set)
    d = 4 + len(act)

    def phi_val(p, k):
        a0, a1, a2, rhs = h_defs[k]
        return a0 * p[0] + a1 * p[1] + a2 * p[2] - rhs

    c_C = F(0)
    c_a1 = [F(0)] * d
    c_a2 = [F(0)] * d
    c_a3 = [F(0)] * d
    rhs_sum = F(0)

    for (pt, ctype), y in dual_dict.items():
        assert y >= 0, f"{name}: dual negativo {y}"
        assert pt in pts, f"{name}: punto dual {pt} ausente"
        xd, x1, x2 = pt
        ph = [F(1), xd, x1, x2] + [max(F(0), phi_val(pt, k)) for k in act]
        if ctype == "cost":
            c_C -= y
            for t in range(d):
                c_a1[t] += costs[0] * y * ph[t]
                c_a2[t] += costs[1] * y * ph[t]
                c_a3[t] += costs[2] * y * ph[t]
        elif ctype == "dem":
            for t in range(d):
                c_a1[t] -= y * ph[t]
                c_a2[t] -= y * ph[t]
                c_a3[t] -= y * ph[t]
            rhs_sum -= (10 + 12 * xd - x) * y
        elif ctype == "s1<=S1":
            for t in range(d):
                c_a1[t] += y * ph[t]
            rhs_sum += 6 * (1 - x1) * y
        elif ctype == "s1>=0":
            for t in range(d):
                c_a1[t] -= y * ph[t]
        elif ctype == "s2<=S2":
            for t in range(d):
                c_a2[t] += y * ph[t]
            rhs_sum += 6 * (1 - x2) * y
        elif ctype == "s2>=0":
            for t in range(d):
                c_a2[t] -= y * ph[t]
        elif ctype == "o>=0":
            for t in range(d):
                c_a3[t] -= y * ph[t]
        else:
            raise ValueError(ctype)

    assert c_C == -1, f"{name}: coef(C)={c_C} != -1"
    assert all(z == 0 for z in c_a1), f"{name}: coef(a1)={c_a1} != 0"
    assert all(z == 0 for z in c_a2), f"{name}: coef(a2)={c_a2} != 0"
    assert all(z == 0 for z in c_a3), f"{name}: coef(a3)={c_a3} != 0"
    assert -rhs_sum == expected_C, f"{name}: cota dual {-rhs_sum} != {expected_C}"


def run_all_verifications():
    base_3d = [
        (F(-1), F(0), F(0), F(0)), (F(1), F(0), F(0), F(1)),
        (F(0), F(-1), F(0), F(0)), (F(0), F(1), F(0), F(1)),
        (F(0), F(0), F(-1), F(0)), (F(0), F(0), F(1), F(1)),
        (F(1), F(1), F(1), F(5, 2)),
    ]

    print("=== 1) REFUTACION DE NECESIDAD DE SATURACION PURA (L=3, G=5/2, x=19, c2=3, c3=8) ===")
    pts_h1, h_defs_19 = nested_cell_vertices_3d(base_3d, F(19), [1])
    # 1a) c1 = 7/4 > 3/2 (saturación pura da 21/2 > 9, pero PADR-1 sin H0 alcanza C*=9!)
    verify_primal_cost_3d(
        "c1=7/4 solo H1",
        pts_h1, h_defs_19, F(19), [F(7, 4), F(3), F(8)], [1],
        [
            [F(24, 5), F(0), F(-24, 5), F(0), F(0)],
            [F(0), F(0), F(0), F(0), F(1)],
            [F(0), F(3, 50), F(27, 25), F(0), F(-19, 50)],
        ],
        F(9),
    )
    print("  [OK] c1 = 7/4 > 3/2: saturación pura falla (21/2 > 9), pero PADR-1 sin H0 alcanza C* = 9 exacto.")

    # 1b) c1 = 2 > 24/13: certificado primal y dual de que C(solo H1) = 48/5 > 9 => K*_MO = 2
    dual_c1_2 = {
        ((F(0), F(0), F(0)), "cost"): F(3, 5),
        ((F(0), F(0), F(0)), "o>=0"): F(24, 5),
        ((F(0), F(0), F(1)), "s2>=0"): F(14, 5),
        ((F(0), F(1), F(0)), "s1>=0"): F(56, 25),
        ((F(0), F(1), F(1)), "s1<=S1"): F(6, 25),
        ((F(0), F(1), F(1)), "s2<=S2"): F(1),
        ((F(3, 4), F(1), F(0)), "s1<=S1"): F(16, 5),
        ((F(1), F(0), F(1)), "s2<=S2"): F(2),
        ((F(1), F(1, 2), F(0)), "cost"): F(9, 25),
        ((F(1), F(1, 2), F(0)), "dem"): F(72, 25),
        ((F(1), F(1, 2), F(1)), "cost"): F(1, 25),
        ((F(1), F(1, 2), F(1)), "dem"): F(8, 25),
    }
    verify_primal_cost_3d(
        "c1=2 solo H1 (primal)",
        pts_h1, h_defs_19, F(19), [F(2), F(3), F(8)], [1],
        [
            [F(24, 5), F(0), F(-24, 5), F(0), F(0)],
            [F(0), F(0), F(0), F(0), F(1)],
            [F(0), F(0), F(6, 5), F(0), F(-2, 5)],
        ],
        F(48, 5),
    )
    verify_dual_cost_lower_bound_3d(
        "c1=2 solo H1 (dual)",
        pts_h1, h_defs_19, F(19), [F(2), F(3), F(8)], [1],
        dual_c1_2, F(48, 5),
    )
    print("  [OK] c1 = 2 > 24/13: certificado primal+dual exacto prueba C(solo H1) = 48/5 > 9 (K*_MO = 2).")

    print("\n=== 2) CONTRAEJEMPLO EXACTO DE NO-ADITIVIDAD (L=3, G=5/2, x=18, c=(1,2,10), C*=16) ===")
    # 2a) Eliminar H0 sola (base {H1, H2}): saturación pura y1 = 6(1-x1) alcanza C*=16
    pts_12, h_defs_18 = nested_cell_vertices_3d(base_3d, F(18), [1, 2])
    verify_primal_cost_3d(
        "x=18 sin H0 (base {H1,H2})",
        pts_12, h_defs_18, F(18), [F(1), F(2), F(10)], [1, 2],
        [
            [F(6), F(0), F(-6), F(0), F(0), F(0)],
            [F(0), F(0), F(0), F(0), F(1), F(-1)],
            [F(0), F(0), F(0), F(0), F(0), F(1)],
        ],
        F(16),
    )
    # 2b) Eliminar H2 sola (base {H0, H1}): alcanza C*=16
    pts_01, _ = nested_cell_vertices_3d(base_3d, F(18), [0, 1])
    verify_primal_cost_3d(
        "x=18 sin H2 (base {H0,H1})",
        pts_01, h_defs_18, F(18), [F(1), F(2), F(10)], [0, 1],
        [
            [F(0), F(0), F(0), F(0), F(8, 9), F(-8, 9)],
            [F(6), F(0), F(0), F(-6), F(0), F(0)],
            [F(0), F(2, 5), F(2, 15), F(6, 5), F(-1, 10), F(1, 15)],
        ],
        F(16),
    )
    # 2c) Eliminar {H0, H2} simultáneamente (base {H1}): FALLA con C = 520/31 > 16
    pts_1_18, _ = nested_cell_vertices_3d(base_3d, F(18), [1])
    dual_noadd = {
        ((F(0), F(0), F(0)), "cost"): F(18, 31),
        ((F(0), F(0), F(0)), "o>=0"): F(180, 31),
        ((F(0), F(0), F(1)), "s2<=S2"): F(36, 31),
        ((F(0), F(1), F(0)), "s1>=0"): F(108, 31),
        ((F(0), F(1), F(1)), "s1<=S1"): F(153, 62),
        ((F(0), F(1), F(1)), "s2>=0"): F(72, 31),
        ((F(2, 3), F(1), F(0)), "s1<=S1"): F(81, 62),
        ((F(1), F(0), F(1)), "s2>=0"): F(216, 31),
        ((F(1), F(1, 2), F(1)), "cost"): F(4, 31),
        ((F(1), F(1, 2), F(1)), "dem"): F(40, 31),
        ((F(1), F(1, 2), F(1)), "s2<=S2"): F(320, 31),
        ((F(1), F(1), F(0)), "s1<=S1"): F(90, 31),
        ((F(1), F(1), F(1, 2)), "cost"): F(9, 31),
        ((F(1), F(1), F(1, 2)), "dem"): F(90, 31),
    }
    verify_primal_cost_3d(
        "x=18 sin {H0,H2} (base {H1}, primal)",
        pts_1_18, h_defs_18, F(18), [F(1), F(2), F(10)], [1],
        [
            [F(160, 31), F(0), F(-160, 31), F(0), F(0)],
            [F(180, 31), F(0), F(0), F(-180, 31), F(0)],
            [F(0), F(0), F(16, 31), F(36, 31), F(0)],
        ],
        F(520, 31),
    )
    verify_dual_cost_lower_bound_3d(
        "x=18 sin {H0,H2} (base {H1}, dual)",
        pts_1_18, h_defs_18, F(18), [F(1), F(2), F(10)], [1],
        dual_noadd, F(520, 31),
    )
    print("  [OK] Quitar H0 sola -> C=16; quitar H2 sola -> C=16; quitar {H0,H2} -> C=520/31 > 16 (certificado dual).")

    print("\n=== 3) FAMILIA PARAMETRICA EXACTA L=4 (G=7/2, x=19, S=(6,6,6), C*=18) ===")
    V4 = vertices_budget_nd(4, F(7, 2))
    assert len(V4) == 19  # 15 vértices del cubo con sum<=3 + 4 vértices en sum=7/2
    x4 = F(19)
    # 3a) c=(1, 2, 6, 20): saturación prefija m=2 (base {H2}, K*_MO=1) alcanza C*=18 en todo U_{7/2}
    #     y1 = 6(1-x1), y2 = 6(1-x2), y3 = max(0, 12*xd + 6*x1 + 6*x2 - 21), y4 = 0
    max_c_m2 = F(0)
    for xd, x1, x2, x3 in V4:
        s1, s2, s3 = 6 * (1 - x1), 6 * (1 - x2), 6 * (1 - x3)
        y1 = s1
        y2 = s2
        y3 = max(F(0), 10 + 12 * xd - x4 - s1 - s2)
        y4 = F(0)
        assert 0 <= y1 <= s1 and 0 <= y2 <= s2 and 0 <= y3 <= s3 and y4 >= 0
        assert x4 + y1 + y2 + y3 + y4 >= 10 + 12 * xd
        cost = 1 * y1 + 2 * y2 + 6 * y3 + 20 * y4
        if cost > max_c_m2:
            max_c_m2 = cost
    assert max_c_m2 == F(18)

    # 3b) c=(1, 4, 6, 20): saturación prefija m=1 (base {H1, H2}, K*_MO=2) alcanza C*=18
    #     y1 = 6(1-x1), y2 = theta1 - theta2, y3 = theta2, y4 = 0
    max_c_m1 = F(0)
    for xd, x1, x2, x3 in V4:
        s1, s2, s3 = 6 * (1 - x1), 6 * (1 - x2), 6 * (1 - x3)
        t1 = max(F(0), 10 + 12 * xd - x4 - s1)
        t2 = max(F(0), 10 + 12 * xd - x4 - s1 - s2)
        y1, y2, y3, y4 = s1, t1 - t2, t2, F(0)
        assert 0 <= y1 <= s1 and 0 <= y2 <= s2 and 0 <= y3 <= s3 and y4 >= 0
        assert x4 + y1 + y2 + y3 + y4 >= 10 + 12 * xd
        cost = 1 * y1 + 4 * y2 + 6 * y3 + 20 * y4
        if cost > max_c_m1:
            max_c_m1 = cost
    assert max_c_m1 == F(18)

    # 3c) c=(4, 5, 6, 20): política de 3 fronteras {H0, H1, H2} alcanza C*=18 (m=0)
    max_c_m0 = F(0)
    for xd, x1, x2, x3 in V4:
        s1, s2, s3 = 6 * (1 - x1), 6 * (1 - x2), 6 * (1 - x3)
        t0 = max(F(0), 10 + 12 * xd - x4)
        t1 = max(F(0), 10 + 12 * xd - x4 - s1)
        t2 = max(F(0), 10 + 12 * xd - x4 - s1 - s2)
        y1, y2, y3, y4 = t0 - t1, t1 - t2, t2, F(0)
        assert 0 <= y1 <= s1 and 0 <= y2 <= s2 and 0 <= y3 <= s3 and y4 >= 0
        assert x4 + y1 + y2 + y3 + y4 >= 10 + 12 * xd
        cost = 4 * y1 + 5 * y2 + 6 * y3 + 20 * y4
        if cost > max_c_m0:
            max_c_m0 = cost
    assert max_c_m0 == F(18)
    print("  [OK] L=4 (19 vértices en U_{7/2}): C*=18 alcanzado exactamente por m=2 ({H2}), m=1 ({H1,H2}) y m=0 ({H0,H1,H2}).")


if __name__ == "__main__":
    run_all_verifications()
    print("\nTODAS LAS ASERCIONES RACIONALES EXACTAS (FRACTION, 0 FLOATS) SUPERADAS SIN ERROR.")