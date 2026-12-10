"""
Verificación 100% Exacta en Aritmética Racional (fractions.Fraction — CERO coma flotante):

Parte A:
  Exactitud de LDR (Gamma in [0, 1]) y PADR-1 (Gamma in [1, 2]) en el modelo 2D GPU-TSRFP.

Parte B (Auditoría adversarial completa del caso L=3, Gamma=5/2):
  1. Enumeración exacta por Cramer (Fraction) de todos los vértices de U_{5/2} y de las
     subceldas generadas por H1 (12*xiD + 6*xi1 = 15), H0 (xiD = 3/4), xi1 = 1/2 y xi2 = 1/2.
  2. Verificación completa en todo el politopo continuo (via vértices de cada celda convexa)
     de la política explícita PADR-1 oblicua (sin H0):
         x_A = 19,  s1*(xi) = 6(1 - xi1),  s2*(xi) = max(0, 12*xiD + 6*xi1 - 15),  o*(xi) = 0
     comprobando no negatividad, capacidades, demanda, continuidad exacta en H1 y valor 35/96.
  3. Certificado dual racional exacto de la cota superior adaptable universal lambda_A <= 35/96
     (4 multiplicadores racionales no negativos en el vértice (1, 1, 1/2)).
  4. Certificados primales Y duales racionales exactos (Fraction) para LDR (397/1251),
     PADR-1 en H0: xiD=3/4 (397/1251, ganancia exactamente 0 sobre LDR),
     PADR-1 en xi1=1/2 (206/633) y PADR-1 en xi2=1/2 (230/657).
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
    """
    Enumera TODOS los vértices de un politopo acotado {x in R^3 : a0*x0 + a1*x1 + a2*x2 <= rhs}
    en aritmética racional exacta mediante la regla de Cramer sobre todas las ternas de planos.
    """
    verts = set()
    for p1, p2, p3 in itertools.combinations(ineqs, 3):
        M = [p1[:3], p2[:3], p3[:3]]
        b = [p1[3], p2[3], p3[3]]
        D = det3(M)
        if D == 0:
            continue
        sol = []
        for col in range(3):
            Mc = [list(row) for row in M]
            for r in range(3):
                Mc[r][col] = b[r]
            sol.append(det3(Mc) / D)
        pt = tuple(sol)
        if all(a0 * pt[0] + a1 * pt[1] + a2 * pt[2] <= rhs for (a0, a1, a2, rhs) in ineqs):
            verts.add(pt)
    return sorted(verts)


def verify_part_A_2d_padr():
    print("=== PARTE A: VERIFICACION EXACTA (FRACTION) PADR-1 Y LDR EN EL MODELO 2D ===")
    # 1) Regimen [0, 5/6): x=0, s(xi)=10(1-xiS), o(xi)=10(xiD+xiS) [LDR pura, 0 rupturas]
    for G in [F(0), F(1, 4), F(1, 2), F(3, 4), F(5, 6)]:
        V = [(F(0), F(0)), (G, F(0)), (F(0), G)] if G > 0 else [(F(0), F(0))]
        x = F(0)
        vals = []
        for xd, xs in V:
            s = 10 * (1 - xs)
            o = 10 * (xd + xs)
            assert 0 <= s <= 10 * (1 - xs) and o >= 0
            assert x + s + o >= 10 + 10 * xd
            vals.append(110 - 3 * x - s - 8 * o)
        lam = min(vals) / (20 + 3 * x)
        assert lam == 5 - 4 * G
    print("  [OK] Regimen [0, 5/6]: LDR pura (0 rupturas) exacta: lam = 5 - 4*Gamma.")

    # 2) Regimen [5/6, 1]: x=10*G, s(xi)=10(1+xiD-G), o(xi)=0 [LDR pura, 0 rupturas]
    for G in [F(5, 6), F(11, 12), F(1)]:
        V = [(F(0), F(0)), (G, F(0)), (F(0), G)]
        x = 10 * G
        vals = []
        for xd, xs in V:
            s = 10 * (1 + xd - G)
            o = F(0)
            assert 0 <= s <= 10 * (1 - xs) and o >= 0
            assert x + s + o >= 10 + 10 * xd
            vals.append(110 - 3 * x - s - 8 * o)
        lam = min(vals) / (20 + 3 * x)
        assert lam == (10 - 3 * G) / (2 + 3 * G)
    print("  [OK] Regimen [5/6, 1]: LDR pura (0 rupturas) exacta: lam = (10-3G)/(2+3G).")

    # 3) Regimen [1, 2]: x=10*G, s*(xi)=10*max(0, 1+xiD-G), o*(xi)=0 [PADR-1 en xiD=G-1]
    for G in [F(1), F(5, 4), F(3, 2), F(7, 4), F(521, 273), F(2)]:
        pts = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1)), (F(1), G - 1), (G - 1, F(1)), (G - 1, F(0))]
        x = 10 * G
        vals = []
        for xd, xs in pts:
            assert 0 <= xd <= 1 and 0 <= xs <= 1 and xd + xs <= G
            b_left = F(0)
            b_right = 10 * (1 + xd - G)
            if xd == G - 1:
                assert b_left == b_right == 0
            s = max(F(0), b_right)
            o = F(0)
            assert 0 <= s <= 10 * (1 - xs)
            assert x + s + o >= 10 + 10 * xd
            vals.append(110 - 3 * x - s - 8 * o)
        lam = min(vals) / (20 + 3 * x)
        assert lam == (9 - 2 * G) / (2 + 3 * G)
    print("  [OK] Regimen [1, 2]: PADR-1 continua (xiD = Gamma-1) exacta: lam = (9-2G)/(2+3G).")


def verify_primal_and_dual_lifted(name, pts, phi_fn, x_opt, V_opt, lam_opt, coeffs_s1, coeffs_s2, coeffs_o, dual_dict):
    """
    Verifica 100% en Fraction:
      (1) Factibilidad primal de la política levantada en TODOS los vértices de todas las subceldas.
      (2) Igualdad exacta del valor garantizado V_opt y ratio lam_opt = V_opt / (20 + 4*x_opt).
      (3) Certificado dual racional exacto de Dinkelbach:
          sum_i y_i * a_i >= c_obj  (igualdad en variables libres, >= en x >= 0),
          sum_i y_i * b_i == 20 * lam_opt,  y_i >= 0,
          demostrando que NINGUNA política en esa clase puede superar lam_opt.
    """
    d = len(coeffs_s1)
    assert len(coeffs_s2) == d and len(coeffs_o) == d
    assert lam_opt == V_opt / (20 + 4 * x_opt)

    # --- 1) Comprobación primal en todos los vértices de las subceldas ---
    min_profit = None
    for p in pts:
        xd, x1, x2 = p
        ph = phi_fn(p)
        s1 = sum(c * v for c, v in zip(coeffs_s1, ph))
        s2 = sum(c * v for c, v in zip(coeffs_s2, ph))
        o = sum(c * v for c, v in zip(coeffs_o, ph))
        D = 10 + 12 * xd
        S1 = 6 * (1 - x1)
        S2 = 6 * (1 - x2)
        assert 0 <= s1 <= S1, f"{name}: s1={s1} fuera de [0, {S1}] en {p}"
        assert 0 <= s2 <= S2, f"{name}: s2={s2} fuera de [0, {S2}] en {p}"
        assert o >= 0, f"{name}: o={o} < 0 en {p}"
        assert x_opt + s1 + s2 + o >= D, f"{name}: demanda no cubierta en {p}"
        profit = 120 - 4 * x_opt - s1 - 3 * s2 - 8 * o
        if min_profit is None or profit < min_profit:
            min_profit = profit
    assert min_profit == V_opt, f"{name}: min_profit={min_profit} != V_opt={V_opt}"

    # --- 2) Comprobación del certificado dual exacto ---
    # Variables del LP de Dinkelbach: x >= 0, V libre, a_s1 (d), a_s2 (d), a_o (d) libres.
    # Restricciones tipo <=:
    #   ben   :  4*x + 1*V + 1*ph.a_s1 + 3*ph.a_s2 + 8*ph.a_o <= 120
    #   dem   : -1*x       - 1*ph.a_s1 - 1*ph.a_s2 - 1*ph.a_o <= -(10 + 12*xd)
    #   s1<=S1:              1*ph.a_s1                        <= 6*(1 - x1)
    #   s1>=0 :             -1*ph.a_s1                        <= 0
    #   s2<=S2:                          1*ph.a_s2            <= 6*(1 - x2)
    #   s2>=0 :                         -1*ph.a_s2            <= 0
    #   o>=0  :                                      -1*ph.a_o <= 0
    # Objetivo a maximizar: V - 4*lam_opt*x (queremos probar <= 20*lam_opt).
    # Multiplicadores y >= 0 deben satisfacer:
    #   coef(V)    == 1
    #   coef(x)    >= -4*lam_opt   (igualdad si x_opt > 0)
    #   coef(a_*)  == 0  para todos los 3*d coeficientes libres
    #   RHS        == 20*lam_opt
    c_x = F(0)
    c_V = F(0)
    c_s1 = [F(0)] * d
    c_s2 = [F(0)] * d
    c_o = [F(0)] * d
    rhs_sum = F(0)

    for (pt, ctype), y in dual_dict.items():
        assert y >= 0, f"{name}: multiplicador dual negativo {y}"
        assert pt in pts, f"{name}: punto dual {pt} no está en la lista de vértices"
        xd, x1, x2 = pt
        ph = phi_fn(pt)
        if ctype == "ben":
            c_x += 4 * y
            c_V += y
            for k in range(d):
                c_s1[k] += y * ph[k]
                c_s2[k] += 3 * y * ph[k]
                c_o[k] += 8 * y * ph[k]
            rhs_sum += 120 * y
        elif ctype == "dem":
            c_x -= y
            for k in range(d):
                c_s1[k] -= y * ph[k]
                c_s2[k] -= y * ph[k]
                c_o[k] -= y * ph[k]
            rhs_sum -= (10 + 12 * xd) * y
        elif ctype == "s1<=S1":
            for k in range(d):
                c_s1[k] += y * ph[k]
            rhs_sum += 6 * (1 - x1) * y
        elif ctype == "s1>=0":
            for k in range(d):
                c_s1[k] -= y * ph[k]
        elif ctype == "s2<=S2":
            for k in range(d):
                c_s2[k] += y * ph[k]
            rhs_sum += 6 * (1 - x2) * y
        elif ctype == "s2>=0":
            for k in range(d):
                c_s2[k] -= y * ph[k]
        elif ctype == "o>=0":
            for k in range(d):
                c_o[k] -= y * ph[k]
        else:
            raise ValueError(f"Tipo de restricción desconocido: {ctype}")

    assert c_V == 1, f"{name}: coef(V)={c_V} != 1"
    assert c_x >= -4 * lam_opt, f"{name}: coef(x)={c_x} < {-4*lam_opt}"
    assert all(z == 0 for z in c_s1), f"{name}: coef(a_s1)={c_s1} != 0"
    assert all(z == 0 for z in c_s2), f"{name}: coef(a_s2)={c_s2} != 0"
    assert all(z == 0 for z in c_o), f"{name}: coef(a_o)={c_o} != 0"
    assert rhs_sum == 20 * lam_opt, f"{name}: RHS={rhs_sum} != {20*lam_opt}"


def verify_part_B_audit_L3_exact():
    print("\n=== PARTE B: AUDITORIA ADVERSARIAL EXACTA (FRACTION, 0 FLOATS) PARA L=3, GAMMA=5/2 ===")
    base_ineqs = [
        (F(-1), F(0), F(0), F(0)),
        (F(1), F(0), F(0), F(1)),
        (F(0), F(-1), F(0), F(0)),
        (F(0), F(1), F(0), F(1)),
        (F(0), F(0), F(-1), F(0)),
        (F(0), F(0), F(1), F(1)),
        (F(1), F(1), F(1), F(5, 2)),
    ]

    # 1) Vértices exactos de U_{5/2} y subceldas de H1: 12*xiD + 6*xi1 = 15
    V_U = polytope_vertices_3d(base_ineqs)
    R_minus = polytope_vertices_3d(base_ineqs + [(F(12), F(6), F(0), F(15))])
    R_plus = polytope_vertices_3d(base_ineqs + [(F(-12), F(-6), F(0), F(-15))])
    H1_verts = [p for p in R_minus if 12 * p[0] + 6 * p[1] == 15]
    H0_verts = polytope_vertices_3d(base_ineqs + [(F(1), F(0), F(0), F(3, 4)), (F(-1), F(0), F(0), F(-3, 4))])

    assert len(V_U) == 10
    assert len(R_minus) == 11
    assert len(R_plus) == 6
    assert len(H1_verts) == 4
    assert len(H0_verts) == 5
    print(f"  [OK] Geometría exacta: U_{{5/2}} ({len(V_U)} vértices), R_H1- ({len(R_minus)} vértices), "
          f"R_H1+ ({len(R_plus)} vértices), H1 ∩ U ({len(H1_verts)} vértices), H0 ∩ U ({len(H0_verts)} vértices).")

    # 2) Verificación global de la política explícita PADR-1 oblicua (sin H0):
    #    x_A = 19,  s1*(xi) = 6(1 - xi1),  s2*(xi) = max(0, 12*xiD + 6*xi1 - 15),  o*(xi) = 0
    xA = F(19)
    # 2a) Rama izquierda R_minus: s1 = 6(1-xi1), s2 = 0, o = 0 (todas las funciones son afines en R_minus)
    vals_minus = []
    for xd, x1, x2 in R_minus:
        assert 12 * xd + 6 * x1 <= 15
        s1 = 6 * (1 - x1)
        s2 = F(0)
        o = F(0)
        assert 0 <= s1 <= 6 * (1 - x1)
        assert 0 <= s2 <= 6 * (1 - x2)
        assert o >= 0
        assert xA + s1 + s2 + o >= 10 + 12 * xd
        vals_minus.append(120 - 4 * xA - s1 - 3 * s2 - 8 * o)
    assert min(vals_minus) == F(38)  # estrictamente > 35 en TODA la celda R_minus

    # 2b) Rama derecha R_plus: s1 = 6(1-xi1), s2 = 12*xiD + 6*xi1 - 15, o = 0 (afines en R_plus)
    vals_plus = []
    for xd, x1, x2 in R_plus:
        assert 12 * xd + 6 * x1 >= 15
        s1 = 6 * (1 - x1)
        s2 = 12 * xd + 6 * x1 - 15
        o = F(0)
        assert 0 <= s1 <= 6 * (1 - x1)
        assert 0 <= s2 <= 6 * (1 - x2)
        assert o >= 0
        assert xA + s1 + s2 + o >= 10 + 12 * xd
        vals_plus.append(120 - 4 * xA - s1 - 3 * s2 - 8 * o)
    assert min(vals_plus) == F(35)

    # 2c) Continuidad exacta en todos los vértices de H1 ∩ U_{5/2}
    for xd, x1, x2 in H1_verts:
        s2_left = F(0)
        s2_right = 12 * xd + 6 * x1 - 15
        assert s2_left == s2_right == 0

    # 2d) Comprobación explícita en los 5 vértices de H0 ∩ U_{5/2} (xiD = 3/4):
    #     en todos ellos 12*xiD + 6*xi1 = 9 + 6*xi1 <= 15 (igualdad solo si xi1=1), luego
    #     H0 cae íntegramente en R_minus y la política NO tiene ninguna ruptura en H0.
    for xd, x1, x2 in H0_verts:
        assert xd == F(3, 4)
        assert 12 * xd + 6 * x1 <= 15
        s1 = 6 * (1 - x1)
        s2 = max(F(0), 12 * xd + 6 * x1 - 15)
        assert s2 == 0
        assert 120 - 4 * xA - s1 - 3 * s2 >= F(38)

    V_padr1_H1 = min(min(vals_minus), min(vals_plus))
    lam_padr1_H1 = V_padr1_H1 / (20 + 4 * xA)
    assert V_padr1_H1 == F(35) and lam_padr1_H1 == F(35, 96)
    print(f"  [OK] Política PADR-1 oblicua explícita factible en TODO U_{{5/2}} (min R_- = 38, min R_+ = 35):")
    print(f"       x_A = 19, V = 35, g(19) = 96 => lam = {lam_padr1_H1} (sin uso de H0).")

    # 3) Certificado dual racional exacto de la cota superior adaptable universal lambda_A <= 35/96
    #    Restricciones en el único vértice xi^(1) = (1, 1, 1/2) in U_{5/2}:
    #      (alpha)  V + 4*x + 1*s1 + 3*s2 + 8*o <= 120
    #      (beta)      -1*x - 1*s1 - 1*s2 - 1*o <= -22
    #      (gamma1)           1*s1              <= 0
    #      (gamma2)                  1*s2       <= 3
    v_crit = (F(1), F(1), F(1, 2))
    assert v_crit in V_U
    alpha = F(1)
    beta = F(131, 24)
    gamma1 = F(107, 24)
    gamma2 = F(59, 24)
    lam_A = F(35, 96)

    assert alpha >= 0 and beta >= 0 and gamma1 >= 0 and gamma2 >= 0
    assert alpha == 1                             # coef(V) == 1
    assert 4 * alpha - beta == -4 * lam_A         # coef(x) == -35/24
    assert 1 * alpha - beta + gamma1 == 0         # coef(s1) == 0
    assert 3 * alpha - beta + gamma2 == 0         # coef(s2) == 0
    assert 8 * alpha - beta == F(61, 24) > 0      # coef(o) == 61/24 > 0
    rhs_dual = 120 * alpha - 22 * beta + 0 * gamma1 + 3 * gamma2
    assert rhs_dual == 20 * lam_A                 # 175/24 == 20 * (35/96)
    print(f"  [OK] Certificado dual adaptable universal verificado en {v_crit}:")
    print(f"       (alpha, beta, gamma1, gamma2) = ({alpha}, {beta}, {gamma1}, {gamma2}) => lam_A <= {lam_A}.")

    # 4) Comparación exacta (primal + dual en Fraction) con LDR y las 3 PADR alineadas a ejes
    # 4a) LDR pura (0 rupturas)
    dual_ldr = {
        ((F(0), F(0), F(0)), "ben"): F(793, 2502),
        ((F(0), F(0), F(0)), "s2<=S2"): F(158, 417),
        ((F(0), F(0), F(0)), "o>=0"): F(3416, 1251),
        ((F(0), F(0), F(1)), "ben"): F(61, 2502),
        ((F(0), F(0), F(1)), "s2>=0"): F(5570, 1251),
        ((F(0), F(1), F(0)), "s1>=0"): F(1246, 417),
        ((F(0), F(1), F(1)), "s1<=S1"): F(3311, 1251),
        ((F(0), F(1), F(1)), "s2<=S2"): F(3815, 1251),
        ((F(1), F(0), F(1)), "ben"): F(61, 1251),
        ((F(1), F(0), F(1)), "s2<=S2"): F(4120, 1251),
        ((F(1), F(1, 2), F(1)), "dem"): F(976, 1251),
        ((F(1), F(1), F(0)), "s1<=S1"): F(5768, 1251),
        ((F(1), F(1), F(1, 2)), "ben"): F(763, 1251),
        ((F(1), F(1), F(1, 2)), "dem"): F(624, 139),
    }
    verify_primal_and_dual_lifted(
        "LDR",
        V_U,
        lambda p: [F(1), p[0], p[1], p[2]],
        F(971, 56), F(397, 14), F(397, 1251),
        [F(30, 7), F(0), F(-30, 7), F(0)],
        [F(6), F(0), F(0), F(-6)],
        [F(0), F(0), F(15, 28), F(9, 4)],
        dual_ldr,
    )

    # 4b) PADR-1 alineada a eje H0: xiD = 3/4
    R_H0_m = polytope_vertices_3d(base_ineqs + [(F(1), F(0), F(0), F(3, 4))])
    R_H0_p = polytope_vertices_3d(base_ineqs + [(F(-1), F(0), F(0), F(-3, 4))])
    pts_H0 = sorted(set(R_H0_m + R_H0_p))
    dual_H0 = {
        ((F(0), F(0), F(0)), "ben"): F(1220, 3753),
        ((F(0), F(0), F(0)), "s2<=S2"): F(158, 417),
        ((F(0), F(0), F(0)), "o>=0"): F(3416, 1251),
        ((F(0), F(0), F(1)), "s2>=0"): F(5570, 1251),
        ((F(0), F(1), F(0)), "s1>=0"): F(1246, 417),
        ((F(0), F(1), F(1)), "ben"): F(61, 3753),
        ((F(0), F(1), F(1)), "s1<=S1"): F(3311, 1251),
        ((F(0), F(1), F(1)), "s2<=S2"): F(3815, 1251),
        ((F(1), F(0), F(1)), "ben"): F(244, 3753),
        ((F(1), F(0), F(1)), "s2<=S2"): F(4120, 1251),
        ((F(1), F(1, 2), F(1)), "dem"): F(976, 1251),
        ((F(1), F(1), F(0)), "s1<=S1"): F(5768, 1251),
        ((F(1), F(1), F(1, 2)), "ben"): F(2228, 3753),
        ((F(1), F(1), F(1, 2)), "dem"): F(624, 139),
    }
    verify_primal_and_dual_lifted(
        "PADR-1 (eje H0: xiD=3/4)",
        pts_H0,
        lambda p: [F(1), p[0], p[1], p[2], max(F(0), p[0] - F(3, 4))],
        F(971, 56), F(397, 14), F(397, 1251),
        [F(30, 7), F(0), F(-30, 7), F(0), F(0)],
        [F(6), F(0), F(0), F(-6), F(0)],
        [F(0), F(0), F(15, 28), F(9, 4), F(0)],
        dual_H0,
    )

    # 4c) PADR-1 alineada a eje xi1 = 1/2
    R_x1_m = polytope_vertices_3d(base_ineqs + [(F(0), F(1), F(0), F(1, 2))])
    R_x1_p = polytope_vertices_3d(base_ineqs + [(F(0), F(-1), F(0), F(-1, 2))])
    pts_x1 = sorted(set(R_x1_m + R_x1_p))
    dual_x1 = {
        ((F(0), F(0), F(0)), "s2<=S2"): F(332, 633),
        ((F(0), F(0), F(0)), "o>=0"): F(1708, 633),
        ((F(0), F(0), F(1)), "s2>=0"): F(1945, 633),
        ((F(0), F(1), F(0)), "s1>=0"): F(854, 1899),
        ((F(0), F(1), F(1)), "ben"): F(427, 1266),
        ((F(1, 2), F(1), F(1)), "s1<=S1"): F(427, 1899),
        ((F(1, 2), F(1), F(1)), "s2<=S2"): F(1945, 633),
        ((F(1), F(0), F(0)), "ben"): F(155, 422),
        ((F(1), F(0), F(1)), "ben"): F(23, 1266),
        ((F(1), F(0), F(1)), "dem"): F(244, 633),
        ((F(1), F(0), F(1)), "s2<=S2"): F(375, 211),
        ((F(1), F(1), F(0)), "ben"): F(117, 422),
        ((F(1), F(1), F(1, 2)), "dem"): F(3112, 633),
        ((F(1), F(1), F(1, 2)), "s1<=S1"): F(8596, 1899),
    }
    verify_primal_and_dual_lifted(
        "PADR-1 (eje xi1=1/2)",
        pts_x1,
        lambda p: [F(1), p[0], p[1], p[2], max(F(0), p[1] - F(1, 2))],
        F(493, 28), F(206, 7), F(206, 633),
        [F(15, 7), F(0), F(0), F(0), F(-30, 7)],
        [F(6), F(0), F(0), F(-6), F(0)],
        [F(0), F(0), F(0), F(9, 4), F(15, 28)],
        dual_x1,
    )

    # 4d) PADR-1 alineada a eje xi2 = 1/2
    R_x2_m = polytope_vertices_3d(base_ineqs + [(F(0), F(0), F(1), F(1, 2))])
    R_x2_p = polytope_vertices_3d(base_ineqs + [(F(0), F(0), F(-1), F(-1, 2))])
    pts_x2 = sorted(set(R_x2_m + R_x2_p))
    dual_x2 = {
        ((F(0), F(0), F(0)), "o>=0"): F(8540, 8541),
        ((F(0), F(0), F(1, 2)), "ben"): F(2135, 17082),
        ((F(0), F(0), F(1, 2)), "s2<=S2"): F(424, 219),
        ((F(0), F(0), F(1)), "s2>=0"): F(29734, 8541),
        ((F(0), F(1), F(0)), "s1>=0"): F(32459, 8541),
        ((F(0), F(1), F(1, 2)), "s1<=S1"): F(392, 117),
        ((F(1, 2), F(1), F(1)), "s1<=S1"): F(427, 657),
        ((F(1, 2), F(1), F(1)), "s2<=S2"): F(19991, 8541),
        ((F(1), F(0), F(0)), "ben"): F(1708, 8541),
        ((F(1), F(0), F(1, 2)), "o>=0"): F(13664, 8541),
        ((F(1), F(1, 2), F(1)), "ben"): F(61, 657),
        ((F(1), F(1, 2), F(1)), "dem"): F(488, 657),
        ((F(1), F(1, 2), F(1)), "s2<=S2"): F(13708, 8541),
        ((F(1), F(1), F(0)), "dem"): F(1708, 2847),
        ((F(1), F(1), F(0)), "s1<=S1"): F(35875, 8541),
        ((F(1), F(1), F(1, 2)), "ben"): F(85, 146),
        ((F(1), F(1), F(1, 2)), "dem"): F(11552, 2847),
    }
    verify_primal_and_dual_lifted(
        "PADR-1 (eje xi2=1/2)",
        pts_x2,
        lambda p: [F(1), p[0], p[1], p[2], max(F(0), p[2] - F(1, 2))],
        F(517, 28), F(230, 7), F(230, 657),
        [F(30, 7), F(0), F(-30, 7), F(0), F(0)],
        [F(3), F(0), F(0), F(0), F(-6)],
        [F(0), F(0), F(15, 28), F(0), F(9, 4)],
        dual_x2,
    )

    print("  [OK] Certificados primales y duales exactos (Fraction) verificados para todas las clases:")
    rows = [
        ("LDR (0 rupturas)", F(397, 1251)),
        ("PADR-1 eje H0 (xiD = 3/4)", F(397, 1251)),
        ("PADR-1 eje xi1 = 1/2", F(206, 633)),
        ("PADR-1 eje xi2 = 1/2", F(230, 657)),
        ("PADR-1 oblicua H1 (12*xiD + 6*xi1 = 15)", F(35, 96)),
    ]
    for label, val in rows:
        gap_frac = lam_A / val - 1
        # Impresión puramente informativa de la fracción exacta y su aproximación decimal
        pct_num = gap_frac * 100
        print(f"       {label:42s} | lam = {str(val):10s} | brecha exacta = {str(gap_frac):10s} "
              f"(~{pct_num.numerator / pct_num.denominator:+.4f}%)")


if __name__ == "__main__":
    verify_part_A_2d_padr()
    verify_part_B_audit_L3_exact()
    print("\nTODAS LAS ASERCIONES RACIONALES EXACTAS SUPERADAS SIN ERROR.")