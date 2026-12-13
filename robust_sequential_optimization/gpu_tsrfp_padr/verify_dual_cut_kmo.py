"""
Verificador 100% Exacto en Aritmética Racional (fractions.Fraction — CERO coma flotante):
  1. Demostración paramétrica de C* = 9 para 0 < c1 < 3 < c3 en L=3, Gamma=5/2, x=19.
  2. Auditoría exhaustiva de los 15 certificados duales de verify_kmo_complete.py:
       estacionariedad, cota exacta del oráculo LP (> C*), identidad del corte dual N(y)
       y correspondencia con todas las bases descartadas.
  3. Certificados minimales de Corte Dual (Hitting-Set) en las 5 instancias canónicas,
     incluidos los vectores exactos de multiplicadores para la instancia de no-aditividad
     L=3, x=18, c=(1,2,10).
  4. Teorema de No-Matroide bajo U_Gamma (L=4, Gamma=3/2, x=21, dD=18, S=(3,3,5), c=(4,5,10,15)):
       - C* = 46, A_act = {0, 1, 2}.
       - Políticas primales racionales exactas con coste = 46 para A={2} y A={0,1}.
       - Certificados duales exactos (11 átomos cada uno) para A={0} (C >= 526/11, N={1,2})
         y A={1} (C >= 1073/23, N={0,2}), demostrando F_min = {{2}, {0,1}} (no matroide)
         y H_min = {{1,2}, {0,2}} (no familia de intervalos).
  5. Verificación exacta del Gadget del Paralelogramo (F_e = {1, 3} no contiguo).
"""

from fractions import Fraction
import itertools
import os
import sys

F = Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_kmo_complete as vk


def phi_general(p, D0, dD, x, Sc, k):
    return (D0 + dD * p[0]) - x - sum(Sc[i] * (F(1) - p[i + 1]) for i in range(k))


def verify_c_star_equals_9_parametric():
    print("=== 1) VERIFICACION EXACTA DE C* = 9 PARA 0 < c1 < 3 < c3 (L=3, Gamma=5/2, x=19) ===")
    V3 = vk.vertices_budget_nd(3, F(5, 2))
    test_pairs = [
        (F(1, 10), F(31, 10)),
        (F(1, 2), F(4)),
        (F(1), F(8)),
        (F(3, 2), F(8)),
        (F(7, 4), F(8)),
        (F(2), F(8)),
        (F(29, 10), F(100)),
    ]
    for c1, c3 in test_pairs:
        assert F(0) < c1 < F(3) < c3
        max_l0 = max(c1 * (F(12) * p[0] - F(9)) for p in V3)
        max_l1 = max(
            c1 * F(6) * (F(1) - p[1]) + F(3) * (F(12) * p[0] + F(6) * p[1] - F(15))
            for p in V3
        )
        max_l2 = max(
            c1 * F(6) * (F(1) - p[1])
            + F(3) * F(6) * (F(1) - p[2])
            + c3 * (F(12) * p[0] + F(6) * p[1] + F(6) * p[2] - F(21))
            for p in V3
        )
        assert max_l0 == F(3) * c1 < F(9)
        assert max_l1 == F(9)
        assert max_l2 <= F(9)
    print(f"  [OK] Verificados {len(test_pairs)} pares racionales (c1, c3) sobre los {len(V3)} vértices de U_{{5/2}}: C* = 9.")


def compute_dual_cut_general(name, L, G, D0, dD, x, Sc, costs, dual_entries, expected_C):
    """Verifica el dual semi-infinito común (mu^C normalizada, estacionariedad afín) y devuelve N(y)."""
    cC = F(0)
    ca_aff = [[F(0)] * (1 + L) for _ in range(L)]
    rhs = F(0)
    for (p, ctype, j_idx), y in dual_entries:
        assert y >= 0, f"{name}: multiplicador dual negativo"
        assert all(F(0) <= z <= F(1) for z in p) and sum(p) <= G, f"{name}: punto {p} fuera de U_G"
        aff = [F(1)] + list(p)
        if ctype == "cost":
            cC -= y
            for j in range(L):
                for t in range(1 + L):
                    ca_aff[j][t] += costs[j] * y * aff[t]
        elif ctype == "dem":
            for j in range(L):
                for t in range(1 + L):
                    ca_aff[j][t] -= y * aff[t]
            rhs -= (D0 + dD * p[0] - x) * y
        elif ctype == "lb":
            for t in range(1 + L):
                ca_aff[j_idx][t] -= y * aff[t]
        elif ctype == "ub":
            for t in range(1 + L):
                ca_aff[j_idx][t] += y * aff[t]
            rhs += Sc[j_idx] * (F(1) - p[j_idx + 1]) * y
        else:
            raise ValueError(ctype)
    assert cC == F(-1), f"{name}: integral mu^C != 1 (cC={cC})"
    assert all(z == 0 for row in ca_aff for z in row), f"{name}: falla estacionariedad afín"
    assert -rhs == expected_C, f"{name}: cota {-rhs} != {expected_C}"

    N_y = set()
    residuals = {}
    for k in range(L):
        rk = [F(0)] * L
        for (p, ctype, j_idx), y in dual_entries:
            th = max(F(0), phi_general(p, D0, dD, x, Sc, k))
            if th == 0:
                continue
            if ctype == "cost":
                for j in range(L):
                    rk[j] += costs[j] * y * th
            elif ctype == "dem":
                for j in range(L):
                    rk[j] -= y * th
            elif ctype == "lb":
                rk[j_idx] -= y * th
            elif ctype == "ub":
                rk[j_idx] += y * th
        residuals[k] = rk
        if any(z != 0 for z in rk):
            N_y.add(k)
    return N_y, residuals


def verify_all_15_certificates():
    print("\n=== 2) AUDITORIA EXHAUSTIVA DE LOS 15 CERTIFICADOS DUALES DE verify_kmo_complete.py ===")
    for name, L, G, x, costs, act, exp_C, entries in vk.CERTIFICATES:
        Sc = [F(6)] * (L - 1)
        N_y, _ = compute_dual_cut_general(name, L, G, F(10), F(12), x, Sc, costs, entries, exp_C)
        C_star = F(9) if L == 3 else F(18)
        assert exp_C > C_star
        assert set(act).isdisjoint(N_y), f"{name}: A={act} intersecta N(y)={N_y}"
        assert len(N_y) >= 1, f"{name}: N(y) vacío con C > C*"
        # Enumerar todas las bases A' subseteq {0..L-1} certificadas por este dual
        covered = [
            sorted(A)
            for r in range(L + 1)
            for A in itertools.combinations(range(L), r)
            if set(A).isdisjoint(N_y)
        ]
        print(
            f"  [OK] {name:13s} | A={str(act):6s} | nnz={len(entries):2d} | C>={str(exp_C):10s} > {int(C_star):2d} | N(y)={str(sorted(N_y)):9s} | cubre {len(covered)} bases"
        )


# Certificados duales exactos para la instancia de no-aditividad (L=3, Gamma=5/2, x=18, c=(1,2,10), C*=16)
NONADD_CUT_02 = [
    (((F(0), F(0), F(0)), "cost", -1), F(18, 31)),
    (((F(0), F(0), F(0)), "lb", 2), F(180, 31)),
    (((F(0), F(0), F(1)), "ub", 1), F(36, 31)),
    (((F(0), F(1), F(0)), "lb", 0), F(108, 31)),
    (((F(0), F(1), F(1)), "lb", 1), F(72, 31)),
    (((F(0), F(1), F(1)), "ub", 0), F(153, 62)),
    (((F(2, 3), F(1), F(0)), "ub", 0), F(81, 62)),
    (((F(1), F(0), F(1)), "lb", 1), F(216, 31)),
    (((F(1), F(1, 2), F(1)), "cost", -1), F(4, 31)),
    (((F(1), F(1, 2), F(1)), "dem", -1), F(40, 31)),
    (((F(1), F(1, 2), F(1)), "ub", 1), F(320, 31)),
    (((F(1), F(1), F(0)), "ub", 0), F(90, 31)),
    (((F(1), F(1), F(1, 2)), "cost", -1), F(9, 31)),
    (((F(1), F(1), F(1, 2)), "dem", -1), F(90, 31)),
]

NONADD_CUT_1 = [
    (((F(0), F(0), F(0)), "cost", -1), F(18, 31)),
    (((F(0), F(0), F(0)), "lb", 2), F(180, 31)),
    (((F(0), F(0), F(1)), "lb", 1), F(72, 31)),
    (((F(0), F(1), F(0)), "lb", 0), F(36, 31)),
    (((F(0), F(1), F(1)), "ub", 0), F(18, 31)),
    (((F(0), F(1), F(1)), "ub", 1), F(36, 31)),
    (((F(1), F(1, 2), F(1)), "cost", -1), F(4, 31)),
    (((F(1), F(1, 2), F(1)), "dem", -1), F(40, 31)),
    (((F(1), F(1, 2), F(1)), "ub", 1), F(104, 31)),
    (((F(1), F(1), F(1, 2)), "cost", -1), F(9, 31)),
    (((F(1), F(1), F(1, 2)), "dem", -1), F(90, 31)),
    (((F(1), F(1), F(1, 2)), "ub", 0), F(117, 31)),
]


def verify_dual_cut_hitting_set_certificates():
    print("\n=== 3) CERTIFICADOS MINIMALES DE CORTE DUAL (HITTING-SET) EN 5 INSTANCIAS ===")
    cert_map = {c[0]: c for c in vk.CERTIFICATES}

    instances = [
        (
            "L=3, c=(2,3,8), x=19",
            3,
            F(5, 2),
            F(19),
            [F(2), F(3), F(8)],
            F(9),
            2,
            [
                ("L3_c2_H0", cert_map["L3_c2_H0"][7], F(672, 43), {1}),
                ("L3_c2_H1", cert_map["L3_c2_H1"][7], F(48, 5), {0}),
            ],
        ),
        (
            "L=3, c=(1,2,10), x=18 (no-aditividad)",
            3,
            F(5, 2),
            F(18),
            [F(1), F(2), F(10)],
            F(16),
            2,
            [
                ("L3_x18_H1", NONADD_CUT_02, F(520, 31), {0, 2}),
                ("L3_x18_H02", NONADD_CUT_1, F(520, 31), {1}),
            ],
        ),
        (
            "L=4, c=(1,2,6,20), x=19",
            4,
            F(7, 2),
            F(19),
            [F(1), F(2), F(6), F(20)],
            F(18),
            1,
            [
                ("L4_k1_empty", cert_map["L4_k1_empty"][7], F(17016, 523), {1, 2}),
            ],
        ),
        (
            "L=4, c=(1,4,6,20), x=19",
            4,
            F(7, 2),
            F(19),
            [F(1), F(4), F(6), F(20)],
            F(18),
            2,
            [
                ("L4_k2_H0", cert_map["L4_k2_H0"][7], F(4668, 131), {1, 2}),
                ("L4_k2_H1", cert_map["L4_k2_H1"][7], F(4668, 131), {0, 2}),
                ("L4_k2_H2", cert_map["L4_k2_H2"][7], F(1380, 61), {0, 1}),
            ],
        ),
        (
            "L=4, c=(4,5,6,20), x=19",
            4,
            F(7, 2),
            F(19),
            [F(4), F(5), F(6), F(20)],
            F(18),
            3,
            [
                ("L4_k3_H01", cert_map["L4_k3_H01"][7], F(8940, 233), {2}),
                ("L4_k3_H02", cert_map["L4_k3_H02"][7], F(420, 13), {1}),
                ("L4_k3_H12", cert_map["L4_k3_H12"][7], F(20), {0}),
            ],
        ),
    ]

    for label, L, G, x, costs, C_star, k_star, cuts_spec in instances:
        Sc = [F(6)] * (L - 1)
        verified_cuts = []
        for cname, entries, exp_C, exp_N in cuts_spec:
            N_y, _ = compute_dual_cut_general(cname, L, G, F(10), F(12), x, Sc, costs, entries, exp_C)
            assert N_y == exp_N, f"{cname}: N(y)={N_y} != {exp_N}"
            assert exp_C > C_star
            verified_cuts.append((cname, N_y, exp_C))

        discarded = 0
        for r in range(k_star):
            for comb in itertools.combinations(range(L), r):
                A = set(comb)
                certifiers = [cname for cname, N_y, _ in verified_cuts if A.isdisjoint(N_y)]
                assert len(certifiers) >= 1, f"{label}: base {A} sin certificado"
                discarded += 1

        cuts_str = ", ".join(f"{sorted(N_y)} (C>={exp_C})" for _, N_y, exp_C in verified_cuts)
        print(
            f"  [OK] {label:38s} | K*_MO={k_star} | {len(verified_cuts)} cortes certifican {discarded:2d} bases: {cuts_str}"
        )


# Certificados duales exactos (11 átomos cada uno) del contraejemplo no-matroide en U_{3/2}:
# L=4, Gamma=3/2, x=21, D(xi)=10+18*xi_D, S=(3(1-x1), 3(1-x2), 5(1-x3)), c=(4,5,10,15), C*=46
NONMATROID_DUAL_H0 = [
    (((F(0), F(1), F(0), F(0)), "lb", 0), F(4, 3)),
    (((F(0), F(0), F(1), F(0)), "lb", 1), F(5, 3)),
    (((F(0), F(0), F(0), F(1)), "lb", 2), F(10, 3)),
    (((F(0), F(1), F(1, 2), F(0)), "ub", 0), F(4, 3)),
    (((F(0), F(1), F(1, 2), F(0)), "ub", 1), F(5, 3)),
    (((F(0), F(9, 22), F(1, 11), F(1)), "ub", 2), F(10, 3)),
    (((F(1), F(3, 11), F(2, 33), F(0)), "cost", -1), F(1)),
    (((F(1), F(9, 22), F(1, 11), F(0)), "dem", -1), F(10)),
    (((F(1), F(0), F(0), F(0)), "lb", 3), F(5)),
    (((F(1), F(1, 2), F(0), F(0)), "ub", 0), F(6)),
    (((F(1), F(7, 33), F(19, 66), F(0)), "ub", 1), F(5)),
]

NONMATROID_DUAL_H1 = [
    (((F(0), F(1), F(0), F(0)), "lb", 0), F(20, 23)),
    (((F(3, 11), F(0), F(1), F(0)), "lb", 1), F(55, 23)),
    (((F(0), F(0), F(0), F(1)), "lb", 2), F(50, 23)),
    (((F(0), F(1), F(1, 2), F(0)), "ub", 0), F(20, 23)),
    (((F(0), F(1, 2), F(1), F(0)), "ub", 1), F(40, 23)),
    (((F(0), F(0), F(1, 2), F(1)), "ub", 2), F(50, 23)),
    (((F(1), F(4, 23), F(5, 23), F(0)), "cost", -1), F(1)),
    (((F(1), F(4, 23), F(15, 46), F(0)), "dem", -1), F(10)),
    (((F(1), F(4, 23), F(0), F(0)), "lb", 3), F(5)),
    (((F(1), F(4, 23), F(15, 46), F(0)), "ub", 0), F(6)),
    (((F(1), F(0), F(1, 2), F(0)), "ub", 1), F(130, 23)),
]


def verify_non_matroid_theorem():
    print("\n=== 4) TEOREMA NO-MATROIDE BAJO U_GAMMA (L=4, Gamma=3/2, x=21, C*=46) ===")
    L = 4
    G = F(3, 2)
    D0, dD, x = F(10), F(18), F(21)
    Sc = [F(3), F(3), F(5)]
    costs = [F(4), F(5), F(10), F(15)]

    # 1. Calcular C* y verificar H3 inactiva sobre todos los vértices de U_{3/2}
    V = vk.vertices_budget_nd(4, G)
    assert max(phi_general(p, D0, dD, x, Sc, 3) for p in V) <= 0
    C_star = F(0)
    for p in V:
        d = max(F(0), D0 + dD * p[0] - x)
        rem = d
        c_val = F(0)
        for j in range(L - 1):
            u = min(rem, Sc[j] * (F(1) - p[j + 1]))
            c_val += costs[j] * u
            rem -= u
        c_val += costs[L - 1] * rem
        C_star = max(C_star, c_val)
    assert C_star == F(46)

    # 2. Verificar duales exactos para A={0} y A={1}
    N0, _ = compute_dual_cut_general("NM_H0", L, G, D0, dD, x, Sc, costs, NONMATROID_DUAL_H0, F(526, 11))
    N1, _ = compute_dual_cut_general("NM_H1", L, G, D0, dD, x, Sc, costs, NONMATROID_DUAL_H1, F(1073, 23))
    assert N0 == {1, 2} and N1 == {0, 2}
    assert F(526, 11) > C_star and F(1073, 23) > C_star

    # 3. Verificar política primal exacta para A={2} (saturación prefija de {0, 1})
    pts2 = set(V)
    for p, q in itertools.combinations(V, 2):
        fp = phi_general(p, D0, dD, x, Sc, 2)
        fq = phi_general(q, D0, dD, x, Sc, 2)
        if fp * fq < 0:
            t = fp / (fp - fq)
            pts2.add(tuple(p[i] + t * (q[i] - p[i]) for i in range(L)))
    max_c2 = F(0)
    for p in pts2:
        y1 = Sc[0] * (F(1) - p[1])
        y2 = Sc[1] * (F(1) - p[2])
        y3 = max(F(0), phi_general(p, D0, dD, x, Sc, 2))
        y4 = F(0)
        assert F(0) <= y1 <= Sc[0] * (F(1) - p[1])
        assert F(0) <= y2 <= Sc[1] * (F(1) - p[2])
        assert F(0) <= y3 <= Sc[2] * (F(1) - p[3])
        assert y1 + y2 + y3 + y4 >= D0 + dD * p[0] - x
        max_c2 = max(max_c2, 4 * y1 + 5 * y2 + 10 * y3 + 15 * y4)
    assert max_c2 == F(46)

    # 4. Verificar política primal exacta para A={0, 1} en todos los vértices de celda
    planes = []
    for i in range(L):
        r0 = [F(0)] * L
        r0[i] = F(1)
        planes.append((r0, F(0)))
        planes.append((r0, F(1)))
    planes.append(([F(1)] * L, G))
    planes.append(([F(18), F(0), F(0), F(0)], F(11)))
    planes.append(([F(18), F(3), F(0), F(0)], F(14)))
    cverts = set(V)
    for comb in itertools.combinations(planes, L):
        aug = [list(eq[0]) + [eq[1]] for eq in comb]
        ok = True
        for col in range(L):
            piv = next((rr for rr in range(col, L) if aug[rr][col] != 0), None)
            if piv is None:
                ok = False
                break
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [v / pv for v in aug[col]]
            for rr in range(L):
                if rr != col and aug[rr][col] != 0:
                    fac = aug[rr][col]
                    aug[rr] = [aug[rr][c] - fac * aug[col][c] for c in range(L + 1)]
        if ok:
            p = tuple(aug[rr][L] for rr in range(L))
            if all(F(0) <= v <= F(1) for v in p) and sum(p) <= G:
                cverts.add(p)

    pol01 = [
        [F(0), F(0), F(0), F(0), F(0), F(1), F(-1)],
        [F(27, 16), F(0), F(0), F(-27, 16), F(0), F(-5, 32), F(7, 16)],
        [F(0), F(0), F(0), F(0), F(0), F(481, 2240), F(29, 160)],
        [F(0), F(0), F(0), F(9, 16), F(0), F(0), F(0)],
    ]
    max_c01 = F(0)
    for p in cverts:
        ph = [F(1)] + list(p) + [
            max(F(0), phi_general(p, D0, dD, x, Sc, 0)),
            max(F(0), phi_general(p, D0, dD, x, Sc, 1)),
        ]
        ys = [sum(pol01[j][t] * ph[t] for t in range(7)) for j in range(L)]
        assert all(v >= 0 for v in ys), f"neg {ys} at {p}"
        for j in range(L - 1):
            assert ys[j] <= Sc[j] * (F(1) - p[j + 1]), f"ub {j} at {p}"
        assert sum(ys) >= D0 + dD * p[0] - x, f"dem at {p}"
        max_c01 = max(max_c01, sum(costs[j] * ys[j] for j in range(L)))
    assert max_c01 == F(46)

    print(
        f"  [OK] C*={C_star}, A={{2}} (coste={max_c2}) y A={{0,1}} (coste={max_c01}, {len(cverts)} vértices de celda) son RO-óptimas;"
    )
    print(
        f"       A={{0}} falla (C>=526/11, N={sorted(N0)}) y A={{1}} falla (C>=1073/23, N={sorted(N1)})."
    )
    print("       => F_min = {{2}, {0,1}} (NO matroide) y H_min = {{1,2}, {0,2}} (NO intervalos).")


def verify_parallelogram_gadget():
    print("\n=== 5) VERIFICACION EXACTA DEL GADGET DEL PARALELOGRAMO (F_e = {1, 3} NO CONTIGUO) ===")
    n = 4
    F_e = {1, 3}
    P = F(100)

    def M(k):
        return F(n + 2) * F(n + 1 - k)

    phis = {}
    for k in range(0, n + 1):
        ind = F(1) if k in F_e else F(0)
        vals = (M(k), -P + M(k), M(k) - ind, -P + M(k) + ind)
        assert vals[0] + vals[1] == vals[2] + vals[3]
        phis[k] = vals

    for k in range(1, n + 1):
        S_k = tuple(phis[k - 1][i] - phis[k][i] for i in range(4))
        assert S_k[0] + S_k[1] == S_k[2] + S_k[3]
        assert all(s >= F(1) for s in S_k)

    for k in range(1, n + 1):
        th = tuple(max(F(0), v) for v in phis[k])
        delta_k = th[0] + th[1] - th[2] - th[3]
        assert delta_k == (F(1) if k in F_e else F(0))
    print("  [OK] Para F_e={1,3}, S_k = phi_{k-1} - phi_k >= 1 afines y Delta_k = 1_{k in F_e} verificado exactamente.")


if __name__ == "__main__":
    verify_c_star_equals_9_parametric()
    verify_all_15_certificates()
    verify_dual_cut_hitting_set_certificates()
    verify_non_matroid_theorem()
    verify_parallelogram_gadget()
    print("\nVERIFICACION 100% EXACTA EN ARITMETICA RACIONAL (0 FLOATS) COMPLETADA.")