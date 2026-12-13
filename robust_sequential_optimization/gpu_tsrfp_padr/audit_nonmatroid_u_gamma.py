"""
Auditoría independiente (100% aritmética exacta con fractions.Fraction)
de la instancia no-matroide bajo incertidumbre presupuestada U_{3/2}:
  L = 4, Gamma = 3/2, x = 21
  D(xi) = 10 + 18*xi_D  =>  d(xi) = -11 + 18*xi_D
  S_1 = 3(1 - xi_1), S_2 = 3(1 - xi_2), S_3 = 5(1 - xi_3)
  c = (4, 5, 10, 15)

Sin importaciones de scripts previos ni librerías de punto flotante.
"""
from fractions import Fraction as F
import itertools


# ---------------------------------------------------------------------------
# Utilidades exactas de geometría poliédrica en Q^d
# ---------------------------------------------------------------------------

def solve_linear_exact(A, b):
    """Eliminación gaussiana exacta en Q. Devuelve tupla de Fraction o None si singular."""
    n = len(b)
    M = [[F(A[i][j]) for j in range(n)] + [F(b[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [val / pv for val in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                factor = M[r][col]
                M[r] = [M[r][j] - factor * M[col][j] for j in range(n + 1)]
    return tuple(M[i][n] for i in range(n))


def in_U_gamma(p, Gamma):
    return all(F(0) <= x <= F(1) for x in p) and sum(p) <= Gamma


def vertices_U_gamma(dim, Gamma):
    """Enumera exactamente todos los vértices de U_Gamma = {xi in [0,1]^dim : sum xi <= Gamma}."""
    verts = set()
    # Vértices 0/1
    for bits in itertools.product((F(0), F(1)), repeat=dim):
        if sum(bits) <= Gamma:
            verts.add(bits)
    # Vértices con exactamente una coordenada fraccionaria Gamma - floor(Gamma)
    k_int = int(Gamma)
    frac = Gamma - k_int
    if frac > 0:
        for i in range(dim):
            for bits in itertools.product((F(0), F(1)), repeat=dim - 1):
                if sum(bits) == k_int:
                    p = bits[:i] + (frac,) + bits[i:]
                    verts.add(p)
    return sorted(verts)


# ---------------------------------------------------------------------------
# Definición de la instancia L=4, Gamma=3/2, x=21
# ---------------------------------------------------------------------------

L = 4
DIM = 4
GAMMA = F(3, 2)
D0, dD, X = F(10), F(18), F(21)
SC = [F(3), F(3), F(5)]
COSTS = [F(4), F(5), F(10), F(15)]


def d_val(p):
    return D0 + dD * p[0] - X


def cap_val(j, p):
    return SC[j] * (F(1) - p[j + 1])


def phi_coeffs(k):
    """Devuelve (a0, [a1..a4]) tal que phi_k(xi) = a0 + a . xi."""
    a0 = D0 - X - sum(SC[:k])
    av = [dD, F(0), F(0), F(0)]
    for j in range(k):
        av[j + 1] = SC[j]
    return a0, av


def eval_phi(k, p):
    a0, av = phi_coeffs(k)
    return a0 + sum(av[i] * p[i] for i in range(DIM))


def eval_theta(k, p):
    v = eval_phi(k, p)
    return v if v > 0 else F(0)


def arrangement_vertices(A_set):
    """Enumera exactamente todos los vértices del arreglo de hiperplanos {phi_k=0 : k in A_set} en U_Gamma."""
    A_eq = []
    b_eq = []
    for i in range(DIM):
        row_lo = [F(0)] * DIM
        row_lo[i] = -F(1)
        A_eq.append(row_lo)
        b_eq.append(F(0))
        row_hi = [F(0)] * DIM
        row_hi[i] = F(1)
        A_eq.append(row_hi)
        b_eq.append(F(1))
    A_eq.append([F(1)] * DIM)
    b_eq.append(GAMMA)
    for k in A_set:
        a0, av = phi_coeffs(k)
        A_eq.append(av)
        b_eq.append(-a0)

    verts = set()
    for idx in itertools.combinations(range(len(A_eq)), DIM):
        p = solve_linear_exact([A_eq[i] for i in idx], [b_eq[i] for i in idx])
        if p is not None and in_U_gamma(p, GAMMA):
            verts.add(p)
    return sorted(verts)


def merit_order_cost(p):
    rem = max(F(0), d_val(p))
    total = F(0)
    for j in range(L - 1):
        u = min(rem, cap_val(j, p))
        total += COSTS[j] * u
        rem -= u
    total += COSTS[L - 1] * rem
    return total


# ---------------------------------------------------------------------------
# Certificados duales exactos (11 átomos cada uno)
# ---------------------------------------------------------------------------

DUAL_A0 = [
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

DUAL_A1 = [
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


def audit_dual(name, entries, expected_obj, expected_N):
    print(f"\n--- Auditoría dual exacta: {name} ---")
    # 1. Soporte en U_{3/2} y pesos positivos
    mu_C_mass = F(0)
    dual_obj = F(0)
    for (p, kind, j), w in entries:
        assert in_U_gamma(p, GAMMA), f"Punto fuera de U_{{3/2}}: {p}"
        assert w > 0, f"Peso no positivo: {w}"
        if kind == "cost":
            mu_C_mass += w
        elif kind == "dem":
            dual_obj += w * d_val(p)
        elif kind == "ub":
            dual_obj -= w * cap_val(j, p)
    assert mu_C_mass == F(1), f"Masa de mu^C = {mu_C_mass} != 1"
    assert dual_obj == expected_obj, f"Objetivo dual = {dual_obj} != {expected_obj}"
    print(f"  Átomos: {len(entries)} | Todos en U_{{3/2}} con pesos > 0 | int d(mu^C) = {mu_C_mass}")
    print(f"  Objetivo dual exacto = {dual_obj} ({float(dual_obj):.6f}) > C* = 46")

    # Función para integrar f(p) respecto a nu_j = mu_j^+ - mu_j^- - mu^D + c_j mu^C
    def int_nu(j, fn):
        acc = F(0)
        for (p, kind, idx), w in entries:
            val = fn(p)
            if kind == "ub" and idx == j:
                acc += w * val
            elif kind == "lb" and idx == j:
                acc -= w * val
            elif kind == "dem":
                acc -= w * val
            elif kind == "cost":
                acc += COSTS[j] * w * val
        return acc

    # 2. Todos los momentos afines int 1 d(nu_j) y int xi_i d(nu_j)
    print("  Momentos afines (int 1 dnu_j, int xi_D dnu_j, int xi_1 dnu_j, int xi_2 dnu_j, int xi_3 dnu_j):")
    for j in range(L):
        m0 = int_nu(j, lambda p: F(1))
        mi = [int_nu(j, lambda p, ii=i: p[ii]) for i in range(DIM)]
        assert m0 == 0 and all(x == 0 for x in mi), f"Momento afín no nulo en j={j}: {m0}, {mi}"
        print(f"    j={j+1}: (0, 0, 0, 0, 0) [OK]")

    # 3. Todos los residuos r_{j,k} = int theta_k d(nu_j) para k = 0, 1, 2, 3
    print("  Residuos r_{j,k} = int theta_k d(nu_j):")
    N_y = set()
    for k in range(L):
        row = [int_nu(j, lambda p, kk=k: eval_theta(kk, p)) for j in range(L)]
        if any(r != 0 for r in row):
            N_y.add(k)
        print(f"    k={k} (H_{k}): {[str(r) for r in row]}")
    assert N_y == expected_N, f"N(y) = {N_y} != {expected_N}"
    print(f"  Corte dual verificado: N(y) = {sorted(N_y)} [OK]")


def main():
    print("=" * 72)
    print("AUDITORÍA INDEPENDIENTE (100% EXACTA): INSTANCIA NO-MATROIDE L=4, U_{3/2}")
    print("=" * 72)

    # 1. Vértices de U_{3/2}, C* y A_act
    V_base = vertices_U_gamma(DIM, GAMMA)
    print(f"\n1. Vértices de U_{{3/2}}: {len(V_base)}")
    active = []
    for k in range(L):
        vals = [eval_phi(k, p) for p in V_base]
        mn, mx = min(vals), max(vals)
        is_act = (mn < 0 and mx > 0)
        if is_act:
            active.append(k)
        print(f"   phi_{k}: min={mn}, max={mx} -> {'ACTIVA' if is_act else 'INACTIVA'}")
    assert active == [0, 1, 2], f"A_act = {active} != [0, 1, 2]"

    V_all = arrangement_vertices([0, 1, 2])
    C_star = max(merit_order_cost(p) for p in V_all)
    argmax_pts = [p for p in V_all if merit_order_cost(p) == C_star]
    assert C_star == F(46)
    print(f"   Vértices del arreglo completo {{0,1,2}}: {len(V_all)}")
    print(f"   C* exacto = {C_star} (alcanzado en {len(argmax_pts)} punto(s), ej. {argmax_pts[0]}) [OK]")

    # 2. Política primal exacta para A = {2}
    print("\n2. Política primal exacta para A = {2}:")
    print("   y1 = 3(1 - xi_1), y2 = 3(1 - xi_2), y3 = theta_2, y4 = 0")
    V_A2 = arrangement_vertices([2])
    max_cost_A2 = F(0)
    for p in V_A2:
        y = [cap_val(0, p), cap_val(1, p), eval_theta(2, p), F(0)]
        assert all(yj >= 0 for yj in y)
        for j in range(L - 1):
            assert y[j] <= cap_val(j, p)
        assert sum(y) >= d_val(p)
        cost = sum(COSTS[j] * y[j] for j in range(L))
        assert cost <= C_star
        if cost > max_cost_A2:
            max_cost_A2 = cost
    assert max_cost_A2 == C_star
    print(f"   Verificada en {len(V_A2)} vértices celulares: factible y max coste = {max_cost_A2} == C* [OK]")

    # 3. Política primal exacta para A = {0, 1}
    print("\n3. Política primal exacta para A = {0, 1}:")
    print("   y1 = theta_0 - theta_1")
    print("   y2 = (27/16)(1 - xi_2) - (5/32)theta_0 + (7/16)theta_1")
    print("   y3 = (481/2240)theta_0 + (29/160)theta_1")
    print("   y4 = (9/16)xi_2")
    V_A01 = arrangement_vertices([0, 1])
    max_cost_A01 = F(0)
    for p in V_A01:
        t0, t1 = eval_theta(0, p), eval_theta(1, p)
        y1 = t0 - t1
        y2 = F(27, 16) * (F(1) - p[2]) - F(5, 32) * t0 + F(7, 16) * t1
        y3 = F(481, 2240) * t0 + F(29, 160) * t1
        y4 = F(9, 16) * p[2]
        y = [y1, y2, y3, y4]
        assert all(yj >= 0 for yj in y), f"Negatividad en {p}: {y}"
        for j in range(L - 1):
            assert y[j] <= cap_val(j, p), f"Capacidad violada en {p}, j={j}: {y[j]} > {cap_val(j, p)}"
        assert sum(y) >= d_val(p), f"Demanda violada en {p}: {sum(y)} < {d_val(p)}"
        cost = sum(COSTS[j] * y[j] for j in range(L))
        assert cost <= C_star, f"Coste violado en {p}: {cost} > {C_star}"
        if cost > max_cost_A01:
            max_cost_A01 = cost
    assert max_cost_A01 == C_star
    print(f"   Verificada en {len(V_A01)} vértices celulares: factible y max coste = {max_cost_A01} == C* [OK]")

    # 4. Certificados duales exactos para A = {0} y A = {1}
    audit_dual("A = {0}", DUAL_A0, F(526, 11), {1, 2})
    audit_dual("A = {1}", DUAL_A1, F(1073, 23), {0, 2})

    print("\n" + "=" * 72)
    print("TODAS LAS VERIFICACIONES EXACTAS SUPERADAS (0 ERRORES, 0 FLOATS)")
    print("=" * 72)


if __name__ == "__main__":
    main()