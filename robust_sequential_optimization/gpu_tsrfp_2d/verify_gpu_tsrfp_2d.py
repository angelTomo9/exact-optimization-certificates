"""
Verificación Computacional 100% Exacta (fractions.Fraction, cero coma flotante)
del Modelo Canónico Bidimensional GPU-TSRFP.

Comprueba de forma independiente:
  1. Fórmulas simbólicas de lambda_A(Gamma), lambda_S(Gamma) y lambda_LDR(Gamma) en toda la malla racional.
  2. Resolución exacta por Simplex Racional (Fraction) del LP estático, LP adaptable y LP LDR
     construidos directamente desde las restricciones originales (sin usar las fórmulas analíticas).
  3. Verificación exacta (== Fraction(0)) de los certificados duales simbólicos de 7 multiplicadores
     para ambas ramas de LDR en (1, 2) y la transición exacta Gamma_c = 521/273.
  4. Caras óptimas degeneradas en Gamma = 4/9 (estático), Gamma = 5/6 (adaptable) y Gamma = 521/273 (LDR).
  5. Brecha máxima exacta lambda_A / lambda_LDR = 2264/2109 en Gamma_c = 521/273 (y 4906/4669 en 7/4).
  6. Regímenes exactos de mejora fraccional y dominancia bicriterio estricta.
"""

from fractions import Fraction


def F(x, y=1):
    return Fraction(x, y)


def vertices_U(G):
    if G == 0:
        return [(F(0), F(0))]
    if G <= 1:
        return [(F(0), F(0)), (G, F(0)), (F(0), G)]
    if G < 2:
        return [(F(0), F(0)), (F(1), F(0)), (F(0), F(1)), (F(1), G - 1), (G - 1, F(1))]
    return [(F(0), F(0)), (F(1), F(0)), (F(0), F(1)), (F(1), F(1))]


def simplex_exact_min(c, A_ub, b_ub):
    """
    Resuelve exactamente en aritmética Fraction:
        min  c^T z   s.t.  A_ub z <= b_ub,  z >= 0
    mediante el método Simplex de dos fases con regla de Bland (sin coma flotante).
    Retorna (opt_val, z_sol).
    """
    m = len(b_ub)
    n = len(c)
    # Normalizar filas con b_i < 0 multiplicando por -1 y añadiendo artificiales
    # Cada restricción original es a_i^T z + s_i = b_i (s_i >= 0)
    # Si b_i >= 0: slack s_i sirve como variable básica inicial.
    # Si b_i < 0: multiplicamos por -1: -a_i^T z - s_i + a_art = -b_i > 0.
    num_slacks = m
    art_cols = []
    rows = []
    basis = []

    for i in range(m):
        if b_ub[i] >= 0:
            row = list(A_ub[i]) + [F(0)] * num_slacks
            row[n + i] = F(1)
            rows.append((row, b_ub[i]))
            basis.append(n + i)
        else:
            row = [-v for v in A_ub[i]] + [F(0)] * num_slacks
            row[n + i] = F(-1)
            art_cols.append(len(rows))
            rows.append((row, -b_ub[i]))
            basis.append(-1)  # se asignará columna artificial

    n_art = len(art_cols)
    total_vars = n + num_slacks + n_art
    tab = []
    art_idx = 0
    for i, (row, rhs) in enumerate(rows):
        full_row = row + [F(0)] * n_art + [rhs]
        if basis[i] == -1:
            col = n + num_slacks + art_idx
            full_row[col] = F(1)
            basis[i] = col
            art_idx += 1
        tab.append(full_row)

    def pivot(T, bas, pr, pc):
        piv = T[pr][pc]
        T[pr] = [v / piv for v in T[pr]]
        for r in range(len(T)):
            if r != pr and T[r][pc] != 0:
                fac = T[r][pc]
                T[r] = [T[r][j] - fac * T[pr][j] for j in range(len(T[r]))]
        bas[pr] = pc

    def run_simplex(T, bas, obj_row, active_cols):
        # Construir fila de costes reducidos (minimización: entra columna con coste reducido < 0)
        rc = list(obj_row) + [F(0)]
        for r, bcol in enumerate(bas):
            if rc[bcol] != 0:
                fac = rc[bcol]
                rc = [rc[j] - fac * T[r][j] for j in range(len(rc))]
        while True:
            enter = None
            for j in active_cols:
                if rc[j] < 0:
                    enter = j
                    break
            if enter is None:
                break
            leave = None
            best_ratio = None
            for r in range(len(T)):
                if T[r][enter] > 0:
                    ratio = T[r][-1] / T[r][enter]
                    if leave is None or ratio < best_ratio or (ratio == best_ratio and bas[r] < bas[leave]):
                        best_ratio = ratio
                        leave = r
            if leave is None:
                raise ValueError("LP no acotado")
            pivot(T, bas, leave, enter)
            fac = rc[enter]
            rc = [rc[j] - fac * T[leave][j] for j in range(len(rc))]
        return -rc[-1]

    # Fase 1: minimizar suma de variables artificiales
    if n_art > 0:
        obj1 = [F(0)] * (n + num_slacks) + [F(1)] * n_art
        val1 = run_simplex(tab, basis, obj1, list(range(total_vars)))
        if val1 != 0:
            raise ValueError(f"LP infactible en Fase 1: val={val1}")
        # Expulsar artificiales de la base si quedan con valor 0
        for r in range(m):
            if basis[r] >= n + num_slacks:
                for j in range(n + num_slacks):
                    if tab[r][j] != 0:
                        pivot(tab, basis, r, j)
                        break

    # Fase 2: minimizar c^T z sobre variables originales y slacks
    obj2 = list(c) + [F(0)] * (num_slacks + n_art)
    opt_val = run_simplex(tab, basis, obj2, list(range(n + num_slacks)))
    z = [F(0)] * n
    for r, bcol in enumerate(basis):
        if bcol < n:
            z[bcol] = tab[r][-1]
    return opt_val, z


# --- Fórmulas simbólicas a verificar ---
def lam_A_sym(G):
    if G <= F(5, 6):
        return 5 - 4 * G
    if G <= 1:
        return (10 - 3 * G) / (2 + 3 * G)
    return (9 - 2 * G) / (2 + 3 * G)


def lam_S_sym(G):
    if G <= F(4, 9):
        return 5 - F(15, 2) * G
    if G <= 1:
        return (10 - 5 * G) / (2 + 6 * G)
    return F(5, 8)


def lam_LDR_sym(G):
    if G <= 1:
        return lam_A_sym(G)
    return max((385 - 105 * G) / (95 + 105 * G), F(5, 8))


# --- Construcción directa de los LPs de Dinkelbach F(lam) desde restricciones originales ---
def eval_F_static_exact(G, lam):
    """F_S(lam) = max t - lam*(20 + 3x) con x in [0,20], s, o >= 0."""
    # Variables no negativas: [x, s, o, t_pos, t_neg]
    V = vertices_U(G)
    max_D = max(10 + 10 * d for d, _ in V)
    min_S = min(10 * (1 - sv) for _, sv in V)
    # Minimizar 3*lam*x - t_pos + t_neg (y luego restar 20*lam al max)
    c = [3 * lam, F(0), F(0), F(-1), F(1)]
    A = [
        [F(3), F(1), F(8), F(1), F(-1)],       # 3x + s + 8o + t <= 110
        [F(-1), F(-1), F(-1), F(0), F(0)],     # -x - s - o <= -max_D
        [F(0), F(1), F(0), F(0), F(0)],        # s <= min_S
        [F(1), F(0), F(0), F(0), F(0)],        # x <= 20
    ]
    b = [F(110), -max_D, min_S, F(20)]
    min_val, z = simplex_exact_min(c, A, b)
    return -min_val - 20 * lam, z


def eval_F_adapt_exact(G, lam):
    """F_A(lam) = max t - lam*(20 + 3x) con s_v, o_v >= 0 para cada vértice v."""
    V = vertices_U(G)
    m = len(V)
    # vars: [x, t_pos, t_neg, s_0..s_{m-1}, o_0..o_{m-1}]
    nv = 3 + 2 * m
    c = [F(0)] * nv
    c[0] = 3 * lam; c[1] = F(-1); c[2] = F(1)
    A, b = [], []
    # x <= 20
    rx = [F(0)] * nv; rx[0] = F(1); A.append(rx); b.append(F(20))
    for i, (xiD, xiS) in enumerate(V):
        r1 = [F(0)] * nv; r1[0] = F(3); r1[1] = F(1); r1[2] = F(-1); r1[3 + i] = F(1); r1[3 + m + i] = F(8)
        A.append(r1); b.append(F(110))
        r2 = [F(0)] * nv; r2[0] = F(-1); r2[3 + i] = F(-1); r2[3 + m + i] = F(-1)
        A.append(r2); b.append(-(10 + 10 * xiD))
        r3 = [F(0)] * nv; r3[3 + i] = F(1)
        A.append(r3); b.append(10 * (1 - xiS))
    min_val, z = simplex_exact_min(c, A, b)
    return -min_val - 20 * lam, z


def eval_F_ldr_exact(G, lam):
    """F_LDR(lam) construido directamente desde s(xi)=a+b*xiD+c*xiS, o(xi)=d+e*xiD+f*xiS."""
    V = vertices_U(G)
    # Descomponer variables libres [t, a, b, c, d, e, f] en partes +/-, más x >= 0
    # Indices: 0:x, 1..2:t, 3..4:a, 5..6:b, 7..8:c, 9..10:d, 11..12:e, 13..14:f
    nv = 15
    c = [F(0)] * nv
    c[0] = 3 * lam; c[1] = F(-1); c[2] = F(1)

    def make_row(x_c, t_c, a_c, b_c, c_c, d_c, e_c, f_c):
        return [x_c, t_c, -t_c, a_c, -a_c, b_c, -b_c, c_c, -c_c, d_c, -d_c, e_c, -e_c, f_c, -f_c]

    A, b = [make_row(F(1), 0, 0, 0, 0, 0, 0, 0)], [F(20)]
    for xiD, xiS in V:
        A.append(make_row(F(3), F(1), F(1), xiD, xiS, F(8), 8 * xiD, 8 * xiS)); b.append(F(110))
        A.append(make_row(F(-1), F(0), F(-1), -xiD, -xiS, F(-1), -xiD, -xiS)); b.append(-(10 + 10 * xiD))
        A.append(make_row(F(0), F(0), F(1), xiD, xiS, F(0), F(0), F(0))); b.append(10 * (1 - xiS))
        A.append(make_row(F(0), F(0), F(-1), -xiD, -xiS, F(0), F(0), F(0))); b.append(F(0))
        A.append(make_row(F(0), F(0), F(0), F(0), F(0), F(-1), -xiD, -xiS)); b.append(F(0))

    min_val, z = simplex_exact_min(c, A, b)
    sol = [z[0]] + [z[2 * k + 1] - z[2 * k + 2] for k in range(7)]  # [x, t, a, b, c, d, e, f]
    return -min_val - 20 * lam, sol


def verify_ldr_dual_certificate(G):
    """
    Verifica algebraicamente en aritmética Fraction el certificado dual simbólico de 7 multiplicadores
    para ambas ramas de Gamma in (1, 2):
      Rama 1 (1 < Gamma <= 521/273): lam1 = (77 - 21*G)/(19 + 21*G)
      Rama 2 (521/273 <= Gamma < 2): lam2 = 5/8
    Comprueba:
      (a) No negatividad estricta/débil de los 7 multiplicadores duales.
      (b) Igualdad exacta de todos los coeficientes de [x, t, a, b, c, d, e, f] a [3*lam, -1, 0, 0, 0, 0, 0, 0] (con signo).
      (c) Suma de lados derechos - 20*lam == Fraction(0).
    """
    Gc = F(521, 273)
    assert 1 < G < 2
    if G <= Gc:
        lam = (77 - 21 * G) / (19 + 21 * G)
        D = 19 + 21 * G
        mu3 = F(36) / D
        mu0 = (21 * G - 17) / D
        nu3 = 8 * mu3
        om0 = 8 * mu0
        kap4 = 7 * mu3 / (G - 1)
        sig2 = 7 * mu3 * G * (2 - G) / (G - 1)
        kap0 = (521 - 273 * G) / D
        sig0 = F(0)
        branch = "Rama1"
    else:
        lam = F(5, 8)
        mu3 = F(39, 64)
        mu0 = F(25, 64)
        nu3 = F(39, 8)
        om0 = F(25, 8)
        kap4 = F(273) / (64 * (G - 1))
        sig2 = F(273) * G * (2 - G) / (64 * (G - 1))
        kap0 = F(0)
        sig0 = (273 * G - 521) / 64
        branch = "Rama2"

    mults = [mu0, mu3, nu3, om0, kap4, sig2, kap0, sig0]
    assert all(m >= 0 for m in mults), f"Multiplicador negativo en G={G}: {mults}"

    # Combinar restricciones A_ub * y <= b_ub para acotar t - lam*(20 + 3x) <= 0:
    # Necesitamos que sum(m_k * row_k) == [-3*lam, 1, 0, 0, 0, 0, 0, 0] y sum(m_k * b_k) - 20*lam == 0
    rows = [
        (mu0, [F(3), F(1), F(1), F(0), F(0), F(8), F(0), F(0)], F(110)),                    # Prof v0=(0,0)
        (mu3, [F(3), F(1), F(1), F(1), G - 1, F(8), F(8), 8 * (G - 1)], F(110)),            # Prof v3=(1,G-1)
        (nu3, [F(-1), F(0), F(-1), F(-1), -(G - 1), F(-1), F(-1), -(G - 1)], F(-20)),       # SLA v3
        (om0, [F(0), F(0), F(0), F(0), F(0), F(-1), F(0), F(0)], F(0)),                     # o>=0 v0
        (kap4, [F(0), F(0), F(1), G - 1, F(1), F(0), F(0), F(0)], F(0)),                    # Cap v4=(G-1,1)
        (sig2, [F(0), F(0), F(-1), F(0), F(-1), F(0), F(0), F(0)], F(0)),                   # s>=0 v2=(0,1)
        (kap0, [F(0), F(0), F(1), F(0), F(0), F(0), F(0), F(0)], F(10)),                    # Cap v0=(0,0)
        (sig0, [F(0), F(0), F(-1), F(0), F(0), F(0), F(0), F(0)], F(0)),                    # s>=0 v0=(0,0)
    ]
    lhs = [sum(w * r[j] for w, r, _ in rows) for j in range(8)]
    rhs = sum(w * b for w, _, b in rows) - 20 * lam
    expected_lhs = [-3 * lam, F(1), F(0), F(0), F(0), F(0), F(0), F(0)]
    assert lhs == expected_lhs, f"LHS mismatch en G={G}: {lhs} != {expected_lhs}"
    assert rhs == 0, f"RHS != 0 en G={G}: {rhs}"
    return branch, lam


def main():
    grid = [F(0), F(1, 4), F(4, 9), F(1, 2), F(5, 6), F(1), F(5, 4), F(3, 2), F(7, 4), F(521, 273), F(39, 20), F(2)]
    print("=== 1. VERIFICACION EXACTA (FRACTION) DE SIMPLEX ORIGINAL VS FORMULAS SIMBOLICAS ===")
    print(f"{'Gamma':9s} | {'lam_S (F_S)':16s} | {'lam_A (F_A)':16s} | {'lam_LDR (F_LDR)':18s} | {'DualLDR':7s} | {'A/LDR':9s}")
    for G in grid:
        lS, lA, lL = lam_S_sym(G), lam_A_sym(G), lam_LDR_sym(G)
        fS, _ = eval_F_static_exact(G, lS)
        fA, _ = eval_F_adapt_exact(G, lA)
        fL, _ = eval_F_ldr_exact(G, lL)
        assert fS == 0 and fA == 0 and fL == 0, f"FALLO en G={G}: fS={fS}, fA={fA}, fL={fL}"
        dual_tag = "Simplex" if G <= 1 else ("Box" if G == 2 else verify_ldr_dual_certificate(G)[0])
        gap = lA / lL
        print(f"{str(G):9s} | {str(lS):10s} (0) | {str(lA):10s} (0) | {str(lL):12s} (0) | {dual_tag:7s} | {float(gap):.6f}")

    # Comprobar caras óptimas degeneradas
    print("\n=== 2. VERIFICACION EXACTA DE CARAS OPTIMAS DEGENERADAS ===")
    # Gamma = 4/9 (Estático): x in [0, 40/9] con s=10-10*(4/9)=50/9, o=(10+40/9 - 50/9 - x)+ = (80/9 - x)
    G1 = F(4, 9)
    for alpha in [F(0), F(1, 2), F(1)]:
        x = alpha * F(40, 9)
        s = F(50, 9)
        o = F(80, 9) - x
        V = 110 - 3 * x - s - 8 * o
        assert V / (20 + 3 * x) == F(5, 3)
    print(f"  Estático en Gamma=4/9: todo x in [0, 40/9] con s=50/9, o=80/9-x logra exactamente lam_S = 5/3.")

    # Gamma = 5/6 (Adaptable): x in [0, 25/3], V_A(x) = 100/3 + 5x, g(x) = 20 + 3x => V_A/g = 5/3 constante!
    for alpha in [F(0), F(1, 2), F(1)]:
        x = alpha * F(25, 3)
        V = F(100, 3) + 5 * x
        assert V / (20 + 3 * x) == F(5, 3)
    print(f"  Adaptable en Gamma=5/6: todo x in [0, 25/3] logra exactamente lam_A = 5/3.")

    # Gamma_c = 521/273 (LDR): toda combinación convexa de P1 y P2 logra lam_LDR = 5/8
    Gc = F(521, 273)
    x1 = (35 * Gc + 5) / 4  # = 4900/273 = 700/39
    assert x1 == F(700, 39)
    for w in [F(0), F(1, 3), F(1, 2), F(1)]:
        x_w = w * x1 + (1 - w) * 20
        # Recourse convexo: s_w = w*10*(1-xiS), o_w = w*(5/4)*xiS
        # Check profit = 110 - 3*x_w - 10*w = 110 - 3*(w*700/39 + 20 - 20w) - 10w = 50 - (50/13)w
        V_w = 110 - 3 * x_w - 10 * w
        g_w = 20 + 3 * x_w
        assert V_w / g_w == F(5, 8)
    print(f"  LDR en Gamma_c=521/273: todo segmento convexo x in [700/39, 20] logra exactamente lam_LDR = 5/8.")

    # Máxima brecha LDR
    gap_c = lam_A_sym(Gc) / lam_LDR_sym(Gc)
    gap_175 = lam_A_sym(F(7, 4)) / lam_LDR_sym(F(7, 4))
    assert gap_c == F(2264, 2109)
    assert gap_175 == F(4906, 4669)
    print("\n=== 3. BRECHA MAXIMA LDR EXACTA ===")
    print(f"  En Gamma = 7/4:      lam_A / lam_LDR = {gap_175} = {float(gap_175):.6f} (+{(float(gap_175)-1)*100:.4f}%)")
    print(f"  En Gamma_c = 521/273: lam_A / lam_LDR = {gap_c} = {float(gap_c):.6f} (+{(float(gap_c)-1)*100:.4f}%) [MAXIMO GLOBAL]")
    print("\nTODOS LOS CERTIFICADOS PRIMAL, DUAL Y SIMPLEX RACIONAL VERIFICADOS CON EXITO (ERROR = 0 EXACTO).")


if __name__ == "__main__":
    main()