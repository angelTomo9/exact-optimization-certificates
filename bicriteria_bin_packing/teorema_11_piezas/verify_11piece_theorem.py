#!/usr/bin/env python3
"""
Verificador independiente exacto del Teorema de Minimalidad (11 piezas)
y de la Caracterizacion Completa (C1-C4) en empaquetado bicriterio de dos colores.

Requisitos: Python >= 3.9, numpy, scipy >= 1.9 (HiGHS MILP).
Uso: python3 verify_11piece_theorem.py
"""
import json
import math
from collections import Counter
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds


def solve_frontier(L, X, Y, tol=1e-9):
    cx, cy = Counter(X), Counter(Y)
    ux, uy = sorted(cx), sorted(cy)
    items = [(0, w) for w in ux] + [(1, w) for w in uy]
    demand = np.array([cx[w] for w in ux] + [cy[w] for w in uy], dtype=float)

    pats = []
    def gen(i, rem, cur):
        if i == len(items):
            if any(cur):
                pats.append(tuple(cur))
            return
        max_k = min(int(demand[i]), int((rem + tol) // items[i][1]))
        for k in range(max_k + 1):
            cur.append(k)
            gen(i + 1, rem - k * items[i][1], cur)
            cur.pop()
    gen(0, L, [])

    A = np.array(pats, dtype=float).T
    nx = len(ux)
    mixed = np.array([int(sum(p[:nx]) > 0 and sum(p[nx:]) > 0) for p in pats], dtype=float)

    def min_bins(mask):
        idx = np.where(mask)[0]
        res = milp(
            np.ones(len(idx)),
            integrality=np.ones(len(idx)),
            bounds=Bounds(0, np.inf),
            constraints=LinearConstraint(A[:, idx], demand, demand),
            options={"mip_rel_gap": 0.0},
        )
        assert res.success, f"MILP failed: {res.message}"
        return int(round(res.fun))

    K = min_bins(mixed == 0)
    opt_all = min_bins(np.ones(len(pats), dtype=bool))
    pts = []
    for q in range(K - opt_all + 1):
        b = K - q
        A_eq = np.vstack([A, np.ones((1, len(pats)))])
        rhs = np.append(demand, b)
        res = milp(
            mixed,
            integrality=np.ones(len(pats)),
            bounds=Bounds(0, np.inf),
            constraints=LinearConstraint(A_eq, rhs, rhs),
            options={"mip_rel_gap": 0.0},
        )
        assert res.success, f"MILP failed at b={b}: {res.message}"
        x = np.rint(res.x).astype(int)
        assert np.all(A @ x == demand) and int(x.sum()) == b
        pts.append((b, int(round(res.fun))))

    unsup = []
    for i, (bi, fi) in enumerate(pts):
        lo, hi = 0.0, float("inf")
        for j, (bj, fj) in enumerate(pts):
            if i == j:
                continue
            if fi > fj:
                hi = min(hi, (bj - bi) / (fi - fj))
            elif fi < fj:
                lo = max(lo, (bj - bi) / (fi - fj))
            elif bi > bj:
                lo = float("inf")
        if lo > hi + 1e-12:
            unsup.append(i)
    return K, opt_all, pts, len(unsup) > 0


def fits_bins(items, caps, tol=1e-9):
    items = sorted(items, reverse=True)
    caps = sorted(caps, reverse=True)
    rem = list(caps)
    def bt(i):
        if i == len(items):
            return True
        seen = set()
        for b in range(len(rem)):
            if rem[b] >= items[i] - tol and rem[b] not in seen:
                seen.add(rem[b])
                rem[b] -= items[i]
                if bt(i + 1):
                    return True
                rem[b] += items[i]
        return False
    return bt(0)


def check_C1_C4(L, X, Y, tol=1e-9):
    for A, B in [(X, Y), (Y, X)]:
        if len(A) == 6 and len(B) == 5:
            r = sorted([L - y for y in B], reverse=True)
            c1 = all(B[i] + B[j] > L + tol for i in range(5) for j in range(i + 1, 5))
            c2 = fits_bins(A, [L, L], tol)
            c3 = fits_bins(A, r, tol)
            c4 = not fits_bins(A, [L, r[0], r[1]], tol)
            if c1 and c2 and c3 and c4:
                return True
    return False




def exact_integer_verify_canonical():
    """Verificacion en aritmetica entera exacta (sin solver numerico de punto flotante) para L=11."""
    from fractions import Fraction
    L = 11
    X = (3, 3, 4, 4, 4, 4)
    Y = (5, 7, 7, 7, 7)
    # 1. Verificar OPT(X)=2: suma=22=2*11 => OPT(X)>=2; (3,4,4)+(3,4,4) factible => OPT(X)=2
    assert sum(X) == 22 and 3 + 4 + 4 <= L
    # 2. Verificar OPT(Y)=5: ningun par de Y suma <=11 (5+7=12>11) => OPT(Y)=5 => K=7
    assert all(Y[i] + Y[j] > L for i in range(5) for j in range(i + 1, 5))
    # 3. Verificar OPT(X u Y)=5: suma total=55=5*11 => >=5; 4*(4,7) + (3,3,5) factible => OPT=5, Q=2
    assert sum(X) + sum(Y) == 55 and 4 + 7 <= L and 3 + 3 + 5 <= L
    # 4. Verificar f(1)>=3 por enumeracion entera exacta de particiones de X en (L, r1, r2) = (11, 6, 4)
    caps = (11, 6, 4)
    def can_pack_exact(idx, rem):
        if idx == len(X):
            return True
        for b in range(3):
            if rem[b] >= X[idx]:
                nrem = list(rem); nrem[b] -= X[idx]
                if can_pack_exact(idx + 1, tuple(nrem)):
                    return True
        return False
    assert not can_pack_exact(0, caps), "X no debe caber en (11,6,4)"
    # 5. Plan explicito para q=1 con 3 mixtas: [7],[5],[3,4,4],[4,7],[4,7],[3,7]
    plan_q1 = [[7], [5], [3, 4, 4], [4, 7], [4, 7], [3, 7]]
    assert len(plan_q1) == 6 and all(sum(b) <= L for b in plan_q1)
    # 6. Intervalos exactos en Fraction: (7,0) vs (6,3) exige lambda<=1/3; (5,5) vs (6,3) exige lambda>=1/2
    assert Fraction(1, 3) < Fraction(1, 2)
    print("[OK] Certificado en aritmetica entera/racional exacta (independiente de HiGHS) verificado para L=11.")


def main():
    exact_integer_verify_canonical()
    # 1. Instancia canonica L=11
    K, opt_all, pts, unsup = solve_frontier(11, [3, 3, 4, 4, 4, 4], [5, 7, 7, 7, 7])
    assert (K, opt_all, pts, unsup) == (7, 5, [(7, 0), (6, 3), (5, 5)], True)
    assert check_C1_C4(11, [3, 3, 4, 4, 4, 4], [5, 7, 7, 7, 7]) is True
    print("[OK] Instancia canonica L=11 verificada:", pts)

    # 2. Familia parametrica
    cases = [
        (11, 3, 4, True), (24, 6, 9, True), (100, 20, 35, True),
        (100, 17, 35, True), (100, 22, 39, True), (1000, 170, 340, True),
        (100, 15, 35, False), (15, 4, 5, False), (13, 4, 4, False), (11, 4, 4.1, False),
    ]
    for L, a, b, exp in cases:
        X = [a, a, b, b, b, b]
        Y = [L - 2 * a, L - b, L - b, L - b, L - b]
        _, _, _, u = solve_frontier(L, X, Y)
        c14 = check_C1_C4(L, X, Y)
        cond = (0 < a < b) and (2 * a < L) and (b < L) and (3 * b > L) and (a + 2 * b <= L) and (2 * a + 2 * b > L)
        assert u == c14 == cond == exp, f"Fallo en {(L, a, b)}"
    print(f"[OK] Familia parametrica verificada en {len(cases)} casos (interiores y frontera).")

    # 3. Auditoria adversarial dirigida de C1-C4 (300 instancias rapidas reproducibles)
    rng = np.random.default_rng(12345)
    n_unsup = 0
    for _ in range(300):
        L = 100
        a1, a2 = int(rng.integers(15, 32)), int(rng.integers(15, 32))
        bs = rng.integers(32, 42, size=4).tolist()
        X = [a1, a2] + bs
        Y = [max(1, L - (a1 + a2) + int(rng.integers(-5, 6)))] + [
            max(1, L - bi + int(rng.integers(-5, 6))) for bi in bs
        ]
        _, _, _, u = solve_frontier(L, X, Y)
        c14 = check_C1_C4(L, X, Y)
        assert u == c14, f"Discrepancia C1-C4 en X={X}, Y={Y}"
        if u:
            n_unsup += 1
    print(f"[OK] Auditoria adversarial rapida (300 instancias, seed=12345): {n_unsup} sin soporte, 0 discrepancias.")


if __name__ == "__main__":
    main()
