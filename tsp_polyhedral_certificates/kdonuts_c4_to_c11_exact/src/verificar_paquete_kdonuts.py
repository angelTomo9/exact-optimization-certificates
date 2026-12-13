#!/usr/bin/env python3
"""
Verificador reproducible e independiente para la familia de desigualdades de exceso metrico
truncado a^(k)^T x >= 2(k-1)^2 en los k-donuts de Boyd-Sebo c(k), k = 4..11.

Comprueba desde cero (construyendo el grafo base y su cierre metrico por Dijkstra):
  1. Cierre metrico W^(k) y ausencia de atajos de vuelta larga para aristas SAME y ADJ.
  2. Construccion explicita del camino Hamiltoniano P*(s,t) que alcanza D_0(s,t) = W^(k)(s,t) - 1
     en todos los pares (s,t) del bloque C_0 para k = 4..11.
  3. Certificado dual racional exacto (y_v = 1/2, lambda = 1) sobre las n(n-1)/2 aristas.
  4. Independencia algebraica a^(k) notin span(W^(k), deg) mediante los dos 4-ciclos alternos.
  5. Tours testigo T_opt^(k), T_match^(k) (k par) y T_odd^(k) (k impar), incluyendo la
     verificacion de aristas de cierre y umbral real beta_min^R(k) vs entero beta_min(k).
  6. Pruebas de regresion automatizadas (assert) contra data/instancias_c4_c11_esperado.json:
     el script aborta con AssertionError si cualquier cifra certificada cambia.
"""

import heapq
import json
import os
import sys
import time
from fractions import Fraction

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_PATH = os.path.join(ROOT_DIR, "data", "instancias_c4_c11_esperado.json")
OUT_JSON = os.path.join(ROOT_DIR, "out", "resumen_certificado_c4_c11.json")
INF = 10**9


def build_k_donut_from_scratch(k):
    """Construye el grafo ponderado base de c(k) y su cierre metrico W^(k)."""
    b = 2 * k + 2
    n = k * b
    adj = {u: [] for u in range(n)}
    raw_edges = []

    def add_e(u, v, w):
        adj[u].append((v, w))
        adj[v].append((u, w))
        raw_edges.append((u, v, w))

    for i in range(k):
        base = i * b
        L0, L1 = base, base + 1
        R0, R1 = base + k + 1, base + 2 * k + 1
        add_e(L0, L1, 1)
        add_e(R0, R1, 1)
        prev = L0
        for step in range(1, k):
            cur = base + 1 + step
            add_e(prev, cur, 1)
            prev = cur
        add_e(prev, R0, 1)
        prev = L1
        for step in range(1, k):
            cur = base + k + 1 + step
            add_e(prev, cur, 1)
            prev = cur
        add_e(prev, R1, 1)

    for i in range(k):
        j = (i + 1) % k
        add_e(i * b + k + 1, j * b + 0, k)
        add_e(i * b + 2 * k + 1, j * b + 1, k)

    W = [[0] * n for _ in range(n)]
    for s in range(n):
        dist = [INF] * n
        dist[s] = 0
        pq = [(0, s)]
        while pq:
            d, u = heapq.heappop(pq)
            if d > dist[u]:
                continue
            for v, w in adj[u]:
                if d + w < dist[v]:
                    dist[v] = d + w
                    heapq.heappush(pq, (d + w, v))
        W[s] = dist
    return n, b, raw_edges, W


def beta_min_int(k):
    return (3 * k - 6) if (k % 2 == 0) else (3 * k - 7)


def beta_min_real(k):
    if k % 2 == 0:
        return Fraction(3 * k - 7) + Fraction(4, k)
    return Fraction(3 * k - 7)


def verify_explicit_D0_paths(k, b, W):
    """Verifica el camino Hamiltoniano explicito P*(s,t) con coste a^(k) = W(s,t) - 1 en C_0."""
    # Orden ciclico de C_0: L0 -> outer -> R0 -> R1 -> inner rev -> L1 -> L0
    cyc = [0] + [1 + s for s in range(1, k)] + [k + 1, 2 * k + 1] + [k + 1 + s for s in range(k - 1, 0, -1)] + [1]
    assert len(cyc) == b and len(set(cyc)) == b
    for idx in range(b):
        assert W[cyc[idx]][cyc[(idx + 1) % b]] == 1

    # Para cada par (i, j) con i != j, construimos P*(cyc[i], cyc[j]) y verificamos exactitud
    for i in range(b):
        for j in range(b):
            if i == j:
                continue
            d_fwd = (j - i) % b
            d_bwd = (i - j) % b
            if d_fwd <= d_bwd:
                d = d_fwd
                step = 1
            else:
                d = d_bwd
                step = -1
            assert W[cyc[i]][cyc[j]] == d

            if d == 1:
                path = [cyc[(i - step * r) % b] for r in range(b)]
            else:
                part1 = [cyc[(i + step * r) % b] for r in range(d)]
                part2 = [cyc[(i - step * r) % b] for r in range(1, b - d + 1)]
                path = part1 + part2

            assert len(path) == b and len(set(path)) == b
            assert path[0] == cyc[i] and path[-1] == cyc[j]
            a_cost = sum(W[path[m]][path[m + 1]] - 1 for m in range(b - 1))
            assert a_cost == d - 1, f"Fallo en P* para k={k}, i={i}, j={j}: {a_cost} != {d - 1}"


def block_0cost_same_side(base, k, side, start_idx):
    outer = [base + 0] + [base + 1 + s for s in range(1, k)] + [base + k + 1]
    inner = [base + 1] + [base + k + 1 + s for s in range(1, k)] + [base + 2 * k + 1]
    if side == "L":
        return (outer + list(reversed(inner))) if start_idx == 0 else (inner + list(reversed(outer)))
    return (list(reversed(outer)) + inner) if start_idx == 0 else (list(reversed(inner)) + outer)


def block_crossing_L0_R0(base, k):
    outer = [base + 0] + [base + 1 + s for s in range(1, k)] + [base + k + 1]
    inner = [base + 1] + [base + k + 1 + s for s in range(1, k)] + [base + 2 * k + 1]
    return [outer[0]] + inner + outer[1:]


def build_T_opt(k, b):
    tour = [2 * k + 1] + [k + 1 + s for s in range(k - 1, 0, -1)] + [1, 0] + [1 + s for s in range(1, k)] + [k + 1]
    for i in range(1, k - 1):
        base = i * b
        tour.extend([base + 0] + [base + 1 + s for s in range(1, k)] + [base + k + 1])
    baseL = (k - 1) * b
    tour.extend(
        [baseL + 0] + [baseL + 1 + s for s in range(1, k)] + [baseL + k + 1, baseL + 2 * k + 1]
        + [baseL + k + 1 + s for s in range(k - 1, 0, -1)] + [baseL + 1]
    )
    for i in range(k - 2, 0, -1):
        base = i * b
        tour.extend([base + 2 * k + 1] + [base + k + 1 + s for s in range(k - 1, 0, -1)] + [base + 1])
    return tour


def build_T_match_even(k, b):
    assert k >= 4 and k % 2 == 0
    tour = []
    for t in range(k // 2):
        if t % 2 == 0:
            u, v = 2 * t + 1, 2 * t
            tour.extend(block_0cost_same_side(u * b, k, "L", 1))
            tour.extend(block_0cost_same_side(v * b, k, "R", 0))
        else:
            u, v = 2 * t, 2 * t + 1
            tour.extend(block_0cost_same_side(u * b, k, "R", 1))
            tour.extend(block_0cost_same_side(v * b, k, "L", 0))
    return tour


def build_T_odd(k, b):
    assert k >= 5 and k % 2 == 1
    tour = []
    tour.extend(block_0cost_same_side(0 * b, k, "R", 1))
    tour.extend(block_crossing_L0_R0(1 * b, k))
    tour.extend(block_0cost_same_side(2 * b, k, "L", 0))
    for u in range(4, k, 2):
        v = u - 1
        tour.extend(block_0cost_same_side(u * b, k, "L", 1))
        tour.extend(block_0cost_same_side(v * b, k, "R", 0))
    return tour


def audit_tour(tour, k, b, W, beta):
    n = k * b
    assert len(tour) == n and len(set(tour)) == n and min(tour) == 0 and max(tour) == n - 1
    blk = [v // b for v in range(n)]
    w_tot = 0
    a_tot = Fraction(0)
    same_e = adj_e = na_cnt = adj_cnt = 0
    na_edges = []
    for idx in range(n):
        u, v = tour[idx], tour[(idx + 1) % n]
        w = W[u][v]
        w_tot += w
        dist = min((blk[u] - blk[v]) % k, (blk[v] - blk[u]) % k)
        if dist == 0:
            same_e += w - 1
            a_tot += w - 1
        elif dist == 1:
            adj_cnt += 1
            adj_e += w - 1
            a_tot += w - 1
        else:
            na_cnt += 1
            na_edges.append({"u": u, "v": v, "bu": blk[u], "bv": blk[v], "W": w, "W_minus_1": w - 1})
            a_tot += min(Fraction(w - 1), Fraction(beta))
    return {
        "n_vertices": n,
        "W_total": w_tot,
        "a_total": a_tot,
        "SAME_excess": same_e,
        "ADJ_count": adj_cnt,
        "ADJ_excess": adj_e,
        "NONADJ_count": na_cnt,
        "NONADJ_edges": na_edges,
    }


def main():
    t0 = time.time()
    with open(DATA_PATH, "r", encoding="utf-8") as f:
        expected_doc = json.load(f)

    print(f"Python: {sys.version.split()[0]} | Paquete congelado Boyd-Sebo k-donuts (k=4..11)")
    print(f"Archivo de referencia: {os.path.relpath(DATA_PATH, ROOT_DIR)}\n")

    results = {"python_version": sys.version.split()[0], "instancias": {}}

    for k in range(4, 12):
        exp = expected_doc["instancias"][str(k)]
        n, b, raw_edges, W = build_k_donut_from_scratch(k)
        LP_BS = 3 * k * k + k
        OPT_BS = 4 * k * k - 2 * k + 2
        B = 2 * (k - 1) ** 2
        beta_int = beta_min_int(k)
        beta_real = beta_min_real(k)
        beta_raw = 3 * k - 1
        blk = [v // b for v in range(n)]

        # 1. Verificacion explicita de P*(s,t) para D_0(s,t) = W(s,t) - 1
        verify_explicit_D0_paths(k, b, W)

        # 2. Verificacion del certificado dual racional exacto (y_v = 1/2, lambda = 1)
        def a_val(u, v, cap=beta_int):
            dist = min((blk[u] - blk[v]) % k, (blk[v] - blk[u]) % k)
            return min(Fraction(W[u][v] - 1), Fraction(cap)) if dist >= 2 else Fraction(W[u][v] - 1)

        num_e = num_zero = num_pos = 0
        min_pos = max_rc = None
        for u in range(n):
            for v in range(u + 1, n):
                num_e += 1
                ae = a_val(u, v, beta_int)
                rc = Fraction(W[u][v]) - Fraction(1) - ae
                assert rc >= 0
                if rc == 0:
                    num_zero += 1
                else:
                    num_pos += 1
                    if min_pos is None or rc < min_pos:
                        min_pos = rc
                    if max_rc is None or rc > max_rc:
                        max_rc = rc
                # Tambien con el umbral real beta_min^R(k)
                assert Fraction(W[u][v]) - Fraction(1) - a_val(u, v, beta_real) >= 0

        # 3. Independencia algebraica de span(W^(k), deg) via los dos 4-ciclos
        da_na = a_val(0, 2 * b) + a_val(1, 2 * b + 1) - a_val(0, 2 * b + 1) - a_val(1, 2 * b)
        dw_na = W[0][2 * b] + W[1][2 * b + 1] - W[0][2 * b + 1] - W[1][2 * b]
        assert da_na == 0 and dw_na == -2

        da_sa = a_val(0, 1) + a_val(2, 3) - a_val(0, 3) - a_val(1, 2)
        dw_sa = W[0][1] + W[2][3] - W[0][3] - W[1][2]
        assert da_sa == -2 and dw_sa == -2

        # 4. Tours testigo T_opt y T_crit (entero y real)
        T_opt = build_T_opt(k, b)
        st_opt = audit_tour(T_opt, k, b, W, beta_int)
        assert st_opt["W_total"] == OPT_BS and st_opt["a_total"] == B

        if k % 2 == 0:
            T_crit = build_T_match_even(k, b)
            crit_name = "T_match_even"
        else:
            T_crit = build_T_odd(k, b)
            crit_name = "T_odd"

        st_crit_int = audit_tour(T_crit, k, b, W, beta_int)
        st_crit_m1 = audit_tour(T_crit, k, b, W, beta_int - 1)
        st_crit_real = audit_tour(T_crit, k, b, W, beta_real)
        assert st_crit_real["a_total"] == B, f"Umbral real no ajustado en k={k}: {st_crit_real['a_total']} != {B}"
        assert st_crit_int["a_total"] >= B and st_crit_m1["a_total"] < B
        # Todas las aristas NON-ADJ del tour critico deben estar activamente truncadas (W-1 >= beta_raw > beta)
        for e in st_crit_int["NONADJ_edges"]:
            assert e["W_minus_1"] >= beta_raw > beta_int

        # 5. Aserciones estrictas de regresion contra data/instancias_c4_c11_esperado.json
        assert n == exp["n"]
        assert b == exp["b"]
        assert num_e == exp["num_aristas"]
        assert LP_BS == exp["LP_BS"]
        assert OPT_BS == exp["OPT_BS"]
        assert B == exp["B"]
        assert beta_int == exp["beta_min_entero"]
        assert str(beta_real) == exp["beta_min_real"]
        assert beta_raw == exp["beta_raw"]
        assert num_zero == exp["dual_ceros"]
        assert num_pos == exp["dual_positivos"]
        assert str(min_pos) == exp["dual_min_pos"]
        assert str(max_rc) == exp["dual_max_rc"]
        assert crit_name == exp["T_crit_nombre"]
        assert int(st_crit_int["a_total"]) == exp["T_crit_a_en_beta"]
        assert int(st_crit_m1["a_total"]) == exp["T_crit_a_en_beta_menos_1"]
        assert st_crit_int["SAME_excess"] == exp["T_crit_SAME"]
        assert st_crit_int["ADJ_count"] == exp["T_crit_ADJ_cnt"]
        assert st_crit_int["NONADJ_count"] == exp["T_crit_NONADJ_cnt"]

        print(
            f"[PASS] c({k:2d}): n={n:3d}, E={num_e:5d} | OPT={OPT_BS:3d}, B={B:3d} | "
            f"beta_R={str(beta_real):>5s}, beta_Z={beta_int:2d} (<{beta_raw:2d}) | "
            f"rc: {num_zero:4d} ceros, {num_pos:5d} pos (min={min_pos}, max={max_rc}) | "
            f"{crit_name}: a(beta_R)={st_crit_real['a_total']}, a(beta_Z)={st_crit_int['a_total']}, "
            f"a(beta_Z-1)={st_crit_m1['a_total']} < {B} | D_0 P*(s,t) OK"
        )

        results["instancias"][str(k)] = {
            "k": k, "n": n, "b": b, "num_aristas": num_e,
            "LP_BS": LP_BS, "OPT_BS": OPT_BS, "B": B,
            "beta_min_entero": beta_int, "beta_min_real": str(beta_real), "beta_raw": beta_raw,
            "dual": {"y_v": "1/2", "lambda": "1", "ceros": num_zero, "positivos": num_pos,
                     "min_pos": str(min_pos), "max_rc": str(max_rc)},
            "cuatro_ciclos": {"da_na": int(da_na), "dw_na": dw_na, "da_sa": int(da_sa), "dw_sa": dw_sa},
            "T_opt": {"W_total": st_opt["W_total"], "a_total": int(st_opt["a_total"])},
            "T_crit": {
                "nombre": crit_name,
                "a_en_beta_real": str(st_crit_real["a_total"]),
                "a_en_beta_entero": int(st_crit_int["a_total"]),
                "a_en_beta_entero_menos_1": int(st_crit_m1["a_total"]),
                "SAME_excess": st_crit_int["SAME_excess"],
                "ADJ_count": st_crit_int["ADJ_count"],
                "NONADJ_count": st_crit_int["NONADJ_count"],
                "NONADJ_edges": st_crit_int["NONADJ_edges"],
            },
        }

    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    elapsed = time.time() - t0
    print(f"\n[EXITO] 100% de las aserciones de regresion y certificados superados para c(4)..c(11) en {elapsed:.2f}s.")
    print(f"        Resumen guardado en: {os.path.relpath(OUT_JSON, ROOT_DIR)}")


if __name__ == "__main__":
    main()
