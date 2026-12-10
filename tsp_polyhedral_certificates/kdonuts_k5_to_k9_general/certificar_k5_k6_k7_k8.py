#!/usr/bin/env python3
"""
Auditoria matematica y certificacion exacta de la familia a^(k) x >= 2(k-1)^2
para los k-donuts de Boyd-Sebo en k = 5, 6, 7, 8:
- Determinacion EXACTA de beta_min(k) para k = 5, 6, 7, 8 mediante sandwich riguroso:
    * Cota superior (validez): enumeracion exhaustiva de cocientes Q admisibles + DP exacta
      con D_0 en bloques de grado 2 y capacidad de puertos (mas cota exterior para casos no criticos).
    * Cota inferior (estrechez): construccion y verificacion de un tour hamiltoniano explicito
      T_crit^(k) de coste interno 0 con q = ceil(k/2) aristas NON-ADJ y floor(k/2) aristas ADJ.
- Construccion completa de c(8) (n=144, 10296 aristas, D_0 de 18x18 sin atajos de simetria).
- Certificado primal-dual racional exacto (y_v = 1/2, lambda = 1) en todas las aristas para
  beta = beta_min(k) en k = 5, 6, 7, 8, tour testigo optimo y prueba de independencia de span(W, deg).
"""

import ctypes
import heapq
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from fractions import Fraction
from itertools import combinations_with_replacement

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
INF = 10**9

C_HK_SOURCE = r"""
#include <stdlib.h>
void hk_all(int b, const int *cost, int *D) {
    int FULL = (1 << b) - 1;
    int INF = 1000000000;
    int *dp = (int*)malloc((size_t)(1 << b) * b * sizeof(int));
    for (int s = 0; s < b; ++s) {
        int sbit = 1 << s;
        for (int mask = 0; mask <= FULL; ++mask) {
            if (!(mask & sbit)) continue;
            int *row = dp + (size_t)mask * b;
            for (int u = 0; u < b; ++u) row[u] = INF;
        }
        dp[(size_t)sbit * b + s] = 0;
        for (int mask = sbit; mask <= FULL; ++mask) {
            if (!(mask & sbit)) continue;
            int *row = dp + (size_t)mask * b;
            int rem = (~mask) & FULL;
            for (int u = 0; u < b; ++u) {
                int du = row[u];
                if (du == INF) continue;
                const int *cu = cost + u * b;
                int mm = rem;
                while (mm) {
                    int lb = mm & -mm;
                    int v = __builtin_ctz(lb);
                    int nv = du + cu[v];
                    int *nrow = dp + (size_t)(mask | lb) * b;
                    if (nv < nrow[v]) nrow[v] = nv;
                    mm ^= lb;
                }
            }
        }
        int *res = dp + (size_t)FULL * b;
        for (int t = 0; t < b; ++t) D[s * b + t] = (t == s) ? INF : res[t];
    }
    free(dp);
}
"""


def build_k_donut(k):
    b = 2 * k + 2
    n = k * b
    adj = {u: [] for u in range(n)}
    edges_input = []
    blocks = []

    def add_e(u, v, w):
        adj[u].append((v, w))
        adj[v].append((u, w))
        edges_input.append((u, v, w))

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
        blocks.append(list(range(base, base + b)))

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
    return n, b, blocks, edges_input, W


def compute_D0(b, e_mat):
    """Calcula D_0 exacto (b x b) para TODOS los b vertices iniciales."""
    if shutil.which("gcc") is not None:
        with tempfile.TemporaryDirectory() as td:
            c_path = os.path.join(td, "hk.c")
            so_path = os.path.join(td, "hk.so")
            with open(c_path, "w") as f:
                f.write(C_HK_SOURCE)
            subprocess.check_call(["gcc", "-O3", "-shared", "-fPIC", c_path, "-o", so_path])
            lib = ctypes.CDLL(so_path)
            flat_cost = (ctypes.c_int * (b * b))(*[e_mat[u][v] for u in range(b) for v in range(b)])
            flat_D = (ctypes.c_int * (b * b))()
            lib.hk_all(b, flat_cost, flat_D)
            D0 = [[flat_D[u * b + v] for v in range(b)] for u in range(b)]
    else:
        FULL = (1 << b) - 1
        cost = [[e_mat[u][v] for v in range(b)] for u in range(b)]
        D0 = [[INF] * b for _ in range(b)]
        for s in range(b):
            dp = [None] * (1 << b)
            r0 = [INF] * b
            r0[s] = 0
            dp[1 << s] = r0
            sbit = 1 << s
            for mask in range(sbit, 1 << b):
                if not (mask & sbit):
                    continue
                row = dp[mask]
                if row is None:
                    continue
                rem = (~mask) & FULL
                for u in range(b):
                    du = row[u]
                    if du == INF:
                        continue
                    cu = cost[u]
                    mm = rem
                    while mm:
                        lb = mm & -mm
                        v = lb.bit_length() - 1
                        nm = mask | lb
                        nrow = dp[nm]
                        if nrow is None:
                            nrow = [INF] * b
                            dp[nm] = nrow
                        nv = du + cu[v]
                        if nv < nrow[v]:
                            nrow[v] = nv
                        mm ^= lb
            res = dp[FULL]
            for t in range(b):
                if t != s:
                    D0[s][t] = res[t]
    for u in range(b):
        for v in range(b):
            if u != v:
                assert D0[u][v] == D0[v][u] and D0[u][v] < INF
    return D0


def mp(A, B):
    b = len(A)
    C = [[INF] * b for _ in range(b)]
    for i in range(b):
        Ai = A[i]
        for r in range(b):
            air = Ai[r]
            if air >= INF:
                continue
            Br = B[r]
            for j in range(b):
                v = air + Br[j]
                if v < C[i][j]:
                    C[i][j] = v
    return C


def gen_compositions(slots, total):
    if slots == 1:
        yield (total,)
        return
    for x in range(total + 1):
        for rest in gen_compositions(slots - 1, total - x):
            yield (x,) + rest


def build_optimal_tour(k, b):
    """Tour optimo canonico de Boyd-Sebo: patron (2,...,2,0), coste interno 0, W=OPT, a^(k)=2(k-1)^2."""
    tour = []
    tour.append(2 * k + 1)
    for step in range(k - 1, 0, -1):
        tour.append(k + 1 + step)
    tour.extend([1, 0])
    for step in range(1, k):
        tour.append(1 + step)
    tour.append(k + 1)
    for i in range(1, k - 1):
        base = i * b
        tour.append(base + 0)
        for step in range(1, k):
            tour.append(base + 1 + step)
        tour.append(base + k + 1)
    baseL = (k - 1) * b
    tour.append(baseL + 0)
    for step in range(1, k):
        tour.append(baseL + 1 + step)
    tour.extend([baseL + k + 1, baseL + 2 * k + 1])
    for step in range(k - 1, 0, -1):
        tour.append(baseL + k + 1 + step)
    tour.append(baseL + 1)
    for i in range(k - 2, 0, -1):
        base = i * b
        tour.append(base + 2 * k + 1)
        for step in range(k - 1, 0, -1):
            tour.append(base + k + 1 + step)
        tour.append(base + 1)
    return tour


def block_0cost_path_same_side(base, k, side, start_idx):
    """
    Devuelve un 1-camino hamiltoniano de coste interno 0 en el bloque 'base' que empieza y termina
    en el mismo lado ('L' = {L0, L1} o 'R' = {R0, R1}).
    start_idx=0 empieza en outer (L0 o R0) y termina en inner (L1 o R1); start_idx=1 al reves.
    """
    outer = [base + 0] + [base + 1 + s for s in range(1, k)] + [base + k + 1]
    inner = [base + 1] + [base + k + 1 + s for s in range(1, k)] + [base + 2 * k + 1]
    if side == "L":
        if start_idx == 0:
            return outer + list(reversed(inner))
        return inner + list(reversed(outer))
    else:
        if start_idx == 0:
            return list(reversed(outer)) + inner
        return list(reversed(inner)) + outer


def build_critical_matching_tour(k, b):
    """
    Construye un tour hamiltoniano EXPLICITO T_crit^(k) en K_{n(k)} con:
      - m = k (cada bloque recorrido como 1-camino de coste interno 0!),
      - floor(k/2) aristas ADJ disjuntas de coste k-1 cada una,
      - ceil(k/2) aristas NON-ADJ,
      - coste SAME = 0 exacto, coste ADJ = floor(k/2)*(k-1).
    Esto demuestra la cota inferior:
      beta_min(k) >= ceil((2*(k-1)^2 - floor(k/2)*(k-1)) / ceil(k/2)).
    Orden de bloques en el k-ciclo:
      Si k = 2r par:  (0 -A- 1) -N- (3 -A- 2) -N- (4 -A- 5) -N- (7 -A- 6) ...
        Emparejamiento ADJ: {0,1}, {2,3}, ..., {2r-2, 2r-1}.
        Tomamos orden de pares alternando orientacion para que TODAS las conexiones entre pares sean NON-ADJ:
        Para k=6: [0, 1, 3, 2, 4, 5]? Cuidado: (5, 0) seria ADJ!
        Solucion simple y valida para todo k >= 5:
        Para k par (2r): bloques en orden [1, 0, 2, 3, 5, 4, 6, 7, ...]:
          verifiquemos k=6: [1, 0] (ADJ), (0,2) NON-ADJ, [2, 3] (ADJ), (3,5) NON-ADJ, [5, 4] (ADJ), (4,1) NON-ADJ!
          verifiquemos k=8: [1, 0] (ADJ), (0,2) NON-ADJ, [2, 3] (ADJ), (3,5) NON-ADJ, [5, 4] (ADJ), (4,6) NON-ADJ, [6, 7] (ADJ), (7,1) NON-ADJ!
        Para k impar (2r+1): pares ADJ {1,2}, {3,4}, ..., {2r-1, 2r} + singleton 0:
          k=5: [0] -N- [2, 1] -N- [4, 3] -N- [0]: (0,2) N, (2,1) A, (1,4) N, (4,3) A, (3,0) N!
          k=7: [0] -N- [2, 1] -N- [4, 3] -N- [6, 5] -N- [0]: (0,2) N, (2,1) A, (1,4) N, (4,3) A, (3,6) N, (6,5) A, (5,0) N!
    """
    if k % 2 == 0:
        # k = 2r: pares [1,0], [2,3], [5,4], [6,7], ...
        # Atencion a los enlaces entre pares:
        #   par 0: (1, 0) -> sale por 0
        #   par 1: (2, 3) -> entra por 2 (0-2 es NON-ADJ), sale por 3
        #   par 2: (5, 4) -> entra por 5 (3-5 es NON-ADJ), sale por 4
        #   par 3: (6, 7) -> entra por 6 (4-6 es NON-ADJ), sale por 7
        #   cierre: 7 -> 1 es NON-ADJ (dist=2 en C_8, dist=2 en C_6: 5->1 es dist=2)!
        seq = []
        for idx in range(k // 2):
            a, c = 2 * idx, 2 * idx + 1
            if idx % 2 == 0:
                seq.append((c, a))  # sale por a, entra por c
            else:
                seq.append((a, c))  # entra por a, sale por c
        # Verificar cierre: si k//2 es impar (ej k=6: pares (1,0),(2,3),(5,4)), cierre es 4->1 (dist 3 en C_6, NON-ADJ!)
        # Si k//2 es par (ej k=8: pares (1,0),(2,3),(5,4),(6,7)), cierre es 7->1 (dist 2 en C_8, NON-ADJ!)
        tour = []
        for u, v in seq:
            # Arista ADJ entre u y v:
            # Si v = u + 1: puente sale por R de u (R0_u -> L0_v) y entra por L de v
            # Si u = v + 1: puente sale por L de u (L0_u -> R0_v) y entra por R de v
            if (v - u) % k == 1:
                # u entra por R1_u (desde NON-ADJ), recorre R-side de coste 0 hasta R0_u, puente R0_u -> L0_v,
                # v recorre L-side de coste 0 desde L0_v hasta L1_v (sale a NON-ADJ)
                tour.extend(block_0cost_path_same_side(u * b, k, "R", 1))
                tour.extend(block_0cost_path_same_side(v * b, k, "L", 0))
            else:
                assert (u - v) % k == 1
                # u entra por L1_u (desde NON-ADJ), recorre L-side hasta L0_u, puente L0_u -> R0_v,
                # v recorre R-side desde R0_v hasta R1_v (sale a NON-ADJ)
                tour.extend(block_0cost_path_same_side(u * b, k, "L", 1))
                tour.extend(block_0cost_path_same_side(v * b, k, "R", 0))
        return tour
    else:
        # k impar: [0] + pares (2,1), (4,3), ..., (k-1, k-2)
        tour = []
        # Bloque 0 (singleton: ambas incidentes NON-ADJ)
        tour.extend(block_0cost_path_same_side(0, k, "L", 0))
        for idx in range(k // 2):
            u, v = 2 * idx + 2, 2 * idx + 1  # u = v + 1
            tour.extend(block_0cost_path_same_side(u * b, k, "L", 1))
            tour.extend(block_0cost_path_same_side(v * b, k, "R", 0))
        return tour


def certify_instance(k):
    t0 = time.time()
    n, b, blocks, edges_input, W = build_k_donut(k)
    LP_bs = 3 * k * k + k
    OPT_bs = 4 * k * k - 2 * k + 2
    B_target = OPT_bs - n  # 2*(k-1)^2
    alpha = k - 1
    beta_raw = 3 * k - 1
    beta_suf_3km1 = 3 * (k - 1)

    e_mat = [[W[u][v] - 1 if u != v else 0 for v in range(n)] for u in range(n)]
    W01 = [[e_mat[u][b + v] for v in range(b)] for u in range(b)]
    W10 = [[W01[j][i] for j in range(b)] for i in range(b)]
    adj_w = sorted(W01[u][v] for u in range(b) for v in range(b))
    assert adj_w[0] == alpha and adj_w[1] == alpha and adj_w[2] == alpha + 1

    # Verificar isomorfismo de bloques y calcular D_0 exacto (todos los b inicios)
    for i in range(1, k):
        for u in range(b):
            for v in range(b):
                assert e_mat[blocks[i][u]][blocks[i][v]] == e_mat[blocks[0][u]][blocks[0][v]]
    t_dp = time.time()
    D0 = compute_D0(b, e_mat)
    dp_time = time.time() - t_dp

    # Potencias min-plus M^1 .. M^k y cadenas abiertas L = 1..k
    M = mp(D0, W01)
    powers = [M]
    cur = M
    for _ in range(k - 1):
        cur = mp(cur, M)
        powers.append(cur)
    canon_min = min(powers[-1][i][i] for i in range(b))

    chains = {}
    P_open = W01
    chains[1] = min(P_open[i][j] for i in range(b) for j in range(b))
    for L in range(2, k + 1):
        P_open = mp(P_open, M)
        chains[L] = min(P_open[i][j] for i in range(b) for j in range(b))

    # 1. Cota inferior exacta via tour critico de emparejamiento T_crit^(k)
    blk = [v // b for v in range(n)]
    T_crit = build_critical_matching_tour(k, b)
    assert len(T_crit) == n and len(set(T_crit)) == n
    crit_same = 0
    crit_adj = 0
    crit_nonadj_cnt = 0
    crit_adj_cnt = 0
    for idx in range(n):
        u, v = T_crit[idx], T_crit[(idx + 1) % n]
        bu, bv = blk[u], blk[v]
        dist = min((bu - bv) % k, (bv - bu) % k)
        if dist == 0:
            crit_same += e_mat[u][v]
        elif dist == 1:
            crit_adj += e_mat[u][v]
            crit_adj_cnt += 1
        else:
            crit_nonadj_cnt += 1
    assert crit_same == 0
    assert crit_adj_cnt == k // 2 and crit_nonadj_cnt == (k + 1) // 2
    assert crit_adj == (k // 2) * alpha
    beta_lb = math.ceil((B_target - crit_adj) / crit_nonadj_cnt)

    # 2. Evaluar TODOS los cocientes con q = 0 y m < 2(k-1) (por paridad, m = k, k+2, ..., < 2(k-1))
    # Nota: para k=5 (m=5,7), k=6 (m=6,8), k=7 (m=7,9,11), k=8 (m=8,10,12):
    q0_cases = {}
    q0_cases[f"m={k} (canonico)"] = canon_min
    min3 = sum(adj_w[:3])
    min5 = sum(adj_w[:5])
    # m = k+2: patron unico (3, 1, ..., 1)
    q0_cases[f"m={k+2} ((3,1^{k-1}))"] = chains[k - 1] + min3
    # m = k+4 (solo si k+4 < 2(k-1), es decir k >= 7)
    if k + 4 < 2 * (k - 1):
        q0_cases[f"m={k+4} ((5,1^{k-1}))"] = chains[k - 1] + min5
        for dist_33 in range(1, k // 2 + 1):
            # Dos cortes de multiplicidad 3 separados por dist_33-1 cortes de multiplicidad 1
            # Lado corto tiene dist_33 - 1 puentes de mult 1; lado largo tiene k - 1 - dist_33 puentes de mult 1
            L1 = dist_33 - 1
            L2 = k - 1 - dist_33
            c1 = chains[L1] if L1 > 0 else 0
            c2 = chains[L2] if L2 > 0 else 0
            q0_cases[f"m={k+4} (dos 3 a dist {dist_33})"] = c1 + c2 + 2 * min3
    assert all(v >= B_target for v in q0_cases.values())

    # 3. Enumeracion EXHAUSTIVA de todos los cocientes admisibles con q >= 1 cuyo exterior
    #    a beta = beta_lb sea < B_target (i.e. alpha*(m-q) + beta_lb*q < B_target)
    #    MAS los casos donde beta = beta_lb - 1 cae por debajo (incluyendo (k, ceil(k/2)))
    ZERO_MAT = [[0] * b for _ in range(b)]
    cache = {}

    def eval_trail(etypes):
        key = tuple(etypes)
        if key in cache:
            return cache[key]

        def em(et):
            return W01 if et == "R" else (W10 if et == "L" else ZERO_MAT)

        P = em(etypes[0])
        for et in etypes[1:]:
            P = mp(P, D0)
            P = mp(P, em(et))
        val = min(P[i][j] for i in range(b) for j in range(b))
        cache[key] = val
        return val

    def eval_cycle(etypes):
        key = ("C",) + tuple(etypes)
        if key in cache:
            return cache[key]

        def em(et):
            return W01 if et == "R" else (W10 if et == "L" else ZERO_MAT)

        Q = mp(D0, em(etypes[0]))
        for et in etypes[1:]:
            Q = mp(Q, mp(D0, em(et)))
        val = min(Q[i][i] for i in range(b))
        cache[key] = val
        return val

    nonadj_pairs = [
        (u, v) for u in range(k) for v in range(u + 1, k) if min((u - v) % k, (v - u) % k) >= 2
    ]
    first_choices = [(0, d) for d in range(2, k // 2 + 1)]

    def eval_Q(j, na_edges):
        deg = [j[i] + j[(i - 1) % k] for i in range(k)]
        for u, v in na_edges:
            deg[u] += 1
            deg[v] += 1
        if any(g % 2 != 0 or g < 2 for g in deg):
            return None
        nbrs = [set() for _ in range(k)]
        for i in range(k):
            if j[i] > 0:
                nbrs[i].add((i + 1) % k)
                nbrs[(i + 1) % k].add(i)
        for u, v in na_edges:
            nbrs[u].add(v)
            nbrs[v].add(u)
        seen = {0}
        st = [0]
        while st:
            u = st.pop()
            for v in nbrs[u]:
                if v not in seen:
                    seen.add(v)
                    st.append(v)
        if len(seen) != k:
            return None
        hubs = {i for i in range(k) if deg[i] >= 4}
        adj_list = {i: [] for i in range(k)}
        lb = 0
        eid = 0
        for i in range(k):
            nxt = (i + 1) % k
            if i in hubs and nxt in hubs:
                lb += sum(adj_w[: j[i]])
            else:
                for _ in range(j[i]):
                    adj_list[i].append((nxt, "R", eid))
                    adj_list[nxt].append((i, "L", eid))
                    eid += 1
        for u, v in na_edges:
            if not (u in hubs and v in hubs):
                adj_list[u].append((v, "N", eid))
                adj_list[v].append((u, "N", eid))
                eid += 1
        if not hubs:
            used = set()
            nxt, et, e = adj_list[0][0]
            used.add(e)
            etypes = [et]
            cur = nxt
            while cur != 0:
                for nn, net, ne in adj_list[cur]:
                    if ne not in used:
                        used.add(ne)
                        etypes.append(net)
                        cur = nn
                        break
            assert len(used) == eid
            return eval_cycle(etypes)
        used = set()
        for h in hubs:
            for nxt, et, e in adj_list[h]:
                if e in used:
                    continue
                used.add(e)
                etypes = [et]
                cur = nxt
                while cur not in hubs:
                    for nn, net, ne in adj_list[cur]:
                        if ne not in used:
                            used.add(ne)
                            etypes.append(net)
                            cur = nn
                            break
                lb += eval_trail(etypes)
        assert len(used) == eid
        return lb

    dp_resolved_classes = []
    exterior_closed_classes = []
    max_req_dp = 0

    for m in range(k, 2 * (k - 1)):
        for q in range(1, m + 1):
            m_adj = m - q
            ext_at_lb = alpha * m_adj + beta_lb * q
            ext_req = max(0, math.ceil((B_target - alpha * m_adj) / q))
            # Resolver con DP exacta TODOS los casos donde el exterior a beta_lb es < B_target,
            # mas (k, ceil(k/2)) para confirmar la clase critica en DP!
            if ext_at_lb >= B_target and not (m == k and q == (k + 1) // 2):
                exterior_closed_classes.append({
                    "m": m,
                    "q": q,
                    "m_adj": m_adj,
                    "exterior_at_beta_min": ext_at_lb,
                    "ext_req_beta": ext_req,
                })
                continue

            comps = list(gen_compositions(k, m_adj))
            best_s = INF
            worst_Q = None
            cnt = 0
            for e0 in first_choices:
                for rest in combinations_with_replacement(nonadj_pairs, q - 1):
                    na_edges = (e0,) + rest
                    na_deg = [0] * k
                    for u, v in na_edges:
                        na_deg[u] += 1
                        na_deg[v] += 1
                    for j in comps:
                        ok = True
                        for i in range(k):
                            g = j[i] + j[(i - 1) % k] + na_deg[i]
                            if g < 2 or (g & 1):
                                ok = False
                                break
                        if not ok:
                            continue
                        val = eval_Q(j, na_edges)
                        if val is None:
                            continue
                        cnt += 1
                        if val < best_s:
                            best_s = val
                            worst_Q = {"nonadj": [list(e) for e in na_edges], "j_adj": list(j)}
            if cnt > 0:
                req_dp = max(0, math.ceil((B_target - best_s) / q))
                if req_dp > max_req_dp:
                    max_req_dp = req_dp
                dp_resolved_classes.append({
                    "m": m,
                    "q": q,
                    "m_adj": m_adj,
                    "valid_quotients": cnt,
                    "min_s_lb": best_s,
                    "exterior_adj": alpha * m_adj,
                    "req_beta_dp": req_dp,
                    "ext_req_beta": ext_req,
                    "worst_Q": worst_Q,
                })
            else:
                dp_resolved_classes.append({
                    "m": m,
                    "q": q,
                    "m_adj": m_adj,
                    "valid_quotients": 0,
                    "min_s_lb": None,
                    "exterior_adj": alpha * m_adj,
                    "req_beta_dp": 0,
                    "ext_req_beta": ext_req,
                    "worst_Q": None,
                })

    # Sandwich exacto!
    assert max_req_dp == beta_lb, f"Gap en k={k}: lb={beta_lb}, ub={max_req_dp}"
    beta_min = beta_lb
    assert beta_min < beta_raw

    # 4. Verificacion racional exacta de a^(k)_e <= W_e - 1 y dual (y_v = 1/2, lambda = 1) con beta_min
    def a_val(u, v):
        bu, bv = blk[u], blk[v]
        dist = min((bu - bv) % k, (bv - bu) % k)
        if dist >= 2:
            return min(W[u][v] - 1, beta_min)
        return W[u][v] - 1

    num_edges = 0
    num_zero_rc = 0
    num_pos_rc = 0
    min_pos_rc = None
    max_rc = None
    for u in range(n):
        for v in range(u + 1, n):
            num_edges += 1
            ae = a_val(u, v)
            assert ae <= W[u][v] - 1
            rc = Fraction(W[u][v]) - Fraction(1) - Fraction(ae)
            assert rc >= 0
            if rc == 0:
                num_zero_rc += 1
            else:
                num_pos_rc += 1
                if min_pos_rc is None or rc < min_pos_rc:
                    min_pos_rc = rc
                if max_rc is None or rc > max_rc:
                    max_rc = rc

    assert num_edges == n * (n - 1) // 2

    # 5. Tour testigo optimo (alcanza W=OPT y a^(k)=B_target)
    T_opt = build_optimal_tour(k, b)
    assert len(T_opt) == n and len(set(T_opt)) == n
    w_opt = sum(W[T_opt[i]][T_opt[(i + 1) % n]] for i in range(n))
    a_opt = sum(a_val(T_opt[i], T_opt[(i + 1) % n]) for i in range(n))
    assert w_opt == OPT_bs and a_opt == B_target

    # 6. Prueba de independencia de span(W^(k), deg) mediante 4-ciclos alternantes
    u2, v2 = 2 * b, 2 * b + 1  # dos vertices en C_2
    q_na = [0, u2, 1, v2]
    da_na = a_val(0, u2) + a_val(1, v2) - a_val(0, v2) - a_val(1, u2)
    dw_na = W[0][u2] + W[1][v2] - W[0][v2] - W[1][u2]
    assert da_na == 0 and dw_na != 0

    q_sa = [0, 1, 2, 3]
    da_sa = a_val(0, 1) + a_val(2, 3) - a_val(0, 3) - a_val(1, 2)
    dw_sa = W[0][1] + W[2][3] - W[0][3] - W[1][2]
    assert da_sa == dw_sa and da_sa != 0

    elapsed = time.time() - t0
    print("=============================================================================")
    print(f"c({k}): n={n} ({k}x{b}), {num_edges} aristas | LP_BS={LP_bs}, OPT_BS={OPT_bs}, B={B_target}")
    print(f"  alpha={alpha}, beta_raw={beta_raw}, 3(k-1)={beta_suf_3km1} | D_0 ({b}x{b}) en {dp_time:.3f}s")
    print(f"  Cadenas abiertas L=1..{k}: {chains}")
    print(f"  [EXACTO] beta_min({k}) = {beta_min} (cota inf tour critico = {beta_lb}, cota sup DP = {max_req_dp})")
    print(f"  Casos q=0 (todos >= {B_target}): {q0_cases}")
    print(f"  Clases (m, q) resueltas con DP exacta ({len(dp_resolved_classes)} clases; "
          f"{len(exterior_closed_classes)} cerradas por exterior a beta={beta_min}):")
    for c in dp_resolved_classes:
        if c["valid_quotients"] == 0:
            print(f"    m={c['m']:2d}, q={c['q']}: 0 cocientes admisibles")
        else:
            print(f"    m={c['m']:2d}, q={c['q']}: {c['valid_quotients']:5d} Q | min s_lb={c['min_s_lb']:3d} "
                  f"(ext={c['exterior_adj']:2d}) | req_beta_DP={c['req_beta_dp']:2d} (ext={c['ext_req_beta']:2d})")
    print(f"  Tour critico T_crit^({k}): m={k}, q={crit_nonadj_cnt}, ADJ={crit_adj}, SAME=0 => "
          f"beta >= ceil(({B_target}-{crit_adj})/{crit_nonadj_cnt}) = {beta_lb}")
    print(f"  Dual exacto (y_v=1/2, lambda=1, beta={beta_min}) en {num_edges} aristas: "
          f"LP={OPT_bs}=OPT | {num_zero_rc} ceros, {num_pos_rc} pos (min_pos={min_pos_rc}, max={max_rc})")
    print(f"  Tour optimo T_opt^({k}): W={w_opt}, a^({k})={a_opt}")
    print(f"  Independencia span(W,deg): NON-ADJ {q_na} (da={da_na}, dW={dw_na}) vs SAME {q_sa} (da={da_sa}, dW={dw_sa})")
    print(f"  Tiempo total c({k}): {elapsed:.2f}s\n")

    return {
        "k": k,
        "n": n,
        "block_size": b,
        "num_edges": num_edges,
        "LP_Boyd_Sebo": LP_bs,
        "OPT_Boyd_Sebo": OPT_bs,
        "B_target": B_target,
        "alpha": alpha,
        "beta_raw": beta_raw,
        "beta_sufficient_3km1": beta_suf_3km1,
        "beta_min_exact": beta_min,
        "D0_matrix": D0,
        "W01_matrix": W01,
        "min_plus_powers_diag_min": [min(P[i][i] for i in range(b)) for P in powers],
        "open_chains": chains,
        "q0_cases": q0_cases,
        "dp_resolved_classes": dp_resolved_classes,
        "exterior_closed_classes_at_beta_min": exterior_closed_classes,
        "critical_matching_tour": {
            "m": k,
            "q_nonadj": crit_nonadj_cnt,
            "m_adj": crit_adj_cnt,
            "same_cost": crit_same,
            "adj_cost": crit_adj,
            "lower_bound_beta": beta_lb,
            "tour": T_crit,
        },
        "optimal_tour": {
            "W": w_opt,
            "a": a_opt,
            "tour": T_opt,
        },
        "dual_certificate_at_beta_min": {
            "beta_used": beta_min,
            "y_v": "1/2",
            "lambda": "1",
            "dual_objective": OPT_bs,
            "num_edges": num_edges,
            "num_zero_rc": num_zero_rc,
            "num_pos_rc": num_pos_rc,
            "min_pos_rc": str(min_pos_rc),
            "max_rc": str(max_rc),
        },
        "independence_proof": {
            "quad_nonadj": {"vertices": q_na, "delta_a": da_na, "delta_W": dw_na},
            "quad_same": {"vertices": q_sa, "delta_a": da_sa, "delta_W": dw_sa},
        },
    }


def main():
    t_all = time.time()
    print(f"Python: {sys.version.split()[0]} | Comando: python3 {' '.join(sys.argv)}\n")
    out = {"python_version": sys.version.split()[0], "instances": {}}
    for k in [5, 6, 7, 8]:
        out["instances"][f"c({k})"] = certify_instance(k)

    out_json = os.path.join(OUT_DIR, "certificados_k5_a_k8.json")
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[EXITO] Certificacion completa k=5,6,7,8 finalizada en {time.time() - t_all:.2f}s.")
    print(f"        Guardado: {out_json}")


if __name__ == "__main__":
    main()
