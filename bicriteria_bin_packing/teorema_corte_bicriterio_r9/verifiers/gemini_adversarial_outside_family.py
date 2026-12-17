#!/usr/bin/env python3
"""
Ronda 8 — Independent Adversarial & Outside-Family Exact Verification Suite.

Uses exact canonical-order multiset DP and exact rational arithmetic
(fractions.Fraction) imported from exact_dp_verifier.py.
Saves full reproducible results to ronda8_arbitraje/results/.
"""
from __future__ import annotations

import csv
import json
import os
import random
import time
from fractions import Fraction
from typing import Dict, List, Tuple

from gemini_exact_dp_verifier import (
    R_formula,
    analyze_frontier_exact,
    build_construction,
    eval_cap_M,
    exact_frontier_dp,
    ratio_formula,
)


def verify_instance(X: List[int], Y: List[int], L: int, tag: str) -> Dict:
    t0 = time.perf_counter()
    frontier, opt_X, opt_Y, K, Q = exact_frontier_dp(X, Y, L)
    pts, sup_set, U = analyze_frontier_exact(frontier, K, Q)
    dt = time.perf_counter() - t0
    n = len(X) + len(Y)

    violations = []
    U_ub = max(0, (n - 6) // 5)
    if U > U_ub:
        violations.append(f"{tag}: U={U} > U_ub={U_ub} (n={n})")

    max_r_obs = 0
    max_rat_obs = Fraction(1, 1)
    r_hits = []
    for M in range(0, K + 2):
        b_star, b_S, r, rat = eval_cap_M(pts, sup_set, K, M)
        R_th = R_formula(n, M)
        rat_th = ratio_formula(n, M)
        if r > R_th:
            violations.append(f"{tag}: M={M} r={r} > R_th={R_th}")
        if rat > rat_th:
            violations.append(f"{tag}: M={M} rat={rat} > rat_th={rat_th}")
        if r >= 1:
            if not (M >= 2 * r + 1 and n >= max(5 * r + 6, 2 * M + r + 2)):
                violations.append(f"{tag}: M={M} r={r} violates joint necessity")
            r_hits.append(
                {
                    "M": M,
                    "b_star": b_star,
                    "b_S": b_S,
                    "r": r,
                    "ratio": str(rat),
                    "R_th": R_th,
                    "rat_th": str(rat_th),
                }
            )
        if r > max_r_obs:
            max_r_obs = r
        if rat > max_rat_obs:
            max_rat_obs = rat

    return {
        "tag": tag,
        "n": n,
        "L": L,
        "X": X,
        "Y": Y,
        "OPT_X": opt_X,
        "OPT_Y": opt_Y,
        "K": K,
        "Q": Q,
        "pts": pts,
        "supported_q": sorted(sup_set),
        "U": U,
        "max_r": max_r_obs,
        "max_ratio": str(max_rat_obs),
        "r_hits": r_hits,
        "violations": violations,
        "runtime_s": round(dt, 6),
    }


def run_suite_1_controls() -> Dict:
    t0 = time.perf_counter()
    # 6,000 mm witness
    X_6k = [503] * 4 + [2723] * 8
    Y_6k = [3253] * 8 + [3953]
    res_6k = verify_instance(X_6k, Y_6k, 6000, "witness_6000mm")
    assert not res_6k["violations"]

    # Control table for n=21, M=7,8,9,10
    n21_controls = []
    for M in [7, 8, 9, 10]:
        R_th = R_formula(21, M)
        rat_th = ratio_formula(21, M)
        row = {
            "n": 21,
            "M": M,
            "R_formula": R_th,
            "max_ratio_formula": str(rat_th),
        }
        if R_th >= 1:
            Xc, Yc, Lc = build_construction(21, M, R_th)
            rc = verify_instance(Xc, Yc, Lc, f"ctrl_n21_M{M}_r{R_th}")
            assert not rc["violations"]
            b_star, b_S, r_obs, rat_obs = eval_cap_M(
                rc["pts"], set(rc["supported_q"]), rc["K"], M
            )
            assert r_obs == R_th and rat_obs == rat_th
            row.update(
                {
                    "b_star": b_star,
                    "b_S": b_S,
                    "r_obs": r_obs,
                    "ratio_obs": str(rat_obs),
                    "L": Lc,
                    "pts": rc["pts"],
                    "supported_q": rc["supported_q"],
                }
            )
        n21_controls.append(row)

    return {
        "witness_6000mm": res_6k,
        "n21_controls": n21_controls,
        "runtime_s": round(time.perf_counter() - t0, 4),
    }


def run_suite_2_construction_sweep() -> Dict:
    t0 = time.perf_counter()
    checked = 0
    failures = 0
    boundary_records = []

    # All feasible (n, M, r) for n=11..23
    for n in range(11, 24):
        for r in range(1, (n - 6) // 5 + 1):
            for M in range(2 * r + 1, (n - r - 2) // 2 + 1):
                X, Y, L = build_construction(n, M, r)
                res = verify_instance(X, Y, L, f"cons_n{n}_M{M}_r{r}")
                b_star, b_S, r_obs, rat_obs = eval_cap_M(
                    res["pts"], set(res["supported_q"]), res["K"], M
                )
                checked += 1
                if res["violations"] or r_obs != r:
                    failures += 1
                if r == R_formula(n, M) and rat_obs != ratio_formula(n, M):
                    failures += 1

    # Boundary cases at n=24, 25, 26 (including r=4 at n=26, M=9!)
    boundary_triples = [
        (24, 7, 3),
        (24, 9, 3),
        (24, 10, 1),
        (25, 8, 3),
        (25, 10, 2),
        (26, 9, 4),
        (26, 9, 3),
        (26, 10, 2),
        (26, 11, 1),
    ]
    for n, M, r in boundary_triples:
        X, Y, L = build_construction(n, M, r)
        res = verify_instance(X, Y, L, f"bound_n{n}_M{M}_r{r}")
        b_star, b_S, r_obs, rat_obs = eval_cap_M(
            res["pts"], set(res["supported_q"]), res["K"], M
        )
        checked += 1
        ok = (not res["violations"]) and (r_obs == r)
        if r == R_formula(n, M):
            ok = ok and (rat_obs == ratio_formula(n, M))
        if not ok:
            failures += 1
        boundary_records.append(
            {
                "n": n,
                "M": M,
                "r_target": r,
                "r_obs": r_obs,
                "b_star": b_star,
                "b_S": b_S,
                "ratio_obs": str(rat_obs),
                "ratio_th": str(ratio_formula(n, M)),
                "U": res["U"],
                "K": res["K"],
                "Q": res["Q"],
                "L": L,
                "runtime_s": res["runtime_s"],
            }
        )

    return {
        "total_triples_checked": checked,
        "failures": failures,
        "boundary_records": boundary_records,
        "runtime_s": round(time.perf_counter() - t0, 4),
    }


def run_suite_3_small_n(seed: int = 2026121601) -> Dict:
    """Dense adversarial test for n <= 10 (where U=0 and r=0 must always hold)."""
    rng = random.Random(seed)
    t0 = time.perf_counter()
    tested = 0
    violations = []
    max_Q = 0
    max_U = 0

    for n in range(2, 11):
        for _ in range(250):
            L = rng.choice([6, 7, 8, 9, 10, 12, 15, 20, 30])
            nx = rng.randint(1, n - 1)
            ny = n - nx
            # Mix tight bi-modal (small + just-under/over L/2) and uniform lengths
            mode = rng.randint(0, 2)
            if mode == 0:
                X = [rng.randint(1, L) for _ in range(nx)]
                Y = [rng.randint(1, L) for _ in range(ny)]
            elif mode == 1:
                half = L // 2
                X = [
                    rng.choice([1, 2, max(1, half - 1), half]) for _ in range(nx)
                ]
                Y = [
                    rng.choice([min(L, half + 1), min(L, half + 2), max(1, half)])
                    for _ in range(ny)
                ]
            else:
                # 3-piece-per-bin stress
                t3 = max(1, L // 3)
                X = [rng.choice([1, t3 - 1 if t3 > 1 else 1, t3, t3 + 1]) for _ in range(nx)]
                Y = [rng.choice([t3, t3 + 1, min(L, 2 * t3), min(L, 2 * t3 - 1)]) for _ in range(ny)]
            X = [min(L, max(1, v)) for v in X]
            Y = [min(L, max(1, v)) for v in Y]
            res = verify_instance(X, Y, L, f"small_n{n}_{tested}")
            tested += 1
            if res["Q"] > max_Q:
                max_Q = res["Q"]
            if res["U"] > max_U:
                max_U = res["U"]
            if res["violations"] or res["U"] > 0 or res["max_r"] > 0:
                violations.append(res["violations"] or [f"Unexpected U={res['U']} at n={n}"])

    return {
        "seed": seed,
        "tested": tested,
        "max_Q": max_Q,
        "max_U": max_U,
        "violations_count": len(violations),
        "runtime_s": round(time.perf_counter() - t0, 4),
    }


def run_suite_4_outside_family(seed: int = 2026121602) -> Dict:
    """
    Generates instances strictly OUTSIDE the Step 4 family that genuinely
    achieve U >= 1 and r >= 1, and checks every single bound with exact DP.
    """
    rng = random.Random(seed)
    t0 = time.perf_counter()
    results = []
    violations = []

    candidates: List[Tuple[str, List[int], List[int], int]] = [
        # (a) Non-unit unequal small X pieces (4, 5) with tight mixed bars (45+55=100, 45+45+4+5=99<=100, 55+4=59, 91+4+5=100)
        ("unequal_small_X_n11", [4, 5, 45, 45, 45, 45], [55, 55, 55, 55, 91], 100),
        # (b) Heterogeneous Y pieces (55,55,54,54 + 90) and unequal large X pieces (45,45,46,46)
        ("hetero_XY_n11", [4, 5, 45, 45, 46, 46], [54, 54, 55, 55, 91], 100),
        # (c) 3-piece pure X bars (instead of 2-piece pure X bars):
        # L=100: pure X = 2*(30,30,30,5)=95? Wait: 3*30+5+5=100! Mixed: 30+70=100 (no room for 5!), cap Y_big=90 (90+5+5=100!)
        ("three_piece_Xbar_n15", [5, 5, 30, 30, 30, 30, 30, 30], [70, 70, 70, 70, 70, 70, 90], 100),
        # (d) 3-piece pure X bars with t=3 (U=2, r=2 outside family! n=22)
        ("three_piece_Xbar_t3_n22", [3, 3, 3, 30, 30, 30, 30, 30, 30, 30, 30, 30], [70, 70, 70, 70, 70, 70, 70, 70, 70, 91], 100),
        # (e) Split Y-bar (one ordinary Y bar split into two Y pieces: 35+35=70, so 12 pieces!)
        ("split_Y_bar_n12", [5, 5, 45, 45, 45, 45], [55, 55, 55, 30, 25, 90], 100),
        # (f) Multi-tier non-uniform gaps: unequal smalls (3,4,5) + 6 large X + 6 Y + 1 cap Y (n=16, U=2, r=2)
        ("unequal_small_t3_n16", [3, 4, 5, 44, 44, 44, 44, 44, 44], [56, 56, 56, 56, 56, 56, 88], 100),
        # (g) Mixed 2-piece and 3-piece X bars + extra easy-saving pair (n=13)
        ("easy_plus_hard_n13", [4, 5, 45, 45, 45, 45, 50], [55, 55, 55, 55, 91, 50], 100),
        # (h) 4-piece pure X bars (L=100: 4*22+6+6=100, Y=8*78 + 88, n=19)
        ("four_piece_Xbar_n19", [6, 6, 22, 22, 22, 22, 22, 22, 22, 22], [78, 78, 78, 78, 78, 78, 78, 78, 88], 100),
    ]

    for tag, X, Y, L in candidates:
        res = verify_instance(X, Y, L, tag)
        results.append(res)
        if res["violations"]:
            violations.extend(res["violations"])

    # Structured random perturbations outside the family (200 instances, n=11..18)
    rand_tested = 0
    rand_u_pos = 0
    rand_r_pos = 0
    for idx in range(1500):
        L = rng.choice([20, 30, 50, 100])
        t = rng.choice([2, 3])
        # Perturb around non-canonical multi-tier sizes
        s_small = [rng.randint(1, max(1, L // 15)) for _ in range(t)]
        half = L // 2
        n_xl = rng.randint(2 * t, 2 * t + 3)
        n_yl = rng.randint(2 * t, 2 * t + 3)
        # Keep distinct count manageable (<= 4 per color) for fast exact DP
        x_pool = [max(2, half - rng.randint(1, max(2, L // 8))) for _ in range(2)]
        y_pool = [min(L - 1, half + rng.randint(1, max(2, L // 8))) for _ in range(2)]
        X = s_small + [rng.choice(x_pool) for _ in range(n_xl)]
        Y = [rng.choice(y_pool) for _ in range(n_yl)] + [min(L, max(y_pool) + rng.randint(1, max(2, L // 10)))]
        if len(X) + len(Y) > 18:
            continue
        res = verify_instance(X, Y, L, f"rand_struct_{idx}")
        rand_tested += 1
        if res["U"] >= 1:
            rand_u_pos += 1
        if res["max_r"] >= 1:
            rand_r_pos += 1
            if len(results) < 25:
                results.append(res)
        if res["violations"]:
            violations.extend(res["violations"])

    u_pos_named = sum(1 for r in results[: len(candidates)] if r["U"] >= 1)
    r_pos_named = sum(1 for r in results[: len(candidates)] if r["max_r"] >= 1)

    return {
        "seed": seed,
        "named_non_family_tested": len(candidates),
        "named_with_U_ge_1": u_pos_named,
        "named_with_r_ge_1": r_pos_named,
        "rand_structured_tested": rand_tested,
        "rand_structured_U_ge_1": rand_u_pos,
        "rand_structured_r_ge_1": rand_r_pos,
        "violations_count": len(violations),
        "violations": violations,
        "examples": results,
        "runtime_s": round(time.perf_counter() - t0, 4),
    }


def verify_barkel_ijoc_example4() -> Dict:
    """
    Independent exact verification of Barkel, Delorme, Malaguti & Monaci
    (IJOC 2025/2026, Online Supplement Section I, Example 4, p. 9):
      W = 24, C = 4 colors, n = 15 items:
      c1: [16, 15, 13, 13]
      c2: [16, 15]
      c3: [11, 8, 3]
      c4: [8, 8, 6, 6, 3, 3]
    Verify exact minimum color fragmentations z(b) for b = 6, 7, 8.
    """
    t0 = time.perf_counter()
    W = 24
    # Item types: (weight, color) -> count
    types = [
        (16, 1), (15, 1), (13, 1),
        (16, 2), (15, 2),
        (11, 3), (8, 3), (3, 3),
        (8, 4), (6, 4), (3, 4),
    ]
    counts = (1, 1, 2, 1, 1, 1, 1, 1, 2, 2, 2)
    k = len(types)

    # Generate all non-empty feasible single-bin patterns with color-count cost
    by_first = [[] for _ in range(k)]

    def gen(idx, rem, cur, col_mask):
        if idx == k:
            if col_mask != 0:
                fi = next(i for i in range(k) if cur[i] > 0)
                c_cnt = bin(col_mask).count("1")
                by_first[fi].append((tuple(cur), c_cnt))
            return
        w, col = types[idx]
        lim = min(counts[idx], rem // w)
        for c in range(lim + 1):
            cur.append(c)
            gen(idx + 1, rem - c * w, cur, col_mask | ((1 << col) if c > 0 else 0))
            cur.pop()

    gen(0, W, [], 0)

    zero = (0,) * k
    memo: Dict[Tuple[int, ...], Dict[int, int]] = {zero: {0: 0}}

    def dp(rem: Tuple[int, ...]) -> Dict[int, int]:
        if rem in memo:
            return memo[rem]
        fi = next(i for i in range(k) if rem[i] > 0)
        best: Dict[int, int] = {}
        for pat, cost in by_first[fi]:
            ok = True
            nxt = []
            for i in range(k):
                if pat[i] > rem[i]:
                    ok = False
                    break
                nxt.append(rem[i] - pat[i])
            if not ok:
                continue
            sub = dp(tuple(nxt))
            for sb, sz in sub.items():
                nb = sb + 1
                if nb > 9:
                    continue
                nz = sz + cost
                if nb not in best or nz < best[nb]:
                    best[nb] = nz
        # Prune dominated (b, z)
        pruned: Dict[int, int] = {}
        min_z = 10**9
        for b in sorted(best.keys()):
            if best[b] < min_z:
                pruned[b] = best[b]
                min_z = best[b]
        memo[rem] = pruned
        return pruned

    pareto_bz = dp(counts)
    return {
        "W": W,
        "C": 4,
        "n": sum(counts),
        "pareto_bz": {str(k): v for k, v in pareto_bz.items()},
        "z_6": pareto_bz.get(6),
        "z_7": pareto_bz.get(7),
        "z_8": pareto_bz.get(8),
        "non_convex_confirmed": (
            pareto_bz.get(6) == 12
            and pareto_bz.get(7) == 11
            and pareto_bz.get(8) == 9
        ),
        "runtime_s": round(time.perf_counter() - t0, 4),
    }


def main():
    os.makedirs("ronda8_arbitraje/results", exist_ok=True)
    t_start = time.perf_counter()

    s1 = run_suite_1_controls()
    print(f"[Suite 1] 6000mm & n=21 controls OK ({s1['runtime_s']}s)")

    s2 = run_suite_2_construction_sweep()
    print(
        f"[Suite 2] Construction sweep: {s2['total_triples_checked']} triples, "
        f"{s2['failures']} failures ({s2['runtime_s']}s)"
    )

    s3 = run_suite_3_small_n()
    print(
        f"[Suite 3] Small n<=10: {s3['tested']} instances, max_U={s3['max_U']}, "
        f"violations={s3['violations_count']} ({s3['runtime_s']}s)"
    )

    s4 = run_suite_4_outside_family()
    print(
        f"[Suite 4] Outside-family: named={s4['named_non_family_tested']} "
        f"(U>=1: {s4['named_with_U_ge_1']}, r>=1: {s4['named_with_r_ge_1']}), "
        f"rand_struct={s4['rand_structured_tested']} "
        f"(U>=1: {s4['rand_structured_U_ge_1']}, r>=1: {s4['rand_structured_r_ge_1']}), "
        f"violations={s4['violations_count']} ({s4['runtime_s']}s)"
    )

    s5 = verify_barkel_ijoc_example4()
    print(
        f"[Suite 5] Barkel IJOC SM1 Example 4: z(6)={s5['z_6']}, z(7)={s5['z_7']}, "
        f"z(8)={s5['z_8']}, non_convex={s5['non_convex_confirmed']} ({s5['runtime_s']}s)"
    )

    summary = {
        "total_runtime_s": round(time.perf_counter() - t_start, 4),
        "suite_1_controls": s1,
        "suite_2_construction_sweep": s2,
        "suite_3_small_n": s3,
        "suite_4_outside_family": s4,
        "suite_5_barkel_ijoc_ex4": s5,
    }
    with open("ronda8_arbitraje/results/verification_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    # Save non-family examples CSV
    with open("ronda8_arbitraje/results/non_family_witnesses.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tag", "n", "L", "K", "Q", "U", "max_r", "max_ratio", "pts", "supported_q", "runtime_s"])
        for ex in s4["examples"]:
            w.writerow([
                ex["tag"], ex["n"], ex["L"], ex["K"], ex["Q"], ex["U"],
                ex["max_r"], ex["max_ratio"], str(ex["pts"]), str(ex["supported_q"]), ex["runtime_s"]
            ])

    # Print key non-family examples with U >= 1
    print("\n--- Notable Non-Family Examples (U >= 1) ---")
    for ex in s4["examples"]:
        if ex["U"] >= 1:
            print(
                f"  {ex['tag']}: n={ex['n']}, L={ex['L']}, K={ex['K']}, Q={ex['Q']}, "
                f"U={ex['U']}, max_r={ex['max_r']}, max_ratio={ex['max_ratio']}, pts={ex['pts']}"
            )
    print("\n--- Boundary Construction Records (n=24..26) ---")
    for br in s2["boundary_records"]:
        print(
            f"  n={br['n']}, M={br['M']}, r={br['r_obs']}/{br['r_target']}, "
            f"b*={br['b_star']}, bS={br['b_S']}, ratio={br['ratio_obs']} (th={br['ratio_th']}), "
            f"U={br['U']}, dt={br['runtime_s']}s"
        )


if __name__ == "__main__":
    main()
