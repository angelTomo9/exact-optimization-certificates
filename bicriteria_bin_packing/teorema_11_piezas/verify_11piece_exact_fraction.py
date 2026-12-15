#!/usr/bin/env python3
"""
Zero-dependency exact rational verifier (stdlib only, ZERO floats, ZERO scipy)
for the 11-Piece Minimality & C1-C4 Characterization Theorem in Bicriteria 2-Color Bin Packing.
"""

from fractions import Fraction as F
import random


def solve_frontier_exact(L, X, Y):
    """Exact branch-and-bound solver using fractions.Fraction (zero floats)."""
    L = F(L)
    items = [(0, F(x)) for x in X] + [(1, F(y)) for y in Y]
    items.sort(key=lambda t: (-t[1], t[0]))
    n = len(items)

    def min_bins_mono(vals):
        vals = sorted([F(v) for v in vals], reverse=True)
        for k in range(1, len(vals) + 1):
            caps = [L] * k

            def bt(i):
                if i == len(vals):
                    return True
                seen = set()
                for b in range(k):
                    if caps[b] >= vals[i] and caps[b] not in seen:
                        seen.add(caps[b])
                        caps[b] -= vals[i]
                        if bt(i + 1):
                            return True
                        caps[b] += vals[i]
                return False

            if bt(0):
                return k
        return len(vals)

    K = min_bins_mono(X) + min_bins_mono(Y)
    opt_all = min_bins_mono(list(X) + list(Y))

    def min_mixed(b):
        best = [b + 1]
        rem = [L] * b
        mask = [0] * b  # bit 1 = X, bit 2 = Y

        def bt(i, cur_m):
            if cur_m >= best[0]:
                return
            if i == n:
                best[0] = cur_m
                return
            col, w = items[i]
            bit = 1 << col
            seen = set()
            for j in range(b):
                if rem[j] >= w:
                    key = (rem[j], mask[j])
                    if key in seen:
                        continue
                    seen.add(key)
                    old_m = mask[j]
                    new_m = old_m | bit
                    add_mix = 1 if (old_m != 3 and new_m == 3) else 0
                    rem[j] -= w
                    mask[j] = new_m
                    bt(i + 1, cur_m + add_mix)
                    rem[j] += w
                    mask[j] = old_m

        bt(0, 0)
        return best[0]

    pts = [(K - q, min_mixed(K - q)) for q in range(K - opt_all + 1)]
    deltas = [pts[q][1] - pts[q - 1][1] for q in range(1, len(pts))]
    unsup = any(deltas[i] < deltas[i - 1] for i in range(1, len(deltas)))
    return K, opt_all, pts, unsup


def fits_bins_exact(items, caps):
    items = sorted([F(x) for x in items], reverse=True)
    caps = sorted([F(c) for c in caps], reverse=True)
    rem = list(caps)

    def bt(i):
        if i == len(items):
            return True
        seen = set()
        for b in range(len(rem)):
            if rem[b] >= items[i] and rem[b] not in seen:
                seen.add(rem[b])
                rem[b] -= items[i]
                if bt(i + 1):
                    return True
                rem[b] += items[i]
        return False

    return bt(0)


def check_C1_C4_exact(L, X, Y):
    L = F(L)
    X = [F(x) for x in X]
    Y = [F(y) for y in Y]
    for A, B in [(X, Y), (Y, X)]:
        if len(A) == 6 and len(B) == 5:
            r = sorted([L - y for y in B], reverse=True)
            c1 = all(B[i] + B[j] > L for i in range(5) for j in range(i + 1, 5))
            c2 = fits_bins_exact(A, [L, L])
            c3 = fits_bins_exact(A, r)
            c4 = not fits_bins_exact(A, [L, r[0], r[1]])
            if c1 and c2 and c3 and c4:
                return True
    return False


def main():
    # 1. Canonical L=11 exact verification + exact lambda interval gap 1/3 < 1/2
    K, opt_all, pts, unsup = solve_frontier_exact(11, [3, 3, 4, 4, 4, 4], [5, 7, 7, 7, 7])
    assert (K, opt_all, pts, unsup) == (7, 5, [(7, 0), (6, 3), (5, 5)], True)
    assert check_C1_C4_exact(11, [3, 3, 4, 4, 4, 4], [5, 7, 7, 7, 7]) is True
    assert F(7 - 6, 3 - 0) < F(6 - 5, 5 - 3)  # lambda <= 1/3 vs lambda >= 1/2 -> unsupported
    print("[OK] 1. Canonical L=11 exact rational frontier [(7,0),(6,3),(5,5)] & C1-C4 verified (1/3 < 1/2).")

    # 2. All 10 parametric cases (interior & boundary, including 4.1 -> F(41,10))
    cases = [
        (11, 3, 4, True),
        (24, 6, 9, True),
        (100, 20, 35, True),
        (100, 17, 35, True),
        (100, 22, 39, True),
        (1000, 170, 340, True),
        (100, 15, 35, False),
        (15, 4, 5, False),
        (13, 4, 4, False),
        (11, 4, F(41, 10), False),
    ]
    for L, a, b, exp in cases:
        L, a, b = F(L), F(a), F(b)
        X = [a, a, b, b, b, b]
        Y = [L - 2 * a, L - b, L - b, L - b, L - b]
        _, _, _, u = solve_frontier_exact(L, X, Y)
        c14 = check_C1_C4_exact(L, X, Y)
        cond = (0 < a < b) and (2 * a < L) and (b < L) and (3 * b > L) and (a + 2 * b <= L) and (2 * a + 2 * b > L)
        assert u == c14 == cond == exp, f"Mismatch at {(L, a, b)}"
    print(f"[OK] 2. All {len(cases)} parametric cases exact rational match (0 discrepancies).")

    # 3. 150 adversarial 11-piece instances (seed=20261214)
    rng = random.Random(20261214)
    n_unsup = 0
    for _ in range(150):
        L = 100
        a1, a2 = rng.randint(15, 31), rng.randint(15, 31)
        bs = [rng.randint(32, 41) for _ in range(4)]
        X = [a1, a2] + bs
        Y = [max(1, L - (a1 + a2) + rng.randint(-5, 5))] + [max(1, L - bi + rng.randint(-5, 5)) for bi in bs]
        _, _, _, u = solve_frontier_exact(L, X, Y)
        c14 = check_C1_C4_exact(L, X, Y)
        assert u == c14
        if u:
            n_unsup += 1
    print(f"[OK] 3. Adversarial 11-piece audit (150 instances): {n_unsup} unsupported, 0 discrepancies with C1-C4.")

    # 4. 100 random <=10-piece instances confirming 0 unsupported frontiers
    for _ in range(100):
        L = 30
        k_tot = rng.randint(6, 10)
        nx = rng.randint(2, k_tot - 2)
        ny = k_tot - nx
        X = [rng.randint(4, 22) for _ in range(nx)]
        Y = [rng.randint(4, 22) for _ in range(ny)]
        _, _, _, u = solve_frontier_exact(L, X, Y)
        assert not u
    print("[OK] 4. Minimality <=10 pieces audit (100 random instances): 0 unsupported frontiers.")
    print("ALL 11-PIECE EXACT RATIONAL CHECKS PASSED 100%.")


if __name__ == "__main__":
    main()
