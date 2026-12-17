#!/usr/bin/env python3
"""
Fast integrity and certificate sanity checker for the Ronda 9 definitive package.
1. Verifies every SHA-256 checksum in SHA256SUMS.txt.
2. Re-verifies key exact mathematical witnesses in < 0.2s using exact DP + Fraction:
   - 6,000 mm control witness (n=21, M=7 -> b*=10, bS=13, r=3, ratio=13/10)
   - Control n=21, M=9 (b*=11, bS=12, r=1, ratio=12/11)
   - Boundary n=26, M=9 (b*=12, bS=16, r=4, ratio=4/3)
   - ChatGPT counterexample packing for L=7, X=(1,1,3,3,3,3), Y=(4,4,4,4,5)
   - Barkel et al. (IJOC 2025/2026 SM1, Sec. I, Example 4): z(6)=12, z(7)=11, z(8)=9
"""
import hashlib
import os
import sys
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from gemini_exact_dp_verifier import (
    analyze_frontier_exact,
    build_construction,
    eval_cap_M,
    exact_frontier_dp,
)
from gemini_adversarial_outside_family import verify_barkel_ijoc_example4


def check_sha256():
    manifest = os.path.join(ROOT, "SHA256SUMS.txt")
    assert os.path.exists(manifest), "Missing SHA256SUMS.txt"
    checked = 0
    with open(manifest, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected, relpath = line.split("  ", 1)
            fpath = os.path.join(ROOT, relpath)
            assert os.path.exists(fpath), f"Missing file: {relpath}"
            actual = hashlib.sha256(open(fpath, "rb").read()).hexdigest()
            assert actual == expected, f"SHA-256 mismatch for {relpath}: {actual} != {expected}"
            checked += 1
    print(f"[OK] SHA256SUMS.txt verified ({checked} files).")


def check_witnesses():
    # 1. 6,000 mm witness
    fr, ox, oy, K, Q = exact_frontier_dp([503] * 4 + [2723] * 8, [3253] * 8 + [3953], 6000)
    pts, sup, U = analyze_frontier_exact(fr, K, Q)
    b_star, b_S, r, rat = eval_cap_M(pts, sup, K, 7)
    assert (b_star, b_S, r, rat, U) == (10, 13, 3, Fraction(13, 10), 3)

    # 2. n=21, M=9
    X, Y, L = build_construction(21, 9, 1)
    fr, ox, oy, K, Q = exact_frontier_dp(X, Y, L)
    pts, sup, U = analyze_frontier_exact(fr, K, Q)
    assert eval_cap_M(pts, sup, K, 9) == (11, 12, 1, Fraction(12, 11))

    # 3. n=26, M=9 (r=4)
    X, Y, L = build_construction(26, 9, 4)
    fr, ox, oy, K, Q = exact_frontier_dp(X, Y, L)
    pts, sup, U = analyze_frontier_exact(fr, K, Q)
    assert eval_cap_M(pts, sup, K, 9) == (12, 16, 4, Fraction(4, 3))

    # 4. ChatGPT counterexample packing (L=7, X=(1,1,3,3,3,3), Y=(4,4,4,4,5))
    # Packing: (3,3,1), (4,3), (4,3), (4,1), (4), (5) -> 6 bars, 3 mixed, leftover 1 in ordinary 4-bar!
    packing = [([3, 3, 1], []), ([3], [4]), ([3], [4]), ([1], [4]), ([], [4]), ([], [5])]
    assert sorted(v for bx, _ in packing for v in bx) == [1, 1, 3, 3, 3, 3]
    assert sorted(v for _, by in packing for v in by) == [4, 4, 4, 4, 5]
    assert all(sum(bx) + sum(by) <= 7 for bx, by in packing)
    assert sum(1 for bx, by in packing if bx and by) == 3

    # 5. Barkel et al. IJOC SM1 Section I Example 4
    b4 = verify_barkel_ijoc_example4()
    assert b4["non_convex_confirmed"] and (b4["z_6"], b4["z_7"], b4["z_8"]) == (12, 11, 9)

    print("[OK] All 5 exact mathematical witnesses verified.")


if __name__ == "__main__":
    check_sha256()
    check_witnesses()
    print("[PASS] Full package integrity & mathematical sanity check succeeded.")
