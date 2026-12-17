import time, math, random, json
from fractions import Fraction
from collections import Counter

# ==============================================================================
# INDEPENDENT EXACT SOLVER (NO ASSUMPTIONS ABOUT CONSTRUCTION)
# Uses exact subset/multiset DP over piece-count states + exact Fraction convex hull
# ==============================================================================

def exact_frontier_dp(X, Y, L):
    """
    Computes the EXACT Pareto frontier of (b, m) for two non-empty multisets X, Y
    with capacity L, without any assumption on piece structure or monotonicity.
    Returns:
      frontier: sorted list of (b, m) with b strictly decreasing, m strictly increasing
      opt_X, opt_Y, K, Q
    """
    # Group identical piece lengths within X and Y
    cx = sorted(Counter(X).items(), reverse=True)
    cy = sorted(Counter(Y).items(), reverse=True)
    lx = [v for v, _ in cx]
    mx = [c for _, c in cx]
    ly = [v for v, _ in cy]
    my = [c for _, c in cy]
    nx_t, ny_t = len(lx), len(ly)

    # Generate all feasible single-bar patterns (pure X, pure Y, mixed)
    # Wait: for fast exact DP when total pieces <= 24, generate maximal/all non-empty feasible patterns
    # To be 100% exact without pruning any needed sub-pattern, generate all non-empty feasible patterns
    # represented as count tuples (tx, ty) with sum <= L.
    def gen_patterns(lens, maxs, cap):
        out = []
        cur = [0] * len(lens)
        def rec(idx, rem):
            if idx == len(lens):
                out.append((tuple(cur), cap - rem))
                return
            v = lens[idx]
            lim = min(maxs[idx], rem // v)
            for c in range(lim + 1):
                cur[idx] = c
                rec(idx + 1, rem - c * v)
            cur[idx] = 0
        rec(0, cap)
        return out

    pats_x = gen_patterns(lx, mx, L)
    pats_y = gen_patterns(ly, my, L)

    # Pure X OPT via exact DP
    def opt_single(pats, target):
        # BFS/DP on states (count tuple) -> min bars
        zero = (0,) * len(target)
        # Filter non-zero patterns
        nz = [p for p, load in pats if load > 0]
        # Simple exact DP by iterating states? For small #states, Dijkstra/BFS!
        # Actually, for exactness & speed, use memoized DFS with dominance or BFS by #bars
        # Wait: let's compute exact min bars for single color via DP over states
        dims = [t + 1 for t in target]
        n_states = 1
        for d in dims:
            n_states *= d
        # Encode/decode or dict BFS
        from collections import deque
        dist = {zero: 0}
        q = deque([zero])
        # Anchor first non-zero coordinate to avoid permutations!
        # Group patterns by first non-zero index
        by_first = [[] for _ in range(len(target))]
        for p in nz:
            for i, v in enumerate(p):
                if v > 0:
                    by_first[i].append(p)
                    break
        while q:
            st = q.popleft()
            d = dist[st]
            if st == target:
                return d
            # Find first coordinate where st[i] < target[i]
            fi = next(i for i in range(len(target)) if st[i] < target[i])
            for p in by_first[fi]:
                nxt = tuple(st[i] + p[i] for i in range(len(target)))
                if all(nxt[i] <= target[i] for i in range(len(target))):
                    if nxt not in dist:
                        dist[nxt] = d + 1
                        if nxt == target:
                            return d + 1
                        q.append(nxt)
        raise RuntimeError("Infeasible single color")

    opt_X = opt_single(pats_x, tuple(mx))
    opt_Y = opt_single(pats_y, tuple(my))
    K = opt_X + opt_Y

    # Full bicriteria exact DP: anchor the FIRST unsatisfied coordinate (in X then Y)
    # State = (tx, ty) -> dict {b: min_m} (Pareto-pruned)
    # Since every bar is chosen to cover the first remaining piece (canonical bar ordering!),
    # there are ZERO permutation duplicates and EVERY valid packing is represented!
    target_all = tuple(mx) + tuple(my)
    n_tot_t = nx_t + ny_t
    zero_all = (0,) * n_tot_t

    # Build all feasible non-empty patterns (tx + ty, is_mixed) grouped by first non-zero index
    by_first = [[] for _ in range(n_tot_t)]
    # Pure X patterns
    for px, load_x in pats_x:
        if load_x == 0:
            continue
        pat = px + (0,) * ny_t
        fi = next(i for i in range(nx_t) if px[i] > 0)
        by_first[fi].append((pat, 0))
    # Pure Y patterns
    for py, load_y in pats_y:
        if load_y == 0:
            continue
        pat = (0,) * nx_t + py
        fi = nx_t + next(i for i in range(ny_t) if py[i] > 0)
        by_first[fi].append((pat, 0))
    # Mixed patterns: combine non-empty px and non-empty py with load_x + load_y <= L
    pats_y_sorted = sorted([(ly_load, py) for py, ly_load in pats_y if ly_load > 0])
    for px, load_x in pats_x:
        if load_x == 0:
            continue
        rem = L - load_x
        fi = next(i for i in range(nx_t) if px[i] > 0)
        for load_y, py in pats_y_sorted:
            if load_y > rem:
                break
            by_first[fi].append((px + py, 1))

    # Memoized exact Pareto frontier for remaining vector -> tuple of (b, m) sorted by b asc, m strictly desc
    # Actually: state = remaining pieces to pack -> Pareto set of (b, m)
    memo = {zero_all: ((0, 0),)}

    def prune(pairs):
        # pairs: list of (b, m). Keep non-dominated: sort by (b, m), keep strictly decreasing m
        pairs.sort()
        out = []
        best_m = 10**9
        for b, m in pairs:
            if m < best_m:
                out.append((b, m))
                best_m = m
        return tuple(out)

    def solve(rem):
        if rem in memo:
            return memo[rem]
        # Find first non-zero coordinate
        fi = next(i for i in range(n_tot_t) if rem[i] > 0)
        cands = []
        for pat, is_mix in by_first[fi]:
            # Check pat <= rem
            ok = True
            for i in range(n_tot_t):
                if pat[i] > rem[i]:
                    ok = False
                    break
            if not ok:
                continue
            nxt = tuple(rem[i] - pat[i] for i in range(n_tot_t))
            sub = solve(nxt)
            for sb, sm in sub:
                cands.append((sb + 1, sm + is_mix))
        res = prune(cands)
        memo[rem] = res
        return res

    raw_frontier = solve(target_all)  # sorted by b asc, m desc
    # Convert to b descending (q = 0..Q), m ascending
    frontier = sorted(raw_frontier, key=lambda p: (-p[0], p[1]))
    Q = K - frontier[-1][0]
    return frontier, opt_X, opt_Y, K, Q

def analyze_frontier_exact(frontier, K, Q):
    """
    Exact rational (Fraction) lower convex hull and support analysis.
    frontier: list of (b, m) with b = K-q for q=0..Q.
    """
    pts = [(K - b, m) for b, m in frontier]  # (q, f(q))
    # Verify q = 0..Q consecutively
    assert [q for q, _ in pts] == list(range(Q + 1)), f"Missing q in {pts}"
    assert pts[0] == (0, 0), f"f(0) != 0 in {pts}"

    # Lower convex hull INCLUDING collinear points!
    # A point i is supported iff there exists lambda >= 0 such that
    #   (K - q_i) + lambda * f_i <= (K - q_j) + lambda * f_j  for all j.
    # For lambda = 0: q_i = Q.
    # For lambda > 0 (mu = 1/lambda > 0): f_i - mu * q_i <= f_j - mu * q_j for all j
    #   <=> max_{j < i} (f_i - f_j)/(q_i - q_j) <= mu <= min_{j > i} (f_j - f_i)/(q_j - q_i)
    supported = []
    for idx, (qi, fi) in enumerate(pts):
        if qi == Q:
            supported.append(qi)
            continue
        lo = Fraction(0)  # mu > 0
        hi = None
        for jdx, (qj, fj) in enumerate(pts):
            if jdx < idx:
                slope = Fraction(fi - fj, qi - qj)
                if slope > lo:
                    lo = slope
            elif jdx > idx:
                slope = Fraction(fj - fi, qj - qi)
                if hi is None or slope < hi:
                    hi = slope
        # Need exists mu > 0 with lo <= mu <= hi
        if hi is None or (lo <= hi and hi > 0):
            supported.append(qi)
    sup_set = set(supported)
    U = (Q + 1) - len(sup_set)
    return pts, sup_set, U

def eval_cap_M(pts, sup_set, K, M):
    adm = [q for q, fq in pts if fq <= M]
    q_star = max(adm)
    s_star = max(q for q in adm if q in sup_set)
    b_star = K - q_star
    b_S = K - s_star
    r = b_S - b_star
    ratio = Fraction(b_S, b_star)
    return b_star, b_S, r, ratio

def R_formula(n, M):
    return max(0, min((n - 6) // 5, (M - 1) // 2, n - 2 * M - 2))

def ratio_formula(n, M):
    R = R_formula(n, M)
    if R == 0:
        return Fraction(1, 1)
    return Fraction(1, 1) + Fraction(R, max(M + 2, 2 * R + 4))

def build_construction(n, M, r):
    assert r >= 1 and M >= 2 * r + 1 and n >= max(5 * r + 6, 2 * M + r + 2)
    t = r + 1
    C = max(M + 1, 2 * t + 1)
    L = 2 * t + 3
    X = [1] * t + [t + 1] * (C - 1)
    Y = [t + 2] * (C - 1) + [t + 3]
    n0 = len(X) + len(Y)
    assert n0 == max(5 * r + 6, 2 * M + r + 2)
    h = n - n0
    if h > 0:
        X = [x * (h + 1) for x in X] + [1] * h
        Y = [y * (h + 1) for y in Y]
        L = (h + 1) * L + h
    return X, Y, L

# ==============================================================================
# 1. VERIFY 6,000 mm CONTROL WITNESS (n=21)
# ==============================================================================
if __name__ == "__main__":
    t0 = time.time()
    X_ctrl = [503]*4 + [2723]*8
    Y_ctrl = [3253]*8 + [3953]*1
    L_ctrl = 6000
    fr, ox, oy, K, Q = exact_frontier_dp(X_ctrl, Y_ctrl, L_ctrl)
    pts, sup, U = analyze_frontier_exact(fr, K, Q)
    print(f"=== CONTROL WITNESS 6000mm (n={len(X_ctrl)+len(Y_ctrl)}, {time.time()-t0:.3f}s) ===")
    print(f"OPT(X)={ox}, OPT(Y)={oy}, K={K}, Q={Q}, U={U}")
    print(f"Frontier (q, f(q)): {pts}")
    print(f"Supported q: {sorted(sup)}")
    for M in [6, 7, 8, 9, 10]:
        bs, bS, r, rat = eval_cap_M(pts, sup, K, M)
        print(f"  M={M:2d}: b*={bs:2d}, bS={bS:2d}, r={r}, ratio={rat} ({float(rat):.6f}) | R_max(21,{M})={R_formula(21,M)}")

    # ==============================================================================
    # 2. EXHAUSTIVE CHECK OF CONSTRUCTION + PADDING FOR ALL n <= 23, ALL FEASIBLE (M, r)
    # ==============================================================================
    t1 = time.time()
    tested_const = 0
    for n in range(11, 24):
        for M in range(3, n):
            R_max = R_formula(n, M)
            for r in range(1, R_max + 1):
                X, Y, L = build_construction(n, M, r)
                fr, ox, oy, K, Q = exact_frontier_dp(X, Y, L)
                pts, sup, U = analyze_frontier_exact(fr, K, Q)
                bs, bS, r_obs, rat = eval_cap_M(pts, sup, K, M)
                assert r_obs == r, f"Construction failed for (n={n},M={M},r={r}): got r={r_obs}, pts={pts}"
                if r == R_max:
                    exp_rat = ratio_formula(n, M)
                    assert rat == exp_rat, f"Ratio failed for (n={n},M={M},R={R_max}): got {rat} vs {exp_rat}"
                tested_const += 1
    print(f"\n=== CONSTRUCTION + PADDING EXHAUSTIVE CHECK (n=11..23, all feasible M,r) ===")
    print(f"Verified {tested_const} triples (n,M,r) with 0 failures in {time.time()-t1:.2f}s!")

    # Specific check for n=21, M=7,8,9,10:
    print("\n=== CONTROL TABLE n=21 ===")
    for M in [7, 8, 9, 10]:
        R = R_formula(21, M)
        rat_max = ratio_formula(21, M)
        if R > 0:
            X, Y, L = build_construction(21, M, R)
            fr, ox, oy, K, Q = exact_frontier_dp(X, Y, L)
            pts, sup, U = analyze_frontier_exact(fr, K, Q)
            bs, bS, r_obs, rat_obs = eval_cap_M(pts, sup, K, M)
            print(f"  n=21, M={M:2d}: R={R}, achieved r={r_obs}, b*={bs}, bS={bS}, ratio={rat_obs} == {rat_max}, pts={pts}")
        else:
            print(f"  n=21, M={M:2d}: R=0, max ratio=1")

    # ==============================================================================
    # 3. ADVERSARIAL RANDOM + STRUCTURED SEARCH OUTSIDE THE CONSTRUCTION FAMILY
    # ==============================================================================
    t2 = time.time()
    rng = random.Random(20261216)
    violations = 0
    max_U_by_n = {}
    max_r_by_nM = {}
    n_instances = 0

    # Sweep n from 6 to 16 with diverse random & adversarial length distributions (small L, medium L, bimodal, prime-like)
    for trial in range(1500):
        n = rng.randint(6, 15)
        nx = rng.randint(1, n - 1)
        ny = n - nx
        mode = trial % 4
        if mode == 0:
            L = rng.randint(10, 30)
            X = [rng.randint(1, L) for _ in range(nx)]
            Y = [rng.randint(1, L) for _ in range(ny)]
        elif mode == 1:
            # Adversarial near-half / bimodal
            L = rng.randint(12, 40)
            X = [rng.choice([1, 2, L//3, L//2 - 1, L//2]) for _ in range(nx)]
            Y = [rng.choice([L//2, L//2 + 1, L//2 + 2, 2*L//3, L - 1]) for _ in range(ny)]
            X = [max(1, min(L, v)) for v in X]
            Y = [max(1, min(L, v)) for v in Y]
        elif mode == 2:
            # 3-4 distinct types with high multiplicity
            L = rng.randint(15, 50)
            tx = [rng.randint(1, L) for _ in range(rng.randint(1, 3))]
            ty = [rng.randint(1, L) for _ in range(rng.randint(1, 3))]
            X = [rng.choice(tx) for _ in range(nx)]
            Y = [rng.choice(ty) for _ in range(ny)]
        else:
            # Perturbed construction-like with extra random pieces
            L = rng.randint(9, 25)
            X = [rng.randint(1, max(1, L//2 + 2)) for _ in range(nx)]
            Y = [rng.randint(max(1, L//2 - 2), L) for _ in range(ny)]

        # Skip if too many distinct types for fast DP (keep <= 8 distinct types total)
        if len(set(X)) + len(set(Y)) > 8:
            continue
        fr, ox, oy, K, Q = exact_frontier_dp(X, Y, L)
        pts, sup, U = analyze_frontier_exact(fr, K, Q)
        n_instances += 1

        # Check U bound
        U_ub = max(0, (n - 6) // 5)
        if U > U_ub:
            violations += 1
            print(f"VIOLATION U: n={n}, U={U} > {U_ub}, X={X}, Y={Y}, L={L}")
        max_U_by_n[n] = max(max_U_by_n.get(n, 0), U)

        # Check r and ratio bounds for EVERY M from 0 to Q + 3
        for M in range(0, max(f for _, f in pts) + 2):
            bs, bS, r, rat = eval_cap_M(pts, sup, K, M)
            R_ub = R_formula(n, M)
            rat_ub = ratio_formula(n, M)
            if r > R_ub or rat > rat_ub:
                violations += 1
                print(f"VIOLATION r/ratio: n={n}, M={M}, r={r} (ub {R_ub}), rat={rat} (ub {rat_ub}), X={X}, Y={Y}, L={L}")
            if r > 0:
                max_r_by_nM[(n, M)] = max(max_r_by_nM.get((n, M), 0), r)

    print(f"\n=== ADVERSARIAL SEARCH OUTSIDE FAMILY (seed=20261216) ===")
    print(f"Evaluated {n_instances} diverse instances (n=6..15) across all M: violations = {violations} ({time.time()-t2:.2f}s)")
    print(f"Max U observed by n: {sorted(max_U_by_n.items())}")
    print(f"Sample positive r observed (n,M)->max_r: {sorted(max_r_by_nM.items())[:15]}")
