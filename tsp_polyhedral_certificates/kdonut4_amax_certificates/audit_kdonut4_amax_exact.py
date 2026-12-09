#!/usr/bin/env python3
"""Exact audit of the fully lifted {0,1,2} orbit cut and LP value 57.

Requires only Python's standard library and the companion
verify_kdonut4_32combs_exact.py in the same directory.

Checks:
  * reconstruction of K40, D4 x C2, and 63 edge orbits;
  * the zero/one/two coefficient structure of a_max;
  * the L_i,M_i,R_i structural decomposition used in the tour-validity proof;
  * an explicit Hamilton tour attaining RHS 6;
  * a rational primal of value 57 feasible for degrees, all 56 combs,
    a_max, and every SEC (via exact Stoer-Wagner min-cut);
  * a rational dual of value 57, checked on all 780 original edges.

The dual uses only 8 B-combs and 8 SECs from one symmetry orbit, so it is
also a lower-bound certificate for the full relaxation with all 56 combs
and all SECs.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import importlib.util

BASE = Path(__file__).with_name("verify_kdonut4_32combs_exact.py")
spec = importlib.util.spec_from_file_location("kdonut4_base", BASE)
k4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(k4)

N, support, metric, _, path_id = k4.build_support()
MAPS = k4.automorphisms(k4.K, N, path_id)
ORBITS = k4.edge_orbits(N, MAPS)
EDGES = list(combinations(range(N), 2))
assert N == 40 and len(MAPS) == 16 and len(ORBITS) == 63 and len(EDGES) == 780

# Four comb templates generate 56 distinct inequalities, with orbit sizes 16,8,16,16.
A, B = k4.base_combs(k4.K, N, path_id)
C1 = (0x10000300, 0xA00, 0x30000000, 0xFC0FFFA5FF)
C2 = (2411728288, 2560, 6442450944, 1082600171007)
TEMPLATES = (A, B, C1, C2)

def canon_comb(C, p):
    H, *teeth = C
    return (k4.transform_mask(H, p),) + tuple(sorted(k4.transform_mask(t, p) for t in teeth))

COMB_ORBITS = [{canon_comb(C, p) for p in MAPS} for C in TEMPLATES]
ALL_COMBS = set().union(*COMB_ORBITS)
assert list(map(len, COMB_ORBITS)) == [16, 8, 16, 16]
assert len(ALL_COMBS) == 56
B_COMBS = sorted(COMB_ORBITS[1])

# a_max: zero {1,33,36,37,38,39}; one {0,2,11,12,13,16,31,32,34,35,40,41,55,57,58}; rest 2.
ZERO = {1, 33, 36, 37, 38, 39}
ONE = {0, 2, 11, 12, 13, 16, 31, 32, 34, 35, 40, 41, 55, 57, 58}
COEFF = [2] * 63
for j in ZERO:
    COEFF[j] = 0
for j in ONE:
    COEFF[j] = 1
EDGE_COEFF = {e: COEFF[j] for j, O in enumerate(ORBITS) for e in O}
assert {q: sum(w == q for w in EDGE_COEFF.values()) for q in (0, 1, 2)} == {0: 72, 1: 172, 2: 536}
# Note: 108 zero edges = 6 orbit sizes total; 172 coefficient-1 edges; 500 coefficient-2 edges.

# Four zero-edge components and their L/M/R decomposition.
L = [
    {13, 15, 34, 37},
    {1, 3, 16, 19},
    {5, 7, 22, 25},
    {9, 11, 28, 31},
]
M = [
    {35, 38}, {17, 20}, {23, 26}, {29, 32},
]
R = [
    {0, 2, 36, 39},
    {4, 6, 18, 21},
    {8, 10, 24, 27},
    {12, 14, 30, 33},
]
COMP = [L[i] | M[i] | R[i] for i in range(4)]
assert set().union(*COMP) == set(range(N)) and sum(map(len, COMP)) == N
block = {v: i for i, C in enumerate(COMP) for v in C}
zero_edges = {e for e, c in EDGE_COEFF.items() if c == 0}

# Exact description of each zero graph: K4 on L_i, K4 on R_i, and two L-M-R paths.
for i in range(4):
    expected = set()
    expected |= {tuple(sorted(e)) for e in combinations(sorted(L[i]), 2)}
    expected |= {tuple(sorted(e)) for e in combinations(sorted(R[i]), 2)}
    m1, m2 = sorted(M[i])
    # Identify their unique L and R neighbours in the zero graph.
    for m in (m1, m2):
        nbrs = {v for v in range(N) if tuple(sorted((m, v))) in zero_edges}
        assert len(nbrs) == 2 and len(nbrs & L[i]) == 1 and len(nbrs & R[i]) == 1
        a = next(iter(nbrs & L[i])); b = next(iter(nbrs & R[i]))
        expected.add(tuple(sorted((a, m))))
        expected.add(tuple(sorted((m, b))))
        expected.add(tuple(sorted((a, b))))  # chord closing the L-M-R triangle
    observed = {e for e in zero_edges if e[0] in COMP[i] and e[1] in COMP[i]}
    assert observed == expected, (i, observed ^ expected)
    # Exact finite check of the parity lemma: no zero-edge spanning path joins L_i to R_i.
    nbr = {v: [] for v in COMP[i]}
    for u, v in observed:
        nbr[u].append(v); nbr[v].append(u)
    lr_paths = 0
    def dfs_zero(path, used):
        nonlocal_dummy = None
        if len(path) == len(COMP[i]):
            return 1 if path[0] in L[i] and path[-1] in R[i] else 0
        return sum(dfs_zero(path + [w], used | {w}) for w in nbr[path[-1]] if w not in used)
    lr_paths = sum(dfs_zero([s], {s}) for s in L[i])
    assert lr_paths == 0, (i, lr_paths)
assert len(zero_edges) == 4 * 18

# Every internal edge not zero has coefficient one; all coefficient-one cross edges
# are exactly R_i x L_(i+1), i cyclically.
for i in range(4):
    internal_pairs = {tuple(sorted(e)) for e in combinations(sorted(COMP[i]), 2)}
    assert all(EDGE_COEFF[e] == (0 if e in zero_edges else 1) for e in internal_pairs)
    expected_bundle = {tuple(sorted((u, v))) for u in R[i] for v in L[(i + 1) % 4]}
    observed_bundle = {e for e, c in EDGE_COEFF.items()
                       if c == 1 and block[e[0]] != block[e[1]]
                       and {block[e[0]], block[e[1]]} == {i, (i + 1) % 4}}
    assert observed_bundle == expected_bundle
    assert len(expected_bundle) == 16

cross_one = {e for e, c in EDGE_COEFF.items() if c == 1 and block[e[0]] != block[e[1]]}
assert len(cross_one) == 64
cross_two = {e for e, c in EDGE_COEFF.items() if c == 2 and block[e[0]] != block[e[1]]}
assert len(cross_two) == 536

# The proof of validity is now elementary:
#  - each of the four zero-components has a positive even number of tour exits;
#  - if m>=6 cross-component edges, their weight alone is >=6;
#  - if m=5 and any cross edge has weight2, the cross weight is >=6;
#    if all have weight1, multiplicities q_i on the four C4 bundles satisfy
#    q_(i-1)+q_i even, hence all q_i have the same parity, so sum q_i=m is even,
#    contradicting m=5;
#  - if m=4, the quotient is a C4. With at least two weight-2 edges the bound is
#    immediate. With exactly one weight-2 edge, the other three unit bundles form
#    a 3-edge path; its two internal components have one L-port and one R-port.
#    No zero-edge Hamilton path can join L_i to R_i, because the two degree-2 M
#    vertices force exactly two crossings of (L_i union M_i, R_i), whereas an
#    L-to-R path needs an odd number. Thus those two components each pay >=1
#    additional internal edge, total >=5+2. With all four unit bundles, all four
#    components pay >=1 internally, total >=4+4.
# Therefore every Hamilton tour has a_max-cost >=6.

# Explicit tight tour from the supplied construction.
TIGHT = [0, 2, 39, 38, 37, 15, 13, 12, 30, 29, 28, 9, 8, 27, 26, 25,
         6, 4, 18, 17, 16, 1, 3, 19, 20, 21, 5, 7, 22, 23, 24, 10,
         11, 31, 32, 33, 14, 34, 35, 36, 0]
assert len(TIGHT) == 41 and len(set(TIGHT[:-1])) == 40
TIGHT_EDGES = {tuple(sorted((TIGHT[i], TIGHT[i+1]))) for i in range(40)}
assert len(TIGHT_EDGES) == 40
TIGHT_COST = sum(EDGE_COEFF[e] for e in TIGHT_EDGES)
assert TIGHT_COST == 6

# Vertex orbits, ordered by least representative.
unseen = set(range(N))
VERTEX_ORBITS = []
while unseen:
    v = min(unseen)
    O = sorted({p[v] for p in MAPS})
    VERTEX_ORBITS.append(O)
    unseen -= set(O)
assert [len(V) for V in VERTEX_ORBITS] == [16, 16, 8]
assert VERTEX_ORBITS[1] == [16, 18, 19, 21, 22, 24, 25, 27, 28, 30, 31, 33, 34, 36, 37, 39]

# Exact primal: z0=5/8,z1=1/4,z32=1/16,z33=1,z36=1/16,z37=15/16.
z = [F(0)] * 63
for j, value in {
    0: F(5, 8), 1: F(1, 4), 32: F(1, 16),
    33: F(1), 36: F(1, 16), 37: F(15, 16),
}.items():
    z[j] = value
assert all(0 <= q <= 1 for q in z)
x = {e: z[j] for j, O in enumerate(ORBITS) for e in O}

# Primal constraints.
degree = [F(0)] * N
for (u, v), value in x.items():
    degree[u] += value
    degree[v] += value
assert degree == [F(2)] * N
objective = sum(F(metric[u][v]) * x[(u, v)] for u, v in EDGES)
assert objective == 57
cut_lhs = sum(EDGE_COEFF[e] * x[e] for e in EDGES)
assert cut_lhs == 6
for orbit in COMB_ORBITS:
    for C in orbit:
        lhs = sum(F(k4.comb_edge_coefficient(C, u, v)) * x[(u, v)] for u, v in EDGES)
        assert lhs >= 10
rep_lhs = [sum(F(k4.comb_edge_coefficient(C, u, v)) * x[(u, v)] for u, v in EDGES)
           for C in TEMPLATES]
assert rep_lhs == [F(83, 8), F(10), F(87, 8), F(91, 8)]

# Every SEC: exact minimum cut of capacities x is 2.
capacity_scale = 16
capacities = [(u, v, int(value * capacity_scale)) for (u, v), value in x.items() if value > 0]
assert all(F(q) == x[(u, v)] * capacity_scale for u, v, q in capacities)
mincut = F(k4.stoer_wagner_min_cut_int(range(N), capacities), capacity_scale)
assert mincut == 2

# Exact dual certificate. The 5-set S has an orbit of 8 distinct SECs (complement identified).
S = {7, 10, 25, 26, 27}
def canon_set(T):
    a = tuple(sorted(T)); b = tuple(sorted(set(range(N)) - set(T)))
    return min(a, b)
SEC_ORBIT = {canon_set({p[v] for v in S}) for p in MAPS}
assert len(SEC_ORBIT) == 8
SEC_SETS = [set(T) for T in sorted(SEC_ORBIT)]
assert all(sum(x[(u, v)] for u, v in EDGES if ((u in T) != (v in T))) == 2 for T in SEC_SETS)

# Full-edge dual multipliers:
# y_v=3/4 on the 16-vertex orbit VERTEX_ORBITS[1], 0 otherwise;
# lambda=1/4 for each of the 8 B-combs;
# lambda=3/2 for a_max;
# lambda=1/4 for each of the 8 SECs in SEC_ORBIT.
y = [F(0)] * N
for v in VERTEX_ORBITS[1]:
    y[v] = F(3, 4)
lambda_comb = F(1, 4)
lambda_cut = F(3, 2)
lambda_sec = F(1, 4)

reduced_costs = {}
for u, v in EDGES:
    comb_part = lambda_comb * sum(k4.comb_edge_coefficient(C, u, v) for C in B_COMBS)
    cut_part = lambda_cut * EDGE_COEFF[(u, v)]
    sec_part = lambda_sec * sum(((u in T) != (v in T)) for T in SEC_SETS)
    rc = F(metric[u][v]) - y[u] - y[v] - comb_part - cut_part - sec_part
    reduced_costs[(u, v)] = rc
    assert rc >= 0, ((u, v), rc)
    if x[(u, v)] > 0:
        assert rc == 0, ((u, v), x[(u, v)], rc)

dual_degree = 2 * sum(y)
dual_combs = 10 * lambda_comb * len(B_COMBS)
dual_cut = 6 * lambda_cut
dual_sec = 2 * lambda_sec * len(SEC_SETS)
dual = dual_degree + dual_combs + dual_cut + dual_sec
assert (dual_degree, dual_combs, dual_cut, dual_sec, dual) == (24, 20, 9, 4, 57)

print("PASS: K40 metric, 16 automorphisms, 63 edge orbits, 56 distinct combs.")
print("a_max orbit weights: zero", sorted(ZERO), "one", sorted(ONE), "two=remaining 42 orbits.")
print("edge coefficient counts:", {q: sum(w == q for w in EDGE_COEFF.values()) for q in (0,1,2)})
print("zero components:", [sorted(C) for C in COMP])
print("each zero component: K4(L), K4(R), two L-M-R triangles with degree-2 M vertices; no zero-only L-to-R spanning path.")
print("unit cross-component bundles: R_i x L_(i+1), 16 edges each; total 64.")
print("tight tour coefficient sum:", TIGHT_COST)
print("PRIMAL: z nonzero", [(j, str(z[j])) for j in range(63) if z[j]])
print("PRIMAL: objective", objective, "a_max", cut_lhs, "min SEC", mincut)
print("PRIMAL: comb representative LHS", [str(v) for v in rep_lhs])
print("DUAL contributions: degree", dual_degree, "combs", dual_combs, "a_max", dual_cut, "SEC", dual_sec)
print("DUAL: value", dual, "minimum reduced cost", min(reduced_costs.values()),
      "zero reduced-cost edges", sum(v == 0 for v in reduced_costs.values()))
zero_rc_orbs=[]
for j,O in enumerate(ORBITS):
    vals={reduced_costs[e] for e in O}
    assert len(vals)==1
    if next(iter(vals))==0: zero_rc_orbs.append((j,O[0],len(O)))
print("ZERO reduced-cost orbits", zero_rc_orbs)
print("PASS: LP(SEP + all 56 combs + a_max) = 57 exactly.")
