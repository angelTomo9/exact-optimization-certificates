"""Reference implementation and exact-rational verifier for Rent-Passing Landlord (RPL) on DAGs.

All credits, accumulated masses, effective rent weights w(v), rent steps delta,
and Young potential values Phi are computed using exact rational arithmetic
(fractions.Fraction) with zero floating-point rounding or epsilon tolerances.
"""

from __future__ import annotations

import heapq
import itertools
import random
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Literal

RoutingMode = Literal["uniform", "min_id"]


@dataclass(frozen=True)
class DAGInstance:
    """Dependency-constrained caching instance on a finite DAG G = (V, E).

    Edge (u, v) in E means u is a dependency (parent) of v:
    v may reside in the cache only if all parents(v) reside in the cache.
    """

    n_nodes: int
    parents: tuple[frozenset[int], ...]
    size: tuple[int, ...]
    cost: tuple[Fraction, ...]
    requests: tuple[int, ...]
    name: str = "dag"

    def __post_init__(self) -> None:
        if not (len(self.parents) == len(self.size) == len(self.cost) == self.n_nodes):
            raise ValueError("parents, size, and cost must have length n_nodes")
        for v in range(self.n_nodes):
            if self.size[v] <= 0 or not isinstance(self.size[v], int):
                raise ValueError(f"size[{v}] must be a positive integer")
            if self.cost[v] <= 0:
                raise ValueError(f"cost[{v}] must be strictly positive")
            for u in self.parents[v]:
                if not (0 <= u < self.n_nodes) or u == v:
                    raise ValueError(f"invalid parent edge ({u}, {v})")
        for r in self.requests:
            if not (0 <= r < self.n_nodes):
                raise ValueError(f"invalid request node {r}")
        # Validate acyclicity via deterministic Kahn topological sort
        _ = self.topo_order()

    def children(self) -> tuple[frozenset[int], ...]:
        ch: list[set[int]] = [set() for _ in range(self.n_nodes)]
        for v in range(self.n_nodes):
            for u in self.parents[v]:
                ch[u].add(v)
        return tuple(frozenset(s) for s in ch)

    def topo_order(self) -> tuple[int, ...]:
        """Deterministic Kahn topological order (parents before children; min-ID tie-break)."""
        ch = self.children()
        indeg = [len(self.parents[v]) for v in range(self.n_nodes)]
        heap = [v for v in range(self.n_nodes) if indeg[v] == 0]
        heapq.heapify(heap)
        order: list[int] = []
        while heap:
            u = heapq.heappop(heap)
            order.append(u)
            for v in sorted(ch[u]):
                indeg[v] -= 1
                if indeg[v] == 0:
                    heapq.heappush(heap, v)
        if len(order) != self.n_nodes:
            raise ValueError("Graph contains a directed cycle; DAG required")
        return tuple(order)

    def closure(self, v: int) -> frozenset[int]:
        """Dependency closure Closure(v): v and all its ancestors."""
        seen: set[int] = set()
        stack = [v]
        while stack:
            x = stack.pop()
            if x not in seen:
                seen.add(x)
                stack.extend(self.parents[x])
        return frozenset(seen)

    def is_closed(self, subset: frozenset[int]) -> bool:
        return all(self.parents[v].issubset(subset) for v in subset)

    def max_request_closure_size(self) -> int:
        return max(
            (sum(self.size[u] for u in self.closure(r)) for r in self.requests),
            default=0,
        )


def optimal_schedule_dag(
    inst: DAGInstance, h: int
) -> tuple[Fraction, tuple[frozenset[int], ...]]:
    """Exact offline OPT_h on an arbitrary DAG via DP over dependency-closed states."""
    if h < inst.max_request_closure_size():
        raise ValueError(
            f"capacity h={h} < max closure size {inst.max_request_closure_size()}"
        )
    # Precompute all feasible dependency-closed subsets of size <= h
    # For small n_nodes (<= 14), exact enumeration guarantees zero pruning errors.
    states: dict[frozenset[int], Fraction] = {frozenset(): Fraction(0)}
    back: list[dict[frozenset[int], frozenset[int]]] = []

    for r in inst.requests:
        req = inst.closure(r)
        nxt: dict[frozenset[int], Fraction] = {}
        came_from: dict[frozenset[int], frozenset[int]] = {}
        for resident, so_far in states.items():
            miss_cost = sum((inst.cost[v] for v in req - resident), Fraction(0))
            spent = so_far + miss_cost
            optional = sorted((resident | req) - req)
            for take in range(len(optional) + 1):
                for combo in itertools.combinations(optional, take):
                    cand = req | frozenset(combo)
                    if sum(inst.size[v] for v in cand) <= h and inst.is_closed(cand):
                        if cand not in nxt or spent < nxt[cand]:
                            nxt[cand] = spent
                            came_from[cand] = resident
        back.append(came_from)
        states = nxt

    final = min(states, key=lambda s: (states[s], sorted(s)))
    chain = [final]
    for came_from in reversed(back[1:]):
        chain.append(came_from[chain[-1]])
    return states[final], tuple(reversed(chain))


@dataclass(frozen=True)
class RentTransfer:
    src: int
    dst: int
    mass: Fraction


@dataclass(frozen=True)
class EventRecord:
    req_idx: int
    kind: str
    node: int | None
    phi_before: Fraction
    phi_after: Fraction
    bound: Fraction
    transfers: tuple[RentTransfer, ...] = ()
    note: str = ""

    @property
    def dphi(self) -> Fraction:
        return self.phi_after - self.phi_before

    @property
    def ok(self) -> bool:
        return self.dphi <= self.bound


@dataclass
class VerificationReport:
    instance: str
    k: int
    h: int
    routing: RoutingMode
    cost_rpl: Fraction
    cost_opt: Fraction
    n_events: int
    n_rent_steps: int
    n_transfers: int
    n_evictions: int
    n_zp_events: int
    violations: list[str] = field(default_factory=list)
    events: list[EventRecord] = field(default_factory=list)

    @property
    def ratio_ok(self) -> bool:
        return (self.k - self.h + 1) * self.cost_rpl <= self.k * self.cost_opt

    @property
    def ok(self) -> bool:
        return not self.violations and self.ratio_ok


def young_phi(
    k: int,
    h: int,
    credit: dict[int, Fraction],
    opt_s: frozenset[int],
    cost: tuple[Fraction, ...],
) -> Fraction:
    online = (h - 1) * sum(credit.values(), Fraction(0))
    offline = k * sum(
        (cost[v] - credit.get(v, Fraction(0)) for v in opt_s), Fraction(0)
    )
    return online + offline


def verify_rpl_exact(
    inst: DAGInstance,
    k: int,
    h: int,
    routing: RoutingMode = "uniform",
    keep_events: bool = False,
) -> VerificationReport:
    """Run exact-rational RPL against exact offline OPT_h and check every lemma/invariant."""
    if not (1 <= h <= k):
        raise ValueError(f"require 1 <= h <= k, got h={h}, k={k}")
    if h < inst.max_request_closure_size():
        raise ValueError("capacity h violates feasibility A5")

    topo = inst.topo_order()
    topo_pos = {v: i for i, v in enumerate(topo)}
    children = inst.children()

    cost_opt, schedule = optimal_schedule_dag(inst, h)

    S: set[int] = set()
    credit: dict[int, Fraction] = {}
    opt_s: frozenset[int] = frozenset()
    cost_rpl = Fraction(0)
    phi_now = Fraction(0)

    violations: list[str] = []
    events: list[EventRecord] = []
    n_events = 0
    n_rent_steps = 0
    n_transfers = 0
    n_evictions = 0
    n_zp_events = 0

    def record(
        req_idx: int,
        kind: str,
        node: int | None,
        bound: Fraction,
        transfers: tuple[RentTransfer, ...] = (),
        note: str = "",
    ) -> None:
        nonlocal phi_now, n_events
        phi_after = young_phi(k, h, credit, opt_s, inst.cost)
        ev = EventRecord(
            req_idx=req_idx,
            kind=kind,
            node=node,
            phi_before=phi_now,
            phi_after=phi_after,
            bound=bound,
            transfers=transfers,
            note=note,
        )
        n_events += 1
        if keep_events:
            events.append(ev)
        if not ev.ok:
            violations.append(
                f"req {req_idx} {kind} node={node}: dPhi={ev.dphi} > bound={bound}"
            )
        if phi_after < 0:
            violations.append(f"req {req_idx} {kind}: Phi={phi_after} < 0")
        phi_now = phi_after

    for t, r in enumerate(inst.requests):
        P = inst.closure(r)
        target = schedule[t]

        # 1. OPT moves first (evict in reverse topological order, fetch in topological order)
        for drop in sorted(opt_s - target, key=lambda v: -topo_pos[v]):
            opt_s = opt_s - {drop}
            if not inst.is_closed(opt_s):
                violations.append(f"req {t} opt_evict {drop}: OPT not closed")
            record(t, "opt_evict", drop, Fraction(0))

        for v in sorted(P, key=lambda x: topo_pos[x]):
            if v not in opt_s:
                opt_s = opt_s | {v}
                if not inst.is_closed(opt_s):
                    violations.append(f"req {t} opt_fetch {v}: OPT not closed")
                record(t, "opt_fetch", v, k * inst.cost[v])

        # 2. Online hits: reset credit to c(v) for all v in P & S
        for v in sorted(P & S, key=lambda x: topo_pos[x]):
            old_c = credit[v]
            credit[v] = inst.cost[v]
            record(t, "hit", v, -(k - h + 1) * (inst.cost[v] - old_c))

        # 3. Online fetches: insert missing nodes P \ S in topological order
        missing = sorted(P - S, key=lambda x: topo_pos[x])
        for g in missing:
            while sum(inst.size[u] for u in S) + inst.size[g] > k:
                # 3a. Evict deterministic min-ID zero-credit leaf in S \ P
                evictable_zero = sorted(
                    u
                    for u in S
                    if u not in P
                    and not (children[u] & S)
                    and credit[u] == 0
                )
                if evictable_zero:
                    vic = evictable_zero[0]
                    S.remove(vic)
                    del credit[vic]
                    n_evictions += 1
                    if not inst.is_closed(frozenset(S)):
                        violations.append(f"req {t} rpl_evict {vic}: S not closed")
                    record(t, "rpl_evict", vic, Fraction(0))
                    continue

                # 3b. Mass propagation in topological order
                acc: dict[int, Fraction] = {u: Fraction(inst.size[u]) for u in S}
                w: dict[int, Fraction] = {u: Fraction(0) for u in S}
                zp: set[int] = set()
                step_transfers: list[RentTransfer] = []

                for u in sorted(S, key=lambda x: topo_pos[x]):
                    if credit[u] > 0:
                        w[u] = acc[u]
                    elif u in P:
                        zp.add(u)
                        # Verify exact invariant: no external mass enters Z_P
                        if acc[u] != Fraction(inst.size[u]):
                            violations.append(
                                f"req {t} rent: Z_P node {u} received external mass {acc[u]} != {inst.size[u]}"
                            )
                    else:
                        res_ch = sorted(children[u] & S)
                        if not res_ch:
                            violations.append(
                                f"req {t} rent: zero-credit unpinned leaf {u} not evicted"
                            )
                            break
                        if routing == "uniform":
                            share = acc[u] / Fraction(len(res_ch))
                            for c in res_ch:
                                acc[c] += share
                                step_transfers.append(RentTransfer(u, c, share))
                        else:  # min_id
                            c_star = res_ch[0]
                            acc[c_star] += acc[u]
                            step_transfers.append(RentTransfer(u, c_star, acc[u]))

                if zp:
                    n_zp_events += 1
                n_rent_steps += 1
                n_transfers += len(step_transfers)

                # Verify Lemma 1 (exact mass conservation)
                size_s = Fraction(sum(inst.size[u] for u in S))
                size_zp = Fraction(sum(inst.size[u] for u in zp))
                total_w = sum(w.values(), Fraction(0))
                if total_w != size_s - size_zp:
                    violations.append(
                        f"req {t} rent: mass conservation failed {total_w} != {size_s - size_zp}"
                    )

                # Verify Lemma 2 (OPT mass absorption bound)
                opt_inter = opt_s & S
                size_opt_inter = Fraction(sum(inst.size[u] for u in opt_inter))
                opt_w = sum((w[u] for u in opt_inter), Fraction(0))
                if opt_w > size_opt_inter - size_zp:
                    violations.append(
                        f"req {t} rent: OPT mass bound failed {opt_w} > {size_opt_inter - size_zp}"
                    )

                # Compute exact minimum delta over positive-credit nodes
                pos_nodes = sorted(u for u in S if credit[u] > 0)
                delta = min(credit[u] / w[u] for u in pos_nodes)
                if delta <= 0:
                    violations.append(f"req {t} rent: non-positive delta={delta}")
                for u in pos_nodes:
                    credit[u] -= delta * w[u]
                    if credit[u] < 0 or credit[u] > inst.cost[u]:
                        violations.append(
                            f"req {t} rent: credit[{u}]={credit[u]} out of [0, {inst.cost[u]}]"
                        )

                record(
                    t,
                    "rent",
                    g,
                    Fraction(0),
                    transfers=tuple(step_transfers),
                    note=f"delta={delta}, |Z_P|={len(zp)}",
                )

            # 3c. Insert g
            S.add(g)
            credit[g] = inst.cost[g]
            cost_rpl += inst.cost[g]
            if not inst.is_closed(frozenset(S)):
                violations.append(f"req {t} rpl_fetch {g}: S not closed")
            if sum(inst.size[u] for u in S) > k:
                violations.append(f"req {t} rpl_fetch {g}: capacity exceeded")
            record(t, "rpl_fetch", g, -(k - h + 1) * inst.cost[g])

    return VerificationReport(
        instance=inst.name,
        k=k,
        h=h,
        routing=routing,
        cost_rpl=cost_rpl,
        cost_opt=cost_opt,
        n_events=n_events,
        n_rent_steps=n_rent_steps,
        n_transfers=n_transfers,
        n_evictions=n_evictions,
        n_zp_events=n_zp_events,
        violations=violations,
        events=events,
    )


def make_random_dag(
    rng: random.Random,
    n: int,
    edge_prob: float,
    max_size: int = 5,
    extreme_costs: bool = False,
    name: str = "rand_dag",
) -> DAGInstance:
    parents: list[frozenset[int]] = []
    for v in range(n):
        ps = {u for u in range(v) if rng.random() < edge_prob}
        parents.append(frozenset(ps))
    size = tuple(rng.randint(1, max_size) for _ in range(n))
    if extreme_costs:
        pool = [
            Fraction(1, 1000),
            Fraction(1, 10),
            Fraction(1),
            Fraction(7, 3),
            Fraction(100),
            Fraction(10000),
            Fraction(1000000),
        ]
        cost = tuple(rng.choice(pool) for _ in range(n))
    else:
        cost = tuple(Fraction(rng.randint(1, 500), rng.randint(1, 7)) for _ in range(n))
    reqs = tuple(rng.randint(0, n - 1) for _ in range(rng.randint(6, 12)))
    return DAGInstance(n, tuple(parents), size, cost, reqs, name=name)


def run_suite() -> None:
    rng = random.Random(20261210)
    families: dict[str, list[tuple[DAGInstance, int, int]]] = {
        "variable_depth_trees": [],
        "high_fanout_stars": [],
        "multi_parent_dags": [],
        "converging_diamonds": [],
        "extreme_heterogeneous": [],
        "adversarial_rpl": [],
    }

    # 1. Variable-depth trees (300 instances)
    for i in range(300):
        n = rng.randint(5, 8)
        ps = [frozenset()]
        for v in range(1, n):
            p = None if rng.random() < 0.25 else rng.randint(0, v - 1)
            ps.append(frozenset() if p is None else frozenset({p}))
        size = tuple(rng.randint(1, 4) for _ in range(n))
        cost = tuple(Fraction(rng.randint(1, 200), rng.randint(1, 5)) for _ in range(n))
        reqs = tuple(rng.randint(0, n - 1) for _ in range(rng.randint(7, 11)))
        inst = DAGInstance(n, tuple(ps), size, cost, reqs, f"tree_{i}")
        mp, tot = inst.max_request_closure_size(), sum(size)
        if mp < tot:
            h = rng.randint(mp, tot - 1)
            k = rng.randint(h, min(tot - 1, h + 5))
            families["variable_depth_trees"].append((inst, k, h))

    # 2. High-fanout stars (200 instances)
    for i in range(200):
        n = rng.randint(6, 9)
        ps = [frozenset()] + [frozenset({0}) for _ in range(n - 2)] + [frozenset()]
        size = tuple(rng.randint(1, 3) for _ in range(n))
        cost = tuple(Fraction(rng.randint(1, 1000), rng.randint(1, 4)) for _ in range(n))
        reqs = tuple(rng.randint(0, n - 1) for _ in range(rng.randint(8, 12)))
        inst = DAGInstance(n, tuple(ps), size, cost, reqs, f"star_{i}")
        mp, tot = inst.max_request_closure_size(), sum(size)
        if mp < tot:
            h = rng.randint(mp, tot - 1)
            k = rng.randint(h, min(tot - 1, h + 4))
            families["high_fanout_stars"].append((inst, k, h))

    # 3. Multi-parent DAGs (400 instances)
    for i in range(400):
        n = rng.randint(5, 8)
        inst = make_random_dag(rng, n, edge_prob=0.45, max_size=4, name=f"dag_{i}")
        mp, tot = inst.max_request_closure_size(), sum(inst.size)
        if mp < tot:
            h = rng.randint(mp, tot - 1)
            k = rng.randint(h, min(tot - 1, h + 5))
            families["multi_parent_dags"].append((inst, k, h))

    # 4. Converging-path diamonds & layered DAGs (250 instances)
    for i in range(250):
        # 0,1 roots -> 2,3 mid -> 4 sink (multiple parents) + 5,6 rival roots/branches
        ps = (
            frozenset(),
            frozenset(),
            frozenset({0, 1}),
            frozenset({0, 1}),
            frozenset({2, 3}),
            frozenset(),
            frozenset({5}),
        )
        size = tuple(rng.randint(1, 4) for _ in range(7))
        cost = tuple(Fraction(rng.randint(1, 500), rng.randint(1, 3)) for _ in range(7))
        reqs = tuple(rng.randint(0, 6) for _ in range(10))
        inst = DAGInstance(7, ps, size, cost, reqs, f"diamond_{i}")
        mp, tot = inst.max_request_closure_size(), sum(size)
        if mp < tot:
            h = rng.randint(mp, tot - 1)
            k = rng.randint(h, min(tot - 1, h + 4))
            families["converging_diamonds"].append((inst, k, h))

    # 5. Extreme heterogeneous sizes & costs (300 instances)
    for i in range(300):
        n = rng.randint(5, 8)
        inst = make_random_dag(
            rng, n, edge_prob=0.40, max_size=15, extreme_costs=True, name=f"extreme_{i}"
        )
        mp, tot = inst.max_request_closure_size(), sum(inst.size)
        if mp < tot:
            h = rng.randint(mp, tot - 1)
            k = rng.randint(h, min(tot - 1, h + 15))
            families["extreme_heterogeneous"].append((inst, k, h))

    # 6. Adversarial sequences targeting RPL:
    #    (a) LL-all counterexample
    #    (b) Z_P stress: tiny-cost pinned root under large missing child while expensive rivals exist
    #    (c) Multi-parent zero-credit merge into one expensive sink + exact credit/w ties
    #    (d) Deep cascade of zero-credit ancestors
    adv_cases: list[tuple[DAGInstance, int, int]] = [
        # (a) LL-all k=2h killer
        (
            DAGInstance(
                6,
                (frozenset(), frozenset({0}), frozenset(), frozenset({2}), frozenset(), frozenset()),
                (5, 1, 5, 1, 4, 4),
                (Fraction(1, 1000), Fraction(1000), Fraction(1, 1000), Fraction(1000), Fraction(1), Fraction(1)),
                (1, 3, 4, 5, 4, 5, 4, 5, 4, 5),
                "adv_ll_all_killer",
            ),
            16,
            8,
        ),
        # (b) Z_P stress: node 0 has tiny cost 1/100, node 1 depends on 0 (size 4, cost 100);
        #     request 0 (hits 0, resets to 1/100), then request 1 (pins 0, must evict rival 2,3,4
        #     with higher cost/size -> 0 hits credit=0 WHILE IN P -> Z_P non-empty!)
        (
            DAGInstance(
                5,
                (frozenset(), frozenset({0}), frozenset(), frozenset(), frozenset()),
                (2, 4, 2, 2, 2),
                (Fraction(1, 100), Fraction(50), Fraction(10), Fraction(10), Fraction(10)),
                (0, 2, 3, 4, 1, 2, 3, 4, 1, 0),
                "adv_zp_pinned_zero",
            ),
            8,
            6,
        ),
        # (c) Multi-parent merge + exact ties: 0,1 cheap roots -> 2,3 cheap mid -> 4 expensive sink;
        #     5,6 rival roots with identical cost/size to trigger simultaneous ties
        (
            DAGInstance(
                7,
                (
                    frozenset(),
                    frozenset(),
                    frozenset({0, 1}),
                    frozenset({0, 1}),
                    frozenset({2, 3}),
                    frozenset(),
                    frozenset(),
                ),
                (2, 3, 2, 2, 1, 3, 3),
                (Fraction(1), Fraction(1), Fraction(1), Fraction(1), Fraction(200), Fraction(3), Fraction(3)),
                (4, 5, 6, 5, 6, 4, 5, 6, 5, 6),
                "adv_diamond_merge_ties",
            ),
            13,
            10,
        ),
        # (d) Deep zero-credit chain cascade (0->1->2->3->4) + rivals 5,6
        (
            DAGInstance(
                7,
                (
                    frozenset(),
                    frozenset({0}),
                    frozenset({1}),
                    frozenset({2}),
                    frozenset({3}),
                    frozenset(),
                    frozenset(),
                ),
                (2, 2, 2, 2, 1, 3, 3),
                (Fraction(1, 10), Fraction(1, 10), Fraction(1, 10), Fraction(1, 10), Fraction(500), Fraction(1), Fraction(1)),
                (4, 5, 6, 5, 6, 5, 6, 4, 5, 6),
                "adv_deep_cascade",
            ),
            12,
            9,
        ),
    ]
    families["adversarial_rpl"].extend(adv_cases)

    print("=== EXACT-RATIONAL VERIFICATION SUITE FOR RENT-PASSING LANDLORD (RPL) ===")
    grand_runs = 0
    grand_events = 0
    grand_rents = 0
    grand_transfers = 0
    grand_zp = 0
    grand_violations = 0
    max_norm_ratio = Fraction(0)

    for routing in ("uniform", "min_id"):
        print(f"\n--- Routing mode: {routing} ---")
        for fam, cases in families.items():
            f_viol = 0
            f_rents = 0
            f_trans = 0
            f_zp = 0
            f_max = Fraction(0)
            for inst, k, h in cases:
                rep = verify_rpl_exact(inst, k, h, routing=routing, keep_events=False)
                grand_runs += 1
                grand_events += rep.n_events
                grand_rents += rep.n_rent_steps
                grand_transfers += rep.n_transfers
                grand_zp += rep.n_zp_events
                f_rents += rep.n_rent_steps
                f_trans += rep.n_transfers
                f_zp += rep.n_zp_events
                if not rep.ok:
                    f_viol += 1
                    grand_violations += 1
                    print(f"  VIOLATION in {inst.name}: {rep.violations[:3]}")
                if rep.cost_opt > 0:
                    norm = (rep.cost_rpl / rep.cost_opt) / (Fraction(k, k - h + 1))
                    if norm > f_max:
                        f_max = norm
                    if norm > max_norm_ratio:
                        max_norm_ratio = norm
            print(
                f"  {fam:<23} runs={len(cases):4d}  rents={f_rents:5d}  "
                f"transfers={f_trans:6d}  Z_P_events={f_zp:4d}  "
                f"max(ratio/bound)={float(f_max):.6f}  violations={f_viol}"
            )

    print(
        f"\nTOTAL: {grand_runs} exact-rational runs, {grand_events:,} events, "
        f"{grand_rents:,} rent steps, {grand_transfers:,} mass transfers, "
        f"{grand_zp:,} Z_P events, max(ratio/Young)={float(max_norm_ratio):.6f}, "
        f"VIOLATIONS={grand_violations}"
    )

    # Detailed step-by-step trace on converging-path diamond DAG
    print("\n=== DETAILED EXACT-RATIONAL TRACE: adv_diamond_merge_ties (uniform) ===")
    d_inst, d_k, d_h = adv_cases[2]
    d_rep = verify_rpl_exact(d_inst, d_k, d_h, routing="uniform", keep_events=True)
    print(
        f"RPL={d_rep.cost_rpl}, OPT={d_rep.cost_opt}, "
        f"ratio={float(d_rep.cost_rpl/d_rep.cost_opt):.4f} <= {d_k}/{d_k-d_h+1}={float(Fraction(d_k, d_k-d_h+1)):.4f}"
    )
    shown = 0
    for ev in d_rep.events:
        if ev.kind == "rent" and ev.transfers and shown < 4:
            tr_str = ", ".join(f"{tr.src}->{tr.dst}:{tr.mass}" for tr in ev.transfers)
            print(
                f"  req={ev.req_idx} rent(for g={ev.node}) {ev.note} | "
                f"Phi: {ev.phi_before} -> {ev.phi_after} (dPhi={ev.dphi} <= 0) | "
                f"transfers=[{tr_str}]"
            )
            shown += 1


if __name__ == "__main__":
    run_suite()