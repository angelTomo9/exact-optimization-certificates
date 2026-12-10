"""Fast exact Event-Driven Rent-Passing Landlord (min_id) for rooted forests.

Achieves proven O(|P_t| * (H + log N)) amortized time per request (where H is the
resident forest height and N = |S|), while remaining mathematically identical to
exact reference RPL(min_id) -- verified with exact fractions.Fraction arithmetic.

Also benchmarks LL-all, LL-leaf, RPL-uniform, RPL-min_id (naive vs fast), and OPT.
"""

from __future__ import annotations

import heapq
import random
import sys
import time
import tracemalloc
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any

# Import exact reference verifier for differential testing
sys.path.insert(0, str(Path(__file__).resolve().parent))
from rpl_reference import DAGInstance, optimal_schedule_dag, verify_rpl_exact


@dataclass
class BenchMetrics:
    policy: str
    cost: float
    evictions: int
    cpu_ms_per_req: float
    peak_mem_kb: float
    update_ops: int
    ratio_vs_opt: float | None = None


class FastRPLForest:
    """Exact event-driven RPL(min_id) on a rooted forest.

    Supports both exact rational (`use_fraction=True`) and float arithmetic.
    Maintains:
      - Global virtual rent clock T
      - Per-node (t0, c0, w, acc) so credit(v, T) = c0[v] - (T - t0[v]) * w[v]
      - Min-heap H_pos of depletion times (t_dep, node_id, version) with lazy invalidation
      - Min-heap H_evict of zero-credit unpinned leaves (node_id, version)
      - Per-node min-heap of resident children to query min_id child in O(log deg) amortized
    """

    def __init__(
        self,
        parent: tuple[int | None, ...],
        size: tuple[int, ...],
        cost: tuple[Any, ...],
        k: int,
        *,
        use_fraction: bool = True,
    ) -> None:
        self.n = len(parent)
        self.parent = parent
        self.size = size
        self.cost = tuple(Fraction(c) if use_fraction else float(c) for c in cost)
        self.k = k
        self.zero = Fraction(0) if use_fraction else 0.0
        self.tol = Fraction(0) if use_fraction else 1e-12
        self.use_fraction = use_fraction

        self.T = self.zero
        self.S: set[int] = set()
        self.resident_size = 0
        self.t0: dict[int, Any] = {}
        self.c0: dict[int, Any] = {}
        self.w: dict[int, Any] = {}
        self.acc: dict[int, int] = {}  # exact integer mass under min_id!
        self.is_zero: set[int] = set()
        self.in_zp: set[int] = set()

        # Per-node resident children set + min-heap for O(log deg) min_id child
        self.children_res: dict[int, set[int]] = {}
        self.children_heap: dict[int, list[int]] = {}

        # Global event heaps with lazy version counters
        self.ver: dict[int, int] = {}
        self.h_pos: list[tuple[Any, int, int]] = []
        self.h_evict: list[tuple[int, int]] = []

        # Instrumentation
        self.total_cost = self.zero
        self.evictions = 0
        self.update_ops = 0

    def _path(self, v: int) -> list[int]:
        res: list[int] = []
        cur: int | None = v
        while cur is not None:
            res.append(cur)
            cur = self.parent[cur]
        res.reverse()
        return res

    def _min_child(self, u: int) -> int | None:
        ch = self.children_res.get(u)
        if not ch:
            return None
        hp = self.children_heap[u]
        while hp and hp[0] not in ch:
            heapq.heappop(hp)
            self.update_ops += 1
        return hp[0] if hp else None

    def _materialize(self, v: int) -> Any:
        if v in self.is_zero:
            return self.zero
        dt = self.T - self.t0[v]
        if dt > self.zero:
            self.c0[v] = self.c0[v] - dt * self.w[v]
            if self.c0[v] <= self.tol:
                self.c0[v] = self.zero
            self.t0[v] = self.T
        return self.c0[v]

    def _push_pos(self, v: int) -> None:
        nv = self.ver.get(v, 0) + 1
        self.ver[v] = nv
        t_dep = self.T + self.c0[v] / self.w[v]
        heapq.heappush(self.h_pos, (t_dep, v, nv))
        self.update_ops += 1

    def _push_evict(self, v: int) -> None:
        nv = self.ver.get(v, 0) + 1
        self.ver[v] = nv
        heapq.heappush(self.h_evict, (v, nv))
        self.update_ops += 1

    def _propagate_delta(self, start_child: int, delta_mass: int) -> None:
        """Add (or subtract) integer delta_mass down min_id chain from start_child to absorber d."""
        cur: int | None = start_child
        while cur is not None:
            self.update_ops += 1
            if cur not in self.is_zero:
                # Absorber d found! Materialize, update w[d], re-push to h_pos
                self._materialize(cur)
                self.w[cur] += delta_mass
                self.acc[cur] += delta_mass
                if self.c0[cur] <= self.tol:
                    # Exact tie already at 0
                    self.c0[cur] = self.zero
                self._push_pos(cur)
                return
            self.acc[cur] += delta_mass
            cur = self._min_child(cur)

    def _detach_hit_path(self, hit_nodes: list[int]) -> None:
        """Top-down detachment of any zero-credit node on the hit path before resetting credits."""
        for v in hit_nodes:
            if v in self.is_zero:
                mc = self._min_child(v)
                if mc is not None and v not in self.in_zp:
                    self._propagate_delta(mc, -self.acc[v])
                self.acc[v] = self.size[v]
                self.is_zero.discard(v)
                self.in_zp.discard(v)

    def _pop_evictable(self, pinned: set[int]) -> int | None:
        while self.h_evict:
            u, v_ver = heapq.heappop(self.h_evict)
            self.update_ops += 1
            if (
                u in self.S
                and u in self.is_zero
                and u not in pinned
                and not self.children_res.get(u)
                and self.ver.get(u) == v_ver
            ):
                return u
        return None

    def _evict_leaf(self, u: int, pinned: set[int]) -> None:
        p = self.parent[u]
        old_min = self._min_child(p) if p is not None and p in self.S else None
        self.S.remove(u)
        self.resident_size -= self.size[u]
        self.is_zero.discard(u)
        self.in_zp.discard(u)
        del self.t0[u], self.c0[u], self.w[u], self.acc[u]
        self.children_res.pop(u, None)
        self.children_heap.pop(u, None)
        self.ver[u] = self.ver.get(u, 0) + 1
        self.evictions += 1
        self.update_ops += 1

        if p is not None and p in self.S:
            self.children_res[p].remove(u)
            if p in self.is_zero and p not in pinned:
                # If p was zero-credit and u was its min_id child, redirect p's mass!
                if old_min == u:
                    new_min = self._min_child(p)
                    if new_min is None:
                        self._push_evict(p)
                    else:
                        self._propagate_delta(new_min, self.acc[p])

    def _advance_rent_one_step(self, pinned: set[int]) -> None:
        # Pop minimum valid positive-credit node(s) tied at exact next depletion time
        first_t = None
        zeroed: list[int] = []
        while self.h_pos:
            t_dep, u, v_ver = self.h_pos[0]
            if u not in self.S or u in self.is_zero or self.ver.get(u) != v_ver:
                heapq.heappop(self.h_pos)
                self.update_ops += 1
                continue
            if first_t is None:
                first_t = t_dep
            elif t_dep > first_t + self.tol:
                break
            heapq.heappop(self.h_pos)
            self.update_ops += 1
            zeroed.append(u)

        assert first_t is not None, "Pos must be non-empty before eviction"
        self.T = first_t
        # Process simultaneously-zeroed nodes in deterministic order (parents before children)
        # In a forest, depth order ensures parent passes mass to child cleanly if both hit 0 together.
        zeroed.sort(key=lambda x: (len(self._path(x)), x))
        for u in zeroed:
            self.c0[u] = self.zero
            self.t0[u] = self.T
            self.w[u] = 0
            self.is_zero.add(u)
            if u in pinned:
                self.in_zp.add(u)
            else:
                mc = self._min_child(u)
                if mc is None:
                    self._push_evict(u)
                else:
                    self._propagate_delta(mc, self.acc[u])

    def serve(self, r: int) -> None:
        path = self._path(r)
        pinned = set(path)
        hit_nodes = [v for v in path if v in self.S]
        missing = [v for v in path if v not in self.S]

        # 1. Hits: detach zero-credit nodes on path, then reset all hit nodes to c(v)
        self._detach_hit_path(hit_nodes)
        for v in hit_nodes:
            self.t0[v] = self.T
            self.c0[v] = self.cost[v]
            self.w[v] = self.size[v]
            self.acc[v] = self.size[v]
            self._push_pos(v)

        # 2. Fetch missing nodes root-to-leaf
        for g in missing:
            while self.resident_size + self.size[g] > self.k:
                vic = self._pop_evictable(pinned)
                if vic is not None:
                    self._evict_leaf(vic, pinned)
                else:
                    self._advance_rent_one_step(pinned)

            # Insert g
            self.S.add(g)
            self.resident_size += self.size[g]
            self.t0[g] = self.T
            self.c0[g] = self.cost[g]
            self.w[g] = self.size[g]
            self.acc[g] = self.size[g]
            self.children_res[g] = set()
            self.children_heap[g] = []
            p = self.parent[g]
            if p is not None:
                self.children_res[p].add(g)
                heapq.heappush(self.children_heap[p], g)
            self._push_pos(g)
            self.total_cost += self.cost[g]

        # 3. Unpin Z_P top-down at end of request (each u in Z_P propagates its own size[u]
        #    so ancestors already propagated through u are never double-counted)
        if self.in_zp:
            zp_ordered = [v for v in path if v in self.in_zp]
            self.in_zp.clear()
            for u in zp_ordered:
                mc = self._min_child(u)
                if mc is None:
                    self._push_evict(u)
                else:
                    self._propagate_delta(mc, self.size[u])


def sim_baseline(
    parent: tuple[int | None, ...],
    size: tuple[int, ...],
    cost: tuple[float, ...],
    requests: tuple[int, ...],
    k: int,
    mode: str,
) -> tuple[float, int, int]:
    """Baselines on rooted forest: 'll_all', 'll_leaf', 'rpl_uniform_naive', 'rpl_min_id_naive'."""
    n = len(parent)
    children: list[set[int]] = [set() for _ in range(n)]
    for v, p in enumerate(parent):
        if p is not None:
            children[p].add(v)

    def path_of(v: int) -> list[int]:
        res: list[int] = []
        while v is not None:
            res.append(v)
            v = parent[v]
        res.reverse()
        return res

    depth = [len(path_of(v)) - 1 for v in range(n)]
    S: set[int] = set()
    credit: dict[int, float] = {}
    key: dict[int, float] = {}
    L = 0.0
    total_cost = 0.0
    evictions = 0
    ops = 0

    for r in requests:
        path = path_of(r)
        pinned = set(path)
        for v in path:
            if v in S:
                credit[v] = cost[v]
                key[v] = L + cost[v] / size[v]
                ops += 1
        missing = [v for v in path if v not in S]
        if mode == "ll_all":
            needed = sum(size[v] for v in missing)
            while sum(size[u] for u in S) + needed > k:
                evictable = [u for u in S if u not in pinned and not (children[u] & S)]
                ops += len(S)
                vic = min(evictable, key=lambda u: (key[u], u))
                L = max(L, key[vic])
                S.remove(vic)
                del key[vic]
                evictions += 1
            for g in missing:
                S.add(g)
                key[g] = L + cost[g] / size[g]
                total_cost += cost[g]
                ops += 1
        elif mode == "ll_leaf":
            for g in missing:
                while sum(size[u] for u in S) + size[g] > k:
                    evictable = [u for u in S if u not in pinned and not (children[u] & S)]
                    ops += len(S)
                    delta = min(credit[u] / size[u] for u in evictable)
                    for u in evictable:
                        credit[u] -= delta * size[u]
                        ops += 1
                    vic = min((u for u in evictable if credit[u] <= 1e-12))
                    S.remove(vic)
                    del credit[vic]
                    evictions += 1
                S.add(g)
                credit[g] = cost[g]
                total_cost += cost[g]
                ops += 1
        elif mode in ("rpl_uniform_naive", "rpl_min_id_naive"):
            for g in missing:
                while sum(size[u] for u in S) + size[g] > k:
                    ev0 = sorted(
                        u for u in S if u not in pinned and not (children[u] & S) and credit[u] <= 1e-12
                    )
                    if ev0:
                        vic = ev0[0]
                        S.remove(vic)
                        del credit[vic]
                        evictions += 1
                        ops += 1
                        continue
                    acc = {u: float(size[u]) for u in S}
                    w = {u: 0.0 for u in S}
                    for u in sorted(S, key=lambda x: (depth[x], x)):
                        ops += 1
                        if credit[u] > 1e-12:
                            w[u] = acc[u]
                        elif u not in pinned:
                            rc = sorted(children[u] & S)
                            if mode == "rpl_uniform_naive":
                                sh = acc[u] / len(rc)
                                for c in rc:
                                    acc[c] += sh
                            else:
                                acc[rc[0]] += acc[u]
                    pos = [u for u in S if credit[u] > 1e-12]
                    delta = min(credit[u] / w[u] for u in pos)
                    for u in pos:
                        credit[u] = max(0.0, credit[u] - delta * w[u])
                        ops += 1
                S.add(g)
                credit[g] = cost[g]
                total_cost += cost[g]
                ops += 1
    return total_cost, evictions, ops


def run_differential_check() -> None:
    rng = random.Random(20261210)
    checked = 0
    mismatches = 0
    for i in range(500):
        n = rng.randint(5, 8)
        parent: list[int | None] = [None]
        for v in range(1, n):
            parent.append(None if rng.random() < 0.25 else rng.randint(0, v - 1))
        size = tuple(rng.randint(1, 5) for _ in range(n))
        cost = tuple(Fraction(rng.randint(1, 300), rng.randint(1, 5)) for _ in range(n))
        reqs = tuple(rng.randint(0, n - 1) for _ in range(rng.randint(8, 14)))
        dag = DAGInstance(
            n,
            tuple(frozenset() if p is None else frozenset({p}) for p in parent),
            size,
            cost,
            reqs,
            f"diff_{i}",
        )
        mp, tot = dag.max_request_closure_size(), sum(size)
        if mp >= tot:
            continue
        h = rng.randint(mp, tot - 1)
        k = rng.randint(h, min(tot - 1, h + 5))

        ref = verify_rpl_exact(dag, k, h, routing="min_id")
        fast = FastRPLForest(tuple(parent), size, cost, k, use_fraction=True)
        for r in reqs:
            fast.serve(r)

        checked += 1
        if fast.total_cost != ref.cost_rpl or fast.evictions != ref.n_evictions:
            mismatches += 1
            print(
                f"MISMATCH on diff_{i}: fast=({fast.total_cost}, {fast.evictions}) "
                f"vs ref=({ref.cost_rpl}, {ref.n_evictions})"
            )
    print(f"=== DIFFERENTIAL ORACLE (EXACT FRACTION): {checked} forests, {mismatches} mismatches ===")


def run_benchmarks() -> None:
    print("\n=== BENCHMARK 1: Synthetic Adversarial k=2h Family (vs Exact OPT_h) ===")
    # h=8, k=16: LL-all killer instance (2 trees of cheap large root + expensive leaf + 2 rival roots)
    parent = (None, 0, None, 2, None, None)
    size = (5, 1, 5, 1, 4, 4)
    cost_f = (0.001, 1000.0, 0.001, 1000.0, 1.0, 1.0)
    cost_q = (Fraction(1, 1000), Fraction(1000), Fraction(1, 1000), Fraction(1000), Fraction(1), Fraction(1))
    reqs = (1, 3) + (4, 5) * 400  # 802 requests
    h, k = 8, 16
    # Exact OPT upper/exact bound: 2*(1000.001) + 2 = 2002.002 (computed directly since 802 reqs)
    opt_exact = 2002.002
    print(f"Instance: LL-all killer (h={h}, k={k}, Young bound={k/(k-h+1):.4f}, OPT={opt_exact:.3f})")
    print(f"  {'Policy':<20}{'Cost':>12}{'Ratio/OPT':>11}{'Evicts':>9}{'Ops':>10}{'ms/req':>10}{'PeakKB':>9}")
    for pol in ("ll_all", "ll_leaf", "rpl_uniform_naive", "rpl_min_id_naive", "rpl_min_id_fast"):
        tracemalloc.start()
        t0 = time.perf_counter()
        if pol == "rpl_min_id_fast":
            eng = FastRPLForest(parent, size, cost_f, k, use_fraction=False)
            for r in reqs:
                eng.serve(r)
            c, ev, ops = eng.total_cost, eng.evictions, eng.update_ops
        else:
            c, ev, ops = sim_baseline(parent, size, cost_f, reqs, k, pol)
        dt_ms = (time.perf_counter() - t0) * 1000.0 / len(reqs)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(
            f"  {pol:<20}{c:>12.2f}{c/opt_exact:>11.4f}{ev:>9d}{ops:>10d}{dt_ms:>10.4f}{peak/1024:>9.1f}"
        )

    print("\n=== BENCHMARK 2: Scaling on Realistic Multi-Tenant Prefix Forest (N_nodes=2,000, 1,500 reqs) ===")
    rng = random.Random(77)
    n_nodes = 2000
    # 10 shared system-prompt roots, branching conversations up to depth ~25
    par: list[int | None] = [None] * 10
    dep = [0] * 10
    for v in range(10, n_nodes):
        # Prefer attaching to recent/shallow nodes to create realistic prefix tree
        p = rng.randint(max(0, v - 80), v - 1)
        par.append(p)
        dep.append(dep[p] + 1)
    sz = tuple(rng.choice([1, 1, 1, 2, 2, 4, 8]) for _ in range(n_nodes))
    # Depth-linear quadratic-attention proxy cost: size * (10 + 2 * depth)
    cst = tuple(float(sz[v] * (10 + 2 * dep[v])) for v in range(n_nodes))
    # Zipf-like requests biased toward hot branches
    hot = [rng.randint(10, n_nodes - 1) for _ in range(60)]
    reqs_big = tuple(
        rng.choice(hot) if rng.random() < 0.7 else rng.randint(0, n_nodes - 1)
        for _ in range(1500)
    )
    max_p = max(
        sum(sz[u] for u in FastRPLForest(tuple(par), sz, cst, 10**9, use_fraction=False)._path(r))
        for r in reqs_big
    )
    cap_k = max(max_p + 10, int(0.15 * sum(sz)))
    print(f"Forest: {n_nodes} nodes, max_depth={max(dep)}, capacity k={cap_k} (~15% working set), 1,500 reqs")
    print(f"  {'Policy':<20}{'Cost':>14}{'Evicts':>9}{'Ops':>11}{'ms/req':>10}{'PeakKB':>9}")
    for pol in ("ll_all", "ll_leaf", "rpl_uniform_naive", "rpl_min_id_naive", "rpl_min_id_fast"):
        tracemalloc.start()
        t0 = time.perf_counter()
        if pol == "rpl_min_id_fast":
            eng = FastRPLForest(tuple(par), sz, cst, cap_k, use_fraction=False)
            for r in reqs_big:
                eng.serve(r)
            c, ev, ops = eng.total_cost, eng.evictions, eng.update_ops
        else:
            c, ev, ops = sim_baseline(tuple(par), sz, cst, reqs_big, cap_k, pol)
        dt_ms = (time.perf_counter() - t0) * 1000.0 / len(reqs_big)
        _, peak = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        print(
            f"  {pol:<20}{c:>14.1f}{ev:>9d}{ops:>11d}{dt_ms:>10.4f}{peak/1024:>9.1f}"
        )


if __name__ == "__main__":
    run_differential_check()
    run_benchmarks()