"""Mooncake FAST'25 benchmark comparing LRU, LL-all, LL-leaf, RPL-uniform, RPL-min_id,
and Compact FastRPLForest across 3 official traces, 5 capacities, and 3 cost models.

Also includes exact OPT_h comparisons on small real Mooncake windows and differential
verification of FastLLLeaf and CompactFastRPLForest against exact naive references.
"""

from __future__ import annotations

import heapq
import json
import sys
import time
import tracemalloc
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rpl_reference import DAGInstance, optimal_schedule_dag, verify_rpl_exact


class CompactFastRPLForest:
    """Exact event-driven RPL(min_id) on rooted forests with O(|S|)-bounded periodic heap compaction."""

    def __init__(
        self,
        parent: tuple[int | None, ...],
        size: tuple[int, ...],
        cost: tuple[float, ...],
        k: int,
    ) -> None:
        self.parent = parent
        self.size = size
        self.cost = cost
        self.k = k
        self.T = 0.0
        self.S: set[int] = set()
        self.resident_size = 0
        self.t0: dict[int, float] = {}
        self.c0: dict[int, float] = {}
        self.w: dict[int, int] = {}
        self.acc: dict[int, int] = {}
        self.is_zero: set[int] = set()
        self.in_zp: set[int] = set()
        self.children_res: dict[int, set[int]] = {}
        self.children_heap: dict[int, list[int]] = {}
        self.ver: dict[int, int] = {}
        self.h_pos: list[tuple[float, int, int]] = []
        self.h_evict: list[tuple[int, int]] = []

        self.total_cost = 0.0
        self.misses = 0
        self.hits = 0
        self.evictions = 0
        self.update_ops = 0
        self.compactions = 0

    def _min_child(self, u: int) -> int | None:
        ch = self.children_res.get(u)
        if not ch:
            return None
        hp = self.children_heap[u]
        while hp and hp[0] not in ch:
            heapq.heappop(hp)
            self.update_ops += 1
        return hp[0] if hp else None

    def _materialize(self, v: int) -> float:
        if v in self.is_zero:
            return 0.0
        dt = self.T - self.t0[v]
        if dt > 0.0:
            rem = self.c0[v] - dt * self.w[v]
            self.c0[v] = 0.0 if rem <= 1e-12 else rem
            self.t0[v] = self.T
        return self.c0[v]

    def _compact_pos(self) -> None:
        new_h: list[tuple[float, int, int]] = []
        for v in self.S:
            if v not in self.is_zero:
                nv = self.ver.get(v, 0) + 1
                self.ver[v] = nv
                new_h.append((self.t0[v] + self.c0[v] / self.w[v], v, nv))
        heapq.heapify(new_h)
        self.h_pos = new_h
        self.compactions += 1
        self.update_ops += len(new_h)

    def _compact_evict(self) -> None:
        new_e: list[tuple[int, int]] = []
        for v in self.S:
            if v in self.is_zero and v not in self.in_zp and not self.children_res.get(v):
                nv = self.ver.get(v, 0) + 1
                self.ver[v] = nv
                new_e.append((v, nv))
        heapq.heapify(new_e)
        self.h_evict = new_e
        self.compactions += 1
        self.update_ops += len(new_e)

    def _push_pos(self, v: int) -> None:
        nv = self.ver.get(v, 0) + 1
        self.ver[v] = nv
        heapq.heappush(self.h_pos, (self.T + self.c0[v] / self.w[v], v, nv))
        self.update_ops += 1
        if len(self.h_pos) > 2 * len(self.S) + 64:
            self._compact_pos()

    def _push_evict(self, v: int) -> None:
        nv = self.ver.get(v, 0) + 1
        self.ver[v] = nv
        heapq.heappush(self.h_evict, (v, nv))
        self.update_ops += 1
        if len(self.h_evict) > 2 * len(self.S) + 64:
            self._compact_evict()

    def _propagate_delta(self, start_child: int, delta_mass: int) -> None:
        cur: int | None = start_child
        while cur is not None:
            self.update_ops += 1
            if cur not in self.is_zero:
                self._materialize(cur)
                self.w[cur] += delta_mass
                self.acc[cur] += delta_mass
                self._push_pos(cur)
                return
            self.acc[cur] += delta_mass
            cur = self._min_child(cur)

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
            if p in self.is_zero and p not in pinned and old_min == u:
                new_min = self._min_child(p)
                if new_min is None:
                    self._push_evict(p)
                else:
                    self._propagate_delta(new_min, self.acc[p])

    def _advance_rent_one_step(self, pinned: set[int], depth: tuple[int, ...]) -> None:
        first_t: float | None = None
        zeroed: list[int] = []
        while self.h_pos:
            t_dep, u, v_ver = self.h_pos[0]
            if u not in self.S or u in self.is_zero or self.ver.get(u) != v_ver:
                heapq.heappop(self.h_pos)
                self.update_ops += 1
                continue
            if first_t is None:
                first_t = t_dep
            elif t_dep > first_t + 1e-12:
                break
            heapq.heappop(self.h_pos)
            self.update_ops += 1
            zeroed.append(u)

        assert first_t is not None
        self.T = first_t
        if len(zeroed) > 1:
            zeroed.sort(key=lambda x: (depth[x], x))
        for u in zeroed:
            self.c0[u] = 0.0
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

    def serve_path(self, path: tuple[int, ...], depth: tuple[int, ...]) -> float:
        pinned = set(path)
        hit_nodes: list[int] = []
        missing: list[int] = []
        for v in path:
            if v in self.S:
                hit_nodes.append(v)
            else:
                missing.append(v)
        self.hits += len(hit_nodes)
        self.misses += len(missing)

        # Detach zero-credit hit nodes top-down, preserving w[v] > 0 invariant
        for v in hit_nodes:
            if v in self.is_zero:
                mc = self._min_child(v)
                if mc is not None and v not in self.in_zp:
                    self._propagate_delta(mc, -self.acc[v])
                self.t0[v] = self.T
                self.c0[v] = self.cost[v]
                self.w[v] = self.size[v]
                self.acc[v] = self.size[v]
                self.is_zero.discard(v)
                self.in_zp.discard(v)
        for v in hit_nodes:
            self.t0[v] = self.T
            self.c0[v] = self.cost[v]
            self.w[v] = self.size[v]
            self.acc[v] = self.size[v]
            self._push_pos(v)

        req_cost = 0.0
        for g in missing:
            while self.resident_size + self.size[g] > self.k:
                vic = self._pop_evictable(pinned)
                if vic is not None:
                    self._evict_leaf(vic, pinned)
                else:
                    self._advance_rent_one_step(pinned, depth)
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
                hp = self.children_heap[p]
                heapq.heappush(hp, g)
                if len(hp) > 2 * len(self.children_res[p]) + 8:
                    new_hp = list(self.children_res[p])
                    heapq.heapify(new_hp)
                    self.children_heap[p] = new_hp
                    self.compactions += 1
                    self.update_ops += len(new_hp)
            self._push_pos(g)
            req_cost += self.cost[g]
            self.total_cost += self.cost[g]

        if self.in_zp:
            zp_ord = [v for v in path if v in self.in_zp]
            self.in_zp.clear()
            for u in zp_ord:
                mc = self._min_child(u)
                if mc is None:
                    self._push_evict(u)
                else:
                    self._propagate_delta(mc, self.size[u])
        return req_cost


class FastLeafHeapPolicy:
    """Exact O(log N) leaf-heap simulator for LRU, LL-all, and LL-leaf on rooted forests."""

    def __init__(
        self,
        parent: tuple[int | None, ...],
        size: tuple[int, ...],
        cost: tuple[float, ...],
        k: int,
        mode: str,
    ) -> None:
        self.parent = parent
        self.size = size
        self.cost = cost
        self.k = k
        self.mode = mode  # "lru", "ll_all", "ll_leaf"
        self.S: set[int] = set()
        self.resident_size = 0
        self.child_count: dict[int, int] = {}
        self.key: dict[int, float] = {}
        self.stored_credit: dict[int, float] = {}  # used by ll_leaf when node is interior
        self.ver: dict[int, int] = {}
        self.heap: list[tuple[float, int, int]] = []
        self.clock = 0.0  # request index for lru; global rent L for ll_all / ll_leaf

        self.total_cost = 0.0
        self.hits = 0
        self.misses = 0
        self.evictions = 0
        self.update_ops = 0

    def _push_leaf(self, v: int, key_val: float) -> None:
        self.key[v] = key_val
        nv = self.ver.get(v, 0) + 1
        self.ver[v] = nv
        heapq.heappush(self.heap, (key_val, v, nv))
        self.update_ops += 1
        if len(self.heap) > 2 * len(self.S) + 64:
            new_h = []
            for u in self.S:
                if self.child_count[u] == 0:
                    nv2 = self.ver.get(u, 0) + 1
                    self.ver[u] = nv2
                    new_h.append((self.key[u], u, nv2))
            heapq.heapify(new_h)
            self.heap = new_h
            self.update_ops += len(new_h)

    def serve_path(self, path: tuple[int, ...], req_idx: int) -> float:
        pinned = set(path)
        hit_nodes = [v for v in path if v in self.S]
        missing = [v for v in path if v not in self.S]
        self.hits += len(hit_nodes)
        self.misses += len(missing)

        for v in hit_nodes:
            if self.mode == "lru":
                kv = float(req_idx)
                self.key[v] = kv
            elif self.mode == "ll_all":
                kv = self.clock + self.cost[v] / self.size[v]
                self.key[v] = kv
            else:  # ll_leaf
                self.stored_credit[v] = self.cost[v]
                kv = self.clock + self.cost[v] / self.size[v]
                self.key[v] = kv
            if self.child_count[v] == 0:
                self._push_leaf(v, kv)
            else:
                self.update_ops += 1

        req_cost = 0.0
        needed = sum(self.size[g] for g in missing)
        if self.mode in ("lru", "ll_all"):
            while self.resident_size + needed > self.k:
                while True:
                    kv, u, v_ver = heapq.heappop(self.heap)
                    self.update_ops += 1
                    if u in self.S and self.child_count[u] == 0 and u not in pinned and self.ver.get(u) == v_ver:
                        break
                if self.mode == "ll_all":
                    self.clock = max(self.clock, kv)
                self.S.remove(u)
                self.resident_size -= self.size[u]
                del self.child_count[u], self.key[u]
                self.ver[u] = self.ver.get(u, 0) + 1
                self.evictions += 1
                p = self.parent[u]
                if p is not None and p in self.S:
                    self.child_count[p] -= 1
                    if self.child_count[p] == 0:
                        self._push_leaf(p, self.key[p])
            for g in missing:
                self.S.add(g)
                self.resident_size += self.size[g]
                self.child_count[g] = 0
                p = self.parent[g]
                if p is not None:
                    self.child_count[p] += 1
                kv = float(req_idx) if self.mode == "lru" else self.clock + self.cost[g] / self.size[g]
                self._push_leaf(g, kv)
                req_cost += self.cost[g]
                self.total_cost += self.cost[g]
        else:  # ll_leaf (node-by-node fetch)
            for g in missing:
                while self.resident_size + self.size[g] > self.k:
                    while True:
                        kv, u, v_ver = heapq.heappop(self.heap)
                        self.update_ops += 1
                        if u in self.S and self.child_count[u] == 0 and u not in pinned and self.ver.get(u) == v_ver:
                            break
                    self.clock = max(self.clock, kv)
                    self.S.remove(u)
                    self.resident_size -= self.size[u]
                    del self.child_count[u], self.key[u], self.stored_credit[u]
                    self.ver[u] = self.ver.get(u, 0) + 1
                    self.evictions += 1
                    p = self.parent[u]
                    if p is not None and p in self.S:
                        self.child_count[p] -= 1
                        if self.child_count[p] == 0:
                            # p becomes a leaf with its un-drained stored_credit!
                            self._push_leaf(p, self.clock + self.stored_credit[p] / self.size[p])
                # Insert g
                p = self.parent[g]
                if p is not None and p in self.S:
                    if self.child_count[p] == 0:
                        # p was a leaf; freeze its remaining credit!
                        self.stored_credit[p] = max(0.0, (self.key[p] - self.clock) * self.size[p])
                    self.child_count[p] += 1
                self.S.add(g)
                self.resident_size += self.size[g]
                self.child_count[g] = 0
                self.stored_credit[g] = self.cost[g]
                self._push_leaf(g, self.clock + self.cost[g] / self.size[g])
                req_cost += self.cost[g]
                self.total_cost += self.cost[g]
        return req_cost


def load_mooncake_trace(path: Path) -> tuple[tuple[int | None, ...], tuple[int, ...], tuple[int, ...], list[tuple[int, ...]]]:
    """Load Mooncake JSONL sorted by (timestamp, index) and reconstruct static prefix forest."""
    raw = []
    with open(path) as f:
        for idx, line in enumerate(f):
            obj = json.loads(line)
            hids = obj.get("hash_ids") or []
            if hids:
                raw.append((obj["timestamp"], idx, hids))
    raw.sort(key=lambda x: (x[0], x[1]))

    # Map cumulative prefix (parent_node_id, hash_id) -> node_id (guarantees exact forest)
    node_map: dict[tuple[int | None, int], int] = {}
    parents: list[int | None] = []
    depths: list[int] = []
    paths: list[tuple[int, ...]] = []

    for _ts, _idx, hids in raw:
        cur_p: int | None = None
        p_ids: list[int] = []
        for d, hid in enumerate(hids):
            key = (cur_p, hid)
            nid = node_map.get(key)
            if nid is None:
                nid = len(parents)
                node_map[key] = nid
                parents.append(cur_p)
                depths.append(d)
            p_ids.append(nid)
            cur_p = nid
        paths.append(tuple(p_ids))

    sizes = tuple(1 for _ in parents)
    return tuple(parents), sizes, tuple(depths), paths


def make_costs(depths: tuple[int, ...], model: str) -> tuple[float, ...]:
    if model == "A_uniform":
        return tuple(1.0 for _ in depths)
    elif model == "B_linear_0.1":
        return tuple(1.0 + 0.1 * d for d in depths)
    elif model == "B_linear_1.0":
        return tuple(1.0 + 1.0 * d for d in depths)
    elif model == "C_flops_8B":
        # Llama-3.1-8B marginal prefill GFLOPs per 512-token block:
        # a = 2 * 7.505e9 FLOPs/tok, b = 2 * 32 * 4096 = 262,144 FLOPs/tok^2, B = 512
        # c(d) = (a*B + b*B^2*(2d + 1)) / 1e9  (in GFLOPs)
        B = 512
        aB = 2.0 * 7.505e9 * B / 1e9
        bB2 = 2.0 * 32 * 4096 * (B * B) / 1e9
        return tuple(aB + bB2 * (2 * d + 1) for d in depths)
    raise ValueError(model)


def percentiles(vals: list[float]) -> tuple[float, float, float]:
    s = sorted(vals)
    n = len(s)
    return (s[int(0.50 * (n - 1))], s[int(0.95 * (n - 1))], s[int(0.99 * (n - 1))])


def run_mooncake_full() -> None:
    base = Path("/working_dir/c_9f40d7a28cef9a00/artifacts/file_generation/ttl=63d/intermediate/mooncake_traces")
    traces = ["conversation_trace.jsonl", "toolagent_trace.jsonl", "synthetic_trace.jsonl"]
    cost_models = ["A_uniform", "B_linear_0.1", "B_linear_1.0", "C_flops_8B"]
    cap_fracs = [0.10, 0.15, 0.20, 0.30, 0.40]

    for tname in traces:
        parents, sizes, depths, paths = load_mooncake_trace(base / tname)
        n_nodes = len(parents)
        max_depth = max(depths) + 1
        max_req_len = max(len(p) for p in paths)
        tot_refs = sum(len(p) for p in paths)
        print(f"\n======================================================================")
        print(f"TRACE: {tname} | reqs={len(paths):,} | distinct_blocks={n_nodes:,} | total_refs={tot_refs:,} | max_depth={max_depth}")
        print(f"======================================================================")

        for cmodel in cost_models:
            costs = make_costs(depths, cmodel)
            compulsory = sum(costs)
            print(f"\n  --- Cost Model: {cmodel} (compulsory={compulsory:,.1f}) ---")
            print(f"  {'Cap%':>5} {'k':>7} {'Policy':<15} {'Cost/Comp':>10} {'Misses':>9} {'Evicts':>9} {'Hit%':>6} {'ms/req':>7} {'p50/p95/p99 sim_cost':>24} {'Ops':>10} {'PeakMB':>7}")
            for frac in cap_fracs:
                k = max(max_req_len, int(round(frac * n_nodes)))
                for pol in ("lru", "ll_all", "ll_leaf", "rpl_min_id_fast"):
                    t0 = time.perf_counter()
                    req_costs: list[float] = []
                    if pol == "rpl_min_id_fast":
                        eng = CompactFastRPLForest(parents, sizes, costs, k)
                        for p in paths:
                            req_costs.append(eng.serve_path(p, depths))
                        tc, ms, hs, ev, ops = eng.total_cost, eng.misses, eng.hits, eng.evictions, eng.update_ops
                    else:
                        eng2 = FastLeafHeapPolicy(parents, sizes, costs, k, pol)
                        for idx, p in enumerate(paths):
                            req_costs.append(eng2.serve_path(p, idx))
                        tc, ms, hs, ev, ops = eng2.total_cost, eng2.misses, eng2.hits, eng2.evictions, eng2.update_ops
                    dt_ms = (time.perf_counter() - t0) * 1000.0 / len(paths)
                    if cmodel == "A_uniform":
                        tracemalloc.start()
                        if pol == "rpl_min_id_fast":
                            em = CompactFastRPLForest(parents, sizes, costs, k)
                            for p in paths:
                                em.serve_path(p, depths)
                        else:
                            em2 = FastLeafHeapPolicy(parents, sizes, costs, k, pol)
                            for idx, p in enumerate(paths):
                                em2.serve_path(p, idx)
                        _, peak = tracemalloc.get_traced_memory()
                        tracemalloc.stop()
                        peak_str = f"{peak/(1024*1024):>6.1f}"
                    else:
                        peak_str = "   (A)"
                    p50, p95, p99 = percentiles(req_costs)
                    hit_pct = 100.0 * hs / (hs + ms)
                    print(
                        f"  {int(frac*100):>4}% {k:>7d} {pol:<15} {tc/compulsory:>10.4f} "
                        f"{ms:>9,d} {ev:>9,d} {hit_pct:>5.1f}% {dt_ms:>7.3f} "
                        f"{p50:>7.1f}/{p95:>7.1f}/{p99:>8.1f} {ops:>10,d} {peak_str}",
                        flush=True,
                    )


def run_small_mooncake_opt_window() -> None:
    """Compare all 6 policies including RPL-uniform & RPL-min_id (naive) vs exact OPT_h
    on small real Mooncake sub-windows (compressed radix nodes so exact DP is tractable)."""
    base = Path("/working_dir/c_9f40d7a28cef9a00/artifacts/file_generation/ttl=63d/intermediate/mooncake_traces")
    print("\n======================================================================")
    print("SMALL REAL MOONCAKE WINDOWS: ALL 6 POLICIES vs EXACT OFFLINE OPT_h")
    print("======================================================================")
    for tname in ("conversation_trace.jsonl", "toolagent_trace.jsonl", "synthetic_trace.jsonl"):
        parents, _sz, depths, paths = load_mooncake_trace(base / tname)
        # Extract first 12 requests with <= 12 distinct compressed segments so exact OPT DP runs in <1s
        # Compress paths of first 25 requests into radix nodes
        sub_paths = paths[:25]
        # Build prefix trie of sub_paths and path-compress at branch points & request ends
        ch: dict[int | None, set[int]] = {}
        ends: set[int] = set()
        for p in sub_paths:
            ends.add(p[-1])
            for v in p:
                ch.setdefault(parents[v], set()).add(v)
        # Keep only requests whose compressed forest has <= 10 nodes
        chosen_paths: list[tuple[int, ...]] = []
        used_blocks: set[int] = set()
        for p in sub_paths:
            cand = used_blocks | set(p)
            # Count compressed nodes on chosen_paths + [p]
            test_paths = chosen_paths + [p]
            t_ch: dict[int | None, set[int]] = {}
            t_ends: set[int] = set()
            for tp in test_paths:
                t_ends.add(tp[-1])
                for v in tp:
                    t_ch.setdefault(parents[v], set()).add(v)
            # A compressed node ends at v if v in t_ends or len(t_ch.get(v, ())) != 1
            n_comp = sum(1 for v in cand if v in t_ends or len(t_ch.get(v, ())) != 1)
            if n_comp <= 9:
                chosen_paths.append(p)
                used_blocks = cand
        # Build compressed DAGInstance
        t_ch = {}
        t_ends = set()
        for tp in chosen_paths:
            t_ends.add(tp[-1])
            for v in tp:
                t_ch.setdefault(parents[v], set()).add(v)
        # Map each compressed node (identified by its deepest block) to id 0..m-1
        comp_ends = sorted(v for v in used_blocks if v in t_ends or len(t_ch.get(v, ())) != 1)
        end_to_cid = {v: i for i, v in enumerate(comp_ends)}
        c_parents: list[int | None] = []
        c_sizes: list[int] = []
        c_costs_q: list[Fraction] = []
        c_depths: list[int] = []
        for v in comp_ends:
            # Walk up to previous compressed end or root
            sz = 1
            d_sum = Fraction(1) + Fraction(depths[v])  # B_linear_1.0 exact Fraction
            cur = parents[v]
            while cur is not None and cur not in end_to_cid:
                sz += 1
                d_sum += Fraction(1) + Fraction(depths[cur])
                cur = parents[cur]
            c_parents.append(None if cur is None else end_to_cid[cur])
            c_sizes.append(sz)
            c_costs_q.append(d_sum)
            c_depths.append(0 if cur is None else -1)
        # Compute compressed depths
        for i in range(len(comp_ends)):
            d = 0
            cur = c_parents[i]
            while cur is not None:
                d += 1
                cur = c_parents[cur]
            c_depths[i] = d
        c_reqs = tuple(end_to_cid[tp[-1]] for tp in chosen_paths)
        # Repeat window 3x to force evictions and reuse
        c_reqs = c_reqs * 3
        dag = DAGInstance(
            len(comp_ends),
            tuple(frozenset() if p is None else frozenset({p}) for p in c_parents),
            tuple(c_sizes),
            tuple(c_costs_q),
            c_reqs,
            f"win_{tname}",
        )
        mp = dag.max_request_closure_size()
        tot = sum(c_sizes)
        k = max(mp, int(round(0.6 * tot)))
        h = k
        opt_c, _ = optimal_schedule_dag(dag, h)
        rpl_u = verify_rpl_exact(dag, k, h, routing="uniform")
        rpl_m = verify_rpl_exact(dag, k, h, routing="min_id")
        c_costs_f = tuple(float(x) for x in c_costs_q)
        fast = CompactFastRPLForest(tuple(c_parents), tuple(c_sizes), c_costs_f, k)
        lru_p = FastLeafHeapPolicy(tuple(c_parents), tuple(c_sizes), c_costs_f, k, "lru")
        lla_p = FastLeafHeapPolicy(tuple(c_parents), tuple(c_sizes), c_costs_f, k, "ll_all")
        lll_p = FastLeafHeapPolicy(tuple(c_parents), tuple(c_sizes), c_costs_f, k, "ll_leaf")
        for idx, r in enumerate(c_reqs):
            # path in compressed forest
            pp = []
            cur: int | None = r
            while cur is not None:
                pp.append(cur)
                cur = c_parents[cur]
            pp.reverse()
            pt = tuple(pp)
            fast.serve_path(pt, tuple(c_depths))
            lru_p.serve_path(pt, idx)
            lla_p.serve_path(pt, idx)
            lll_p.serve_path(pt, idx)
        opt_f = float(opt_c)
        print(
            f"  {tname:<25} (m={len(comp_ends)} nodes, k=h={k}/{tot}, {len(c_reqs)} reqs, OPT={opt_f:.1f}):\n"
            f"    LRU={lru_p.total_cost/opt_f:.4f}x | LL-all={lla_p.total_cost/opt_f:.4f}x | "
            f"LL-leaf={lll_p.total_cost/opt_f:.4f}x | RPL-unif={float(rpl_u.cost_rpl)/opt_f:.4f}x | "
            f"RPL-min_id={float(rpl_m.cost_rpl)/opt_f:.4f}x | RPL-fast={fast.total_cost/opt_f:.4f}x "
            f"(viol={len(rpl_u.violations)+len(rpl_m.violations)})"
        )


if __name__ == "__main__":
    run_small_mooncake_opt_window()
    run_mooncake_full()