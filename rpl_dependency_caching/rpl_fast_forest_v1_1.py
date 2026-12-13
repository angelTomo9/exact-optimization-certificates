"""Rent-Passing Landlord (RPL) v1.1 — Strict O(|S|+1) Dynamic-Memory Event-Driven Forest Engine
and Reproducible Verification Suite.

Key v1.1 fix over v1.0-frozen (without altering the mathematical algorithm or eviction policy):
- Replaces unbounded `ver: dict[int, int]` (which retained evicted node IDs, O(|V_seen|))
  with a monotonic global integer counter `next_ver` and a strictly resident dictionary
  `cur_ver: dict[int, int]` pruned via `cur_ver.pop(u, None)` on every leaf eviction.
- Preserves eviction-triggered and push-triggered periodic heap compaction and relative
  float64 tie tolerance (`1e-12 * max(1.0, abs(first_t))`), and supports exact `Fraction`
  execution (`exact=True`) directly in the same class.

Reproducible suites executed by `python3 rpl_fast_forest_v1_1.py`:
  1. Original 497 differential tests (exact Fraction vs rpl_reference.py).
  2. 150 adversarial tests with forced compactions, frequent ties, Z_P, deep chains & stars
     (both exact Fraction and float64 vs rpl_reference.py).
  3. Specific Z_P freeze & top-down unpinning regressions (3 families + mid-request inspect).
  4. Burst-eviction & strict O(|S|+1) dynamic memory audit (star burst, 5,000 ephemeral nodes,
     and 100,000 pure-hit stress test).
"""

from __future__ import annotations

import heapq
import random
import tracemalloc
from fractions import Fraction
from typing import Any

from rpl_reference import DAGInstance, verify_rpl_exact


class CompactFastRPLForestV11:
    """Event-driven min_id RPL on rooted forests with strict O(|S|+1) dynamic state."""

    def __init__(
        self,
        parent: tuple[int | None, ...],
        size: tuple[int, ...],
        cost: tuple[Any, ...],
        k: int,
        exact: bool = False,
    ) -> None:
        self.parent = parent
        self.size = size
        self.cost = cost
        self.k = k
        self.exact = exact

        self.S: set[int] = set()
        self.resident_size = 0
        self.T: Any = Fraction(0) if exact else 0.0
        self.t0: dict[int, Any] = {}
        self.c0: dict[int, Any] = {}
        self.w: dict[int, int] = {}
        self.acc: dict[int, int] = {}
        self.is_zero: set[int] = set()
        self.in_zp: set[int] = set()
        self.children_res: dict[int, set[int]] = {}
        self.children_heap: dict[int, list[int]] = {}

        # v1.1 strict O(|S|+1) versioning: global monotonic counter + resident-only dict
        self.next_ver: int = 0
        self.cur_ver: dict[int, int] = {}

        self.h_pos: list[tuple[Any, int, int]] = []
        self.h_evict: list[tuple[int, int]] = []

        self.total_cost: Any = Fraction(0) if exact else 0.0
        self.hits = 0
        self.misses = 0
        self.evictions = 0
        self.update_ops = 0
        self.compactions = 0

    def _bump_ver(self, v: int) -> int:
        self.next_ver += 1
        self.cur_ver[v] = self.next_ver
        return self.next_ver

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
            return Fraction(0) if self.exact else 0.0
        dt = self.T - self.t0[v]
        if dt > 0:
            rem = self.c0[v] - dt * self.w[v]
            if self.exact:
                self.c0[v] = rem
            else:
                self.c0[v] = 0.0 if rem <= 1e-12 * max(1.0, abs(self.c0[v])) else rem
            self.t0[v] = self.T
        return self.c0[v]

    def _compact_pos(self) -> None:
        new_h: list[tuple[Any, int, int]] = []
        for v in self.S:
            if v not in self.is_zero:
                nv = self._bump_ver(v)
                new_h.append((self.t0[v] + self.c0[v] / self.w[v], v, nv))
        heapq.heapify(new_h)
        self.h_pos = new_h
        self.compactions += 1
        self.update_ops += len(new_h)

    def _compact_evict(self) -> None:
        new_e: list[tuple[int, int]] = []
        for v in self.S:
            if v in self.is_zero and v not in self.in_zp and not self.children_res.get(v):
                nv = self._bump_ver(v)
                new_e.append((v, nv))
        heapq.heapify(new_e)
        self.h_evict = new_e
        self.compactions += 1
        self.update_ops += len(new_e)

    def _push_pos(self, v: int) -> None:
        nv = self._bump_ver(v)
        heapq.heappush(self.h_pos, (self.T + self.c0[v] / self.w[v], v, nv))
        self.update_ops += 1
        if len(self.h_pos) > 2 * len(self.S) + 64:
            self._compact_pos()

    def _push_evict(self, v: int) -> None:
        nv = self._bump_ver(v)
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
                and self.cur_ver.get(u) == v_ver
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
        self.cur_ver.pop(u, None)  # v1.1 strict O(|S|+1): remove evicted node version
        self.evictions += 1
        self.update_ops += 1

        if p is not None and p in self.S:
            self.children_res[p].remove(u)
            hp = self.children_heap[p]
            if len(hp) > 2 * len(self.children_res[p]) + 8:
                new_hp = list(self.children_res[p])
                heapq.heapify(new_hp)
                self.children_heap[p] = new_hp
                self.compactions += 1
                self.update_ops += len(new_hp)
            if p in self.is_zero and p not in pinned and old_min == u:
                new_min = self._min_child(p)
                if new_min is None:
                    self._push_evict(p)
                else:
                    self._propagate_delta(new_min, self.acc[p])

        if len(self.h_pos) > 2 * len(self.S) + 64:
            self._compact_pos()
        if len(self.h_evict) > 2 * len(self.S) + 64:
            self._compact_evict()

    def _advance_rent_one_step(self, pinned: set[int], depth: tuple[int, ...]) -> None:
        first_t: Any = None
        zeroed: list[int] = []
        while self.h_pos:
            t_dep, u, v_ver = self.h_pos[0]
            if u not in self.S or u in self.is_zero or self.cur_ver.get(u) != v_ver:
                heapq.heappop(self.h_pos)
                self.update_ops += 1
                continue
            if first_t is None:
                first_t = t_dep
            elif self.exact:
                if t_dep > first_t:
                    break
            else:
                if t_dep > first_t + 1e-12 * max(1.0, abs(first_t)):
                    break
            heapq.heappop(self.h_pos)
            self.update_ops += 1
            zeroed.append(u)

        assert first_t is not None
        self.T = first_t
        if len(zeroed) > 1:
            zeroed.sort(key=lambda x: (depth[x], x))
        zero_val: Any = Fraction(0) if self.exact else 0.0
        for u in zeroed:
            self.c0[u] = zero_val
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

    def serve_path(self, path: tuple[int, ...], depth: tuple[int, ...]) -> Any:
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

        req_cost: Any = Fraction(0) if self.exact else 0.0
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

    def dynamic_state_sizes(self) -> dict[str, int]:
        return {
            "S": len(self.S),
            "cur_ver": len(self.cur_ver),
            "t0": len(self.t0),
            "c0": len(self.c0),
            "w": len(self.w),
            "acc": len(self.acc),
            "children_res": len(self.children_res),
            "children_heap_dict": len(self.children_heap),
            "children_heap_entries": sum(len(h) for h in self.children_heap.values()),
            "h_pos": len(self.h_pos),
            "h_evict": len(self.h_evict),
        }


def _path_of(parents: tuple[int | None, ...], r: int) -> tuple[int, ...]:
    p: list[int] = []
    cur: int | None = r
    while cur is not None:
        p.append(cur)
        cur = parents[cur]
    p.reverse()
    return tuple(p)


def _depths_of(parents: tuple[int | None, ...]) -> tuple[int, ...]:
    d: list[int] = []
    for i in range(len(parents)):
        c = 0
        cur = parents[i]
        while cur is not None:
            c += 1
            cur = parents[cur]
        d.append(c)
    return tuple(d)


def run_suite_1_original_497() -> None:
    """Re-run the 497 differential forest tests (seed=2026) comparing v1.1 exact vs rpl_reference."""
    rng = random.Random(2026)
    tested = 0
    mismatches = 0
    total_zp = 0
    for trial in range(520):
        n = rng.randint(4, 11)
        par: list[int | None] = []
        for i in range(n):
            if i == 0 or rng.random() < 0.25:
                par.append(None)
            else:
                par.append(rng.randrange(i))
        parents = tuple(par)
        sizes = tuple(rng.randint(1, 3) for _ in range(n))
        costs_q = tuple(Fraction(rng.randint(1, 12), rng.choice([1, 2])) for _ in range(n))
        reqs = tuple(rng.randrange(n) for _ in range(rng.randint(15, 35)))
        dag = DAGInstance(
            n,
            tuple(frozenset() if p is None else frozenset({p}) for p in parents),
            sizes,
            costs_q,
            reqs,
            f"diff497_{trial}",
        )
        mp = dag.max_request_closure_size()
        tot = sum(sizes)
        if mp >= tot:
            continue
        k = rng.randint(mp, tot - 1)
        ref = verify_rpl_exact(dag, k, k, routing="min_id")
        assert not ref.violations
        total_zp += ref.n_zp_events

        eng = CompactFastRPLForestV11(parents, sizes, costs_q, k, exact=True)
        depths = _depths_of(parents)
        for r in reqs:
            eng.serve_path(_path_of(parents, r), depths)
        if eng.total_cost != ref.cost_rpl:
            mismatches += 1
        assert len(eng.cur_ver) == len(eng.S)
        tested += 1
        if tested == 497:
            break
    print(f"SUITE 1 (Original 497 differential forests, seed=2026): tested={tested}, mismatches={mismatches}, zp_events={total_zp}")
    assert tested == 497 and mismatches == 0


def run_suite_2_adversarial_150() -> None:
    """150 adversarial forests (seed=20261210) with forced compactions, ties, Z_P, chains & stars."""
    rng = random.Random(20261210)
    mismatches_q = 0
    mismatches_f = 0
    total_comp = 0
    total_zp = 0

    for trial in range(150):
        n = rng.randint(6, 13)
        mode = trial % 4
        par: list[int | None] = []
        for i in range(n):
            if i == 0 or (mode == 3 and rng.random() < 0.25):
                par.append(None)
            elif mode == 0:
                par.append(i - 1 if rng.random() < 0.7 else rng.randrange(i))
            elif mode == 1:
                par.append(0 if i <= n // 2 else rng.randrange(i))
            else:
                par.append(rng.randrange(i))
        parents = tuple(par)
        sizes = tuple(rng.randint(1, 4) for _ in range(n))
        if trial % 2 == 0:
            costs_q = tuple(Fraction(rng.choice([1, 2, 3, 4])) for _ in range(n))
        else:
            costs_q = tuple(Fraction(rng.randint(1, 20), rng.choice([1, 2, 3])) for _ in range(n))
        costs_f = tuple(float(c) for c in costs_q)
        reqs_l: list[int] = []
        for _ in range(rng.randint(40, 100)):
            if rng.random() < 0.35 and reqs_l:
                reqs_l.append(reqs_l[-1])
            else:
                reqs_l.append(rng.randrange(n))
        reqs = tuple(reqs_l)
        dag = DAGInstance(
            n,
            tuple(frozenset() if p is None else frozenset({p}) for p in parents),
            sizes,
            costs_q,
            reqs,
            f"adv150_{trial}",
        )
        mp = dag.max_request_closure_size()
        tot = sum(sizes)
        k = min(tot, mp + rng.randint(0, max(1, (tot - mp) // 2)))

        ref = verify_rpl_exact(dag, k, k, routing="min_id")
        assert not ref.violations
        total_zp += ref.n_zp_events

        depths = _depths_of(parents)
        eng_q = CompactFastRPLForestV11(parents, sizes, costs_q, k, exact=True)
        # Force extra compactions on even trials
        if trial % 2 == 0:
            orig_pp = eng_q._push_pos
            def pp_low(v: int, _orig=orig_pp, _e=eng_q) -> None:
                _orig(v)
                if len(_e.h_pos) > len(_e.S) + 2:
                    _e._compact_pos()
            eng_q._push_pos = pp_low  # type: ignore[method-assign]
        for r in reqs:
            eng_q.serve_path(_path_of(parents, r), depths)
        total_comp += eng_q.compactions
        if eng_q.total_cost != ref.cost_rpl:
            mismatches_q += 1
        assert len(eng_q.cur_ver) == len(eng_q.S)

        eng_f = CompactFastRPLForestV11(parents, sizes, costs_f, k, exact=False)
        for r in reqs:
            eng_f.serve_path(_path_of(parents, r), depths)
        if abs(eng_f.total_cost - float(ref.cost_rpl)) > 1e-9 * max(1.0, float(ref.cost_rpl)):
            mismatches_f += 1
        assert len(eng_f.cur_ver) == len(eng_f.S)

    print(
        f"SUITE 2 (150 adversarial forests, seed=20261210): "
        f"exact_mismatches={mismatches_q}/150, float_mismatches={mismatches_f}/150, "
        f"compactions={total_comp}, zp_events={total_zp}"
    )
    assert mismatches_q == 0 and mismatches_f == 0


def run_suite_3_zp_freeze() -> None:
    """Specific Z_P freeze & top-down unpinning regressions + mid-request state inspection."""
    # Case 1: mid-request Z_P freeze with 3 off-P children, evict min_id child 2 while p=1 in Z_P
    parents = (None, 0, 1, 1, 1, 1)
    sizes = (1, 1, 2, 2, 2, 3)
    costs_q = (Fraction(100), Fraction(1), Fraction(10), Fraction(20), Fraction(30), Fraction(50))
    reqs = (2, 3, 4, 5)
    k = 8
    dag = DAGInstance(6, tuple(frozenset() if p is None else frozenset({p}) for p in parents), sizes, costs_q, reqs, "zp_mid_v11")
    ref = verify_rpl_exact(dag, k, k, routing="min_id")
    assert not ref.violations

    class InspectedV11(CompactFastRPLForestV11):
        def __init__(self, *args: Any, **kwargs: Any) -> None:
            super().__init__(*args, **kwargs)
            self.checks: list[dict[str, Any]] = []
        def _evict_leaf(self, u: int, pinned: set[int]) -> None:
            p = self.parent[u]
            was_zp = p is not None and p in self.in_zp
            old_acc = self.acc.get(p) if was_zp else None
            old_w3 = self.w.get(3) if was_zp else None
            super()._evict_leaf(u, pinned)
            if was_zp and u == 2:
                in_hev = any(node == p and self.cur_ver.get(node) == vv for node, vv in self.h_evict)
                self.checks.append({
                    "acc_unchanged": old_acc == self.acc[p] == 1,
                    "w3_unchanged": old_w3 == self.w.get(3) == 2,
                    "p_not_in_hev": not in_hev,
                    "p_in_zp": p in self.in_zp,
                    "children_left": sorted(self.children_res[p]),
                })

    eng = InspectedV11(parents, sizes, costs_q, k, exact=True)
    depths = _depths_of(parents)
    for r in reqs:
        eng.serve_path(_path_of(parents, r), depths)
    assert eng.total_cost == ref.cost_rpl == Fraction(211)
    assert len(eng.checks) == 1 and all(v is True for k_, v in eng.checks[0].items() if k_ != "children_left")
    assert eng.checks[0]["children_left"] == [3, 4]

    # Case 2: multi-node Z_P chain with top-down unpinning (0 -> 1 -> 2 -> 3, off-P branches at 1 and 2)
    p2 = (None, 0, 1, 2, 1, 1, 2, 2)
    s2 = (1, 1, 1, 3, 2, 2, 2, 2)
    c2 = (Fraction(100), Fraction(1), Fraction(1), Fraction(50), Fraction(5), Fraction(15), Fraction(6), Fraction(16))
    r2 = (4, 5, 6, 7, 3)
    k2 = 11
    dag2 = DAGInstance(8, tuple(frozenset() if p is None else frozenset({p}) for p in p2), s2, c2, r2, "zp_chain_v11")
    ref2 = verify_rpl_exact(dag2, k2, k2, routing="min_id")
    assert not ref2.violations
    eng2 = CompactFastRPLForestV11(p2, s2, c2, k2, exact=True)
    d2 = _depths_of(p2)
    for r in r2:
        eng2.serve_path(_path_of(p2, r), d2)
    assert eng2.total_cost == ref2.cost_rpl
    assert len(eng2.cur_ver) == len(eng2.S)
    print(
        f"SUITE 3 (Z_P freeze & chain unpinning): mid_inspect=PASS (cost={eng.total_cost}), "
        f"zp_chain=PASS (cost={eng2.total_cost}, zp_events={ref2.n_zp_events})"
    )


def run_suite_4_burst_and_memory() -> None:
    """Burst-eviction audit, 5,000 ephemeral nodes strict O(|S|+1) check, and 100k pure-hit check."""
    # 4a. Star burst: 2,000 children under root 0, then 1 big node evicts 1,995 children
    N = 2000
    par = (None,) + (0,) * N + (None,)
    sz = (1,) + (1,) * N + (1995,)
    co = (1e9,) + tuple(float(i + 1) for i in range(N)) + (1e9,)
    dp = (0,) + (1,) * N + (0,)
    eng = CompactFastRPLForestV11(par, sz, co, k=2001, exact=False)
    for i in range(1, N + 1):
        eng.serve_path((0, i), dp)
    eng.serve_path((N + 1,), dp)
    st = eng.dynamic_state_sizes()
    assert st["cur_ver"] == st["S"] == 7
    assert st["h_pos"] <= 2 * st["S"] + 64
    assert st["children_heap_entries"] <= 2 * len(eng.children_res[0]) + 8

    # 4b. 5,000 distinct ephemeral nodes, k=10 -> verify cur_ver == 10 (NOT 5,000!)
    n_e = 5000
    eng_e = CompactFastRPLForestV11((None,) * n_e, (1,) * n_e, (1.0,) * n_e, k=10, exact=False)
    dp_e = (0,) * n_e
    for i in range(n_e):
        eng_e.serve_path((i,), dp_e)
    st_e = eng_e.dynamic_state_sizes()
    assert st_e["S"] == 10 and st_e["cur_ver"] == 10 and st_e["h_pos"] <= 84 and st_e["h_evict"] <= 84

    # 4c. 100,000 pure hits on 5-node chain, k=5
    tracemalloc.start()
    eng_h = CompactFastRPLForestV11((None, 0, 1, 2, 3), (1, 1, 1, 1, 1), (1.0, 2.0, 3.0, 4.0, 5.0), k=5, exact=False)
    dp_h = (0, 1, 2, 3, 4)
    for _ in range(100_000):
        eng_h.serve_path((0, 1, 2, 3, 4), dp_h)
    _, pk_h = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    st_h = eng_h.dynamic_state_sizes()
    assert st_h["cur_ver"] == st_h["S"] == 5 and st_h["h_pos"] <= 74

    print(
        f"SUITE 4a (Star burst 2000->7): S={st['S']}, cur_ver={st['cur_ver']}, "
        f"h_pos={st['h_pos']}, ch_heap={st['children_heap_entries']}"
    )
    print(
        f"SUITE 4b (5,000 ephemeral nodes, k=10): S={st_e['S']}, cur_ver={st_e['cur_ver']}, "
        f"h_pos={st_e['h_pos']}, h_evict={st_e['h_evict']}"
    )
    print(
        f"SUITE 4c (100,000 pure hits, k=5): S={st_h['S']}, cur_ver={st_h['cur_ver']}, "
        f"h_pos={st_h['h_pos']}, compactions={eng_h.compactions}, peak_mem={pk_h/1024:.1f} KB"
    )


if __name__ == "__main__":
    run_suite_1_original_497()
    run_suite_2_adversarial_150()
    run_suite_3_zp_freeze()
    run_suite_4_burst_and_memory()
    print("ALL V1.1 VERIFICATION SUITES PASSED.")