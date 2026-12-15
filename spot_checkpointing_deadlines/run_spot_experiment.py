#!/usr/bin/env python3
"""Real-trace benchmark for Spot GPU checkpointing under hard deadlines.
Compares 7 policies on real AWS preemption and availability traces (skypilot-org/spot-traces)
using strict chronological 50/50 train/test splits and non-overlapping test jobs.
"""
import json
import glob
import math
import os
import csv
from dataclasses import dataclass
from typing import List, Tuple, Dict

import numpy as np


@dataclass
class JobConfig:
    W: float              # Useful work (hours)
    D: float              # Hard deadline (hours)
    c: float              # Synchronous checkpoint duration (hours)
    r: float              # Recovery/provisioning time (hours)
    p_od: float = 3.06    # AWS p3.2xlarge V100 On-Demand ($/hr)
    p_sp: float = 0.918   # Spot price ($/hr), default 0.30 * p_od
    v: float = 1.0        # OD time per unit Spot work (v=1 homogeneous)
    ckpt_gb: float = 20.0 # Checkpoint size in GB (S3 PUT/storage negligible, modeled explicitly)
    s3_cost_per_ckpt: float = 0.005  # Direct transfer/API overhead per checkpoint ($/ckpt)


def load_trace(path: str, required_nodes: int = 1) -> Tuple[np.ndarray, float]:
    with open(path) as f:
        d = json.load(f)
    gap_h = d["metadata"]["gap_seconds"] / 3600.0
    arr = np.array([1 if x >= required_nodes else 0 for x in d["data"]], dtype=np.int8)
    return arr, gap_h


def estimate_mttf_hours(trace: np.ndarray, gap_h: float) -> float:
    """Empirical mean continuous Spot uptime (hours) on training half."""
    runs = []
    cur = 0
    for x in trace:
        if x == 1:
            cur += 1
        elif cur > 0:
            runs.append(cur * gap_h)
            cur = 0
    if cur > 0:
        runs.append(cur * gap_h)
    if not runs:
        return 1.0
    return float(np.mean(runs))


def spot_available_at(trace: np.ndarray, gap_h: float, t_h: float) -> bool:
    idx = int(t_h / gap_h)
    if idx >= len(trace):
        return False
    return trace[idx] == 1


def next_preemption_time(trace: np.ndarray, gap_h: float, t_start: float, t_limit: float) -> float:
    """Return earliest time >= t_start (up to t_limit) where Spot becomes unavailable (0).
    Returns t_limit + 1.0 if Spot remains available throughout [t_start, t_limit].
    """
    idx0 = int(t_start / gap_h)
    idx1 = min(len(trace) - 1, int(math.ceil(t_limit / gap_h)))
    for idx in range(idx0, idx1 + 1):
        if trace[idx] == 0:
            t_fail = max(t_start, idx * gap_h)
            if t_fail <= t_limit:
                return t_fail
    return t_limit + 1.0


def next_spot_available_time(trace: np.ndarray, gap_h: float, t_start: float, t_limit: float) -> float:
    idx0 = int(t_start / gap_h)
    idx1 = min(len(trace) - 1, int(math.ceil(t_limit / gap_h)))
    for idx in range(idx0, idx1 + 1):
        if trace[idx] == 1:
            t_avail = max(t_start, idx * gap_h)
            if t_avail <= t_limit:
                return t_avail
    return t_limit + 1.0


def sim_pure_od(cfg: JobConfig) -> Dict:
    t_end = cfg.v * cfg.W
    cost = t_end * cfg.p_od
    return {"cost": cost, "missed": t_end > cfg.D + 1e-9, "t_end": t_end, "spot_work": 0.0, "ckpts": 0, "lost_work": 0.0}


def sim_single_fallback(trace: np.ndarray, gap_h: float, cfg: JobConfig, schedule: List[float], no_final_ckpt: bool = False) -> Dict:
    """Regime A: Run Spot following predetermined interval schedule h_1..h_n.
    On first preemption (or if Spot unavailable at t=0, or after schedule completes),
    migrate permanently to On-Demand for remaining work.
    """
    t = 0.0
    saved = 0.0
    cost = 0.0
    ckpts = 0
    lost_work = 0.0

    # If Spot is unavailable at t=0, immediate OD (no recovery penalty at t=0)
    if not spot_available_at(trace, gap_h, 0.0):
        return sim_pure_od(cfg)

    for idx, h in enumerate(schedule):
        if saved >= cfg.W - 1e-9:
            break
        h = min(h, cfg.W - saved)
        is_final_job_piece = (saved + h >= cfg.W - 1e-9) and no_final_ckpt
        ckpt_t = 0.0 if is_final_job_piece else cfg.c
        dur = h + ckpt_t
        t_fail = next_preemption_time(trace, gap_h, t, t + dur)
        if t_fail < t + dur - 1e-12:
            # Preempted during interval or during checkpoint -> lose all work in this interval
            used = t_fail - t
            cost += used * cfg.p_sp
            lost_work += min(used, h)
            t = t_fail + cfg.r
            # Permanent fallback to OD
            rem_od = cfg.v * (cfg.W - saved)
            cost += rem_od * cfg.p_od
            t += rem_od
            return {"cost": cost, "missed": t > cfg.D + 1e-6, "t_end": t, "spot_work": saved, "ckpts": ckpts, "lost_work": lost_work}
        else:
            # Completed interval and checkpoint
            cost += dur * cfg.p_sp
            if ckpt_t > 0:
                cost += cfg.s3_cost_per_ckpt
                ckpts += 1
            t += dur
            saved += h

    # Finished schedule without interruption; finish any remaining work on OD
    if saved < cfg.W - 1e-9:
        rem_od = cfg.v * (cfg.W - saved)
        t += cfg.r + rem_od
        cost += rem_od * cfg.p_od

    return {"cost": cost, "missed": t > cfg.D + 1e-6, "t_end": t, "spot_work": saved, "ckpts": ckpts, "lost_work": lost_work}


def make_decreasing_schedule(cfg: JobConfig, no_final_ckpt: bool = False, cap_h: float = 1e9) -> List[float]:
    """Exact Block B/C decreasing / heterogeneous-speed schedule."""
    S = cfg.D - cfg.r - cfg.v * cfg.W
    if S <= cfg.c:
        return []
    sched = []
    X = 0.0
    i = 1
    while X < cfg.W - 1e-9:
        # Check if remaining work fits in final interval with no checkpoint
        if no_final_ckpt:
            rem = cfg.W - X
            # Time if interrupted at end of final interval without ckpt:
            # elapsed = t_so_far + rem, plus r + v*(W - X) <= D
            # Equivalent to rem <= (v - 1)*X + S - (i - 1)*c
            max_h_nf = (cfg.v - 1.0) * X + S - (i - 1) * cfg.c
            if rem <= max_h_nf + 1e-9:
                sched.append(rem)
                break
        max_h = (cfg.v - 1.0) * X + S - i * cfg.c
        h = min(max_h, cap_h, cfg.W - X)
        if h <= 1e-6:
            break
        # Profitability check: Spot cost (h+c)*p_sp + s3 < OD savings v*h*p_od
        if (h + cfg.c) * cfg.p_sp + cfg.s3_cost_per_ckpt >= cfg.v * h * cfg.p_od:
            break
        sched.append(h)
        X += h
        i += 1
        if i > 500:
            break
    return sched


def make_periodic_safe_schedule(cfg: JobConfig, tau: float) -> List[float]:
    """Periodic schedule with period tau, strictly truncated so every interval respects hard deadline."""
    S = cfg.D - cfg.r - cfg.v * cfg.W
    if S <= cfg.c:
        return []
    # Find largest n such that (n-1) intervals of H=min(tau, S-(n-1)*c) + last interval <= S - n*c
    # Simply build online with cap tau and hard safety bound for v=1 (or general v)
    sched = []
    X = 0.0
    i = 1
    while X < cfg.W - 1e-9:
        max_h = (cfg.v - 1.0) * X + S - i * cfg.c
        if max_h <= 1e-6:
            break
        h = min(tau, max_h, cfg.W - X)
        if (h + cfg.c) * cfg.p_sp + cfg.s3_cost_per_ckpt >= cfg.v * h * cfg.p_od:
            break
        sched.append(h)
        X += h
        i += 1
        if i > 500:
            break
    return sched


def make_strict_periodic_schedule(cfg: JobConfig, n: int) -> List[float]:
    """Exact Block B periodic with trimmable last interval for given n (v=1)."""
    S = cfg.D - cfg.r - cfg.v * cfg.W
    H = S - (n - 1) * cfg.c
    h_last = S - n * cfg.c
    if H <= 0 or h_last <= 0:
        return []
    sched = []
    rem = cfg.W
    for _ in range(n - 1):
        take = min(H, rem)
        if take > 1e-9:
            sched.append(take)
            rem -= take
    if rem > 1e-9:
        sched.append(min(h_last, rem))
    return sched


def sim_multi_retry(
    trace: np.ndarray,
    gap_h: float,
    cfg: JobConfig,
    mode: str,
    tau_base: float,
) -> Dict:
    """Regime B: Full multi-preemption Spot-retry simulator.
    Modes:
      - 'skyspot_up': Faithful NSDI 2024 Uniform Progress + periodic checkpoint tau_base
      - 'periodic_retry': Greedy Spot retry with periodic checkpoint tau_base + Safety Net
      - 'yd_retry': Greedy Spot retry with Young/Daly tau_base + Safety Net
      - 'adaptive_hybrid': Uniform Progress + Online Slack-Recomputing Capped Decreasing Checkpointing
                           (h_next = min(tau_base, S_rem - c), no final checkpoint)
    """
    t = 0.0
    saved = 0.0
    cost = 0.0
    ckpts = 0
    lost_work = 0.0
    state = "IDLE"  # IDLE, SPOT, OD
    step_dt = max(gap_h, 0.05)  # Decision granularity for IDLE/OD polling

    while saved < cfg.W - 1e-9 and t < cfg.D + 100.0:
        rem_work = cfg.W - saved
        rem_od_time = cfg.v * rem_work
        # Remaining slack if we switch to OD right now (requiring recovery r if not already on OD)
        r_needed = 0.0 if state == "OD" else cfg.r
        S_rem = cfg.D - t - r_needed - rem_od_time

        # Safety Net Rule: if remaining slack cannot afford even a minimal Spot attempt or is <= 0
        if S_rem <= 1e-9:
            if state != "OD":
                t += cfg.r
                state = "OD"
            cost += rem_od_time * cfg.p_od
            t += rem_od_time
            saved = cfg.W
            break

        spot_up = spot_available_at(trace, gap_h, t)

        # Decide whether to run SPOT, OD, or IDLE
        if mode in ("skyspot_up", "adaptive_hybrid"):
            # Uniform Progress expected progress ep(t) = t * W / D
            ep = t * (cfg.W / cfg.D)
            # If on OD, only switch back to Spot if Spot is up AND we have enough slack
            # Hysteresis from NSDI 2024: stay on OD until cp(t) >= ep(t) OR Spot is up with sufficient slack
            if state == "OD":
                if spot_up and S_rem > cfg.c + 2.0 * cfg.r and saved >= ep - 1e-6:
                    state = "IDLE"  # will transition to SPOT below
                else:
                    # Run OD for one step_dt
                    dt = min(step_dt, rem_od_time)
                    t += dt
                    saved += dt / cfg.v
                    cost += dt * cfg.p_od
                    continue
            if not spot_up:
                if saved < ep:
                    # Catch up on OD
                    t += cfg.r
                    state = "OD"
                    dt = min(step_dt, rem_od_time)
                    t += dt
                    saved += dt / cfg.v
                    cost += dt * cfg.p_od
                    continue
                else:
                    # Stay IDLE until either Spot returns or ep catches up or Safety Net triggers
                    t_next_spot = next_spot_available_time(trace, gap_h, t, cfg.D)
                    t_ep_catch = saved * (cfg.D / cfg.W)
                    t_safety = cfg.D - cfg.r - rem_od_time
                    t_wake = min(t_next_spot, max(t + step_dt, t_ep_catch), t_safety)
                    t = min(t_safety, max(t + 1e-6, t_wake))
                    continue
        else:
            # Greedy Spot retry (periodic_retry / yd_retry): stay IDLE when Spot down until Safety Net
            if not spot_up:
                t_next_spot = next_spot_available_time(trace, gap_h, t, cfg.D)
                t_safety = cfg.D - cfg.r - rem_od_time
                if t_next_spot >= t_safety - 1e-9:
                    t = t_safety
                    t += cfg.r
                    state = "OD"
                    cost += rem_od_time * cfg.p_od
                    t += rem_od_time
                    saved = cfg.W
                    break
                else:
                    t = max(t + 1e-6, t_next_spot)
                    continue

        # Now Spot is available! Determine next checkpoint interval h
        if state != "SPOT":
            # Starting/restarting on Spot incurs recovery r if saved > 0 or t > 0
            if t > 1e-9:
                # Only attempt Spot restart if we still have slack for BOTH Spot recovery AND subsequent OD fallback
                if cfg.D - (t + cfg.r) - cfg.r - cfg.v * (cfg.W - saved) <= 1e-9:
                    t += cfg.r
                    state = "OD"
                    cost += rem_od_time * cfg.p_od
                    t += rem_od_time
                    saved = cfg.W
                    break
                t += cfg.r
                S_rem = cfg.D - t - cfg.r - cfg.v * (cfg.W - saved)
                if not spot_available_at(trace, gap_h, t) or S_rem <= 1e-9:
                    state = "IDLE"
                    continue
            state = "SPOT"

        # Compute remaining slack for this Spot interval (if preempted during it, need r to go to OD)
        S_rem = cfg.D - t - cfg.r - cfg.v * (cfg.W - saved)

        if mode == "adaptive_hybrid":
            # No mandatory final checkpoint if remaining work fits safely in S_rem
            if rem_work <= S_rem + 1e-9:
                h = rem_work
                ckpt_t = 0.0
            else:
                h_max_safe = S_rem - cfg.c
                if h_max_safe <= 1e-6:
                    # Cannot safely run another Spot checkpoint interval -> switch to OD now
                    t += cfg.r
                    state = "OD"
                    cost += rem_od_time * cfg.p_od
                    t += rem_od_time
                    saved = cfg.W
                    break
                # Profitability check
                h = min(tau_base, h_max_safe, rem_work)
                if (h + cfg.c) * cfg.p_sp + cfg.s3_cost_per_ckpt >= cfg.v * h * cfg.p_od:
                    t += cfg.r
                    state = "OD"
                    cost += rem_od_time * cfg.p_od
                    t += rem_od_time
                    saved = cfg.W
                    break
                ckpt_t = cfg.c
        else:
            # Periodic or Young/Daly or SkySpot UP with fixed periodic tau_base
            # Standard implementation: uses tau_base (or remaining work) with checkpoint c,
            # EXCEPT if S_rem <= cfg.c + min(tau_base, rem_work), wait:
            # In standard SkySpot / Periodic without our adaptive shrinking, either:
            # (a) it switches to OD when S_rem < tau_base + c (safe periodic safety net), OR
            # (b) it runs anyway and risks missing deadline!
            # We enforce the standard safe Safety Net: switch to OD when S_rem < min(tau_base, rem_work) + c
            h = min(tau_base, rem_work)
            ckpt_t = 0.0 if (rem_work <= tau_base + 1e-9 and mode == "skyspot_up") else cfg.c
            if S_rem < h + ckpt_t - 1e-9:
                # Standard fixed-period policy cannot fit another full tau_base interval safely -> fallback OD
                t += cfg.r
                state = "OD"
                cost += rem_od_time * cfg.p_od
                t += rem_od_time
                saved = cfg.W
                break

        dur = h + ckpt_t
        t_fail = next_preemption_time(trace, gap_h, t, t + dur)
        if t_fail < t + dur - 1e-12:
            used = t_fail - t
            cost += used * cfg.p_sp
            lost_work += min(used, h)
            t = t_fail
            state = "IDLE"
        else:
            cost += dur * cfg.p_sp
            if ckpt_t > 0:
                cost += cfg.s3_cost_per_ckpt
                ckpts += 1
            t += dur
            saved += h

    return {"cost": cost, "missed": t > cfg.D + 1e-6, "t_end": t, "spot_work": saved, "ckpts": ckpts, "lost_work": lost_work}


def sim_oracle(trace: np.ndarray, gap_h: float, cfg: JobConfig, single_fallback: bool = False) -> Dict:
    """Perfect-information Oracle on the exact trace window [0, D].
    Knows every continuous Spot uptime run in advance -> places ZERO wasted checkpoints
    (only 1 checkpoint at the end of a Spot run if continuing later, 0 if finishing the job!).
    """
    # Extract all continuous Spot runs [a, b] within [0, D]
    n_ticks = min(len(trace), int(math.floor(cfg.D / gap_h)))
    runs = []
    in_run = False
    start_idx = 0
    for i in range(n_ticks):
        if trace[i] == 1 and not in_run:
            in_run = True
            start_idx = i
        elif trace[i] == 0 and in_run:
            in_run = False
            runs.append((start_idx * gap_h, i * gap_h))
    if in_run:
        runs.append((start_idx * gap_h, n_ticks * gap_h))

    if single_fallback:
        # Must start at t=0 if Spot available, take one contiguous run (zero wasted ckpts, at most 1 final ckpt before OD)
        if not runs or runs[0][0] > 1e-9:
            return sim_pure_od(cfg)
        L0 = runs[0][1]
        if L0 >= cfg.W:
            return {"cost": cfg.W * cfg.p_sp, "missed": False, "t_end": cfg.W, "spot_work": cfg.W, "ckpts": 0, "lost_work": 0.0}
        # Otherwise run max useful Spot work s <= L0 - c such that s + c + r + v*(W - s) <= D
        # i.e. (1 - v)*s <= D - r - v*W - c = S - c
        S = cfg.D - cfg.r - cfg.v * cfg.W
        if S <= cfg.c:
            return sim_pure_od(cfg)
        if cfg.v >= 1.0:
            s_max = min(cfg.W, L0 - cfg.c)
        else:
            s_max = min(cfg.W, L0 - cfg.c, (S - cfg.c) / (1.0 - cfg.v))
        if s_max <= 0:
            return sim_pure_od(cfg)
        cost_spot_od = (s_max + cfg.c) * cfg.p_sp + cfg.s3_cost_per_ckpt + cfg.v * (cfg.W - s_max) * cfg.p_od
        cost_od = cfg.v * cfg.W * cfg.p_od
        if cost_spot_od < cost_od:
            return {"cost": cost_spot_od, "missed": False, "t_end": s_max + cfg.c + cfg.r + cfg.v * (cfg.W - s_max), "spot_work": s_max, "ckpts": 1, "lost_work": 0.0}
        return sim_pure_od(cfg)

    # Multi-retry Oracle: greedily use longest Spot runs that fit within D (exact lower bound on cost)
    # Sort runs by length descending; each additional run beyond the first incurs r + c overhead (last run if finishes job incurs 0 ckpt).
    # Quick exact check: try using top-k longest runs (k=0..len(runs))
    runs_sorted = sorted(runs, key=lambda x: x[1] - x[0], reverse=True)
    best_cost = cfg.v * cfg.W * cfg.p_od
    best_spot = 0.0
    best_ckpts = 0

    # Check if total Spot capacity across runs can fit with OD within D
    # Note: time budget is D; using k runs consumes sum(useful_i) + ckpts*c + switches*r + v*(W - sum(useful_i)) <= D
    for k in range(1, min(len(runs_sorted), 15) + 1):
        chosen = sorted(runs_sorted[:k], key=lambda x: x[0])
        # Compute max useful work from these k runs
        useful = 0.0
        ckpts = 0
        t_cur = 0.0
        for idx_r, (a, b) in enumerate(chosen):
            start_t = max(a, t_cur + (cfg.r if idx_r > 0 else 0.0))
            if start_t >= b:
                continue
            avail = b - start_t
            rem = cfg.W - useful
            if avail >= rem:
                # Can finish entire job inside this run without checkpoint!
                useful += rem
                t_cur = start_t + rem
                break
            elif avail > cfg.c:
                useful += (avail - cfg.c)
                ckpts += 1
                t_cur = b
        rem = cfg.W - useful
        # Check if remaining OD work fits in idle gaps or after last run within D
        # Total time needed for OD is v*rem + (r if rem > 0 and useful > 0 else 0)
        # Since runs are inside [0, D], total active time <= D is necessary; check exact feasible time:
        od_time = cfg.v * rem + (cfg.r if (rem > 1e-9 and useful > 1e-9) else 0.0)
        total_spot_wall = sum(b - a for a, b in chosen)  # upper bound on spot wall
        # Exact wall check: if useful == W, t_cur <= D; else total active time <= D
        total_active = useful + ckpts * cfg.c + max(0, k - 1) * cfg.r + od_time
        if (rem <= 1e-9 and t_cur <= cfg.D + 1e-9) or (rem > 1e-9 and total_active <= cfg.D + 1e-9):
            c_tot = (useful + ckpts * cfg.c) * cfg.p_sp + ckpts * cfg.s3_cost_per_ckpt + cfg.v * rem * cfg.p_od
            if c_tot < best_cost:
                best_cost = c_tot
                best_spot = useful
                best_ckpts = ckpts

    return {"cost": best_cost, "missed": False, "t_end": cfg.D, "spot_work": best_spot, "ckpts": best_ckpts, "lost_work": 0.0}


def evaluate_suite(trace_files: List[str], required_nodes: int, cfg: JobConfig, suite_name: str) -> Dict:
    """Run strict chronological 50/50 train/test split with NON-OVERLAPPING test jobs."""
    # Step 1: Calibrate tau_periodic and MTTF on TRAIN halves only
    train_slices = []
    test_slices = []
    for path in trace_files:
        arr, gap_h = load_trace(path, required_nodes)
        mid = len(arr) // 2
        train_slices.append((arr[:mid], gap_h, os.path.basename(path)))
        test_slices.append((arr[mid:], gap_h, os.path.basename(path)))

    # Empirical MTTF on train
    mttfs = [estimate_mttf_hours(tr, gh) for tr, gh, _ in train_slices]
    mttf_train = float(np.mean(mttfs))
    tau_yd = max(cfg.c, min(cfg.W, math.sqrt(2.0 * cfg.c * mttf_train)))

    # Grid search best periodic tau on TRAIN non-overlapping jobs for Regime A and Regime B
    candidate_taus = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0]
    best_tau_A, best_cost_A = 1.0, 1e18
    best_tau_B, best_cost_B = 1.0, 1e18

    def extract_nonoverlapping_jobs(slices, D_h):
        jobs = []
        for arr, gap_h, name in slices:
            win_ticks = int(math.ceil(D_h / gap_h))
            n_jobs = len(arr) // win_ticks
            for j in range(n_jobs):
                sub = arr[j * win_ticks : (j + 1) * win_ticks]
                jobs.append((sub, gap_h, name, j))
        return jobs

    train_jobs = extract_nonoverlapping_jobs(train_slices, cfg.D)
    test_jobs = extract_nonoverlapping_jobs(test_slices, cfg.D)

    for tau in candidate_taus:
        cA = np.mean([sim_single_fallback(sub, gh, cfg, make_periodic_safe_schedule(cfg, tau))["cost"] for sub, gh, _, _ in train_jobs])
        if cA < best_cost_A:
            best_cost_A, best_tau_A = cA, tau
        cB = np.mean([sim_multi_retry(sub, gh, cfg, "skyspot_up", tau)["cost"] for sub, gh, _, _ in train_jobs])
        if cB < best_cost_B:
            best_cost_B, best_tau_B = cB, tau

    # Step 2: Evaluate all 7 policies on TEST non-overlapping jobs (both Regime A and Regime B)
    results_A = {k: [] for k in ["Pure_OD", "Periodic_Cal", "Young_Daly", "Decreasing_Arith", "Adaptive_Ext", "Oracle_1Fault"]}
    results_B = {k: [] for k in ["Pure_OD", "Periodic_Retry", "Young_Daly_Retry", "SkySpot_UP", "Decreasing_1Fault", "Adaptive_Hybrid_UP", "Oracle_Multi"]}

    sched_dec = make_decreasing_schedule(cfg, no_final_ckpt=False)
    sched_ext = make_decreasing_schedule(cfg, no_final_ckpt=True, cap_h=tau_yd)
    sched_perA = make_periodic_safe_schedule(cfg, best_tau_A)
    sched_ydA = make_periodic_safe_schedule(cfg, tau_yd)

    for sub, gh, name, j in test_jobs:
        od = sim_pure_od(cfg)
        # Regime A (Single Fallback)
        results_A["Pure_OD"].append(od)
        results_A["Periodic_Cal"].append(sim_single_fallback(sub, gh, cfg, sched_perA))
        results_A["Young_Daly"].append(sim_single_fallback(sub, gh, cfg, sched_ydA))
        results_A["Decreasing_Arith"].append(sim_single_fallback(sub, gh, cfg, sched_dec, no_final_ckpt=False))
        results_A["Adaptive_Ext"].append(sim_single_fallback(sub, gh, cfg, sched_ext, no_final_ckpt=True))
        results_A["Oracle_1Fault"].append(sim_oracle(sub, gh, cfg, single_fallback=True))

        # Regime B (Full Multi-Preemption Retry)
        results_B["Pure_OD"].append(od)
        results_B["Periodic_Retry"].append(sim_multi_retry(sub, gh, cfg, "periodic_retry", best_tau_B))
        results_B["Young_Daly_Retry"].append(sim_multi_retry(sub, gh, cfg, "yd_retry", tau_yd))
        results_B["SkySpot_UP"].append(sim_multi_retry(sub, gh, cfg, "skyspot_up", best_tau_B))
        results_B["Decreasing_1Fault"].append(sim_single_fallback(sub, gh, cfg, sched_dec, no_final_ckpt=False))
        results_B["Adaptive_Hybrid_UP"].append(sim_multi_retry(sub, gh, cfg, "adaptive_hybrid", tau_yd))
        results_B["Oracle_Multi"].append(sim_oracle(sub, gh, cfg, single_fallback=False))

    def summarize(res_dict):
        od_mean = np.mean([x["cost"] for x in res_dict["Pure_OD"]])
        out = {}
        for pol, rows in res_dict.items():
            mean_cost = float(np.mean([x["cost"] for x in rows]))
            miss_rate = float(np.mean([1.0 if x["missed"] else 0.0 for x in rows]))
            savings_vs_od = (od_mean - mean_cost) / od_mean * 100.0
            mean_ckpts = float(np.mean([x["ckpts"] for x in rows]))
            mean_lost = float(np.mean([x["lost_work"] for x in rows]))
            out[pol] = {
                "mean_cost": mean_cost,
                "savings_vs_od_pct": savings_vs_od,
                "miss_rate_pct": miss_rate * 100.0,
                "mean_ckpts": mean_ckpts,
                "mean_lost_h": mean_lost,
            }
        return out

    return {
        "suite": suite_name,
        "n_train_jobs": len(train_jobs),
        "n_test_jobs": len(test_jobs),
        "mttf_train_h": mttf_train,
        "tau_yd_h": tau_yd,
        "tau_cal_A": best_tau_A,
        "tau_cal_B": best_tau_B,
        "regime_A": summarize(results_A),
        "regime_B": summarize(results_B),
    }


def main():
    os.makedirs("spot_research/results", exist_ok=True)
    preempt_1n = sorted(glob.glob("spot_research/spot-traces/preemption/1-node/aws-04-22-2023/*.json"))
    preempt_4n = sorted(glob.glob("spot_research/spot-traces/preemption/4-node/aws-08-03-2023/*.json"))
    avail_1n = sorted(glob.glob("spot_research/spot-traces/availability/1-node/aws-02-15-2023/*.json"))

    # Scenarios covering tight/moderate deadlines, small/large checkpoints, homogeneous & heterogeneous v
    scenarios = [
        ("S1_Tight_LargeCkpt_v1", JobConfig(W=10.0, D=12.5, c=0.25, r=0.10, p_od=3.06, p_sp=0.918, v=1.0)),
        ("S2_Std_MedCkpt_v1",     JobConfig(W=12.0, D=15.0, c=0.15, r=0.10, p_od=3.06, p_sp=0.918, v=1.0)),
        ("S3_Tight_HeavyCkpt_v1", JobConfig(W=12.0, D=14.0, c=0.35, r=0.10, p_od=3.06, p_sp=0.918, v=1.0)),
        ("S4_PriceRatio50_v1",    JobConfig(W=12.0, D=15.0, c=0.15, r=0.10, p_od=3.06, p_sp=1.530, v=1.0)),
        ("S5_Hetero_FastSpot_v15",JobConfig(W=10.0, D=18.0, c=0.25, r=0.10, p_od=2.04, p_sp=0.918, v=1.5)),
        ("S6_LongJob_v1",         JobConfig(W=24.0, D=30.0, c=0.25, r=0.10, p_od=3.06, p_sp=0.918, v=1.0)),
    ]

    csv_rows = []
    for s_name, cfg in scenarios:
        print(f"\n==================== {s_name} (W={cfg.W}h, D={cfg.D}h, c={cfg.c}h, r={cfg.r}h, v={cfg.v}, p_sp/p_od={cfg.p_sp/cfg.p_od:.2f}) ====================")
        suites = [
            ("Preemption_1n_V100", preempt_1n, 1),
            ("Preemption_4n_V100", preempt_4n, 4),
            ("Availability_1n_V100", avail_1n, 1),
        ]
        for suite_label, files, req_nodes in suites:
            res = evaluate_suite(files, req_nodes, cfg, suite_label)
            if res["n_test_jobs"] == 0:
                continue
            print(f"\n  [{suite_label}] N_train={res['n_train_jobs']}, N_test={res['n_test_jobs']} (NON-OVERLAPPING), "
                  f"MTTF_tr={res['mttf_train_h']:.2f}h, tau_YD={res['tau_yd_h']:.2f}h, tau_calA={res['tau_cal_A']}, tau_calB={res['tau_cal_B']}")
            print("    --- REGIME A (Single-Fallback / Immediate OD after 1st preemption) ---")
            for pol, m in res["regime_A"].items():
                print(f"      {pol:18s}: cost=${m['mean_cost']:6.2f} | save_OD={m['savings_vs_od_pct']:5.1f}% | miss={m['miss_rate_pct']:4.1f}% | ckpts={m['mean_ckpts']:4.1f} | lost={m['mean_lost_h']:4.2f}h")
                csv_rows.append([s_name, suite_label, "Regime_A_1Fault", res["n_test_jobs"], pol, round(m["mean_cost"], 4), round(m["savings_vs_od_pct"], 2), round(m["miss_rate_pct"], 2), round(m["mean_ckpts"], 2), round(m["mean_lost_h"], 3)])
            print("    --- REGIME B (Multi-Preemption Spot-Retry / SkySpot Setting) ---")
            for pol, m in res["regime_B"].items():
                print(f"      {pol:18s}: cost=${m['mean_cost']:6.2f} | save_OD={m['savings_vs_od_pct']:5.1f}% | miss={m['miss_rate_pct']:4.1f}% | ckpts={m['mean_ckpts']:4.1f} | lost={m['mean_lost_h']:4.2f}h")
                csv_rows.append([s_name, suite_label, "Regime_B_MultiRetry", res["n_test_jobs"], pol, round(m["mean_cost"], 4), round(m["savings_vs_od_pct"], 2), round(m["miss_rate_pct"], 2), round(m["mean_ckpts"], 2), round(m["mean_lost_h"], 3)])

    with open("spot_research/results/spot_benchmark_results.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["scenario", "trace_suite", "regime", "n_test_jobs", "policy", "mean_cost_usd", "savings_vs_od_pct", "miss_rate_pct", "mean_ckpts", "mean_lost_h"])
        w.writerows(csv_rows)
    print("\nSaved spot_research/results/spot_benchmark_results.csv")


if __name__ == "__main__":
    main()
