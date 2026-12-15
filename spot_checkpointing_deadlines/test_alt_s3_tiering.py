#!/usr/bin/env python3
"""First quantitative refutation test for ONE alternative mathematical opportunity (Block F):
Optimal S3 Multi-Tier Storage Selection & Lifecycle vs AWS S3 Intelligent-Tiering
using verified AWS S3 us-east-1 list prices (Dec 2026).
"""
import numpy as np

# Verified AWS S3 us-east-1 list prices (Dec 2026, aws.amazon.com/s3/pricing)
P_STD = 0.023        # $/GB-month
P_IA  = 0.0125       # $/GB-month, 128KB min, 30d min, $0.01/GB retrieval, $0.001/1k GET
P_GIR = 0.004        # $/GB-month, 128KB min, 90d min, $0.03/GB retrieval, $0.01/1k GET
P_IT_MON = 0.0025 / 1000.0  # $/object-month for objects >= 128 KB
RET_IA = 0.01        # $/GB
RET_GIR = 0.03       # $/GB
GET_STD = 0.0004 / 1000.0
GET_IA  = 0.001 / 1000.0
GET_GIR = 0.01 / 1000.0
MIN_KB = 128.0
GB_PER_KB = 1.0 / (1024.0 * 1024.0)

def monthly_cost_per_object(size_kb: float, reads_per_mo: float, tier: str, avg_lifetime_mo: float = 12.0) -> float:
    size_gb = size_kb * GB_PER_KB
    bill_gb = max(size_kb, MIN_KB) * GB_PER_KB
    if tier == "Standard":
        return size_gb * P_STD + reads_per_mo * GET_STD
    elif tier == "Standard-IA":
        # Amortize 30-day min duration penalty if lifetime < 1 mo
        dur_factor = max(1.0, 1.0 / avg_lifetime_mo)
        return bill_gb * P_IA * dur_factor + reads_per_mo * (size_gb * RET_IA + GET_IA)
    elif tier == "Glacier-IR":
        dur_factor = max(1.0, 3.0 / avg_lifetime_mo)
        return bill_gb * P_GIR * dur_factor + reads_per_mo * (size_gb * RET_GIR + GET_GIR)
    elif tier == "Intelligent-Tiering":
        # Objects < 128 KB stay at Standard rate, $0 monitoring
        if size_kb < MIN_KB:
            return size_gb * P_STD + reads_per_mo * GET_STD
        # Under Poisson read rate lambda (reads/month):
        # IT transitions to IA after 30d (1 mo) unread -> steady-state fraction in FA vs IA vs AIA:
        # P(unread >= 1 mo) = exp(-lambda), P(unread >= 3 mo) = exp(-3*lambda)
        # Exact stationary time fractions in FA, IA, AIA for Poisson(lambda) access:
        # E[time in FA per inter-arrival] = (1 - exp(-lam))/lam
        # E[time in IA per inter-arrival] = (exp(-lam) - exp(-3*lam))/lam
        # E[time in AIA per inter-arrival] = exp(-3*lam)/lam
        if reads_per_mo < 1e-9:
            f_fa, f_ia, f_aia = 0.0, 0.0, 1.0
        else:
            lam = reads_per_mo
            f_fa = 1.0 - np.exp(-lam)
            f_ia = np.exp(-lam) - np.exp(-3.0 * lam)
            f_aia = np.exp(-3.0 * lam)
        eff_rate = f_fa * P_STD + f_ia * P_IA + f_aia * P_GIR
        return size_gb * eff_rate + P_IT_MON + reads_per_mo * GET_STD
    raise ValueError(tier)

# Test 4 realistic enterprise bucket profiles (10M objects each):
# Profile 1: Mixed analytics / data lake (lognormal sizes median 512 KB, cold skewed reads)
# Profile 2: Small-to-medium media/documents (150 KB - 500 KB, cold: 0.05 reads/mo -> IT monitoring fee distortion!)
# Profile 3: Large Parquet/ML artifacts (10 MB - 100 MB, mixed hot/cold)
# Profile 4: IoT/Logs tiny objects (10 KB - 100 KB, cold -> below 128 KB IT floor, compaction opportunity!)
rng = np.random.default_rng(42)
N = 50_000

profiles = {
    "P1_Mixed_DataLake": (
        np.exp(rng.normal(np.log(512.0), 1.8, N)),        # KB
        rng.choice([0.0, 0.02, 0.1, 1.0, 5.0], N, p=[0.40, 0.25, 0.15, 0.12, 0.08]),
    ),
    "P2_SmallMed_150_500KB_Cold": (
        rng.uniform(150.0, 500.0, N),
        rng.choice([0.0, 0.02, 0.1, 0.5], N, p=[0.50, 0.30, 0.15, 0.05]),
    ),
    "P3_Large_Parquet_ML_10_100MB": (
        rng.uniform(10_240.0, 102_400.0, N),
        rng.choice([0.0, 0.05, 0.2, 2.0], N, p=[0.45, 0.25, 0.15, 0.15]),
    ),
    "P4_Tiny_Objects_10_100KB_Cold": (
        rng.uniform(10.0, 100.0, N),
        rng.choice([0.0, 0.01, 0.05, 0.5], N, p=[0.60, 0.25, 0.10, 0.05]),
    ),
}

print("=== ALTERNATIVE OPPORTUNITY REFUTATION TEST: S3 MULTI-TIER STORAGE (us-east-1) ===")
for name, (sizes, reads) in profiles.items():
    c_std = sum(monthly_cost_per_object(s, r, "Standard") for s, r in zip(sizes, reads))
    c_it  = sum(monthly_cost_per_object(s, r, "Intelligent-Tiering") for s, r in zip(sizes, reads))
    c_ia  = sum(monthly_cost_per_object(s, r, "Standard-IA") for s, r in zip(sizes, reads))
    c_gir = sum(monthly_cost_per_object(s, r, "Glacier-IR") for s, r in zip(sizes, reads))
    # Simple AWS native lifecycle baseline: objects >= 128 KB -> IT, < 128 KB -> Standard (same as IT!)
    # Oracle per-object static optimal tier (knowing exact lambda & size):
    c_opt = sum(min(monthly_cost_per_object(s, r, t) for t in ("Standard", "Standard-IA", "Glacier-IR", "Intelligent-Tiering"))
                for s, r in zip(sizes, reads))
    best_native = min(c_std, c_it, c_ia, c_gir)
    best_native_name = ["Standard", "Intelligent-Tiering", "Standard-IA", "Glacier-IR"][int(np.argmin([c_std, c_it, c_ia, c_gir]))]
    gap_vs_it = (c_it - c_opt) / c_it * 100.0
    gap_vs_best = (best_native - c_opt) / best_native * 100.0
    # Also compute break-even object size where Glacier-IR beats IT for cold objects (reads=0):
    # size_gb * 0.004 < size_gb * 0.004 + 0.0025/1000 -> ALWAYS cheaper by $0.0025/1k!
    # Relative saving on a 256 KB cold object:
    # IT cost = (256/1048576)*0.004 + 0.0000025 = 0.000000976 + 0.0000025 = 0.000003476
    # GIR cost = 0.000000976 -> 71.9% cheaper!
    print(f"\n[{name}] (mean size={np.mean(sizes):.0f} KB, total={np.sum(sizes)*GB_PER_KB:.1f} GB)")
    print(f"  Standard=${c_std:.2f} | IT=${c_it:.2f} | Std-IA=${c_ia:.2f} | Glacier-IR=${c_gir:.2f}")
    print(f"  Best single native class: {best_native_name} (${best_native:.2f}) | Per-object Oracle: ${c_opt:.2f}")
    print(f"  Oracle saving vs IT: {gap_vs_it:.1f}% | Oracle saving vs best single native class: {gap_vs_best:.1f}%")
    if name == "P4_Tiny_Objects_10_100KB_Cold":
        # Compaction test: bundling tiny cold objects into 10 MB archives in Glacier-IR
        tot_gb = np.sum(sizes) * GB_PER_KB
        c_compact = tot_gb * P_GIR + np.sum(reads) * (np.mean(sizes) * GB_PER_KB * RET_GIR)
        print(f"  [Compaction into 10MB Glacier-IR bundles] Est. cost=${c_compact:.2f} ({(best_native-c_compact)/best_native*100:.1f}% vs best native, excl. compaction compute/index overhead)")
