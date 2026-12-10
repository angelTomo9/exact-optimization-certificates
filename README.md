# Exact Optimization Certificates: Polyhedral TSP, Dependency-Constrained Caching (RPL) & Two-Stage Adjustable Robust Optimization

**Author:** Angel Moreno Gutierrez  
**ORCID:** [0009-0007-3643-4328](https://orcid.org/0009-0007-3643-4328)

This repository collects formally proved theoretical results and **exact rational computational certificates** (zero floating-point error, using Python's `fractions.Fraction` and exact modular linear algebra) across three areas of mathematical optimization and algorithms:

1. **Symmetric Traveling Salesman Problem ($\operatorname{STSP}$) Polyhedral Theory:** exact primal-dual closure $\operatorname{LP} = \operatorname{OPT} = 58$ and exact face dimension $\dim(F) = 598$ on the $k=4$ Boyd–Sebő weighted donut ($n=40$), comb-ceiling breaking ($\operatorname{LP}=56 \to 57$), and exact 2-cut closure of the infinite odd Held–Karp $\frac{4}{3}$-gap family $G_k$.
2. **Online Dependency-Constrained Caching (Rent-Passing Landlord — RPL):** exact rational potential verification ($\Delta\Phi \le 0$, Young's competitive bound) on general DAGs and an exact event-driven $O(|P_t|(H + \log N))$ algorithm for rooted prefix forests (e.g., multi-tenant LLM KV-cache trees).
3. **Two-Stage Adjustable Robust Optimization (ARO) & Linear Decision Rules (LDR):** structural monotonicity of initial exposure under adaptability, capital efficiency ($\text{ROC}$) divergence under correlated uncertainty, exact financing regimes, and 2D GPU-TSRFP exact LDR gap certificates.

---

## 1. Polyhedral Certificates for the Symmetric TSP (`tsp_polyhedral_certificates/`)

| Artifact | Scope & Key Result | Verification |
|---|---|---|
| [`kdonut4_exact_lp58/`](tsp_polyhedral_certificates/kdonut4_exact_lp58/) | **$k=4$ Boyd–Sebő weighted donut ($n=40$, $D_4 \times C_2$):** exact dual closure **$\operatorname{LP} = \operatorname{OPT} = 58$** via lifted inequality $d_{\text{lift}}^\top x \ge 24$, 51 witness tours, 12 exact OPP DP reductions, and **exact face dimension $\dim(F) = 598$** (599 independent tight tours + 181 orthogonal homogeneous equations over $\mathbb{Z}$). | `verificar_certificados_4donut.py` + `certificado_4donut_datos.json` (15s exact verification) |
| [`kdonut4_amax_certificates/`](tsp_polyhedral_certificates/kdonut4_amax_certificates/TEOREMA_KDONUT4_AMAX.md) | **$k=4$ Boyd–Sebő donut — comb ceiling & $a_{\max}$:** proves $\operatorname{LP}(\text{SEP}+32\text{ combs})=56$, $\operatorname{LP}(\text{SEP}+a_{\max})=56$, **$\operatorname{LP}(\text{SEP}+56\text{ combs}+a_{\max})=57$**, and symmetric optimal face dimension $= 4$. | 4 exact rational Python certificates (`fractions.Fraction` + exact Stoer–Wagner min-cut) |
| [`cierre_exacto_tsp_Gk.md`](tsp_polyhedral_certificates/cierre_exacto_tsp_Gk.md) | **Infinite odd family $G_k$ ($k \ge 3$, $n=3(k+1)$):** exact analytical dual certificate closing $\operatorname{LP} = \operatorname{OPT}(G_k) = 4k+2$ using only **two** classical Path (PWB) inequalities with weights $\frac{1}{2}$. | Edge-by-edge analytical proof + verified for $k \in \{5,7,9,11,13\}$ |
| [`INFORME_N18_SEPARACION_21_ORBITAS.md`](tsp_polyhedral_certificates/INFORME_N18_SEPARACION_21_ORBITAS.md) | Exact orbit-space separation analysis ($n=18$, 21 edge orbits). | Analytical & exact rational verification |
| [`Teorema_familia_Cm_TSP.pdf`](tsp_polyhedral_certificates/Teorema_familia_Cm_TSP.pdf) | Exact TSP theorem for the $C_m$ family. | Formal PDF write-up |

```bash
# Reproduce exact LP = OPT = 58 and dim(F) = 598 on the 4-donut:
python tsp_polyhedral_certificates/kdonut4_exact_lp58/verificar_certificados_4donut.py
```

---

## 2. Online Dependency-Constrained Caching: Rent-Passing Landlord (`rpl_dependency_caching/`)

| Artifact | Scope & Key Result | Verification |
|---|---|---|
| [`rpl_reference.py`](rpl_dependency_caching/rpl_reference.py) | Reference implementation and exact-rational (`fractions.Fraction`) Young-potential verifier for **Rent-Passing Landlord (RPL)** on general DAGs. | **2,696 exact runs, 93,868 events, 0 violations** of $\Delta\Phi \le 0$ and competitive ratio $\le \frac{k}{k-h+1}$ |
| [`rpl_fast_forest.py`](rpl_dependency_caching/rpl_fast_forest.py) | Event-driven exact `FastRPLForest` achieving **$O(|P_t|(H + \log N))$** amortized time per request on rooted prefix forests (multi-tenant LLM KV-cache structure). | Differential oracle against `rpl_reference.py`: **497 forests, 0 mismatches** in exact `Fraction` arithmetic |

```bash
python rpl_dependency_caching/rpl_reference.py
python rpl_dependency_caching/rpl_fast_forest.py
```

---

## 3. Two-Stage Adjustable Robust Optimization (`robust_sequential_optimization/`)

| Artifact | Scope & Key Result |
|---|---|
| [`gpu_tsrfp_2d/verify_gpu_tsrfp_2d.py`](robust_sequential_optimization/gpu_tsrfp_2d/verify_gpu_tsrfp_2d.py) | **2D Canonical GPU-TSRFP model:** exact Two-Phase Simplex in `fractions.Fraction` verifying Static, Adaptable, and Linear Decision Rule (LDR) policies, 7-multiplier dual certificates, degenerate optimal faces, and exact maximum LDR gap $\frac{\lambda_A}{\lambda_{\text{LDR}}} = \frac{2264}{2109}$ ($+7.3495\%$) at $\Gamma_c = \frac{521}{273}$. |
| [`nota_arbitraje_multinivel.md`](robust_sequential_optimization/nota_arbitraje_multinivel.md) | Triangular cycle $A \to B \to C \to A$ with observable multilevel order-book uncertainty: exact gap $\Delta V = \frac{9}{47}$, exact survival under common/asymmetric fees, and Helly superlevel characterization in $\mathbb{R}$. |
| [`monotonicidad_exposicion_adaptabilidad.md`](robust_sequential_optimization/monotonicidad_exposicion_adaptabilidad.md) | Scalar two-stage robust model: proves $H(x) = G(x)$ on $[0, x_S^+]$, strict expansion $x_A^* > x_S^+$ whenever $V_A > V_S$, strong-convexity and lateral-derivative bounds, and exact two-book realization ($\Delta V = \frac{11}{240}$). |
| [`nota_eficiencia_capital_mn_v1_1.md`](robust_sequential_optimization/nota_eficiencia_capital_mn_v1_1.md) | Two parallel routes with shared capital $Q$ and linear financing $\rho\,C(x)$: proves rectangular uncertainty cannot reduce committed capital, while correlated uncertainty yields $\text{ROC}_A / \text{ROC}_S \to +\infty$ ($\mathcal{M}_n$, $\mathcal{M}_n^{(1/20)}$), three exact financing regimes separated by $\rho^*(n) = \frac{4}{50+11n}$, and an impossibility bound under bounded resources. |

---

## License

Released under the [MIT License](LICENSE).
