# Exact Optimization Certificates: Polyhedral TSP, Dependency-Constrained Caching (RPL) & Two-Stage Adjustable Robust Optimization

**Author:** Angel Moreno Gutierrez  
**ORCID:** [0009-0007-3643-4328](https://orcid.org/0009-0007-3643-4328)

This repository collects formally proved theoretical results, technical reports, and **exact rational computational certificates** (zero floating-point error, using Python's `fractions.Fraction` and exact modular linear algebra) across five areas of mathematical optimization and online/systems algorithms:

1. **Symmetric Traveling Salesman Problem ($\operatorname{STSP}$) Polyhedral Theory:** exact primal-dual closure $\operatorname{LP} = \operatorname{OPT}$ on the Boyd–Sebő weighted $k$-donuts for $k = 4, 5, 6, 7, 8, 9$ (up to $n = 180$, $16{,}110$ edges), exact face dimension $\dim(F) = 598$ on $c(4)$, an explicit counterexample at $c(11)$ ($n = 264$) establishing the $3k - 7$ threshold, and exact 2-cut closure of the infinite odd Held–Karp $\frac{4}{3}$-gap family $G_k$.
2. **Online Dependency-Constrained Caching (Rent-Passing Landlord — RPL):** formal 10-page technical report (PDF), exact rational Young-potential verification on general DAGs, an exact event-driven $O(|P_t|(H + \log N))$ engine for rooted prefix forests (plus [`v1.1`](rpl_dependency_caching/rpl_fast_forest_v1_1.py) exact forest audit), and a Mooncake FAST'25 real-trace benchmark (`v1.0-frozen`).
3. **Two-Stage Adjustable Robust Optimization (ARO), LDR, Piecewise Affine Decision Rules (PADR) & MIN-MO-HINGES:** structural monotonicity of initial exposure, capital efficiency ($\text{ROC}$) divergence under correlated uncertainty, exact 2D/3D/4D GPU-TSRFP PADR certificates, breakpoint elimination, exact $K^*_{\text{MO}}$ dual lower bounds, and the **Infinite Uniform Clutter Family Theorem $\mathcal{T}_n = \binom{[n]}{n-1}$ ($\forall n \ge 4$, exact integrality gap $2 - \frac{2}{n} \to 2$ in fixed $d = 3$)** alongside exact certificates for $J_3$, closing-cut $\{0,4\}$, and $\mathcal{T}_4 \dots \mathcal{T}_7$.
4. **Bicriteria 2-Color Bin Packing (`bicriteria_bin_packing/`):** complete real-length proof establishing exact minimality at **11 items** for unsupported Pareto-efficient points, complete combinatorial characterization **C1–C4**, **Ronda 9 Joint Bound Theorem** giving exact $(n, M, r)$ feasibility, exact formula $R(n, M)$, and $\sup b_{\mathrm S}/b^\star = 3/2$ with dual independent pure-Python exact verifiers and SHA-256 manifest.
5. **Deadline-Constrained Adaptive Checkpointing on Heterogeneous Spot Instances (`spot_checkpointing_deadlines/`):** closed-form recurrence $X_i = v X_{i-1} + S - ic$, exact phase transition at $S_{\mathrm{crit}} = \frac{v}{v-1}c$, $A_{\max}/P_{\max} \to 2$ homogeneous capacity dominance, $\Theta(W)$ vs. $\Theta(\log W)$ checkpoint-count separation, exact rational verifier `verify_blocks_bc.py`, and chronological 50/50 out-of-sample audit on `skypilot-org/spot-traces`.

---

## 1. Polyhedral Certificates for the Symmetric TSP (`tsp_polyhedral_certificates/`)

| Artifact | Scope & Key Result | Verification |
|---|---|---|
| [`kdonuts_k5_to_k9_general/`](tsp_polyhedral_certificates/kdonuts_k5_to_k9_general/) | **Boyd–Sebő $k$-donuts ($k = 5, 6, 7, 8, 9$ + $c(11)$ counterexample):** exact LP=OPT dual closure for $c(5)=92$, $c(6)=134$, $c(7)=184$, $c(8)=242$, $c(9)=308$ ($n=180$, $16{,}110$ edges) with exact $\beta_{\min}(k) \in \{8, 12, 14, 18, 20\}$, plus an explicit tour in $c(11)$ ($n=264$) refuting $\beta_{\min}(k) = \beta_{\text{match}}(k)$ and proving $\beta_{\min}(11) = 26 = 3k - 7$. | `certificar_k5_k6_k7_k8.py`, `certificar_c9_y_teorema_general.py` + frozen JSON certificates & logs |
| [`kdonuts_c4_to_c11_exact/`](tsp_polyhedral_certificates/kdonuts_c4_to_c11_exact/) | **Unified standalone $c(4)\dots c(11)$ exact package:** self-contained zero-dependency pure-Python exact rational verifier reconstructing and checking all certificates from $c(4)$ to $c(11)$. | `src/verificar_paquete_kdonuts.py` + frozen JSON/TXT outputs |
| [`kdonut4_exact_lp58/`](tsp_polyhedral_certificates/kdonut4_exact_lp58/) | **$k=4$ Boyd–Sebő weighted donut ($n=40$, $D_4 \times C_2$):** exact dual closure **$\operatorname{LP} = \operatorname{OPT} = 58$** via lifted inequality $d_{\text{lift}}^\top x \ge 24$, 51 witness tours, 12 exact OPP DP reductions, and **exact face dimension $\dim(F) = 598$** (599 independent tight tours + 181 orthogonal homogeneous equations over $\mathbb{Z}$). | `verificar_certificados_4donut.py` + `certificado_4donut_datos.json` |
| [`kdonut4_amax_certificates/`](tsp_polyhedral_certificates/kdonut4_amax_certificates/TEOREMA_KDONUT4_AMAX.md) | **$k=4$ Boyd–Sebő donut — comb ceiling & $a_{\max}$:** proves $\operatorname{LP}(\text{SEP}+32\text{ combs})=56$, $\operatorname{LP}(\text{SEP}+a_{\max})=56$, **$\operatorname{LP}(\text{SEP}+56\text{ combs}+a_{\max})=57$**, and symmetric optimal face dimension $= 4$. | 4 exact rational Python certificates (`fractions.Fraction` + Stoer–Wagner min-cut) |
| [`cierre_exacto_tsp_Gk.md`](tsp_polyhedral_certificates/cierre_exacto_tsp_Gk.md) | **Infinite odd family $G_k$ ($k \ge 3$, $n=3(k+1)$):** exact analytical dual certificate closing $\operatorname{LP} = \operatorname{OPT}(G_k) = 4k+2$ using only **two** classical Path (PWB) inequalities with weights $\frac{1}{2}$. | Edge-by-edge analytical proof + verified for $k \in \{5,7,9,11,13\}$ |
| [`INFORME_N18_SEPARACION_21_ORBITAS.md`](tsp_polyhedral_certificates/INFORME_N18_SEPARACION_21_ORBITAS.md) | Exact orbit-space separation analysis ($n=18$, 21 edge orbits). | Analytical & exact rational verification |
| [`Teorema_familia_Cm_TSP.pdf`](tsp_polyhedral_certificates/Teorema_familia_Cm_TSP.pdf) | Exact TSP theorem for the $C_m$ family. | Formal PDF write-up |

---

## 2. Online Dependency-Constrained Caching: Rent-Passing Landlord (`rpl_dependency_caching/`)

| Artifact | Scope & Key Result | Verification |
|---|---|---|
| [`rpl_deterministic_technical_report.pdf`](rpl_dependency_caching/rpl_deterministic_technical_report.pdf) | **Formal Technical Report (PDF):** complete mathematical analysis of deterministic RPL on DAGs, Young potential proof, $O(|P_t|(H + \log N))$ forest data structure, and Mooncake FAST'25 empirical evaluation. | Companion reproducibility manifest: [`readme_reproducibility.md`](rpl_dependency_caching/readme_reproducibility.md) |
| [`rpl_reference.py`](rpl_dependency_caching/rpl_reference.py) | Reference implementation and exact-rational (`fractions.Fraction`) Young-potential verifier for **Rent-Passing Landlord (RPL)** on general DAGs. | **2,696 exact runs, 93,868 events, 0 violations** of $\Delta\Phi \le 0$ and competitive ratio $\le \frac{k}{k-h+1}$ |
| [`rpl_fast_forest.py`](rpl_dependency_caching/rpl_fast_forest.py) | Event-driven exact `FastRPLForest` achieving **$O(|P_t|(H + \log N))$** amortized time per request on rooted prefix forests (multi-tenant LLM KV-cache structure). | Differential oracle against `rpl_reference.py`: **497 forests, 0 mismatches** in exact `Fraction` arithmetic |
| [`rpl_fast_forest_v1_1.py`](rpl_dependency_caching/rpl_fast_forest_v1_1.py) | **RPL Fast Forest v1.1 (exact `children_res` invariance & audit fix):** updated event-driven prefix-forest implementation with full closure audit in [`rpl_cierre_definitivo_auditoria_children_res.md`](rpl_dependency_caching/rpl_cierre_definitivo_auditoria_children_res.md). | Full v1.1 exact verification suite (`0` mismatches) |
| [`mooncake_benchmark.py`](rpl_dependency_caching/mooncake_benchmark.py) | `CompactFastRPLForest` (bounded periodic heap compaction) + full benchmark suite on official Mooncake FAST'25 LLM KV-cache traces. | Frozen SHA-256 manifest in `readme_reproducibility.md` |

---

## 3. Two-Stage Adjustable Robust Optimization & PADR (`robust_sequential_optimization/`)

| Artifact | Scope & Key Result |
|---|---|
| [`min_mo_hinges/`](robust_sequential_optimization/min_mo_hinges/TEOREMA_INFINITO_TN_GAP_2.md) | **MIN-MO-HINGES — Infinite Family Theorem $\mathcal{T}_n = \binom{[n]}{n-1}$ ($\forall n \ge 4$, $\operatorname{gap} = 2 - \frac{2}{n} \to 2$ in fixed $d = 3$ on $\mathcal{U}_{5/2}$):** standalone zero-float symbolic $\mathbb{Q}(\lambda)$ + Bernstein dual verifier [`verify_tn_infinite_theorem.py`](robust_sequential_optimization/min_mo_hinges/verify_tn_infinite_theorem.py), plus exact `Fraction` primal/dual certificates for $J_3$ (`gap 6/5`), closing-cut $\{0,4\}$ (`gap 4/3`), and uniform clutters $\mathcal{T}_4$ (`3/2`), $\mathcal{T}_5$ (`8/5`), $\mathcal{T}_6$ (`5/3`), $\mathcal{T}_7$ (`12/7`). |
| [`gpu_tsrfp_padr/verify_dual_cut_kmo.py`](robust_sequential_optimization/gpu_tsrfp_padr/verify_dual_cut_kmo.py) | **Exact $K^*_{\text{MO}}$ Dual Cut Verifier:** zero-float exact rational dual-cut verification across $K^*_{\text{MO}}$ instances. |
| [`gpu_tsrfp_padr/audit_nonmatroid_u_gamma.py`](robust_sequential_optimization/gpu_tsrfp_padr/audit_nonmatroid_u_gamma.py) | **Non-Matroid Structural Audit over $\mathcal{U}_\Gamma$:** exact computational audit of non-matroidal extremal obstruction structure under budgeted uncertainty. |
| [`gpu_tsrfp_padr/verify_gpu_tsrfp_2d.py`](robust_sequential_optimization/gpu_tsrfp_padr/verify_gpu_tsrfp_2d.py) | **2D Canonical GPU-TSRFP:** exact Two-Phase Simplex in `fractions.Fraction` verifying Static, Adaptable, and LDR policies, 7-multiplier dual certificates, degenerate optimal faces, and exact maximum LDR gap $\frac{\lambda_A}{\lambda_{\text{LDR}}} = \frac{2264}{2109}$ ($+7.3495\%$) at $\Gamma_c = \frac{521}{273}$. |
| [`gpu_tsrfp_padr/verify_padr_multitier.py`](robust_sequential_optimization/gpu_tsrfp_padr/verify_padr_multitier.py) | **Exact PADR-1 ($L=2, 3$):** exact Cramer vertex enumeration on $U_{5/2}$, oblique PADR-1 primal/dual certificates, and exact comparison against LDR and axis-aligned splits. |
| [`gpu_tsrfp_padr/verify_breakpoint_elimination.py`](robust_sequential_optimization/gpu_tsrfp_padr/verify_breakpoint_elimination.py) | **Breakpoint Elimination Theory:** Prefix Saturation Theorem ($L=2,3,4$), refutation of pure saturation necessity, exact non-additivity counterexample (14-multiplier dual), and $L=4$ parametric family. |
| [`gpu_tsrfp_padr/verify_kmo_complete.py`](robust_sequential_optimization/gpu_tsrfp_padr/verify_kmo_complete.py) | **Exact $K^*_{\text{MO}}$ Lower Bounds:** 15 exact rational dual certificates proving $K^*_{\text{MO}} = 1, 2, 3$ across $L=3, 4$ merit-order robust policies. |
| [`nota_arbitraje_multinivel.md`](robust_sequential_optimization/nota_arbitraje_multinivel.md) | Triangular cycle $A \to B \to C \to A$ with observable multilevel order-book uncertainty: exact gap $\Delta V = \frac{9}{47}$, fee survival, and Helly superlevel characterization in $\mathbb{R}$. |
| [`monotonicidad_exposicion_adaptabilidad.md`](robust_sequential_optimization/monotonicidad_exposicion_adaptabilidad.md) | Scalar two-stage robust model: proves $H(x) = G(x)$ on $[0, x_S^+]$, strict expansion $x_A^* > x_S^+$ whenever $V_A > V_S$, strong-convexity and lateral-derivative bounds, and exact two-book realization ($\Delta V = \frac{11}{240}$). |
| [`nota_eficiencia_capital_mn_v1_1.md`](robust_sequential_optimization/nota_eficiencia_capital_mn_v1_1.md) | Two parallel routes with shared capital $Q$ and linear financing $\rho\,C(x)$: rectangular vs. correlated uncertainty, $\text{ROC}_A / \text{ROC}_S \to +\infty$ ($\mathcal{M}_n$, $\mathcal{M}_n^{(1/20)}$), three exact financing regimes separated by $\rho^*(n) = \frac{4}{50+11n}$, and bounded-resource impossibility theorem. |

---

## 4. Bicriteria 2-Color Bin Packing (`bicriteria_bin_packing/`)

| Artifact | Scope & Key Result | Verification |
|---|---|---|
| [`teorema_11_piezas_informe.pdf`](bicriteria_bin_packing/teorema_11_piezas/teorema_11_piezas_informe.pdf) / [`.tex`](bicriteria_bin_packing/teorema_11_piezas/teorema_11_piezas_informe.tex) | **11-Piece Minimality & C1–C4 Characterization:** proves for arbitrary positive real lengths that $\le 10$ items always admit a fully supported convex Pareto frontier, constructs the canonical $L=11$ witness `[(7,0),(6,3),(5,5)]`, establishes exact necessary-and-sufficient conditions **C1–C4**, refines the parametric family to $3b > L,\, a + 2b \le L,\, 2a + 2b > L$, and proves the exact two-color BPPMCF equivalence. | [`verify_11piece_exact_fraction.py`](bicriteria_bin_packing/teorema_11_piezas/verify_11piece_exact_fraction.py) (`stdlib` exact `Fraction`, zero floats) + [`verify_11piece_theorem.py`](bicriteria_bin_packing/teorema_11_piezas/verify_11piece_theorem.py) (`HiGHS` MILP) + [`certificates_tables.json`](bicriteria_bin_packing/teorema_11_piezas/certificates_tables.json) |
| [`teorema_corte_bicriterio_cierre_r9.pdf`](bicriteria_bin_packing/teorema_corte_bicriterio_r9/paper/teorema_corte_bicriterio_cierre_r9.pdf) / [`.tex`](bicriteria_bin_packing/teorema_corte_bicriterio_r9/paper/teorema_corte_bicriterio_cierre_r9.tex) | **Joint Bound Theorem (Ronda 9 Closure):** exact feasible $(n, M, r)$ region ($M \ge 2r+1$, $n \ge \max\{5r+6,\, 2M+r+2\}$), closed-form maximum $R(n, M)$, exact $\max b_{\mathrm S}/b^\star$ formula, and unattained supremum **$\sup b_{\mathrm S}/b^\star = 3/2$**. | Dual independent exact pure-Python verifiers ([`verify_integrity.py`](bicriteria_bin_packing/teorema_corte_bicriterio_r9/verifiers/verify_integrity.py), `dot_verifica_r8.py`, `gemini_exact_dp_verifier.py`) + [`SHA256SUMS.txt`](bicriteria_bin_packing/teorema_corte_bicriterio_r9/SHA256SUMS.txt) |

---

## 5. Deadline-Constrained Adaptive Checkpointing on Spot Instances (`spot_checkpointing_deadlines/`)

| Artifact | Scope & Key Result | Verification |
|---|---|---|
| [`spot_checkpointing_ronda3_informe.pdf`](spot_checkpointing_deadlines/spot_checkpointing_ronda3_informe.pdf) / [`.tex`](spot_checkpointing_deadlines/spot_checkpointing_ronda3_informe.tex) | **Heterogeneous Spot Checkpointing & Phase Transition:** closes homogeneous $A(n) - P(n) = \frac{c(n-1)(n-2)}{2}$ ($A_{\max}/P_{\max} \to 2$), exact heterogeneous recurrence $X_i = v X_{i-1} + S - ic$ with phase transition at $S_{\mathrm{crit}} = \frac{v}{v-1}c$, supercritical $\Theta(W)$ vs. $\Theta(\log W)$ separation, online zero-deadline-miss rule, and full empirical audit on AWS `skypilot-org/spot-traces`. | [`verify_blocks_bc.py`](spot_checkpointing_deadlines/verify_blocks_bc.py) (`fractions.Fraction` exact arithmetic) + [`run_spot_experiment.py`](spot_checkpointing_deadlines/run_spot_experiment.py) + [`spot_benchmark_results.csv`](spot_checkpointing_deadlines/results/spot_benchmark_results.csv) |

---

## License

Released under the [MIT License](LICENSE).
