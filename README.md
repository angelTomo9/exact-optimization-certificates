# Exact Optimization Certificates: Polyhedral TSP & Two-Stage Adjustable Robust Optimization

**Author:** Angel Moreno Gutierrez  
**ORCID:** [0009-0007-3643-4328](https://orcid.org/0009-0007-3643-4328)

This repository collects formally proved theoretical results and **exact rational computational certificates** (zero floating-point error, using Python's `fractions.Fraction`) across two areas of mathematical optimization:

1. **Symmetric Traveling Salesman Problem ($\operatorname{STSP}$) Polyhedral Theory:** exact primal-dual certificates for lifting cuts, breaking comb ceilings on the $k=4$ Boyd–Sebő weighted donut ($n=40$), and closing the Held–Karp $\frac{4}{3}$ integrality gap on the infinite odd family $G_k$.
2. **Two-Stage Adjustable Robust Optimization (ARO) & Sequential Market Execution:** structural monotonicity of initial exposure under adaptability, capital efficiency ($\text{ROC}$) divergence under correlated uncertainty, exact financing regimes, and impossibility bounds under bounded resources.

---

## 1. Polyhedral Certificates for the Symmetric TSP (`tsp_polyhedral_certificates/`)

| Artifact | Scope & Key Result | Verification |
|---|---|---|
| [`kdonut4_amax_certificates/TEOREMA_KDONUT4_AMAX.md`](tsp_polyhedral_certificates/kdonut4_amax_certificates/TEOREMA_KDONUT4_AMAX.md) | **$k=4$ Boyd–Sebő weighted donut ($n=40$, $D_4 \times C_2$):** proves $\operatorname{LP}(\text{SEP}+32\text{ combs})=56$, $\operatorname{LP}(\text{SEP}+a_{\max})=56$, **$\operatorname{LP}(\text{SEP}+56\text{ combs}+a_{\max})=57$** (breaking the 56 ceiling via the lifted $\{0,1,2\}$ cut $a_{\max}^\top x \ge 6$), and exact symmetric optimal face dimension $= 4$. | 4 exact rational Python certificates (`fractions.Fraction` + exact Stoer–Wagner min-cut) |
| [`cierre_exacto_tsp_Gk.md`](tsp_polyhedral_certificates/cierre_exacto_tsp_Gk.md) | **Infinite odd family $G_k$ ($k \ge 3$, $n=3(k+1)$):** exact analytical dual certificate closing $\operatorname{LP} = \operatorname{OPT}(G_k) = 4k+2$ using only **two** classical Path (PWB) inequalities with weights $\frac{1}{2}$ (no degree equations or SECs). | Edge-by-edge analytical proof + verified for $k \in \{5,7,9,11,13\}$ |
| [`INFORME_N18_SEPARACION_21_ORBITAS.md`](tsp_polyhedral_certificates/INFORME_N18_SEPARACION_21_ORBITAS.md) | Exact orbit-space separation analysis ($n=18$, 21 edge orbits). | Analytical & exact rational verification |
| [`Teorema_familia_Cm_TSP.pdf`](tsp_polyhedral_certificates/Teorema_familia_Cm_TSP.pdf) | Exact TSP theorem for the $C_m$ family. | Formal PDF write-up |

### Reproducing the $k=4$ Boyd–Sebő Donut Certificates

All core primal-dual checks use only the Python standard library (`sympy` is only required for the affine rank check in the 4th script):

```bash
cd tsp_polyhedral_certificates/kdonut4_amax_certificates
python verify_kdonut4_32combs_exact.py
python audit_kdonut4_amax_sep56_exact.py
python audit_kdonut4_amax_exact.py
python audit_kdonut4_amax_optimal_face.py
```

---

## 2. Two-Stage Adjustable Robust Optimization (`robust_sequential_optimization/`)

| Artifact | Scope & Key Result |
|---|---|
| [`nota_arbitraje_multinivel.md`](robust_sequential_optimization/nota_arbitraje_multinivel.md) | Triangular cycle $A \to B \to C \to A$ with observable multilevel order-book uncertainty: proves exact static-vs-adaptable gap $\Delta V = \frac{9}{47}$, exact survival under common ($\lambda \in (\frac{3}{5}, 1]$) and asymmetric ($\frac{5}{9} < \frac{\lambda_L}{\lambda_H} < \frac{25}{16}$) fees, and Helly-based superlevel characterization in $\mathbb{R}$. |
| [`monotonicidad_exposicion_adaptabilidad.md`](robust_sequential_optimization/monotonicidad_exposicion_adaptabilidad.md) | Scalar two-stage robust model with concave continuation $g_\omega$ and non-decreasing cost $c(x)$: proves $H(x) = G(x)$ on $[0, x_S^+]$, strict expansion $x_A^* > x_S^+$ whenever $V_A > V_S$, quantitative upper/lower bounds under strong convexity and lateral derivatives, and an exact two-book realization ($\Delta V = \frac{11}{240}$). |
| [`nota_eficiencia_capital_mn_v1_1.md`](robust_sequential_optimization/nota_eficiencia_capital_mn_v1_1.md) | Two parallel routes with shared capital $Q$ and linear financing $\rho\,C(x)$: proves rectangular uncertainty cannot reduce committed capital, while correlated uncertainty yields $\text{ROC}_A / \text{ROC}_S \to +\infty$ ($\mathcal{M}_n$ and $\mathcal{M}_n^{(1/20)}$), three exact financing regimes separated by $\rho^*(n) = \frac{4}{50+11n}$, and an impossibility bound under bounded capital/depth. |

---

## License

Released under the [MIT License](LICENSE).
