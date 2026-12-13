# Informe Acumulativo de Investigación — MIN-MO-HINGES

**Última actualización:** 12 de diciembre de 2026  
**Objetivo general:** Caracterizar la compresión mínima de políticas de recourse robustamente óptimas mediante bisagras canónicas $\theta_k(\xi) = [\phi_k(\xi)]_+$ en modelos de despacho por orden de mérito, preservando exactamente el coste robusto óptimo $C^*$.

---

## Resumen de teoremas cerrados y verificados

| # | Resultado | Régimen | Brecha LP/IP | Estado | Verificador / Certificados |
|---|---|---|---:|---|---|
| 1 | **Saturación prefija** ($M_m \le C^*$, monotonía y búsqueda binaria) | General | — | Demostrado | — |
| 2 | **Dual común y transferencia de certificados** entre particiones celulares | General | — | Demostrado | — |
| 3 | **Teorema del Bloqueador:** $\mathcal H_{\min} = b(\mathcal F_{\min})$ | General | — | Demostrado | — |
| 4 | **Optimalidad afín en simplices:** $K^*_{\mathrm{MO}} = 0$ (imposibilidad de $K_3$ en $d=1$ y $\Gamma \le 1$) | General (simplex) | $1$ | Demostrado | `informe_etapa1_min_mo_hinges.md` |
| 5 | **Refutación de contigüidad diagonal:** $L=4, d=4, \Gamma=3$, $\mathcal F_{\min}=\{\{2\},\{0,1,3\}\}$, $\mathcal H_{\min}=K_{1,3}$ (ideal) | Estrictamente diagonal | $1$ | Demostrado y verificado en $\mathbb Q$ | `verify_diagonal_noncontiguous.py`, `diagonal_dual_certificates.json` |
| 6 | **Complejidad de $M_m$:** $O(d\log^2 d)$ aritméticas (Batcher + Cole) y cota polinomial en bits con $B_{\mathrm{tot}}$ | Presupuestada $\mathcal U_\Gamma$ | — | Demostrado y auditado | `informe_etapa1_min_mo_hinges.md` |
| 7 | **No idealidad $K_3$:** $L=3, d=3, \Gamma=5/2$, $\mathcal H_{\min} = K_3$, $|\det|=2$, vértice $(1/2,1/2,1/2)$ | Afín acoplado | $4/3$ | Demostrado y verificado en $\mathbb Q$ | Verificadores previos (6/8/8 puntos; 10/14/14 mults $>0$) |
| 8 | **Realización exacta de $J_3 = \Delta_4$ (MNI, autobloqueante):** $L=4, d=3, \Gamma=5/2$, $|\det|=3$, vértice $(2/3,1/3,1/3,1/3)$ | Afín acoplado | $6/5$ | Demostrado y verificado en $\mathbb Q$ | `verify_j3_mni.py`, `j3_certificates.json` |
| 9 | **Certificación completa del clutter con corte de cierre $\{0,4\}$:** $L=5, d=3, \Gamma=5/2$, $\mathcal H_{\min}=\{\{0,4\},\{0,1,2,3\},\{1,2,3,4\}\}$ | Afín acoplado | $4/3$ | Demostrado y verificado en $\mathbb Q$ | `verify_closing_cut_04.py`, `closing_cut_04_certificates.json` |
| 10 | **Certificación exacta del clutter uniforme $\mathcal T_4 = \binom{[4]}{3}$ (no ideal, no MNI):** $L=4, d=3, \Gamma=5/2$, $|\det(J-I)|=3$, vértice $(1/3,1/3,1/3,1/3)$ | Afín acoplado | **$3/2$** | Demostrado y verificado en $\mathbb Q$ | `verify_t4_uniform.py`, `t4_uniform_certificates.json` |

---

## Resultados experimentales recientes y cuestiones abiertas

- **Candidato numérico $\mathcal T_5 = \binom{[5]}{4}$ (brecha $8/5 = 1.6$):** detectado numéricamente en $L=5, d=3, \Gamma=5/2$ mediante partición proporcional $(0.50, 0.30, 0.20)$ de $T$ con $c = (8, 10, 10.5, 11, 19)$, $C^* = 217$ (5 singletons con margen $\ge 0.3169$ y 10 parejas con holgura $0$). Pendiente de certificación racional exacta (10 primales + 5 duales).
- **Obstrucción a particiones 1D proporcionales para $\mathcal T_n$ ($n \to \infty$):** la partición proporcional de una única capacidad $T$ en dimensión fija no puede extenderse a $n$ arbitrario por compacidad de $[0,1]$ (dos cortes cercanos tienden a un singleton, que falla). Extender $\mathcal T_n$ a $n$ arbitrario (brecha $\frac{2(n-1)}{n} \to 2$) requiere incrementar la dimensión $d$ con $n$ o introducir variaciones direccionales independientes.
- **Líneas cerradas provisionalmente:** búsqueda ciega de $C_5$ (0 hallazgos en 2286 instancias estructuradas en $d \in \{3,4\}$; no demostrada imposibilidad).
- **Otras cuestiones abiertas:** idealidad en el régimen estrictamente diagonal; realizabilidad de $K_3$ en $d = 2$.

---

## Addendum (2026-12-13): Cierre exacto de $\mathcal{T}_5, \mathcal{T}_6, \mathcal{T}_7$ y Teorema de Realizabilidad Infinita $\mathcal{T}_n \to 2$ en dimensión fija $d = 3$

Se resuelve por completo la obstrucción anterior sobre particiones 1D proporcionales concentrando las bisagras interiores en una banda acotada alrededor de $\lambda = \frac{4}{5}$ con perturbación $\varepsilon = \frac{1}{100}$:

| # | Resultado | Régimen | Brecha LP/IP | Estado | Verificador / Certificados |
|---|---|---|---:|---|---|
| 11 | **Certificación exacta $\mathcal{T}_5 = \binom{[5]}{4}$:** $L=5, d=3, \Gamma=5/2$, $C^*=217$ | Afín acoplado | **$8/5 = 1.6$** | Demostrado y verificado en $\mathbb Q$ | `verify_t5_uniform.py`, `t5_uniform_certificates.json` (10 primales + 5 duales) |
| 12 | **Certificación exacta $\mathcal{T}_6 = \binom{[6]}{5}$:** $L=6, d=3, \Gamma=5/2$, $C^*=217$ | Afín acoplado | **$5/3 \approx 1.667$** | Demostrado y verificado en $\mathbb Q$ | `verify_t6_uniform.py`, `t6_uniform_certificates.json` (15 primales + 6 duales) |
| 13 | **Certificación exacta $\mathcal{T}_7 = \binom{[7]}{6}$:** $L=7, d=3, \Gamma=5/2$, $C^*=217$ | Afín acoplado | **$12/7 \approx 1.714$** | Demostrado y verificado en $\mathbb Q$ | `verify_t7_uniform.py`, `t7_uniform_certificates.json` (21 primales + 7 duales) |
| 14 | **Teorema Infinito $\mathcal{T}_n = \binom{[n]}{n-1}$ ($\forall n \ge 4$):** familia paramétrica racional en $d = 3$ fijo ($\mathcal{U}_{5/2}$, banda $[\frac{4}{5}, \frac{81}{100}]$, $\varepsilon = \frac{1}{100}$) | Afín acoplado (dimensión fija) | **$2 - \frac{2}{n} \xrightarrow{n \to \infty} 2$** | Demostrado analítica y simbólicamente en $\mathbb Q(\lambda)$ | [`TEOREMA_INFINITO_TN_GAP_2.md`](TEOREMA_INFINITO_TN_GAP_2.md), [`verify_tn_infinite_theorem.py`](verify_tn_infinite_theorem.py) (`0` floats) |

Detalle de verificación exacta para $\mathcal{T}_5, \mathcal{T}_6, \mathcal{T}_7$ disponible en [`informe_etapa4_t5_t6_t7_exact.md`](informe_etapa4_t5_t6_t7_exact.md).
