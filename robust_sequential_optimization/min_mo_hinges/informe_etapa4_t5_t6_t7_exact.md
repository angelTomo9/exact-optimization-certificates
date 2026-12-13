# Informe de Investigación MIN-MO-HINGES — Etapa 4
## Certificación exacta en `fractions.Fraction` de $\mathcal{T}_5$ (`8/5`), $\mathcal{T}_6$ (`5/3`) y $\mathcal{T}_7$ (`12/7`)

**Fecha:** 2026-12-13  
**Estado:** Verificación racional exacta (`0` floats, solo biblioteca estándar) superada al `100%` in-place en `Teoremas\03_robust_optimization_and_padr\min_mo_hinges\`.

---

## 1. Marco común en $d=3$, $\mathcal{U}_{5/2}$ ($C^* = 217$)

Todas las instancias comparten:
- $\mathcal{U}_{5/2} = \{\xi \in [0,1]^3 : \xi_1 + \xi_2 + \xi_3 \le 5/2\}$ ($10$ vértices),
- $d(\xi) = -17 + 25\xi_1 + 10\xi_2 + 10\xi_3$,
- $S_1(\xi) = 10\xi_1 + 20\xi_3$,
- $T(\xi) = 50 - 30\xi_1 - 15\xi_2 - 10\xi_3 \ge 0$ (único cero en $\xi^* = (1,1,1/2)$, donde $\phi_1(\xi^*) = 3 > 0$ y $F(\xi^*) = 217$ invariante por anclaje telescópico).

---

## 2. Resumen de resultados certificados (`100% PASS`)

| Instancia | Clutter $\mathcal{H}_{\min}$ | $L$ | Primales $\binom{[L]}{2}$ ($C=217$) | Duales singleton ($g(\mu) > 217$) | $\det(J_L - I_L)$ | Óptimo LP $\tau^*$ | Brecha exacta | Verificador standalone |
|---|---|---:|---:|---:|---:|---:|---:|---|
| $\mathcal{T}_4$ | $\binom{[4]}{3}$ | 4 | 6/6 PASS | 4/4 PASS ($\min g-C^* = 77/243$) | $-3$ | $4/3$ | **$3/2$ ($1.5000$)** | `verify_t4_uniform.py` |
| $\mathcal{T}_5$ | $\binom{[5]}{4}$ | 5 | 10/10 PASS | 5/5 PASS ($\min g-C^* = 77/243$) | $+4$ | $5/4$ | **$8/5$ ($1.6000$)** | `verify_t5_uniform.py` |
| $\mathcal{T}_6$ | $\binom{[6]}{5}$ | 6 | 15/15 PASS | 6/6 PASS ($\min g-C^* = 77/243$) | $-5$ | $6/5$ | **$5/3$ ($1.6667$)** | `verify_t6_uniform.py` |
| $\mathcal{T}_7$ | $\binom{[7]}{6}$ | 7 | 21/21 PASS | 7/7 PASS ($\min g-C^* = 77/243$) | $+6$ | $7/6$ | **$12/7$ ($1.7143$)** | `verify_t7_uniform.py` |

### Detalle exacto de $\mathcal{T}_5$ (`8/5`)
- Subdivisión 1D proporcional: $(S_2,S_3,S_4) = (\frac12, \frac3{10}, \frac15) T(\xi)$, $c = (8, 10, \frac{21}{2}, 11, 19)$.
- Poliedro $Q(\mathcal{T}_5)$: $26$ vértices ($16$ fraccionarios), único minimizador LP $z^* = (\frac14)^5$.

### Detalle exacto de $\mathcal{T}_6$ (`5/3`)
- Subdivisión no proporcional sobre generadores $(g_0, g_1, g_2) = (\frac52 - \xi_1 - \xi_2 - \xi_3,\; 1-\xi_1,\; 1-\xi_2)$ ($T = 10g_0 + 20g_1 + 5g_2$):
  - $S_2 = 20 - 13\xi_1 - 5\xi_2 - 4\xi_3$, $S_3 = \frac{27}{2} - 7\xi_1 - 5\xi_2 - 3\xi_3$, $S_4 = 10 - 6\xi_1 - 3\xi_2 - 2\xi_3$, $S_5 = \frac{13}{2} - 4\xi_1 - 2\xi_2 - \xi_3$,
  - $c = (8, 10, \frac{52}{5}, \frac{54}{5}, \frac{113}{10}, 19)$.
- Poliedro $Q(\mathcal{T}_6)$: $57$ vértices ($42$ fraccionarios), único minimizador LP $z^* = (\frac15)^6$.
- Duales exactos: $52808/243$, $80528/353$, $80528/353$, $130211/578$, $5688173/25668$, $207126217/942305$.

### Detalle exacto de $\mathcal{T}_7$ (`12/7`)
- Subdivisión de bloques: $(S_2,\dots,S_6) = (4g_0+9g_1+g_2,\; 3g_0+4g_1+2g_2,\; g_0+2g_1+\frac12 g_2,\; g_0+2g_1+\frac12 g_2,\; g_0+3g_1+g_2)$,
  - $c = (8, 10, \frac{41}{4}, \frac{211}{20}, \frac{217}{20}, \frac{45}{4}, 19)$.
- Poliedro $Q(\mathcal{T}_7)$: $120$ vértices ($99$ fraccionarios), único minimizador LP $z^* = (\frac16)^7$.
- Duales exactos: $52808/243$, $80528/353$, $80528/353$, $6510253/28900$, $3893438/17395$, $11375851/51336$, $4556066419/20730710$.

---

## 3. Alcance científico y cuestión abierta ($\mathcal{T}_n \to 2$)

- Refutada la obstrucción por el número finito de vértices originales ($10$) de $\mathcal{U}_{5/2}$: los hiperplanos $\phi_k(\xi)=0$ refinan $\mathcal{U}_{5/2}$ en $O(n^3)$ celdas y las medidas atómicas pueden apoyarse en puntos interiores.
- Demostrado analíticamente el anclaje telescópico $F(\xi^*)=217$ y el corte continuo del segmento interior $\xi(t) = (1-t)\xi^*$ en $t(\lambda) = \frac{3}{20+50\lambda} \in (\frac{3}{70}, \frac{3}{20})$.
- **Conjetura abierta (en estudio):** existencia de una prueba cerrada que garantice simultáneamente estabilidad primal de las parejas interiores y separación dual estricta $g(\mu^{(i)}) > 217$ para todo $n \ge 8$.

---

## 4. Cierre de Track B documental (contexto del proyecto)
- **BC3 / FIEBDC-3:** `NO-GO` definitivo (compresión por BuildGets `9,95 EUR/mes`, Presto `40-58 EUR/mes`, Trabe `49-290 EUR/mes`, Budquo + asimetría de responsabilidad y PDFs escaneados).
- **Freight Audit & Recovery:** `NO-GO` a SaaS/híbrido (`400 EUR/mes + 17,5%` frente a auditoras `20-40%` a éxito como Onveka/Invoice Detectives y techo manual). Se redirige el frente económico hacia análisis empírico de microestructura CLOB observable.
