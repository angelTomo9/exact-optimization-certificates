# Nota técnica: Eficiencia de capital y límites de la adaptabilidad en dos rutas paralelas de arbitraje (v1.1)

**Resumen.** Estudiamos un modelo secuencial robusto con dos rutas paralelas de conversión ($A \to B \to A$ y $A \to C \to A$) que comparten capital inicial $Q$ en $A$, con libros de órdenes multinivel, comisiones estrictamente positivas, una vía alternativa de liquidación (*unwind*) independiente del libro principal sin arbitraje bilateral gratuito y coste lineal de financiación $\rho\,C(x)$. Esta versión **v1.1** conserva íntegros los parámetros y resultados de v1 e incorpora: (i) la formalización completa del Caso B del Teorema 1 en unidades homogéneas de $A$ con balance de inventario de *unwind* en todos los escenarios, (ii) la derivación autocontenida de las tres cotas lineales $L, H_1, H_2$ de $\mathcal{M}_n^{(1/20)}$, (iii) la demostración conjunta de unicidad del óptimo adaptable $(1, 0)$ en el escenario $H$, y (iv) el verificador independiente `verify_Mn_roc_v1_1.py` basado en resolución exacta de los LPs estático y adaptable mediante Simplex de Dos Fases en `fractions.Fraction`.

---

## 1. Modelo y resultados sin financiación ($\rho = 0$)

Partimos de capital compartido $Q > 0$ $[\text{A}]$, asignado en $t_0$ como $x = (x_1, x_2) \in X(Q) := \{(x_1, x_2) \in \mathbb{R}_+^2 : x_1 + x_2 \le Q\}$, con capital comprometido $C(x) := x_1 + x_2$ $[\text{A}]$. Las entradas $A \to B$ y $A \to C$ convierten $x_1, x_2$ en $y_B = f_{AB}(x_1)$ $[\text{B}]$ e $y_C = f_{AC}(x_2)$ $[\text{C}]$. Tras la latencia $\tau$ se revela el estado $\omega \in \Omega$ y se ejecutan $q_1 \in [0, y_B]$ $[\text{B}]$ en el libro de retorno multinivel $B \to A$ ($f_{BA,\omega}$) y $q_2 \in [0, y_C]$ $[\text{C}]$ en el libro de retorno multinivel $C \to A$ ($f_{CA,\omega}$).

**Vía alternativa de *unwind*:** los inventarios residuales $y_B - q_1$ $[\text{B}]$ e $y_C - q_2$ $[\text{C}]$ se liquidan a tasas fijas $u_B$ $[\text{A/B}]$ y $u_C$ $[\text{A/C}]$ a través de una **vía de liquidación alternativa o garantizada** (p. ej. contraparte OTC, cotización firme de creador de mercado o piscina de liquidez independiente), **distinta del libro de retorno multinivel** usado en las operaciones principales. Su profundidad disponible ($D_{u_B}$ $[\text{B}]$, $D_{u_C}$ $[\text{C}]$) es separada de las profundidades $D_{BA}(\omega), D_{CA}(\omega)$ de los libros multinivel, de modo que nunca se consume dos veces la misma profundidad. Exigimos ausencia estricta de arbitraje bilateral gratuito: $r_{AB,1} u_B < 1$ y $r_{AC,1} u_C < 1$.

**Proposición 1 (Incertidumbre rectangular).** *Si $\Omega = \Omega_1 \times \Omega_2$ (estados independientes entre rutas), las entradas son lineales, $r_{AB} u_B < 1$, $r_{AC} u_C < 1$ y $Q$ no satura los óptimos sin restricción, entonces $C(x_A^*) \ge C(x_S^*)$ al comparar óptimos únicos, mínimos de capital entre óptimos, o máximos de capital entre óptimos. Para selecciones arbitrarias entre óptimos empatados, una ruta indiferente ($\pi_2 \equiv 0$) permite $C(x_A) < C(x_S)$ sin correlación.*

**Familia $\mathcal{M}_n$ ($n \ge 10$, comisión fija $\gamma = \frac{1}{20}$, $Q(n) = n$):**
- Entradas $A \to B, A \to C$: tasa bruta $\frac{20}{19}$ (**neta $1$**), profundidad $n$ $[\text{A}]$. Vías alternativas de *unwind*: $u_B = u_C = \frac{4}{5}$ (bruta $\frac{16}{19}$); $1 \cdot \frac{4}{5} < 1$.
- Ruta 1 ($B \to A$, $2$ niveles): en $L$, $(\frac{1}{2}, \frac{9}{5})$ y $(n-\frac{1}{2}, \frac{1}{5})$; en $H$, $(1, \frac{13}{10})$ y $(n-1, \frac{1}{5})$.
- Ruta 2 ($C \to A$, $2$ niveles): en $L$, $(\frac{n}{2}, 1+\frac{4}{n})$ y $(\frac{n}{2}, \frac{1}{5})$; en $H$, $(\frac{n}{2}, 1-\frac{1}{n})$ y $(\frac{n}{2}, \frac{1}{5})$.

Sin financiación ($\rho = 0$), los únicos óptimos globales son $x_A^* = (1, 0)$ ($V_{\text{adapt}} = \frac{3}{10}$, $C_A = 1$) y $x_S^* = (1, \frac{3n}{50})$ ($V_{\text{static}} = \frac{6}{25}$, $C_S = 1 + \frac{3n}{50}$), con $\frac{\text{ROC}_A}{\text{ROC}_S} = \frac{5}{4} + \frac{3n}{40} \to +\infty$.

---

## 2. Regímenes exactos con financiación lineal $\rho\,C(x)$ en $\mathcal{M}_n$

Añadiendo $-\rho(x_1 + x_2)$ a ambas estrategias en $\mathcal{M}_n$ ($n \ge 10$):
- **Óptimo adaptable ($0 \le \rho < \frac{3}{10}$):** $x_A^*(\rho) = (1, 0)$ único, $V_{\text{adapt}}(\rho) = \frac{3}{10} - \rho$, $C_A = 1$, $\text{ROC}_A(\rho) = \frac{3}{10} - \rho$.
- **Óptimo estático — regímenes exactos separados por $\rho^*(n) := \frac{4}{50 + 11n}$ y $\rho = \frac{3}{10}$:**
  Las tres cotas lineales válidas en todo $\mathbb{R}_+^2$ son:
  $$L:\ \frac{4}{5} - \left(\frac{4}{5}+\rho\right)x_1 + \left(\frac{4}{n}-\rho\right)x_2,\quad H_1:\ \left(\frac{3}{10}-\rho\right)x_1 - \left(\frac{1}{n}+\rho\right)x_2,\quad H_2:\ \frac{11}{10} - \left(\frac{4}{5}+\rho\right)x_1 - \left(\frac{1}{n}+\rho\right)x_2$$

  1. **Régimen 1 ($0 \le \rho < \rho^*(n)$):** pesos duales $\left(\frac{1 + n\rho}{5},\ \frac{8 + 10\rho}{11},\ \frac{4 - (50 + 11n)\rho}{55}\right) > 0$ certifican $V_{\text{static}}(\rho) = \frac{6}{25} - (1 + \frac{3n}{50})\rho$ con óptimo único $x_S^* = (1, \frac{3n}{50})$. Aquí $C_S > C_A$ y $\text{ROC}_A(\rho) > \text{ROC}_S(\rho)$.
  2. **Régimen crítico ($\rho = \rho^*(n) = \frac{4}{50 + 11n}$):** $\lambda_{H_2} = 0$, certificando $V_{\text{static}}(\rho^*) = \frac{8}{11}(\frac{3}{10} - \rho^*)$ en todo el segmento cerrado $x(\theta) = (\frac{8}{11} + \frac{3}{11}\theta,\ \frac{3n}{50}\theta)$ ($\theta \in [0, 1]$). Bajo mínimo capital se elige $(\frac{8}{11}, 0)$.
  3. **Régimen 2 ($\rho^*(n) < \rho < \frac{3}{10}$):** pesos duales $\left(\frac{3 - 10\rho}{11},\ \frac{8 + 10\rho}{11}\right) > 0$ con coeficiente negativo $-\frac{(50+11n)\rho - 4}{11n}$ en $x_2$ certifican $x_S^* = (\frac{8}{11}, 0)$ único, $C_A = 1 > \frac{8}{11} = C_S$ y $\text{ROC}_A(\rho) = \text{ROC}_S(\rho) = \frac{3}{10} - \rho$.
  4. **Frontera $\rho = \frac{3}{10}$:** $V_{\text{adapt}} = V_{\text{static}} = 0$ y no operar $(0, 0)$ es óptimo, pero **no es único**: los conjuntos óptimos exactos son $[0, 1] \times \{0\}$ (adaptable) y $[0, \frac{8}{11}] \times \{0\}$ (estática). Para $\rho > \frac{3}{10}$, $(0, 0)$ es el único óptimo global.

---

## 3. Teorema de imposibilidad bajo recursos acotados y balance de *unwind*

**Teorema 1 (Cota universal de $\text{ROC}_A / \text{ROC}_S$).** *Supongamos que:*
1. *El patrimonio bruto final (en $[\text{A}]$, antes de financiación) está acotado por $R_{\max} < \infty$ por unidad de capital comprometido, esto es, $W_A^{\text{bruto}}(\pi, \omega) \le Q - C(x) + R_{\max}\,C(x)$ para toda política factible y todo $\omega \in \Omega$, con $R_{\max} - 1 - \rho > 0$.*
2. *El beneficio estático óptimo satisface $V_{\text{static}} \ge \underline{V} > 0$.*
3. *El capital comprometido por las soluciones estáticas óptimas está acotado en unidades de $A$ por $C(x_S^*) \le C_{\max} < \infty$.*

*Entonces, para toda solución óptima adaptable con $C(x_A^*) > 0$:*
$$\frac{\text{ROC}_A}{\text{ROC}_S} \;\le\; \frac{C_{\max}(R_{\max} - 1 - \rho)}{\underline{V}} \;<\; +\infty$$

*Demostración.* De (2) y (3), $\text{ROC}_S = \frac{V_{\text{static}}}{C(x_S^*)} \ge \frac{\underline{V}}{C_{\max}} > 0$. De (1), $V_{\text{adapt}} \le (R_{\max} - 1 - \rho) C(x_A^*)$, luego $\text{ROC}_A = \frac{V_{\text{adapt}}}{C(x_A^*)} \le R_{\max} - 1 - \rho$. Dividiendo ambas desigualdades se obtiene la cota. $\blacksquare$

**Obtención rigurosa de $C_{\max}$ en unidades homogéneas de $A$:**
- **Caso A (Presupuesto compartido acotado $Q \le \overline{Q}$ $[\text{A}]$):** directamente $C_{\max} = \overline{Q}$ $[\text{A}]$.
- **Caso B (Profundidades de libros multinivel acotadas):**
  - Sean $D_{BA}^{\max} := \max_{\omega \in \Omega} D_{BA}(\omega)$ $[\text{B}]$ y $D_{CA}^{\max} := \max_{\omega \in \Omega} D_{CA}(\omega)$ $[\text{C}]$ las profundidades máximas de los libros de retorno multinivel (distintas de las profundidades $D_{u_B}, D_{u_C}$ de las vías alternativas de *unwind*).
  - Sean $\underline{r}_{AB} := \inf_{x_1 \in (0, D_{AB}]} \frac{f_{AB}(x_1)}{x_1} > 0$ $[\text{B/A}]$ y $\underline{r}_{AC} := \inf_{x_2 \in (0, D_{AC}]} \frac{f_{AC}(x_2)}{x_2} > 0$ $[\text{C/A}]$ las cotas inferiores positivas de las tasas medias de entrada sobre sus dominios factibles $[0, D_{AB}]$ y $[0, D_{AC}]$, con $r_{AB,1} u_B < 1$ y $r_{AC,1} u_C < 1$ (y $\rho \ge 0$).
  - *Argumento para la Ruta 1:* si una solución estática $(x_1, x_2)$ tuviera $x_1 > \frac{D_{BA}^{\max}}{\underline{r}_{AB}}$ $[\text{A}]$, entonces su inventario convertido satisfaría $y_B = f_{AB}(x_1) \ge \underline{r}_{AB} x_1 > D_{BA}^{\max} \ge D_{BA}(\omega)$ $[\text{B}]$ en **todo** escenario $\omega \in \Omega$. Por tanto, cualquier cantidad $q_1 \le D_{BA}(\omega)$ dejaría un remanente estricto $y_B - q_1 > 0$ liquidado en la vía alternativa de *unwind*. Reducir $x_1$ a $x_1' := f_{AB}^{-1}(D_{BA}^{\max}) \le \frac{D_{BA}^{\max}}{\underline{r}_{AB}}$ mantiene factible $q_1 \le D_{BA}^{\max}$ en todo $\omega$ y ahorra estrictamente $(1 - r_{AB}(x_1) u_B + \rho)(x_1 - x_1') > 0$ en cada escenario, contradiciendo la optimalidad estática. Luego todo óptimo estático cumple $x_{S,1}^* \le \frac{D_{BA}^{\max}}{\underline{r}_{AB}}$ $[\text{A}]$.
  - *Argumento idéntico para la Ruta 2:* $y_C = f_{AC}(x_2) \ge \underline{r}_{AC} x_2 > D_{CA}^{\max}$ fuerza remanente liquidado en $u_C$ con pérdida estricta en todo $\omega$, luego $x_{S,2}^* \le \frac{D_{CA}^{\max}}{\underline{r}_{AC}}$ $[\text{A}]$.
  - Sumando ambas rutas (en $[\text{A}]$):
    $$C(x_S^*) \;\le\; C_{\max} := \min\!\left(D_{AB},\ \frac{D_{BA}^{\max}}{\underline{r}_{AB}}\right) + \min\!\left(D_{AC},\ \frac{D_{CA}^{\max}}{\underline{r}_{AC}}\right) \quad [\text{A}]$$

**Balance exacto de inventario en la vía alternativa de *unwind* (todos los escenarios de $\mathcal{M}_n$ y $\mathcal{M}_n^{(1/20)}$):**
- *Óptimo adaptable $x_A^* = (1, 0)$:* $y_B = 1$ $[\text{B}]$, $y_C = 0$ $[\text{C}]$.
  - En el estado $L$: $q_1^*(L) = \frac{1}{2}$ $[\text{B}]$ en el libro $B \to A$, residuo liquidado en *unwind* $= 1 - \frac{1}{2} = \mathbf{\frac{1}{2}\ [\text{B}]}$; en $C$, $0\ [\text{C}]$.
  - En el estado $H$: $q_1^*(H) = 1$ $[\text{B}]$ en el libro $B \to A$, residuo liquidado en *unwind* $= 1 - 1 = \mathbf{0\ [\text{B}]}$; en $C$, $0\ [\text{C}]$.
- *Óptimo estático $x_S^* = (1, \frac{3n}{50})$ (o $(\frac{8}{11}, 0)$):* $q_1 = x_{S,1}^*$, $q_2 = x_{S,2}^*$ en ambos estados $L$ y $H$, luego el residuo liquidado en *unwind* es **$\mathbf{0\ [\text{B}]}$ y $\mathbf{0\ [\text{C}]}$ en todos los escenarios**.
- Por tanto, en los óptimos estudiados, la vía alternativa de *unwind* necesita como máximo **$\frac{1}{2}$ unidad de $B$** y **$0$ unidades de $C$** (no requiere liquidez infinita).

---

## 4. Demostración autocontenida de $\mathcal{M}_n^{(1/20)}$ ($\rho = \frac{1}{20}$, $n \ge 10$)

Fijamos $\rho = \frac{1}{20}$ y modificamos en $\mathcal{M}_n$ únicamente el nivel 1 de la Ruta 2: $r_{2,L,1} = \frac{21}{20} + \frac{4}{n}$ y $r_{2,H,1} = \frac{21}{20} - \frac{1}{n}$. Todas las tasas netas quedan en $[\frac{1}{5}, \frac{9}{5}]$ (brutas en $[\frac{4}{19}, \frac{36}{19}]$ con $\gamma = \frac{1}{20}$) y $u_B = u_C = \frac{4}{5}$ ($1 \cdot \frac{4}{5} < 1$).

### 4.1. Cota conjunta y unicidad rigurosa del óptimo adaptable $x_A^* = (1, 0)$
En el escenario $H \in \Omega = \{L, H\}$, **ambos libros de retorno $(1, H)$ y $(2, H)$ se realizan simultáneamente** (son componentes del mismo estado $H$). Para cualquier $(x_1, x_2) \in X(n)$ y cualesquiera decisiones de *recourse* factibles $q_1 \in [0, x_1]$, $q_2 \in [0, x_2]$ en $H$:
- En la Ruta 1 ($r_{1,H,1} = \frac{13}{10} > u_B = \frac{4}{5} > \frac{1}{5} = r_{1,H,2}$):
  $$\pi_{1,H}(x_1, q_1) \le \max_{0 \le q \le x_1}\pi_{1,H}(x_1, q) = \begin{cases} \frac{1}{4}x_1 & 0 \le x_1 \le 1 \\ \frac{1}{2} - \frac{1}{4}x_1 & 1 \le x_1 \le n \end{cases} = \frac{1}{4} - \frac{1}{4}|x_1 - 1|$$
- En la Ruta 2 ($r_{2,H,1} = \frac{21}{20} - \frac{1}{n} \ge \frac{19}{20} > u_C = \frac{4}{5} > \frac{1}{5} = r_{2,H,2}$ para todo $n \ge 10$):
  $$\pi_{2,H}(x_2, q_2) \le \max_{0 \le q \le x_2}\pi_{2,H}(x_2, q) = \begin{cases} -\frac{1}{n}x_2 & 0 \le x_2 \le \frac{n}{2} \\ -\frac{1}{2} - \frac{1}{4}(x_2 - \frac{n}{2}) & \frac{n}{2} \le x_2 \le n \end{cases} \le -\frac{1}{n}\min\!\left(x_2,\ \frac{n}{2}\right)$$

Sumando ambas cotas **en el mismo escenario realizable $H$**, obtenemos la cota conjunta válida para todo $(x_1, x_2) \in X(n)$ y todo $n \ge 10$:
$$\Pi_H^A(x_1, x_2) \;\le\; \frac{1}{4} - \frac{1}{4}|x_1 - 1| - \frac{1}{n}\min\!\left(x_2,\ \frac{n}{2}\right) \;\le\; \frac{1}{4}$$
Como $\frac{1}{4}|x_1 - 1| \ge 0$ y $\frac{1}{n}\min(x_2, \frac{n}{2}) \ge 0$, la igualdad $\Pi_H^A(x_1, x_2) = \frac{1}{4}$ se cumple **si y solo si** $|x_1 - 1| = 0$ y $\min(x_2, \frac{n}{2}) = 0$, es decir, **únicamente en $(x_1, x_2) = (1, 0)$**. Como además en $(1, 0)$ con $q^*(L) = (\frac{1}{2}, 0)$ y $q^*(H) = (1, 0)$ se alcanza $\Pi_L = \frac{9}{10} + \frac{2}{5} - 1 - \frac{1}{20} = \frac{1}{4}$ y $\Pi_H = \frac{13}{10} - 1 - \frac{1}{20} = \frac{1}{4}$, concluimos que **$V_{\text{adapt}} = \frac{1}{4}$** y **$(1, 0)$ es el único óptimo global adaptable para todo $n \ge 10$** (sin requerir ninguna hipótesis adicional).

### 4.2. Derivación autocontenida de $L, H_1, H_2$ y certificado dual estático ($V_{\text{static}} = \frac{19}{100}$)
En el problema estático ($1 - u_i + \rho = \frac{1}{4} > 0$), todo óptimo satisface $q_1 = x_1,\ q_2 = x_2$. Las funciones exactas de beneficio neto estático sobre $X(n)$ son:
- $\pi_{1,L}^{\text{stat}}(x_1) = \min\!\big(\frac{3}{4}x_1,\ \frac{4}{5} - \frac{17}{20}x_1\big) \le \frac{4}{5} - \frac{17}{20}x_1$ para todo $x_1 \in [0, n]$.
- $\pi_{2,L}^{\text{stat}}(x_2) = \min\!\big(\frac{4}{n}x_2,\ (2 + \frac{17n}{40}) - \frac{17}{20}x_2\big) \le \frac{4}{n}x_2$ para todo $x_2 \in [0, n]$.
- $\pi_{1,H}^{\text{stat}}(x_1) = \min\!\big(\frac{1}{4}x_1,\ \frac{11}{10} - \frac{17}{20}x_1\big)$ (acotada simultáneamente por $\frac{1}{4}x_1$ y por $\frac{11}{10} - \frac{17}{20}x_1$ en $[0, n]$).
- $\pi_{2,H}^{\text{stat}}(x_2) = \min\!\big(-\frac{1}{n}x_2,\ (-\frac{1}{2} + \frac{17n}{40}) - \frac{17}{20}x_2\big) \le -\frac{1}{n}x_2$ para todo $x_2 \in [0, n]$.

Sumando por estado obtenemos tres cotas afines válidas en **todo el dominio factible $X(n)$**:
$$L(x) = \frac{4}{5} - \frac{17}{20}x_1 + \frac{4}{n}x_2,\qquad H_1(x) = \frac{1}{4}x_1 - \frac{1}{n}x_2,\qquad H_2(x) = \frac{11}{10} - \frac{17}{20}x_1 - \frac{1}{n}x_2$$
Aplicando los pesos estrictamente positivos $(\lambda_L, \lambda_{H_1}, \lambda_{H_2}) = \left(\frac{1}{5},\ \frac{17}{22},\ \frac{3}{110}\right)$ ($\frac{22 + 85 + 3}{110} = 1$):
- Coeficiente de $x_1$: $-\frac{17}{20}\cdot\frac{1}{5} + \frac{1}{4}\cdot\frac{17}{22} - \frac{17}{20}\cdot\frac{3}{110} = \frac{-374 + 425 - 51}{2200} = 0$.
- Coeficiente de $x_2$: $\frac{4}{n}\cdot\frac{1}{5} - \frac{1}{n}\!\left(\frac{17}{22} + \frac{3}{110}\right) = \frac{4}{5n} - \frac{88}{110n} = 0$.
- Término constante: $\frac{4}{5}\cdot\frac{1}{5} + \frac{11}{10}\cdot\frac{3}{110} = \frac{4}{25} + \frac{3}{100} = \mathbf{\frac{19}{100}}$.

Luego $\min(\Pi_L^{\text{stat}}(x), \Pi_H^{\text{stat}}(x)) \le \frac{19}{100}$ en todo $X(n)$, con igualdad si y solo si $L(x) = H_1(x) = H_2(x) = \frac{19}{100}$, cuya **única solución** es $x_S^*(n) = \left(1,\ \frac{3n}{50}\right)$ (estrictamente factible: $x_{S,2}^* < \frac{n}{2}$ y $C_S(n) = 1 + \frac{3n}{50} < n = Q(n)$ para todo $n \ge 10$). En consecuencia:
$$\frac{\text{ROC}_A(n)}{\text{ROC}_S(n)} = \frac{1/4}{\frac{19/100}{1 + 3n/50}} = \mathbf{\frac{25}{19}\!\left(1 + \frac{3n}{50}\right) \;\xrightarrow{n \to \infty}\; +\infty}$$

---

## 5. Verificación independiente (`verify_Mn_roc_v1_1.py`) y limitaciones

- **Separación rigorosa:** las pruebas de las secciones 1–4 son **simbólicas para todo $n \ge 10$**; `verify_Mn_roc_v1_1.py` realiza una comprobación numérica exacta independiente para valores concretos ($n \in \{10, 14, 20, 50, 100\}$ en todos los regímenes de $\mathcal{M}_n$, y $n \in \{10, 14, 20, 50, 100, 1000\}$ en $\mathcal{M}_n^{(1/20)}$) resolviendo ambos LPs desde cero con Simplex de Dos Fases en `Fraction` e inspeccionando la cara óptima $\{t = V^*\}$ sin usar $L, H_1, H_2$.
- **Limitaciones que permanecen:** (1) la divergencia exige $Q(n), D_2(n)$ crecientes (Teorema 1); (2) la sensibilidad a $\rho$ colapsa la ventaja de ROC en $\mathcal{M}_n$ para $\rho > \rho^*(n)$; (3) la novedad frente a toda la literatura especializada de ARO no está acreditada externamente; (4) la relevancia cuantitativa en mercados reales con *spreads* en puntos básicos y latencia estocástica queda pendiente de validación empírica.
