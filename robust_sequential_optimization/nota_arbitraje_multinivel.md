# Nota técnica: Ventaja de adaptabilidad en arbitraje triangular con libros de órdenes multinivel

**Resumen.** Integramos el ejemplo racional de dos estados ($L, H$) en un ciclo completo $A \to B \to C \to A$ sin arbitraje bilateral ficticio y demostramos que la incertidumbre observable sobre la estructura multinivel del libro $B \to C$ rompe el colapso de las decisiones intermedias. Probamos una brecha exacta $V_{\text{adapt}} - V_{\text{static}} = \frac{9}{47}$ sin comisiones, su supervivencia exacta en todo el rango rentable de comisiones comunes $\lambda \in (\frac{3}{5}, 1]$ (con $\Delta V(\lambda) = \frac{9(5\lambda - 3)}{94}$ y decisión estática óptima constante $q^* = \frac{87}{188}$) y bajo comisiones asimétricas $\frac{5}{9} < \frac{\lambda_L}{\lambda_H} < \frac{25}{16}$, y caracterizamos de forma necesaria y suficiente la disjunción de superniveles en libros de $L$ niveles mediante el teorema de Helly en $\mathbb{R}$.

---

## 1. Definición del modelo en el ciclo completo $A \to B \to C \to A$

Partimos de capital inicial $I^{(0)} = (1, 0, 0)$ (una unidad de $A$). Las cuatro etapas del ciclo son:

1. **Etapa 1 ($A \to B$):** libro determinista de un nivel con tasa $r_1 = 1\ \text{[B/A]}$ y profundidad $D_1 \ge 1\ \text{[A]}$. Se envía $q_1 \in [0, 1]\ \text{[A]}$, obteniendo $I^{(1)} = (1 - q_1,\ q_1,\ 0)$.
2. **Etapa 2 ($B \to C$):** se revela el estado $\omega \in \Omega$ del libro multinivel $B \to C$ (función de ejecución cóncava, continua y lineal a trozos $f_\omega: [0, D_\omega] \to \mathbb{R}_{\ge 0}$, con $D_\omega \ge 1$). Se envía $q_2 \in [0, q_1]\ \text{[B]}$:
   - *Política estática:* $q_2 \in [0, q_1]$ se fija antes de observar $\omega$.
   - *Política adaptable:* $q_2 = q_2(\omega) \in [0, q_1]$ se elige tras observar $\omega$.
   Inventario tras la etapa 2: $I^{(2)} = (1 - q_1,\ q_1 - q_2,\ f_\omega(q_2))$.
3. **Etapa 3 ($C \to A$):** todo $I_C^{(2)} = f_\omega(q_2)$ se convierte a $A$ a tasa $r_3 = 1\ \text{[A/C]}$ (profundidad suficiente).
4. **Etapa 4 (*Unwind* $B \to A$):** todo el inventario residual $I_B^{(2)} = q_1 - q_2$ se liquida a $A$ a tasa $u_B = 1\ \text{[A/B]}$ (profundidad suficiente).

**Verificación de conservación y ausencia de arbitraje bilateral ficticio:**
- Conservación en $A$: $1 = (1 - q_1) + q_1$; conservación en $B$: $q_1 = (q_1 - q_2) + q_2$. Ninguna unidad se omite ni se cuenta dos veces.
- Ausencia de arbitraje bilateral $A \to B \to A$: $r_1 u_B = 1$, por lo que $q_2 = 0$ produce riqueza final $1$ (beneficio neto $0$).
- Riqueza final en $A$:
  $$W_\omega(q_1, q_2) = (1 - q_1) + (q_1 - q_2)\cdot 1 + f_\omega(q_2)\cdot 1 = 1 - q_2 + f_\omega(q_2)$$
  Como $q_1$ solo actúa restringiendo $q_2 \in [0, q_1]$, elegir $q_1^* = 1$ es siempre óptimo, reduciendo el problema a $q := q_2 \in [0, 1]$ con patrimonio $W_\omega(q) = 1 - q + f_\omega(q)$.

*(Nota previa demostrada: si el libro $f$ es fijo y únicamente varía el inventario $x_2 \in [\underline{x}_2, \overline{x}_2]$, entonces $W(x_2, q)$ y $W(x_2, \alpha x_2)$ son estrictamente crecientes en $x_2$, luego $V_{\text{adapt}} = V_{\text{static}}$ siempre. La incertidumbre observable del libro es indispensable para romper el colapso).*

---

## 2. Teorema del ejemplo racional ($L$ vs. $H$) y demostración de la brecha $\frac{9}{47}$

Fijamos $\Omega = \{L, H\}$ con libros de $2$ niveles en $B \to C$ (profundidad total $1\ \text{[B]}$):
- **Estado $L$:** nivel 1 $(d_{L,1} = \frac{1}{4},\ r_{L,1} = 3)$; nivel 2 $(d_{L,2} = \frac{3}{4},\ r_{L,2} = \frac{1}{10})$.
- **Estado $H$:** nivel 1 $(d_{H,1} = \frac{3}{4},\ r_{H,1} = \frac{5}{3})$; nivel 2 $(d_{H,2} = \frac{1}{4},\ r_{H,2} = \frac{1}{10})$.

Las funciones de patrimonio final en $[0, 1]$ son:
$$W_L(q) = \begin{cases} 1 + 2q & q \in [0, \frac{1}{4}] \\ \frac{69}{40} - \frac{9}{10}q & q \in [\frac{1}{4}, 1] \end{cases}, \qquad W_H(q) = \begin{cases} 1 + \frac{2}{3}q & q \in [0, \frac{3}{4}] \\ \frac{87}{40} - \frac{9}{10}q & q \in [\frac{3}{4}, 1] \end{cases}$$

**Teorema 1.** *En la instancia $L/H$: (a) $V_{\text{adapt}} = \frac{3}{2}$, alcanzado únicamente en $(q_L^*, q_H^*) = (\frac{1}{4}, \frac{3}{4})$; (b) $V_{\text{static}} = \frac{123}{94}$, alcanzado únicamente en $q^* = \frac{87}{188}$; (c) $V_{\text{adapt}} - V_{\text{static}} = \frac{9}{47} > 0$; y (d) enviar el $100\%$ ($q = 1$) es estrictamente subóptimo ($W_L(1) = \frac{33}{40} < 1$, $W_H(1) = \frac{51}{40} < \frac{3}{2}$).*

**Demostración.**
- *(a)* $V_{\text{adapt}} = \min(\max_{q \in [0,1]} W_L(q),\ \max_{q \in [0,1]} W_H(q))$. Por signo de pendientes, $W_L$ alcanza su único máximo en $q_L^* = \frac{1}{4}$ ($W_L(\frac{1}{4}) = \frac{3}{2}$) y $W_H$ en $q_H^* = \frac{3}{4}$ ($W_H(\frac{3}{4}) = \frac{3}{2}$), luego $V_{\text{adapt}} = \frac{3}{2}$.
- *(b)* Sea $M(q) = \min(W_L(q), W_H(q))$:
  1. En $[0, \frac{1}{4}]$: $M(q) = 1 + \frac{2}{3}q \le M(\frac{1}{4}) = \frac{7}{6}$.
  2. En $[\frac{1}{4}, \frac{3}{4}]$: $W_L$ decrece de $\frac{3}{2}$ a $\frac{21}{20}$ y $W_H$ crece de $\frac{7}{6}$ a $\frac{3}{2}$. Su intersección única es $\frac{69}{40} - \frac{9}{10}q^* = 1 + \frac{2}{3}q^* \iff q^* = \frac{87}{188} \in (\frac{1}{4}, \frac{3}{4})$, donde $M(q^*) = 1 + \frac{2}{3}\cdot\frac{87}{188} = \frac{123}{94}$.
  3. En $[\frac{3}{4}, 1]$: ambas decrecen y $M(q) = W_L(q) \le \frac{21}{20}$.
  Como $\frac{123}{94} > \frac{7}{6} > \frac{21}{20}$, resulta $V_{\text{static}} = \frac{123}{94}$.
- *(c)* $\frac{3}{2} - \frac{123}{94} = \frac{141 - 123}{94} = \frac{9}{47}$. $\blacksquare$

---

## 3. Caracterización mediante intervalos y generalización a $L$ niveles

Para un conjunto compacto $\Omega$ de estados observables y funciones cóncavas $W_\omega(q) = (1 - q) u_B + f_\omega(q) r_3(\omega)$ sobre $[0, 1]$, sea $V_\omega^* = \max_{q \in [0,1]} W_\omega(q)$, $V_{\text{adapt}} = \inf_{\omega \in \Omega} V_\omega^*$ y $S_\omega = \{q \in [0, 1] : W_\omega(q) \ge V_{\text{adapt}}\} = [a_\omega, b_\omega]$ (intervalo cerrado no vacío por concavidad).

**Teorema 2 (Caracterización por Helly en $\mathbb{R}$).**
$$V_{\text{adapt}} > V_{\text{static}} \;\iff\; \bigcap_{\omega \in \Omega} S_\omega = \emptyset \;\iff\; \exists \omega_1, \omega_2 \in \Omega \text{ tales que } S_{\omega_1} \cap S_{\omega_2} = \emptyset \;\iff\; \sup_{\omega \in \Omega} a_\omega > \inf_{\omega \in \Omega} b_\omega$$

**Corolario (Condición necesaria y suficiente exacta para $2$ estados y $L$ niveles).**
Sean $\Omega = \{1, 2\}$ con libros de $L$ niveles y pendientes marginales decrecientes $m_{\omega, \ell} = r_{\omega, \ell} r_3 - u_B$. Sea $M_\omega = [q_\omega^-, q_\omega^+]$ el conjunto (intervalo) de maximizadores de $W_\omega$ sobre $[0, 1]$, y supongamos sin pérdida de generalidad $V_1^* \le V_2^*$ (de modo que $V_{\text{adapt}} = V_1^*$ y $S_1 = M_1 = [q_1^-, q_1^+]$). Entonces $S_1 \cap S_2 = \emptyset$ (equivalente a $V_{\text{adapt}} > V_{\text{static}}$) **si y solo si** $\max_{q \in [q_1^-, q_1^+]} W_2(q) < V_1^*$, lo cual por unimodalidad de $W_2$ equivale exactamente a:
$$\big(q_1^+ < q_2^- \;\text{ y }\; W_2(q_1^+) < V_1^*\big) \quad \lor \quad \big(q_2^+ < q_1^- \;\text{ y }\; W_2(q_1^-) < V_1^*\big)$$

*(Nota: la mera separación de maximizadores $q_1^+ < q_2^-$ es necesaria para la primera rama, pero **no suficiente** si $W_2(q_1^+) \ge V_1^*$).*

---

## 4. Robustez frente a comisiones

### 4.1. Comisión común $\lambda \in (0, 1]$ multiplicando $f_\omega(q)$
Con $W_\omega^{(\lambda)}(q) = 1 - q + \lambda f_\omega(q)$:
- Máximo en $L$: $W_L^{(\lambda)}(\frac{1}{4}) = \frac{3 + 3\lambda}{4}$ (rentable si $\lambda > \frac{1}{3}$).
- Máximo en $H$: $W_H^{(\lambda)}(\frac{3}{4}) = \frac{1 + 5\lambda}{4}$ (rentable si $\lambda > \frac{3}{5}$).
- Para todo $\lambda \in (\frac{3}{5}, 1]$ se cumple $\frac{1 + 5\lambda}{4} \le \frac{3 + 3\lambda}{4}$, luego $V_{\text{adapt}}(\lambda) = \frac{1 + 5\lambda}{4} > 1$.
- En $[\frac{1}{4}, \frac{3}{4}]$, la intersección $W_L^{(\lambda)}(q^*) = W_H^{(\lambda)}(q^*)$ da $\frac{29}{40}\lambda = \frac{47}{30}\lambda q^* \implies \mathbf{q^* = \frac{87}{188}}$ (invariante frente a $\lambda$), con $V_{\text{static}}(\lambda) = \frac{101 + 145\lambda}{188} > 1$.
- **Brecha exacta:**
  $$\Delta V(\lambda) = V_{\text{adapt}}(\lambda) - V_{\text{static}}(\lambda) = \frac{9(5\lambda - 3)}{94}$$
- **Conclusión:** tanto la rentabilidad adaptable, como la rentabilidad estática, como la ventaja estricta $\Delta V(\lambda) > 0$ sobreviven exactamente en el mismo intervalo **$\lambda \in (\frac{3}{5}, 1]$** (hasta un $40\%$ de comisión efectiva).

### 4.2. Comisiones dependientes del estado $(\lambda_L, \lambda_H) \in (\frac{1}{3}, 1] \times (\frac{3}{5}, 1]$
Aplicando el Corolario del Teorema 2:
- Si $V_H^* \le V_L^*$ ($5\lambda_H - 3\lambda_L \le 2$): $V_{\text{adapt}} = V_H^*$ y $\Delta V > 0 \iff W_L^{(\lambda_L)}(\frac{3}{4}) < V_H^* \iff \frac{1}{4} + \frac{4}{5}\lambda_L < \frac{1 + 5\lambda_H}{4} \iff \frac{\lambda_L}{\lambda_H} < \frac{25}{16}$.
- Si $V_L^* < V_H^*$ ($5\lambda_H - 3\lambda_L > 2$): $V_{\text{adapt}} = V_L^*$ y $\Delta V > 0 \iff W_H^{(\lambda_H)}(\frac{1}{4}) < V_L^* \iff 1 + \frac{1}{4}(\frac{5}{3}\lambda_H - 1) < \frac{3 + 3\lambda_L}{4} \iff \frac{\lambda_L}{\lambda_H} > \frac{5}{9}$.

Luego la ventaja estricta sobrevive exactamente mientras **$\frac{5}{9} < \frac{\lambda_L}{\lambda_H} < \frac{25}{16}$**.

---

## 5. Auditoría bibliográfica de novedad

- **Wei y Zhang (2024), *Adjustability in Robust Linear Optimization* (Mathematical Programming):** caracterizan de forma general cuándo la adaptabilidad aporta valor estrictamente positivo en optimización lineal robusta (brecha minimax frente a políticas estáticas). Nuestro resultado para $|\Omega| < \infty$ sobre libros lineales a trozos es un **caso particular 1-dimensional** de este marco general.
- **Wu, Jin y Gao (2026), *Constrained Optimal Execution Problem in Limit Order Book Market with Stochastic Market Depth* (European Journal of Operational Research)** y **Ackermann et al. (2020), *Optimal Trade Execution in an Order Book Model with Stochastic Liquidity* (`arXiv:2006.05843`):** estudian control estocástico de **ejecución óptima de un único activo** con profundidad aleatoria en libros de órdenes (minimizando costes esperados o sensibles al riesgo). No abordan arbitraje cíclico multi-activo con liquidación alternativa (*unwind*) ni certificados deterministas de peor caso.
- **Valoración honesta de novedad:** la caracterización por intervalos ($S_\omega$ + Helly) es análisis convexo elemental en $\mathbb{R}$, no un teorema nuevo en optimización robusta general. La aportación específica de esta nota es cerrar de forma exacta la frontera en arbitraje triangular: ni la incertidumbre pura de inventario (libro fijo) ni los llenados parciales proporcionales homogéneos rompen el colapso de decisiones intermedias, mientras que la **incertidumbre observable sobre la forma multinivel del libro** sí produce una brecha estricta robusta a comisiones.

---

## 6. Limitaciones y cuestiones abiertas

1. El ejemplo asume tasas $r_1 = u_B = r_3 = 1$ deterministas y un libro $B \to C$ observable sin latencia posterior; si el libro cambia *después* de enviar $q_2$, se reintroduce riesgo de ejecución no observable.
2. Las tasas del nivel 1 ($3$ y $\frac{5}{3}$) son pedagógicas para obtener fracciones limpias; en mercados reales las primas son de puntos básicos ($1 + 10^{-3}$), aunque el teorema de intervalos y el mecanismo algebraico son independientes de la escala.
3. **Problema abierto natural:** acoplar **dos libros multinivel inciertos en serie** ($A \to B$ en etapa 1 y $B \to C$ en etapa 2) con incertidumbre acoplada entre ambos libros, donde el conjunto de decisiones óptimas vive en dimensión $\ge 2$ y ya no basta el teorema de Helly unidimensional.
