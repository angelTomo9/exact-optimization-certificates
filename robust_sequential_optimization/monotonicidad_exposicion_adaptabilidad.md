# Monotonicidad de la exposición inicial bajo adaptabilidad en optimización robusta secuencial

**Ámbito:** optimización robusta escalar de dos etapas, incertidumbre observable, funciones de continuación cóncavas y coste inicial no decreciente.

---

## Resumen

Se analiza un problema escalar de optimización robusta secuencial en dos etapas en el que una decisión inicial $x \in [0, X_{\max}]$ fija la cota superior disponible para una segunda decisión $q \in [0, x]$, adoptada tras observar el estado de incertidumbre $\omega \in \Omega$. Para cada estado $\omega$, el rendimiento incremental de la segunda etapa viene dado por una función continua y cóncava $g_\omega$, mientras que la primera etapa incurre en un coste $c(x)$ continuo y no decreciente.

Comparando el valor estático $V_S$ (ambas decisiones fijadas *ex ante*) frente al valor adaptable $V_A$ ($q = q(\omega)$ elegido *ex post*), demostramos que la envolvente robusta adaptable $H(x)$ domina a la función de rendimiento estático $G(x)$ con diferencia $D(x) = H(x) - G(x)$ no decreciente y, más aún, que ambas coinciden exactamente en $[0, x_S^+]$, donde $x_S^+$ es el mayor óptimo estático. Como consecuencia, los extremos de los conjuntos óptimos satisfacen $x_A^- \ge x_S^-$ y $x_A^+ \ge x_S^+$, y bajo ventaja estricta de adaptabilidad ($V_A > V_S$) **todo** óptimo adaptable satisface $x_A^* > x_S^+$. Se establecen además cotas cuantitativas para costes estrictamente convexos, $\mu$-fuertemente convexos y convexos diferenciables lateralmente, se valida la necesidad de las hipótesis mediante contraejemplos y se aplica el marco a un ciclo de arbitraje secuencial con dos libros multinivel y coste de *unwind*, obteniendo una brecha exacta $\Delta V = \frac{11}{240}$ con expansión de exposición de $\frac{5}{12}$ a $\frac{7}{12}$.

---

## 1. Modelo matemático

Sea $X = [0, X_{\max}]$ con $X_{\max} > 0$, y sea $\Omega$ un espacio topológico compacto no vacío (en particular, cualquier conjunto finito con la topología discreta). Suponemos:

1. La aplicación $(\omega, x) \mapsto g_\omega(x) \in \mathbb{R}$ es conjuntamente continua en $\Omega \times X$, y para cada $\omega \in \Omega$, la función $g_\omega : X \to \mathbb{R}$ es cóncava.
2. La función de coste inicial $c : X \to \mathbb{R}$ es continua y no decreciente.
3. La decisión inicial es $x \in X$ (tomada antes de observar $\omega$) y la segunda decisión es $q \in [0, x]$.

El rendimiento neto asociado a la realización $\omega \in \Omega$ es:
$$\Pi_\omega(x, q) = g_\omega(q) - c(x).$$

### 1.1. Problema estático

Cuando tanto $x$ como $q$ se fijan antes de observar $\omega$:
$$V_S = \max_{\substack{x \in X \\ 0 \le q \le x}} \min_{\omega \in \Omega} \big[g_\omega(q) - c(x)\big].$$
Como $c$ es no decreciente, para todo $q \in X$ fijo es óptimo escoger $x = q$. Definiendo
$$G(x) := \min_{\omega \in \Omega} g_\omega(x),$$
el problema estático se reduce a:
$$V_S = \max_{x \in X} \big[G(x) - c(x)\big].$$

### 1.2. Problema adaptable

Cuando $q = q(\omega) \in [0, x]$ se selecciona tras observar $\omega$:
$$V_A = \max_{x \in X} \min_{\omega \in \Omega} \max_{0 \le q \le x} \big[g_\omega(q) - c(x)\big].$$
Definimos la envolvente de continuación por estado y su peor caso:
$$\widetilde{g}_\omega(x) := \max_{0 \le q \le x} g_\omega(q), \qquad H(x) := \min_{\omega \in \Omega} \widetilde{g}_\omega(x).$$
Entonces:
$$V_A = \max_{x \in X} \big[H(x) - c(x)\big].$$
Dado que $q = x$ siempre es admisible, se cumple $H(x) \ge G(x)$ para todo $x \in X$, de modo que $V_A \ge V_S$. Definimos el valor de la adaptabilidad como $\Delta V := V_A - V_S \ge 0$.

---

## 2. Lemas estructurales

**Lema 1 (Propiedades de $G$ y $H$).** *Para cada $\omega \in \Omega$, $\widetilde{g}_\omega$ es continua, no decreciente y cóncava en $X$. Además, $(\omega, x) \mapsto \widetilde{g}_\omega(x)$ es conjuntamente continua en $\Omega \times X$, por lo que $G$ y $H$ son continuas y cóncavas en $X$, y $H$ es no decreciente.*

*Demostración.* La monotonía de $\widetilde{g}_\omega$ es inmediata porque $[0, x]$ crece con $x$. Para la concavidad, sean $x_1, x_2 \in X$ con maximizadores $q_1 \in [0, x_1]$, $q_2 \in [0, x_2]$ y $\lambda \in [0, 1]$. Ponemos $x_\lambda = (1-\lambda)x_1 + \lambda x_2$ y $q_\lambda = (1-\lambda)q_1 + \lambda q_2 \in [0, x_\lambda]$. Por concavidad de $g_\omega$:
$$\widetilde{g}_\omega(x_\lambda) \ge g_\omega(q_\lambda) \ge (1-\lambda)g_\omega(q_1) + \lambda g_\omega(q_2) = (1-\lambda)\widetilde{g}_\omega(x_1) + \lambda \widetilde{g}_\omega(x_2).$$
Escribiendo $\widetilde{g}_\omega(x) = \max_{t \in [0,1]} g_\omega(tx)$, como $(\omega, x, t) \mapsto g_\omega(tx)$ es continua en $\Omega \times X \times [0,1]$ y $[0,1]$ es compacto, el teorema del máximo de Berge garantiza la continuidad conjunta de $(\omega, x) \mapsto \widetilde{g}_\omega(x)$. Aplicando nuevamente el teorema de Berge sobre el compacto $\Omega$, $G$ y $H$ están bien definidas (los mínimos se alcanzan) y son continuas. Como el mínimo puntual de funciones cóncavas es cóncavo y el de funciones no decrecientes es no decreciente, $G$ y $H$ son cóncavas y $H$ es no decreciente. $\blacksquare$

**Lema 2 (Descenso estricto de $G$ tras una brecha positiva).** *Si existe $x_0 \in X$ tal que $H(x_0) > G(x_0)$, entonces $G(x) < G(x_0)$ para todo $x \in (x_0, X_{\max}]$.*

*Demostración.* Sea $\omega_0 \in \Omega$ tal que $g_{\omega_0}(x_0) = G(x_0)$. Como $\widetilde{g}_{\omega_0}(x_0) \ge H(x_0) > G(x_0) = g_{\omega_0}(x_0)$, existe $q_0 \in [0, x_0)$ tal que $g_{\omega_0}(q_0) > g_{\omega_0}(x_0)$. Para cualquier $x > x_0$, escribimos $x_0 = (1-\lambda)q_0 + \lambda x$ con $\lambda = \frac{x_0 - q_0}{x - q_0} \in (0, 1)$. Por concavidad de $g_{\omega_0}$:
$$g_{\omega_0}(x_0) \ge (1-\lambda)g_{\omega_0}(q_0) + \lambda g_{\omega_0}(x) > (1-\lambda)g_{\omega_0}(x_0) + \lambda g_{\omega_0}(x),$$
lo que implica $g_{\omega_0}(x) < g_{\omega_0}(x_0) = G(x_0)$. Luego $G(x) \le g_{\omega_0}(x) < G(x_0)$. $\blacksquare$

**Lema 3 (Monotonía de la ventaja de continuación).** *La función $D(x) := H(x) - G(x)$ es no decreciente en $X$. Más aún, si $D(x_1) > 0$, entonces $D(x_2) > D(x_1)$ para todo $x_2 > x_1$.*

*Demostración.* Sean $x_1 < x_2$. Si $D(x_1) = 0$, entonces $D(x_2) \ge 0 = D(x_1)$ pues $H \ge G$. Si $D(x_1) > 0$, el Lema 2 da $G(x_2) < G(x_1)$ y el Lema 1 da $H(x_2) \ge H(x_1)$, luego $D(x_2) = H(x_2) - G(x_2) > H(x_1) - G(x_1) = D(x_1)$. $\blacksquare$

---

## 3. Teorema principal: expansión de la exposición inicial

Por continuidad sobre el compacto $X$, los conjuntos de maximizadores
$$S := \arg\max_{x \in X} \big[G(x) - c(x)\big], \qquad A := \arg\max_{x \in X} \big[H(x) - c(x)\big]$$
son compactos y no vacíos. Denotamos sus extremos por $x_S^- = \min S$, $x_S^+ = \max S$, $x_A^- = \min A$ y $x_A^+ = \max A$.

**Teorema 1 (Monotonicidad de la exposición inicial bajo adaptabilidad).** *Bajo las hipótesis de la Sección 1:*
1. *(Coincidencia hasta el mayor óptimo estático)* $H(x) = G(x)$ para todo $x \in [0, x_S^+]$.
2. *(Orden de extremos)* $x_A^- \ge x_S^-$ y $x_A^+ \ge x_S^+$.
3. *(Separación estricta bajo ventaja positiva)* Si $V_A > V_S$, entonces todo $x_A^* \in A$ satisface $x_A^* > x_S^+$.

*Demostración.*
1. Si $x_S^+ = 0$, la igualdad es inmediata porque $\widetilde{g}_\omega(0) = g_\omega(0)$. Supongamos $x_S^+ > 0$ y sea $x_0 \in [0, x_S^+)$. Si $H(x_0) > G(x_0)$, el Lema 2 implica $G(x_S^+) < G(x_0)$; como $c$ es no decreciente, $c(x_S^+) \ge c(x_0)$, de donde $G(x_S^+) - c(x_S^+) < G(x_0) - c(x_0)$, contradiciendo $x_S^+ \in S$. Por tanto, $H(x_0) = G(x_0)$ para todo $x_0 < x_S^+$. Por continuidad de $H - G$, tomando el límite $x_0 \to (x_S^+)^-$ se obtiene $H(x_S^+) = G(x_S^+)$.
2. Si $x < x_S^-$, entonces $x \le x_S^+$ y por (1) resulta $H(x) - c(x) = G(x) - c(x) < V_S \le V_A$, luego $x \notin A$ y $x_A^- \ge x_S^-$. Para el extremo superior: si $V_A > V_S$, el apartado (3) implica $x_A^+ \ge x_A^- > x_S^+$; si $V_A = V_S$, por (1) se tiene $H(x_S^+) - c(x_S^+) = G(x_S^+) - c(x_S^+) = V_S = V_A$, luego $x_S^+ \in A$ y $x_A^+ \ge x_S^+$.
3. Si $V_A > V_S$ y existiera $x_A^* \in A$ con $x_A^* \le x_S^+$, entonces por (1) tendríamos $V_A = H(x_A^*) - c(x_A^*) = G(x_A^*) - c(x_A^*) \le V_S$, contradicción. Luego $x_A^* > x_S^+$. $\blacksquare$

**Relación con Topkis (1978).** Para $\theta \in [0, 1]$, la familia $F(x, \theta) = (1-\theta)[G(x) - c(x)] + \theta[H(x) - c(x)]$ tiene diferencias crecientes en $(x, \theta)$ porque $F(x, 1) - F(x, 0) = D(x)$ es no decreciente (Lema 3). El teorema de monotonía de Topkis proporciona directamente el orden débil en sentido fuerte de conjuntos (apartado 2); la aportación específica adicional del Teorema 1 es la identidad exacta $H = G$ en $[0, x_S^+]$ (apartado 1), de la que se deriva la separación estricta uniforme de todos los óptimos adaptables cuando $\Delta V > 0$ (apartado 3).

---

## 4. Consecuencias bajo convexidad del coste

**Corolario 1 (Coste estrictamente convexo).** *Si $c$ es estrictamente convexa y no decreciente, los óptimos $x_S^*$ y $x_A^*$ son únicos, satisfacen $x_A^* \ge x_S^*$, y cumplen la equivalencia:*
$$x_A^* > x_S^* \;\iff\; V_A > V_S.$$

*Demostración.* $G - c$ y $H - c$ son estrictamente cóncavas, luego $S = \{x_S^*\}$ y $A = \{x_A^*\}$. Por el Teorema 1(2), $x_A^* \ge x_S^*$. Si $V_A > V_S$, el Teorema 1(3) da $x_A^* > x_S^*$. Recíprocamente, si $V_A = V_S$, por el Teorema 1(1) se tiene $H(x_S^*) - c(x_S^*) = G(x_S^*) - c(x_S^*) = V_A$, luego $x_S^* \in A = \{x_A^*\}$ y $x_A^* = x_S^*$. $\blacksquare$

**Corolario 2 (Cota superior bajo convexidad fuerte).** *Si $c$ es $\mu$-fuertemente convexa ($\mu > 0$) y no decreciente, los óptimos únicos $x_S^*$ y $x_A^*$ satisfacen:*
$$x_A^* - x_S^* \;\le\; \sqrt{\frac{2\Delta V}{\mu}}.$$

*Demostración.* Como $H$ es cóncava, $f := c - H$ es $\mu$-fuertemente convexa en $X$ y alcanza su mínimo único en $x_A^*$. Por optimalidad de primer orden sobre el convexo $X$, existe un subgradiente $v \in \partial f(x_A^*)$ tal que $v(x - x_A^*) \ge 0$ para todo $x \in X$. La $\mu$-convexidad fuerte en $x = x_S^*$ da:
$$f(x_S^*) \ge f(x_A^*) + v(x_S^* - x_A^*) + \frac{\mu}{2}(x_A^* - x_S^*)^2 \ge f(x_A^*) + \frac{\mu}{2}(x_A^* - x_S^*)^2.$$
Por el Teorema 1(1), $f(x_S^*) = c(x_S^*) - H(x_S^*) = c(x_S^*) - G(x_S^*) = -V_S$, mientras que $f(x_A^*) = -V_A$. Reordenando se obtiene $\Delta V \ge \frac{\mu}{2}(x_A^* - x_S^*)^2$. $\blacksquare$

**Corolario 3 (Cota inferior mediante derivadas laterales).** *Si $c$ es convexa y no decreciente, $\Delta V > 0$, y la derivada lateral derecha $H'_+(x_S^+)$ es finita, entonces todo $x_A^* \in A$ cumple $H'_+(x_S^+) - c'_+(x_S^+) > 0$ y:*
$$x_A^* - x_S^+ \;\ge\; \frac{\Delta V}{H'_+(x_S^+) - c'_+(x_S^+)}.$$

*Demostración.* Por el Teorema 1(3), $x_A^* > x_S^+$, luego $x_S^+ < X_{\max}$ y $c'_+(x_S^+) \in [0, +\infty)$ es finita. Por concavidad de $H$ y convexidad de $c$:
$$H(x_A^*) - H(x_S^+) \le H'_+(x_S^+)(x_A^* - x_S^+), \qquad c(x_A^*) - c(x_S^+) \ge c'_+(x_S^+)(x_A^* - x_S^+).$$
Restando y usando $H(x_S^+) - c(x_S^+) = V_S$ (Teorema 1(1)), se obtiene $\Delta V \le [H'_+(x_S^+) - c'_+(x_S^+)](x_A^* - x_S^+)$. Como $\Delta V > 0$ y $x_A^* - x_S^+ > 0$, el denominador es estrictamente positivo y se despeja la cota. $\blacksquare$

---

## 5. Aplicación: ciclo secuencial con dos libros multinivel y coste de *unwind*

Partimos de $1$ unidad de $A$. En la etapa 1 se convierte $q_1 \in [0, 1]$ de $A$ en $x = f_1(q_1)$ unidades de $B$; tras observar $\omega \in \{L, H\}$, en la etapa 2 se convierte $q \in [0, x]$ de $B$ en $f_\omega(q)$ de $C$. Finalmente, $C \to A$ liquida a tasa $r_3 = 1$ y el residual $x - q$ de $B$ se liquida (*unwind* $B \to A$) a tasa $u_B = \frac{4}{5}$.

- **Libro $A \to B$ (dos niveles):** nivel 1 $(d = \frac{1}{2}, r = 1)$, nivel 2 $(d = \frac{1}{2}, r = \frac{4}{5})$. La profundidad máxima obtenible en $B$ es $X_{\max} = \frac{9}{10}$, con inversa $K(x) = f_1^{-1}(x)$:
  $$K(x) = \begin{cases} x & x \in [0, \frac{1}{2}], \\ \frac{5}{4}x - \frac{1}{8} & x \in [\frac{1}{2}, \frac{9}{10}], \end{cases} \qquad c(x) := K(x) - \frac{4}{5}x = \begin{cases} \frac{1}{5}x & x \in [0, \frac{1}{2}], \\ \frac{9}{20}x - \frac{1}{8} & x \in [\frac{1}{2}, \frac{9}{10}]. \end{cases}$$
  No existe arbitraje bilateral ($1 \cdot \frac{4}{5} < 1$) y $c$ es continua, estrictamente creciente y convexa.
- **Libro $B \to C$ ($\Omega = \{L, H\}$):**
  - Estado $L$: nivel 1 $(\frac{1}{4}, \frac{11}{5})$, nivel 2 $(\frac{3}{4}, \frac{1}{5})$.
  - Estado $H$: nivel 1 $(\frac{3}{4}, \frac{7}{5})$, nivel 2 $(\frac{1}{4}, \frac{1}{5})$.
  Definimos $g_\omega(q) := f_\omega(q) - \frac{4}{5}q$:
  $$g_L(q) = \begin{cases} \frac{7}{5}q & q \le \frac{1}{4}, \\ \frac{1}{2} - \frac{3}{5}q & q \ge \frac{1}{4}, \end{cases} \qquad g_H(q) = \begin{cases} \frac{3}{5}q & q \le \frac{3}{4}, \\ \frac{9}{10} - \frac{3}{5}q & q \ge \frac{3}{4}. \end{cases}$$
- **Beneficio neto:** $W_\omega(x, q) - 1 = \big(1 - K(x) + \frac{4}{5}(x - q) + f_\omega(q)\big) - 1 = g_\omega(q) - c(x)$.

### Resolución exacta

- **Estática:** $G(x) = \min\{g_L(x), g_H(x)\}$ coincide con $\frac{3}{5}x$ en $[0, \frac{5}{12}]$ y con $\frac{1}{2} - \frac{3}{5}x$ en $[\frac{5}{12}, \frac{9}{10}]$. El objetivo $G(x) - c(x)$ crece con pendiente $\frac{2}{5}$ en $[0, \frac{5}{12}]$ y decrece después, alcanzando su único máximo en:
  $$x_S^* = \frac{5}{12}, \qquad q_{1,S}^* = K\!\left(\frac{5}{12}\right) = \frac{5}{12}, \qquad V_S = \frac{1}{6}.$$
- **Adaptable:** $\widetilde{g}_L(x) = \min\{\frac{7}{5}x, \frac{7}{20}\}$ y $\widetilde{g}_H(x) = \min\{\frac{3}{5}x, \frac{9}{20}\}$, de modo que $H(x) = \min\{\frac{3}{5}x, \frac{7}{20}\}$. El objetivo $H(x) - c(x)$ crece con pendiente $\frac{2}{5}$ en $[0, \frac{1}{2}]$, con pendiente $\frac{3}{5} - \frac{9}{20} = \frac{3}{20}$ en $[\frac{1}{2}, \frac{7}{12}]$, y decrece en $[\frac{7}{12}, \frac{9}{10}]$. Su único máximo es:
  $$x_A^* = \frac{7}{12}, \qquad q_{1,A}^* = K\!\left(\frac{7}{12}\right) = \frac{29}{48}, \qquad V_A = \frac{17}{80},$$
  con decisiones de segunda etapa $q_{2,L}^* = \frac{1}{4}$ y $q_{2,H}^* = \frac{7}{12}$, y riqueza final $W_L = W_H = \frac{97}{80}$.
- **Verificación de los teoremas:**
  - $H(x) = G(x) = \frac{3}{5}x$ en todo $[0, \frac{5}{12}]$.
  - $\Delta V = \frac{17}{80} - \frac{1}{6} = \frac{11}{240} > 0$ y $x_A^* - x_S^* = \frac{7}{12} - \frac{5}{12} = \frac{1}{6} > 0$.
  - Corolario 3 en $x_S^+ = \frac{5}{12}$: $H'_+(\frac{5}{12}) = \frac{3}{5}$, $c'_+(\frac{5}{12}) = \frac{1}{5}$, luego $\frac{\Delta V}{H'_+ - c'_+} = \frac{11/240}{2/5} = \frac{11}{96} \le \frac{16}{96} = \frac{1}{6}$.

---

## 6. Contraejemplos sobre la necesidad de las hipótesis

1. **Coste no decreciente es esencial:** en $X = [0, 1]$ con $g_L(x) = 1 - x$, $g_H(x) = 2x$ y $c(x) = -2x$ (decreciente), se tiene $G(x) - c(x) = \min(1 + x, 4x)$ y $H(x) - c(x) = \min(1, 2x) + 2x$. Ambos alcanzan su único máximo en $x_S^* = x_A^* = 1$, con $V_A = 3 > 2 = V_S$ y $H(1) = 1 > 0 = G(1)$, violando los apartados (1) y (3) del Teorema 1.
2. **Concavidad de $g_\omega$ es esencial:** para un único estado con $g$ lineal a trozos por $(0,0), (\frac{1}{4}, 1), (\frac{1}{2}, 0), (\frac{3}{4}, 2), (1, 0)$ y $c \equiv 0$, el máximo estático es $x_S^+ = \frac{3}{4}$, pero $H(\frac{1}{2}) = 1 > 0 = G(\frac{1}{2})$, fallando el apartado (1).
3. **Multiplicidad de óptimos con $\Delta V = 0$:** si $G - c$ y $H - c$ son constantes en un intervalo, $S$ y $A$ pueden solaparse; la separación estricta $x_A^* > x_S^+$ exige $\Delta V > 0$.

---

## 7. Limitaciones y líneas abiertas

El resultado depende del carácter escalar de $x$, de las dos etapas, de la observación exacta de $\omega$ antes de elegir $q$ y de la ausencia de incertidumbre en la primera pata y en la liquidación residual. Quedan abiertas las extensiones a exposición inicial multidimensional ($x \in \mathbb{R}^d$), dos libros inciertos acoplados en serie, *unwind* con profundidad limitada o coste dependiente del estado, y evolución posterior del libro tras enviar $q$.

---

## Referencias

1. Topkis, D. M. (1978). *Minimizing a Submodular Function on a Lattice*. Operations Research, 26(2), 305–321.
2. Milgrom, P. y Shannon, C. (1994). *Monotone Comparative Statics*. Econometrica, 62(1), 157–180.
3. Wei, N. y Zhang, P. (2024). *Adjustability in Robust Linear Optimization*. Mathematical Programming, 208, 581–628.
4. Wu, W., Jin, C., Gao, J. y Yan, J. (2026). *Constrained Optimal Execution Problem in Limit Order Book Market with Stochastic Market Depth*. European Journal of Operational Research.
