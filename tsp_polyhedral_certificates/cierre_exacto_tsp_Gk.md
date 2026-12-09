# Cierre exacto de la relajación lineal del TSP en la familia $G_k$ ($k \ge 3$ impar) mediante dos desigualdades Path

**Ámbito:** optimización combinatoria, poliedro del Problema del Viajante Simétrico ($\operatorname{STSP}(n)$), certificados duales analíticos.

---

## Resumen

Para cada entero impar $k \ge 3$, consideramos la clausura métrica del grafo $G_k$ de $n = 3(k+1)$ vértices (tres caminos disjuntos de longitud $k$ unidos por dos triángulos en sus extremos), una familia clásica con brecha de integralidad de Held–Karp que tiende a $\frac{4}{3}$. Demostramos analíticamente que el valor óptimo entero $\operatorname{OPT}(G_k) = 4k + 2$ queda certificado de forma exacta mediante la combinación dual con pesos $\frac{1}{2}$ de **únicamente dos desigualdades Path ($\operatorname{PWB}$) clásicas** de Cornuéjols–Fonlupt–Naddef (1985), sin recurrir a ecuaciones de grado, cortes de subtour (SEC), cotas $x_e \le 1$ ni otras facetas adicionales. Para $k = 3$, la segunda desigualdad degenera en una desigualdad 2-matching (peine de 3 dientes), cerrando también dicho caso con la misma fórmula.

---

## 1. Definición de la familia $G_k$

Para cada entero $k \ge 3$, sea $G_k = (V, E_k)$ el grafo no dirigido de $n = 3(k+1)$ vértices etiquetados como $(p, j)$ con $p \in \{0, 1, 2\}$ y $j \in \{0, 1, \dots, k\}$:

- **Tres caminos disjuntos de longitud $k$:** aristas $\{(p, j), (p, j+1)\}$ para todo $p \in \{0, 1, 2\}$ y $0 \le j < k$.
- **Dos triángulos extremos:** cliques sobre $\{(0, 0), (1, 0), (2, 0)\}$ y sobre $\{(0, k), (1, k), (2, k)\}$.

Todas las aristas de $G_k$ tienen peso $1$. La instancia del TSP simétrico sobre $K_n$ utiliza la matriz de distancias mínimas $w(u, v)$ en $G_k$ (clausura métrica). Es conocido que la relajación de Held–Karp satisface $\operatorname{HK}(G_k) = n = 3k + 3$, mientras que el óptimo entero es $\operatorname{OPT}(G_k) = 4k + 2$, de modo que $\frac{\operatorname{OPT}(G_k)}{\operatorname{HK}(G_k)} = \frac{4k+2}{3k+3} \to \frac{4}{3}$ cuando $k \to \infty$.

---

## 2. Definición de las dos desigualdades Path ($\operatorname{PWB}$)

Para $1 \le h \le k$, definimos los mangos anidados, los dientes completos y los dientes interiores:
$$H_h = \{(p, j) : p \in \{0, 1, 2\},\; 0 \le j < h\}, \qquad T_p = \{(p, j) : 0 \le j \le k\}, \qquad T'_p = \{(p, j) : 1 \le j \le k-1\}.$$

Para todo entero **impar** $k \ge 3$, consideramos las dos desigualdades 3-path de Cornuéjols–Fonlupt–Naddef (1985):

1. **Desigualdad exterior $\operatorname{PWB}_k$** ($k$ mangos anidados impares y $3$ dientes completos):
   $$\operatorname{PWB}_k(x) := \sum_{h=1}^{k} x(\delta(H_h)) + \sum_{p=0}^{2} x(\delta(T_p)) \;\ge\; 4k + 6.$$
2. **Desigualdad interior $\operatorname{PWB}_{k-2}^{\text{int}}$** ($k - 2$ mangos anidados impares y $3$ dientes interiores):
   $$\operatorname{PWB}_{k-2}^{\text{int}}(x) := \sum_{h=2}^{k-1} x(\delta(H_h)) + \sum_{p=0}^{2} x(\delta(T'_p)) \;\ge\; 4(k - 2) + 6 = 4k - 2.$$

Ambas desigualdades son válidas (y definen facetas de $\operatorname{STSP}(n)$) para todo ciclo hamiltoniano de $K_n$: cada diente $T_p$ (resp. $T'_p$) interseca las $k + 1$ cavidades de $\{H_1, \dots, H_k\}$ (resp. las $k - 1$ cavidades de $\{H_2, \dots, H_{k-1}\}$) en exactamente un vértice, y el número de mangos ($k$ y $k-2$) es impar. En el caso límite $k = 3$ ($n = 12$), $\operatorname{PWB}_1^{\text{int}}(x) = x(\delta(H_2)) + \sum_{p=0}^2 x(\delta(T'_p)) \ge 10$ es una desigualdad 2-matching (peine de 3 dientes de tamaño $2$).

**Observación de simetría.** Bajo la reflexión de extremos $\sigma(p, j) = (p, k - j)$, se cumple $\sigma(H_h) = V \setminus H_{k+1-h}$, por lo que $\delta(\sigma(H_h)) = \delta(H_{k+1-h})$, y los conjuntos $T_p$ y $T'_p$ son invariantes. En consecuencia, tanto $\operatorname{PWB}_k(x)$ como $\operatorname{PWB}_{k-2}^{\text{int}}(x)$ son invariantes frente a permutaciones de los caminos $p \in \{0, 1, 2\}$ y frente a la reflexión $j \leftrightarrow k - j$.

---

## 3. Teorema principal y demostración del certificado dual

**Teorema.** *Para todo entero impar $k \ge 3$, el valor óptimo del TSP en la clausura métrica de $G_k$ es $\operatorname{OPT}(G_k) = 4k + 2$, y queda certificado exactamente para todo $x \ge 0$ por la desigualdad dual:*
$$\frac{1}{2}\operatorname{PWB}_k(x) + \frac{1}{2}\operatorname{PWB}_{k-2}^{\text{int}}(x) \;\le\; w(x).$$

*Demostración.* Sea $c(u, v)$ el coeficiente de la arista $uv$ en $\operatorname{PWB}_k(x) + \operatorname{PWB}_{k-2}^{\text{int}}(x)$. Probamos que $c(u, v) \le 2w(u, v)$ para todo par de vértices distintos $u = (p, a)$ y $v = (q, b)$.

### Caso 1: mismo camino ($p = q$, con $0 \le a < b \le k$)

La distancia métrica es $w(u, v) = b - a$. En $\operatorname{PWB}_k$, la arista $uv$ cruza exactamente $b - a$ mangos ($H_{a+1}, \dots, H_b$) y $0$ dientes $T_p$. Analizamos la aportación de $\operatorname{PWB}_{k-2}^{\text{int}}$:

- **Subcaso 1a ($1 \le a < b \le k - 1$):** cruza $b - a$ mangos interiores y $0$ dientes $T'_p$, luego $c(u, v) = 2(b - a) = 2w(u, v)$.
- **Subcaso 1b ($a = 0,\; 1 \le b \le k - 1$, o simétricamente $1 \le a \le k - 1,\; b = k$):** cruza $b - 1$ mangos interiores y $1$ diente interior ($T'_p$), luego $c(u, v) = b + (b - 1) + 1 = 2b = 2w(u, v)$.
- **Subcaso 1c ($a = 0,\; b = k$):** cruza los $k - 2$ mangos interiores y $0$ dientes interiores, luego $c(u, v) = k + (k - 2) = 2k - 2 < 2k = 2w(u, v)$.

### Caso 2: caminos distintos ($p \ne q$)

Por simetría entre vértices y bajo la reflexión $j \leftrightarrow k - j$, suponemos sin pérdida de generalidad que $a \le b$ y $a + b \le k$. Entonces el camino más corto entre $u$ y $v$ pasa por el triángulo en $j = 0$ (longitud $a + b + 1 \le 2k - (a + b) + 1$), de modo que $w(u, v) = a + b + 1$. En $\operatorname{PWB}_k$, la arista cruza $b - a$ mangos y $2$ dientes ($T_p, T_q$), aportando $(b - a) + 2$. Analizamos $\operatorname{PWB}_{k-2}^{\text{int}}$:

- **Subcaso 2a ($a = 0,\; b = 0$):** no cruza ningún mango interior ni ningún diente interior, luego $c(u, v) = 2 = 2w(u, v)$.
- **Subcaso 2b ($a = 0,\; 1 \le b \le k - 1$):** cruza $b - 1$ mangos interiores y $1$ diente interior ($T'_q$), luego $c(u, v) = (b + 2) + (b - 1) + 1 = 2b + 2 = 2w(u, v)$.
- **Subcaso 2c ($a = 0,\; b = k$):** cruza los $k - 2$ mangos interiores y $0$ dientes interiores, luego $c(u, v) = (k + 2) + (k - 2) = 2k < 2(k + 1) = 2w(u, v)$.
- **Subcaso 2d ($1 \le a \le b \le k - 1$, única opción restante bajo $a + b \le k$):** cruza $b - a$ mangos interiores y $2$ dientes interiores ($T'_p, T'_q$), luego:
  $$c(u, v) = 2(b - a) + 4 \;\le\; 2(a + b + 1) = 2w(u, v),$$
  ya que $a \ge 1 \implies 4a \ge 4 > 2$.

En todos los casos se verifica $c(u, v) \le 2w(u, v)$. Por tanto, para todo vector $x \ge 0$ que satisfaga ambas desigualdades Path:
$$w(x) \;\ge\; \frac{1}{2}\operatorname{PWB}_k(x) + \frac{1}{2}\operatorname{PWB}_{k-2}^{\text{int}}(x) \;\ge\; \frac{1}{2}(4k + 6) + \frac{1}{2}(4k - 2) = 4k + 2.$$

### Certificado primal (cierre exacto)

El ciclo hamiltoniano explícito
$$(0,0) \to (1,0) \to (2,0) \to (2,1) \to \cdots \to (2,k) \to (1,k) \to \cdots \to (1,1) \to (0,k) \to \cdots \to (0,1) \to (0,0)$$
recorre todos los $3(k+1)$ vértices exactamente una vez. Sus aristas tienen pesos: $1 + 1 + k + 1 + (k - 1) + k + k = 4k + 2$ (puesto que $w((1,1), (0,k)) = (k - 1) + 1 = k$). Como el coste primal coincide con la cota inferior dual, queda probado que $\operatorname{LP} = \operatorname{OPT}(G_k) = 4k + 2$. $\blacksquare$

*(Verificación computacional adicional: se comprobó exhaustivamente que $\max_{u \ne v} [c(u, v) - 2w(u, v)] = 0$, $w(x^*) = 4k + 2$, $\operatorname{PWB}_k(x^*) = 4k + 6$ y $\operatorname{PWB}_{k-2}^{\text{int}}(x^*) = 4k - 2$ para $k \in \{5, 7, 9, 11, 13\}$).*

---

## 4. Alcance y valoración científica

- **Lo demostrado:** un certificado dual analítico cerrado de tamaño constante ($2$ desigualdades, sin ecuaciones de grado ni cortes de subtour) que cierra exactamente la relajación lineal del TSP en toda la familia infinita impar $G_k$ ($k \ge 3$).
- **Límites:** tanto la familia $G_k$ (instancias estándar que alcanzan asintóticamente la brecha $\frac{4}{3}$ de Held–Karp) como las desigualdades Path ($\operatorname{PWB}$) son clásicas en la literatura del TSP; el resultado no introduce una nueva familia de facetas ni afecta a la complejidad computacional del TSP.

---

## Referencias

1. Cornuéjols, G., Fonlupt, J. y Naddef, D. (1985). *The Traveling Salesman Problem on a Graph and Some Related Integer Polyhedra*. Mathematical Programming, 33(1), 1–27.
2. Applegate, D. L., Bixby, R. E., Chvátal, V. y Cook, W. J. (2006). *The Traveling Salesman Problem: A Computational Study*. Princeton University Press.
