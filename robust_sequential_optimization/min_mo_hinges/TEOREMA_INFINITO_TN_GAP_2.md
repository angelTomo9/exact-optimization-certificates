# Teorema de Realizabilidad de la Familia Infinita $\mathcal{T}_n = \binom{[n]}{n-1}$ en MIN-MO-HINGES
## Brecha de integralidad exacta $2 - \frac{2}{n} \xrightarrow{n \to \infty} 2$ en dimensión fija $d = 3$

**Fecha:** 2026-12-13  
**Verificador standalone sin punto flotante:** [`verify_tn_infinite_theorem.py`](verify_tn_infinite_theorem.py) (`0` floats, solo biblioteca estándar, aritmética racional `fractions.Fraction` + aritmética simbólica exacta en $\mathbb{Q}(\lambda)$ con cotas de Bernstein).

---

## 1. Definición unificada de la instancia $\mathcal{I}_n$ ($\forall n \ge 4$, indexación 1 a 1)

Sobre el conjunto de incertidumbre presupuestado fijo:
$$\mathcal{U}_{5/2} = \{\xi \in [0,1]^3 : \xi_1 + \xi_2 + \xi_3 \le \tfrac{5}{2}\},$$
con demanda afín $d(\xi) = -17 + 25\xi_1 + 10\xi_2 + 10\xi_3$, primera capacidad $S_1(\xi) = 10\xi_1 + 20\xi_3$ y capacidad intermedia total $T(\xi) = 50 - 30\xi_1 - 15\xi_2 - 10\xi_3 \ge 0$:

Para **todo** entero $n \ge 4$, definimos una instancia racional $\mathcal{I}_n$ con exactamente **$n$ generadores/etapas** indexados por $j \in \{0, 1, \dots, n-1\}$:

1. **Capacidades $C_j(\xi)$ por etapa $j$:**
   - **Etapa $j = 0$:** $C_0(\xi) = S_1(\xi) = 10\xi_1 + 20\xi_3$.
   - **Etapas intermedias $j \in \{1, \dots, n-2\}$** ($n-2$ etapas disjuntas de la etapa final, que subdividen $T(\xi)$): $C_j(\xi) = w_j T(\xi)$, con pesos $w_j > 0$, $\sum_{j=1}^{n-2} w_j = 1$:
     - Para $n = 4$ ($j \in \{1, 2\}$): $w_1 = \frac{4}{5}$, $w_2 = \frac{1}{5}$.
     - Para $n \ge 5$ ($j \in \{1, \dots, n-2\}$):
       $$w_1 = \frac{4}{5}, \qquad w_j = \frac{1}{100(n-4)} \;\;(j = 2, \dots, n-3), \qquad w_{n-2} = \frac{19}{100}.$$
   - **Etapa final $j = n - 1$:** sin límite superior ($C_{n-1} = +\infty$, capacidad suficiente para satisfacer toda demanda residual).

2. **Costes marginales estrictamente crecientes ($j = 0, \dots, n-1$, con $\varepsilon = \frac{1}{100}$):**
   $$c_0 = 8, \qquad c_j = 10 + \frac{j-1}{100(n-3)} \in \left[10,\, 10 + \frac{1}{100}\right] \;\;(j = 1, \dots, n-2), \qquad c_{n-1} = 19.$$
   En particular, $c_1 = 10$ y $c_{n-2} = 10 + \frac{1}{100}$ para **todo** $n \ge 4$.

3. **Bisagras canónicas ($\phi_r$, $r = 0, 1, \dots, n-1$):**  
   Definimos los cortes acumulados $\lambda_k := \sum_{j=1}^{k} w_j$ ($k = 1, \dots, n-2$). Se cumple:
   - $\phi_0(\xi) = d(\xi)$, $\theta_0 = [\phi_0]_+$.
   - $\phi_1(\xi) = d(\xi) - C_0(\xi) = \phi_1(\xi)$ ($\lambda_0 = 0$), $\theta_1 = [\phi_1]_+$.
   - **Bisagras interiores ($r = 2, \dots, n-2$):** $\phi_r(\xi) = \phi_1(\xi) - \lambda_{r-1} T(\xi)$, con:
     $$\lambda_1 = \frac{4}{5}, \qquad \lambda_{r-1} = \frac{4}{5} + \frac{r-2}{100(n-4)} \in \left[\frac{4}{5},\, \frac{81}{100}\right] \quad \forall r \in \{2, \dots, n-2\},\;\forall n \ge 4.$$
     (Para $n=4$, el único índice interior es $r=2$ con $\lambda_1 = \frac{4}{5} \in [\frac{4}{5}, \frac{81}{100}]$; para $n \ge 5$, hay $n-3$ cortes estrictamente crecientes en $[\frac{4}{5}, \frac{81}{100}]$.)
   - **Última bisagra ($r = n - 1$):** $\phi_{n-1}(\xi) = \phi_1(\xi) - T(\xi)$ ($\lambda_{n-2} = 1$).

---

## 2. Enunciado del Teorema Principal

**Teorema (Realizabilidad exacta de $\mathcal{T}_n = \binom{[n]}{n-1}$ en dimensión fija $d = 3$).**  
Para **todo** entero $n \ge 4$, la instancia racional $\mathcal{I}_n$ definida arriba satisface:
1. $C_j(\xi) \ge 0$ en $\mathcal{U}_{5/2}$, todas las bisagras $\phi_0 \ge \phi_1 \ge \dots \ge \phi_{n-1}$ son activas ($\min \phi_r < 0 < \max \phi_r$) y el óptimo robusto con recurso completo es exactamente $C^{*(n)} = 217$.
2. $\mathcal{F}_{\min}^{(n)} = \binom{[n]}{2}$ (toda pareja $\{i, j\} \subset \{0, \dots, n-1\}$ admite una política MO-hinge continua globalmente factible con coste $\le 217$; ningún singleton $\{i\}$ es factible a coste $217$).
3. $\mathcal{H}_{\min}^{(n)} = b(\mathcal{F}_{\min}^{(n)}) = \mathcal{T}_n = \binom{[n]}{n-1}$, con certificados duales atómicos explícitos $\widetilde{\mu}^{(i)}$ admisibles sobre $\mathcal{I}_n$ tales que $g^{(n)}(\widetilde{\mu}^{(i)}) > 217$ y soporte residual exacto $N(\widetilde{\mu}^{(i)}) = [n] \setminus \{i\}$.
4. El poliedro de cobertura $Q(\mathcal{T}_n)$ tiene $|\det(J_n - I_n)| = n - 1$, único minimizador LP $z^* = \frac{1}{n-1}\mathbf{1}_n$ de valor $\tau^*(\mathcal{T}_n) = \frac{n}{n-1}$, óptimo entero $\tau(\mathcal{T}_n) = 2$, y **brecha de integralidad exacta**:
$$\operatorname{gap}(\mathcal{T}_n) = 2 - \frac{2}{n} \xrightarrow{n \to \infty} 2.$$

---

## 3. Estructura de la demostración (4 Lemas verificados sin punto flotante)

1. **Lema 1 (Invariancia exacta de $C^{*(n)} = 217$):**  
   En la instancia base $K_3$ ($c=(8,10,19)$, capacidades $(S_1, T, +\infty)$), $\xi^* = (1,1,\frac{1}{2})$ es el único cero de $T(\xi)$ en $\mathcal{U}_{5/2}$ y alcanza $F_{K_3}(\xi^*) = 217$, mientras que en los otros $9$ vértices $v \ne \xi^*$ se cumple $F_{K_3}(v) \le 187$ ($\delta_v \ge 30$). En $\mathcal{I}_n$, para toda política óptima de despacho por mérito $(y_0^*, \dots, y_{n-1}^*)$, la suma $\sum_{j=1}^{n-2} c_j y_j^* \le (10 + \frac{1}{100})\sum_{j=1}^{n-2} y_j^* \le 10 \sum y_j^* + \frac{1}{100} T(\xi)$, luego $F^{(n)}(v) \le F_{K_3}(v) + \frac{50}{100} \le \frac{375}{2} < 217$ en todo $v \ne \xi^*$ y $F^{(n)}(\xi^*) = 217$.

2. **Lema 2 (Elevación primal 1-a-1 $K_3 \to n$-etapas y Fórmula Maestra Primal en $[\frac{1}{2}, 1]$):**  
   Dada cualquier política $K_3$ factible $(y_0^{K_3}, y_{\mathrm{mid}}^{K_3}, y_2^{K_3})$ con coste medio $10 + \frac{1}{100}$ tal que $0 \le y_0^{K_3} \le S_1$, $0 \le y_{\mathrm{mid}}^{K_3} \le T$, $y_2^{K_3} \ge 0$, $y_0^{K_3} + y_{\mathrm{mid}}^{K_3} + y_2^{K_3} \ge d$ y $8 y_0^{K_3} + (10+\frac{1}{100}) y_{\mathrm{mid}}^{K_3} + 19 y_2^{K_3} \le 217$, la elevación a $n$ etapas:
   $$y_0^{(n)} = y_0^{K_3}, \qquad y_j^{(n)} = w_j\, y_{\mathrm{mid}}^{K_3} \;\;(j = 1, \dots, n-2), \qquad y_{n-1}^{(n)} = y_2^{K_3}$$
   es **exactamente factible** en $\mathcal{I}_n$, pues $0 \le y_j^{(n)} \le w_j T = C_j$, $\sum_{j=1}^{n-2} y_j^{(n)} = y_{\mathrm{mid}}^{K_3}$ y
   $$\sum_{j=1}^{n-2} c_j w_j y_{\mathrm{mid}}^{K_3} \le \Big(\max_{1 \le j \le n-2} c_j\Big) y_{\mathrm{mid}}^{K_3} = \left(10 + \frac{1}{100}\right) y_{\mathrm{mid}}^{K_3}.$$
   Para toda pareja $\{\theta_a, \theta_b\}$ ($a=0$ ó $\frac{1}{2} \le a < b \le 1$, con $b \in [\frac{1}{2}, 1]$ y $\theta_0 := \phi_1$), definimos $q_{a,b}(\xi) := \frac{\theta_a(\xi)-\theta_b(\xi)}{b-a} \in [0, T(\xi)]$ y la política con **coeficientes constantes**:
   $$y_0^{K_3} = 10\xi_1 + \frac{137}{8}\xi_3 + \frac{23}{48}\theta_b - \frac{11}{20}q_{a,b}, \qquad y_{\mathrm{mid}}^{K_3} = q_{a,b}, \qquad y_2^{K_3} = 7(1-\xi_3) - \frac{1}{6}\theta_b - \frac{7}{20}q_{a,b}.$$
   Su factibilidad global continua en $\mathcal{U}_{5/2}$ queda demostrada por partición exhaustiva en 3 ramas:
   - **Rama $P_-(a) = \{\phi_a \le 0\} \subset P_-(1)$:** $q_{a,b} = \theta_b = 0$. Todas las restricciones son independientes de $(a,b)$ y se verifican en los $12$ vértices de $P_-(1) = \{\phi_1 - T \le 0\}$.
   - **Rama $P_0(a,b) = \{\phi_a \ge 0,\, \phi_b \le 0\}$:** $\theta_b = 0$ y las $7$ restricciones son **afines en el escalar $q_{a,b}$**:
     * Sub-rama 2a ($a = 0$ en $R_2 := \{\phi_1 \ge 0,\, \phi_{1/2} \le 0\}$): $q_{0,b} = \frac{\phi_1}{b} \in [\phi_1, 2\phi_1] \subset [0, 2\phi_1]$. Por afinidad en $q$, ambos extremos quedan cubiertos por $q = 0$ (verificado en $P_-(1)$, pues $R_2 \subset P_-(1)$) y $q = 2\phi_1$ (verificado en los $8$ vértices de $R_2$).
     * Sub-rama 2b (todo $(a,b)$ con $\frac{1}{2} \le a < b$, y $a=0$ en $R_3 := \{\phi_{1/2} \ge 0,\, \phi_1 - T \le 0\}$): aquí $q_{a,b} \in [0, T]$. Por afinidad en $q$, ambos extremos se cubren por $q = 0$ (en $P_-(1)$, que contiene a $P_0(a,b)$) y $q = T$ (en los $8$ vértices del slab $R_3$).
   - **Rama $P_+(b) = \{\phi_b \ge 0\} \subset \{\phi_{1/2} \ge 0\}$ ($b \in [\frac{1}{2}, 1]$):** $q_{a,b} = T$ (independiente de $a$) y $\theta_b = \phi_1 - b T$ (afín en $b$). Todo vértice de $P_+(b)$ o bien está en $\{\phi_b = 0\} \subset R_3$ (donde $\theta_b = 0, q = T$, ya verificado en $R_3$), o bien es un vértice de $\mathcal{U}_{5/2}$ con $\phi_b > 0 \implies \phi_{1/2} > 0$. La enumeración exacta de los $10$ vértices de $\mathcal{U}_{5/2}$ arroja únicamente $\xi^*=(1,1,\frac{1}{2})$ y $(1,1,0)$ en $\{\phi_{1/2}>0\}$; comprobados en ambos extremos $b \in \{\frac{1}{2}, 1\}$, la afinidad en $b$ certifica todo $b \in [\frac{1}{2}, 1]$.  
   En consecuencia, **toda pareja** $\{i, j\} \subset \{1, \dots, n-1\}$ queda certificada simultáneamente para todo $n \ge 4$.

3. **Lema 3 (Cierre primal $\{\phi_0, \theta_\lambda\}$ en $[\frac{4}{5}, \frac{81}{100}]$ y extremos $\{0, 1\}, \{0, n-1\}$):**  
   Para todo corte interior $r \in \{2, \dots, n-2\}$ se cumple $\lambda_{r-1} \in [\frac{4}{5}, \frac{81}{100}]$, luego $\theta_{81/100}(\xi) \le \theta_{\lambda_{r-1}}(\xi) \le \theta_{4/5}(\xi)$ puntualmente en $\mathcal{U}_{5/2}$. Una **única** política fija `pol_phi0_slab`$(1, \xi, \theta_0, z)$ satisface todas las cotas con $c_{\mathrm{mid}} = 10 + \frac{1}{100}$ simultáneamente en $z = \theta_{4/5}$ y $z = \theta_{81/100}$ sobre los $23$ vértices de la partición de $\{\phi_0, \phi_{4/5}, \phi_{81/100}\}$ en $\mathcal{U}_{5/2}$. Por linealidad de las restricciones en $z$ sobre cada celda convexa fija, certifica todas las parejas $\{0, r\}$ ($r = 2, \dots, n-2$). Las dos parejas restantes $\{0, 1\}$ y $\{0, n-1\}$ quedan certificadas explícitamente mediante `pol_01` y `pol_0_last` a $\varepsilon = \frac{1}{100}$.

4. **Lema 4 (Certificado Dual Simbólico en $\mathbb{Q}(\lambda)$ y elevación 1-a-1 a $n$ etapas):**  
   - **Elevación dual 1-a-1 exactísima ($K_3 \to \mathcal{I}_n$):** Dado cualquier certificado dual admisible en $K_3$ respecto a la bisagra $\theta$ ($\mu^C \ge 0$, $\sum \mu^C = 1$, $\mu^D \ge 0$, $\mu_0^+, \mu_1^+, \mu_0^-, \mu_{\mathrm{mid}}^-, \mu_2^- \ge 0$, anulando los $15$ momentos contra $(1,\xi,\theta)$ y con $g^{K_3}(\mu) > 217$), definimos las medidas en $\mathcal{I}_n$ conservando $(\mu^C, \mu^D, \mu_0^\pm, \mu_2^-)$ y fijando para cada etapa intermedia $j \in \{1, \dots, n-2\}$:
     $$\widetilde{\mu}_j^+ := \mu_1^+ \ge 0, \qquad \widetilde{\mu}_j^- := \mu_{\mathrm{mid}}^- + (c_j - 10)\mu^C \ge 0.$$
     Como $c_j \ge 10$ y $\mu^C \ge 0$, todas las medidas son no negativas y $\sum \mu^C = 1$. Además, para **todo** $j \in \{1, \dots, n-2\}$:
     $$\widetilde{\nu}_j = \widetilde{\mu}_j^+ - \widetilde{\mu}_j^- - \mu^D + c_j \mu^C = \mu_1^+ - \mu_{\mathrm{mid}}^- - \mu^D + 10 \mu^C \equiv \nu_{\mathrm{mid}}^{K_3},$$
     anulando idénticamente los $5n$ momentos, mientras la función objetivo dual cumple:
     $$g^{(n)}(\widetilde{\mu}) = \int d\,\mathrm{d}\mu^D - \int S_1\,\mathrm{d}\mu_0^+ - \sum_{j=1}^{n-2} w_j \int T\,\mathrm{d}\mu_1^+ = g^{K_3}(\mu) > 217$$
     al ser $\sum_{j=1}^{n-2} w_j = 1$.
   - **Base simbólica en $[\frac{4}{5}, \frac{81}{100}]$ y extremos $\{0\}, \{1\}, \{n-1\}$:** En $K_3$, el sistema dual simbólico $13 \times 13$ en $\mathbb{Q}(\lambda)$ con $7$ vértices fijos y el átomo móvil $v^*(\lambda) = \big(1, \frac{17+5\lambda}{20+5\lambda}, \frac{26+5\lambda}{2(20+5\lambda)}\big) \in \mathcal{U}_{5/2}$ anula idénticamente las $16$ ecuaciones de momentos y normalización como polinomios en $\mathbb{Q}[\lambda]$, tiene los $13$ multiplicadores estrictamente positivos en todo $[\frac{4}{5}, \frac{81}{100}]$ (cotas exactas de Bernstein) y cumple $g^{K_3}(\mu(\lambda)) - 217 \ge \frac{6206258002701129659}{983419895808000000} > 6.310893 > 0$. Los singletons $\{0\}$, $\{1\}$ y $\{n-1\}$ quedan certificados con $g = \frac{52808}{243}$, $\frac{80528}{353}$ y $\frac{35010854}{159467}$.
   - **Cierre combinatorio:** Todo singleton $\{i\}$ ($i = 0, \dots, n-1$) es descartado por su dual elevado $\widetilde{\mu}^{(i)}$ de valor $> 217$ y toda pareja $\{i, j\}$ es factible a coste $\le 217$ (Lemas 2–3), luego $\mathcal{F}_{\min}^{(n)} = \binom{[n]}{2}$, cada $\widetilde{\mu}^{(i)}$ tiene patrón residual $N(\widetilde{\mu}^{(i)}) = [n]\setminus\{i\}$, y por el Teorema del Bloqueador $\mathcal{H}_{\min}^{(n)} = b(\binom{[n]}{2}) = \mathcal{T}_n = \binom{[n]}{n-1}$. $\square$

---

## 4. Auditoría independiente de árbitro

- **Revisión adversaria en 6 rondas (`trackA_c_r6.md`, 2026-12-13):** Veredicto final **`ACEPTADO SIN FISURAS`** tras unificar la indexación 1 a 1 ($j \in \{0\} \dot{\cup} \{1,\dots,n-2\} \dot{\cup} \{n-1\}$), demostrar exhaustivamente las cotas afines en $q_{a,b}$ (sub-ramas $R_2, R_3$) y en $b \in [\frac{1}{2}, 1]$ sobre $P_+(b)$, y comprobar explícitamente los $5n$ momentos del dual elevado en $n=4$ y $n=20$ junto con las cotas exactas de Bernstein en $\mathbb{Q}(\lambda)$.

