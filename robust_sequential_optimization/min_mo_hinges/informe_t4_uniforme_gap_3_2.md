# Informe de Investigación MIN-MO-HINGES — Etapa 3B
## Certificación exacta del clutter uniforme $\mathcal T_4 = \binom{[4]}{3}$ (brecha de integralidad $3/2$) y avance hacia la familia $\mathcal T_n$

**Fecha:** 12 de diciembre de 2026  
**Archivos reproducibles adjuntos:**
- `verify_t4_uniform.py` (verificador independiente sin punto flotante, solo biblioteca estándar)
- `t4_uniform_certificates.json` (6 políticas primales exactas + 4 certificados duales atómicos exactos en $\mathbb Q$)
- `informe_acumulativo_min_mo_hinges.md` (informe acumulativo actualizado)

---

## 1. Instancia recuperada y teorema principal

Recuperada determinísticamente del candidato numérico original (`tr=26`, semilla 147) y escalando los costes por $2$ para obtener datos completamente enteros (salvo $\Gamma = 5/2$):

Sobre $\mathcal U_{5/2} = \{\xi \in [0,1]^3 : \xi_1 + \xi_2 + \xi_3 \le 5/2\}$ (10 vértices), sean $L = 4$, $d = 3$:
$$d(\xi) = -17 + 25\xi_1 + 10\xi_2 + 10\xi_3,$$
$$S_1(\xi) = 10\xi_1 + 20\xi_3, \qquad S_2(\xi) = 23 - 12\xi_1 - 9\xi_2 - 4\xi_3, \qquad S_3(\xi) = 26 - 15\xi_1 - 9\xi_2 - 4\xi_3,$$
$$c = (8,\ 10,\ 13,\ 19).$$

Sobre los 10 vértices de $\mathcal U_{5/2}$:
- Capacidades no negativas y ajustadas: $S_1 \in [0, 30]$, $S_2 \in [0, 23]$, $S_3 \in [0, 26]$.
- Cuatro bisagras activas: $\phi_0 \in [-17, 23]$, $\phi_1 \in [-27, 8]$, $\phi_2 \in [-46, 6]$, $\phi_3 \in [-68, 4]$, luego $E = \{0,1,2,3\}$.
- Óptimo robusto puntual: $C^* = 217$.

**Teorema (Realización exacta de $\mathcal T_4 = \binom{[4]}{3}$ y brecha de integralidad $3/2$).** *En la instancia anterior se cumple exactamente:*
$$\mathcal F_{\min} = \binom{[4]}{2}, \qquad \mathcal H_{\min} = \mathcal T_4 = \binom{[4]}{3}.$$
*Su poliedro de cobertura $Q(\mathcal T_4)$ tiene matriz de incidencia $J - I$ con $|\det(J - I)| = 3$, único minimizador LP $z^* = (\frac{1}{3}, \frac{1}{3}, \frac{1}{3}, \frac{1}{3})$ de valor $\frac{4}{3}$, óptimo entero $\tau(\mathcal T_4) = 2$, y **brecha de integralidad exacta $\frac{3}{2}$** (la mayor certificada hasta ahora en MIN-MO-HINGES).*

*Precisión combinatoria:* $\mathcal T_4$ es **no ideal**, pero **no es minimalmente no ideal (MNI)**, ya que al contraer cualquier elemento se obtiene $K_3$ (reflejado en los 4 vértices fraccionarios adicionales de tipo $(0, \frac{1}{2}, \frac{1}{2}, \frac{1}{2})$ en $Q(\mathcal T_4)$).

## 2. Demostración certificada (`fractions.Fraction`)

1. **Seis políticas primales exactas ($C(A) = 217$ para toda pareja $A \in \binom{[4]}{2}$):**
   `t4_uniform_certificates.json` contiene seis políticas racionales factibles con coste máximo $217$, verificadas en todos los vértices celulares: $\{0,1\}, \{0,2\}, \{0,3\}$ (19 vértices cada una) y $\{1,2\}, \{1,3\}, \{2,3\}$ (18 vértices cada una).
2. **Cuatro certificados duales exactos ($C(\{i\}) > 217$ y $N(\mu^{(i)}) = E \setminus \{i\}$):**

| Base $A$ | Puntos de soporte | Multiplicadores $>0$ | Cota dual exacta $g(\mu)$ | Comparación con $C^* = 217$ | Soporte residual $N(\mu)$ |
|---|---:|---:|---:|---:|---|
| $\{0\}$ | 6 | 12 | $52808/243 \approx 217.3169$ | $> 217$ | $\{1,2,3\}$ |
| $\{1\}$ | 9 | 17 | $80528/353 \approx 228.1246$ | $> 217$ | $\{0,2,3\}$ |
| $\{2\}$ | 6 | 14 | $80528/353 \approx 228.1246$ | $> 217$ | $\{0,1,3\}$ |
| $\{3\}$ | 8 | 17 | $222177/994 \approx 223.5181$ | $> 217$ | $\{0,1,2\}$ |

   Los cuatro certificados descartan todos los singletons y, por monotonía, la base vacía. Las seis políticas primales certifican todas las parejas y, por monotonía, todos los subconjuntos de tamaño $\ge 3$.
3. **Poliedro $Q(\mathcal T_4)$ y brecha exacta $3/2$:**
   - Dual LP: asignar $y = (\frac{1}{3}, \frac{1}{3}, \frac{1}{3}, \frac{1}{3})$ a las 4 restricciones satisface $(J-I)^\top y = \mathbf 1$ con valor dual $\frac{4}{3}$.
   - Primal LP: $z^* = (\frac{1}{3}, \frac{1}{3}, \frac{1}{3}, \frac{1}{3})$ satura $(J-I)z^* = \mathbf 1$ con valor $\frac{4}{3}$ (y es el único vértice minimizador de $Q(\mathcal T_4)$).
   - Entero: todo singleton falla en la terna que lo excluye y toda pareja cubre las 4 ternas, luego $\tau(\mathcal T_4) = 2$ y $\operatorname{gap} = \frac{2}{4/3} = \frac{3}{2}$. $\square$

---

## 3. Avance hacia la familia $\mathcal T_n = \binom{[n]}{n-1}$ y obstrucción de la partición 1D proporcional

Al analizar $\mathcal T_4$ se observó que $S_2 + S_3 \approx T$ (la capacidad de $K_3$). Probando particiones proporcionales $S_j = w_j T$ ($j = 2, \dots, n-1$, $\sum w_j = 1$) con $c = (8, 10, \dots, 19)$:
1. **Evidencia numérica positiva para $\mathcal T_5 = \binom{[5]}{4}$ (brecha $8/5 = 1.6$):** con $w = (0.50, 0.30, 0.20)$ y $c = (8, 10, 10.5, 11, 19)$, los 5 singletons dan holgura dual $\ge 0.3169 > 0$ y las 10 parejas alcanzan $C^* = 217$ (pendiente de certificación racional exacta en la próxima etapa).
2. **Obstrucción geométrica para partición 1D proporcional cuando $n \to \infty$:** para $n = 6, 7$ agrupando los puntos de corte $\tau_k = \sum_{j=2}^k w_j$ en $[0.50, 0.80]$, las parejas adyacentes $(\tau_k, \tau_{k+1})$ más próximas fallan ($C > 217$). Por compacidad de $[0,1]$, cualquier partición 1D de un único $T$ con $n$ niveles fuerza dos puntos $\tau_k, \tau_{k+1}$ a distancia $\le \frac{1}{n-2} \to 0$; por continuidad de $C(\{\tau_a, \tau_b\})$ y ser $C(\{\tau_a\}) > C^*$ en todo singleton, una partición 1D proporcional de un único $T$ solo puede realizar $\mathcal T_n$ hasta un $n_{\max}$ finito. Para llevar $\mathcal T_n$ a $n \to \infty$ (brecha $\to 2$) será necesario introducir **direcciones independientes de incertidumbre** (aumentando $d$ con $n$).

---

## 4. Evaluación científica y utilidad

- **Corrección matemática y verificación exacta:** `verify_t4_uniform.py` verifica los 10 testigos y $Q(\mathcal T_4)$ en `fractions.Fraction` sin punto flotante (`ALL EXACT RATIONAL CHECKS FOR T_4 = C([4], 3) PASSED 100%`).
- **Novedad frente a la literatura:** Eleva la brecha de integralidad certificada en MIN-MO-HINGES de $4/3$ ($K_3$) a $3/2$ ($\mathcal T_4$), demostrando además que la familia de clutters realizables incluye hipergrafos uniformes $\binom{[n]}{n-1}$ (no solo grafos ni deltas $\Delta_n$).
- **Utilidad algorítmica:** Confirma que la relajación LP del problema maestro en Dual-Cut Hitting-Set puede perder al menos un factor $3/2$ (y numéricamente $8/5$ en $L=5$) en el número mínimo de bisagras.
- **Aplicaciones y utilidad económica:** Distinguimos estrictamente entre la **brecha de integralidad combinatoria del clutter** (que mide cuánto subestima la relajación LP el número mínimo de bisagras necesarias) y la **brecha de optimalidad económica del despacho** (en dólares/euros): aquí el coste robusto óptimo $C^* = 217$ se preserva exactamente, pero seleccionar un subconjunto mínimo de reglas de despacho por tramos mediante relajación LP puede subestimar en un $33\%$ el número mínimo de tramos de recourse necesarios.
