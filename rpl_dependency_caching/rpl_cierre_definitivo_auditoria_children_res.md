# Informe de Cierre Definitivo: Rent-Passing Landlord (RPL) y Auditoría de Memoria de `children_res`

**Fecha:** 11 de diciembre de 2026  
**Alcance:** Auditoría independiente de memoria física de `children_res` en `CompactFastRPLForestV11` (`rpl_fast_forest_v1_1.py`) sin modificar ningún archivo de `v1.0-frozen` ni `v1.1`, y cierre formal de la línea de ingeniería de RPL.

---

## 1. Resumen Ejecutivo y Veredicto

- **Veredicto sobre `children_res`:** **DEFECTO REAL CONFIRMADO (acumulación cuadrática $\Theta(K^2)$ en memoria física de CPython).**
- **Alcance del defecto:** Afecta a la afirmación de memoria física $O(\max_{\tau \le t} |S_\tau| + 1)$ en `CompactFastRPLForestV11` (`rpl_fast_forest_v1_1.py`). **No** invalida el algoritmo matemático RPL, **no** invalida la cota competitiva $\frac{k}{k-h+1}$, ni altera las decisiones de expulsión.
- **Mecanismo:** En CPython, `set.remove(u)` (línea 181 de `rpl_fast_forest_v1_1.py`) elimina la entrada reemplazándola por una lápida (*dummy*) sin reducir jamás la tabla hash interna del conjunto. Aunque `children_heap[p]` sí se compacta al cruzar `len(hp) > 2 * len(children_res[p]) + 8`, el conjunto interno `children_res[p]` nunca se reconstruye mientras el padre $p$ permanezca residente.
- **Resultado medido (CPython 3.11.2):** Para $K = 2048$ (con $|S_{\max}| = 2048$), la suma de `sys.getsizeof(s)` sobre los conjuntos internos alcanza **33.996.800 bytes (32,42 MiB)** —con 1.023 conjuntos vacíos ocupando 32.984 bytes cada uno— y `tracemalloc` alcanza **35.171,4 KiB (34,35 MiB)**, escalando exactamente como $\Theta(K^2)$.
- **Corrección mínima documentada (sin aplicar aún a v1.1):** Mantener un diccionario estrictamente residente `children_peak[p]` (entero) y reconstruir `self.children_res[p] = set(ch)` cuando `children_peak[p] > 2 * len(ch) + 8`. Reduce la memoria interna de 32,42 MiB a **719,8 KiB** en $K = 2048$ (estrictamente $O(|S| + 1)$) con coste temporal amortizado **$O(1)$ por expulsión**.
- **Decisión de cierre:** Se cierra formalmente la ingeniería de RPL. `v1.0-frozen` y `v1.1` permanecen intactas. No se abrirán nuevas cadenas de optimización ni desarrollo comercial para KV caching.

---

## 2. Separación Epistémica del Estado de RPL

| Categoría | Elementos |
|---|---|
| **Demostrado matemáticamente** *(revisión manual, sin Lean/Coq/Isabelle)* | Garantía competitiva determinista $\mathrm{RPL}_k(\sigma) \le \frac{k}{k-h+1}\mathrm{OPT}_h(\sigma)$ bajo Modelo A; existencia de $\Delta > 0$ vía sumidero en $G[S \setminus P]$ y $w(v) \ge s(v) > 0$; complejidad temporal Word-RAM $O\big((H + \log(N+1))\sum_{t=1}^T |P_t|\big)$; demostración de que la corrección mínima con `children_peak` restaura $\sum_{p \in S}\operatorname{cap}(\texttt{children\_res}[p]) = O(|S|+1)$ con coste amortizado $O(1)$ por expulsión. |
| **Verificado computacionalmente (ejecutado en esta auditoría)** | Compatibilidad exacta de la secuencia adversarial con `rpl_reference.py` (`fractions.Fraction`) para $K \in \{4, 6, 8, 10\}$ (0 violaciones, igualdad exacta de coste y estado); crecimiento $\Theta(K^2)$ en `CompactFastRPLForestV11` para $K \in \{16, 32, 64, 128, 256, 512, 1024, 2048\}$; reducción a $O(K)$ mediante simulación del fix mínimo en subclase externa sin tocar v1.1. *(Nota: las suites previas de 497/150 pruebas declaradas en v1.1 no se re-ejecutaron en esta sesión y se mantienen como resultados previamente declarados.)* |
| **Conocido en literatura** | Young (1994/2002) Landlord; Dallot et al. (INFOCOM 2024) Recursive LRU ($k$-competitivo determinista en DAGs unitarios); Mooncake FAST'25 (descarta ventaja comercial de RPL en serving estándar LLM frente a LL-all/LRU). |
| **Pendiente (fuera de alcance por cierre)** | Revisión externa independiente del manuscrito matemático; formalización mecanizada (Lean 4/Coq/Isabelle); aplicación opcional del parche de 6 líneas (`children_peak`) si se genera una versión v1.2 exclusivamente para publicación académica. |

---

## 3. Construcción Adversarial Mínima y Compatibilidad con RPL Exacto

### 3.1 Secuencia mínima compatible con el algoritmo exacto
Sea $K \ge 4$ par, con $m = K/2$ padres raíz persistentes y $q = K/2$ hijos efímeros por padre:
1. **Topología (bosque de altura 1):**
   - Nodos $0, 1, \dots, m-1$: raíces (`parent = None`), tamaño $s(p) = 1$, coste alto $c_0(p) = 10^9$.
   - Para cada padre $p \in \{0, \dots, m-1\}$, $q$ hijos $c_{p,1}, \dots, c_{p,q}$ con `parent = p`, tamaño $s = 1$ y coste unitario $c_0 = 1$.
2. **Secuencia de peticiones $\sigma$:**
   - **Fase 0 (carga de padres):** pedir $0, 1, \dots, m-1$. Los $m$ padres entran en caché sin expulsiones ($|S| = m$).
   - **Fase $p$ ($p = 0, \dots, m-1$):** pedir secuencialmente los $q$ hijos $c_{p,1}, \dots, c_{p,q}$ (cierre $P_t = \{p, c_{p,j}\}$).

### 3.2 Por qué la política exacta de expulsión de RPL permite esta secuencia
- En la **Fase 0 ($p=0$)**, al insertar $c_{0,1}, \dots, c_{0,q}$, el tamaño residente pasa de $m$ a $m+q = K$ sin expulsiones. El conjunto `children_res[0]` alcanza cardinalidad $q$ y su tabla hash en CPython crece a capacidad $\Theta(q)$.
- Al iniciar la **Fase $p \ge 1$**, el caché está lleno ($s(S) = K$). Los $m$ padres tienen crédito $\ge 10^9 - (p-1) \gg 1$ (y el padre $p$ se refresca a $10^9$ al recibir hit), mientras que los $q$ hijos del padre anterior $p-1$ son hojas residentes con crédito exacto $1$ y peso efectivo $w = 1$.
- El primer paso de renta toma exactamente $\Delta = 1$, llevando a cero simultáneamente los créditos de los $q$ hijos de $p-1$, mientras todos los padres conservan crédito $\ge 10^9 - p > 0$.
- En consecuencia, RPL expulsa una a una las $q$ hojas del padre $p-1$ mediante `children_res[p-1].remove(u)` para dar cabida a los $q$ hijos del padre $p$.
- El padre $p-1$ **permanece residente** con `len(children_res[p-1]) == 0`, reteniendo intacta su tabla hash de tamaño $\Theta(q)$.
- Al completar las $m$ fases, los $m-1$ padres anteriores están vacíos pero retienen $\Theta(q)$ bytes cada uno, y el último padre tiene $q$ hijos ($\Theta(q)$ bytes), sumando $\Theta(m \cdot q) = \Theta(K^2)$ con $\max_{\tau \le t} |S_\tau| = K$.

### 3.3 Verificación exacta con `rpl_reference.py` (`fractions.Fraction`)
Ejecutada contra `verify_rpl_exact(..., routing="min_id")`:
- $K=4$ ($m=2, q=2$): coincidencia exacta, `cost = 2000000004`, `evictions = 2`, 0 violaciones, 2/2 padres residentes, 1/1 padre anterior vacío.
- $K=6$ ($m=3, q=3$): coincidencia exacta, `cost = 3000000009`, `evictions = 6`, 0 violaciones, 3/3 padres residentes, 2/2 padres anteriores vacíos.
- $K=8$ ($m=4, q=4$): coincidencia exacta, `cost = 4000000016`, `evictions = 12`, 0 violaciones, 4/4 padres residentes, 3/3 padres anteriores vacíos.
- $K=10$ ($m=5, q=5$): coincidencia exacta, `cost = 5000000025`, `evictions = 20`, 0 violaciones, 5/5 padres residentes, 4/4 padres anteriores vacíos.

---

## 4. Mediciones Reales de Escalado en `CompactFastRPLForestV11`

Entorno: CPython 3.11.2 (GCC 12.2.0, 64-bit).

| $K$ | $m$ | $q$ | $|S|$ | $\max |S|$ | `len(children_res)` | $\sum \|s\|$ | `getsizeof(dict)` (B) | $\sum \texttt{getsizeof}(s)$ (B) | $\frac{\sum \text{sets}}{K}$ | $\frac{\sum \text{sets}}{K^2}$ | `tracemalloc` actual (KiB) | `tracemalloc` pico (KiB) | Refs. no residentes* |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 8 | 8 | 16 | 16 | 16 | 8 | 1.168 | 7.552 | 472,0 | 29,500 | 28,1 | 28,5 | 7 |
| 32 | 16 | 16 | 32 | 32 | 32 | 16 | 2.264 | 15.104 | 472,0 | 14,750 | 49,5 | 52,2 | 15 |
| 64 | 32 | 32 | 64 | 64 | 64 | 32 | 4.688 | 79.360 | 1.240,0 | 19,375 | 147,5 | 151,8 | 31 |
| 128 | 64 | 64 | 128 | 128 | 128 | 64 | 9.304 | 158.720 | 1.240,0 | 9,688 | 279,3 | 297,2 | 63 |
| 256 | 128 | 128 | 256 | 256 | 256 | 128 | 18.512 | 1.103.872 | 4.312,0 | 16,844 | 1.340,7 | 1.346,1 | 127 |
| 512 | 256 | 256 | 512 | 512 | 512 | 256 | 36.952 | 2.207.744 | 4.312,0 | 8,422 | 2.650,1 | 2.715,3 | 255 |
| 1024 | 512 | 512 | 1024 | 1024 | 1024 | 512 | 73.808 | 16.998.400 | 16.600,0 | 16,211 | 17.633,3 | 17.772,1 | 511 |
| 2048 | 1024 | 1024 | 2048 | 2048 | 2048 | 1024 | 147.544 | 33.996.800 | 16.600,0 | 8,105 | 35.171,4 | 35.491,5 | 1023 |

*\*Detalle de referencias a nodos no residentes:* `cur_ver`, `t0`, `c0`, `w`, `acc`, `is_zero`, `in_zp`, claves y valores de `children_res`, claves de `children_heap`, `h_pos` y `h_evict` presentan exactamente **0** referencias a nodos no residentes. Las únicas referencias residuales son exactamente $m-1$ entradas perezosas dentro de `children_heap` (1 entrada por padre antiguo, acotada por $\le 8$ por padre debido al umbral `2 * len + 8`, es decir $O(|S|)$ en total).

**Detalle por conjunto interno en $K=2048$:**
- 1.023 padres antiguos con `len(s) == 0`: **32.984 bytes** cada uno (33,74 MB de tablas hash vacías).
- 1 último padre con `len(s) == 1024`: **32.984 bytes**.
- 1.024 hojas residentes con `len(s) == 0`: **216 bytes** cada una.

---

## 5. Corrección Mínima y Análisis de Coste Amortizado

### 5.1 Por qué dos arreglos ingenuos NO bastan
1. **Reiniciar solo cuando el conjunto queda vacío (`if not ch: children_res[p] = set()`):** Insuficiente. Si cada padre conserva 1 hijo permanente (`cost = 10^9`) y $q-1$ hijos efímeros, `children_res[p]` nunca queda vacío y sigue acumulando $\Theta(K^2)$.
2. **Reconstruir `children_res[p]` únicamente cuando se compacta `children_heap[p]`:** Insuficiente. Si un padre está en `is_zero` y `_min_child(p)` vacía perezosamente `children_heap[p]` conforme se expulsan sus hijos menores, `len(hp)` decrece junto con `len(ch)` y el umbral `len(hp) > 2 * len(ch) + 8` puede no dispararse jamás.

### 5.2 Corrección mínima hermética (`children_peak`)
Mantener un diccionario estrictamente residente `self.children_peak: dict[int, int] = {}`:
- Al insertar nodo `g`: `self.children_peak[g] = 0`; si `p is not None`, actualizar `if len(self.children_res[p]) > self.children_peak[p]: self.children_peak[p] = len(self.children_res[p])`.
- Al expulsar hoja `u`: `self.children_peak.pop(u, None)`; si `p is not None and p in self.S`:
  ```python
  ch = self.children_res[p]
  if self.children_peak[p] > 2 * len(ch) + 8:
      self.children_res[p] = set(ch)
      self.children_peak[p] = len(ch)
  ```

### 5.3 Prueba de invariante espacial y coste amortizado
- **Invariante espacial:** Para todo $p \in S$, en todo instante `children_peak[p] <= 2 * len(children_res[p]) + 8`. Como `children_res[p]` se creó desde cero en su última compactación y nunca superó `children_peak[p]` elementos desde entonces, su capacidad física en CPython es $O(\deg_S(p) + 1)$. Sumando sobre todo el bosque residente ($\sum_{p \in S} \deg_S(p) \le |S| - 1$):
  $$\sum_{p \in S} \operatorname{capacity}(\texttt{children\_res}[p]) = O\left(\sum_{p \in S}(\deg_S(p) + 1)\right) = O(|S| + 1).$$
  Combinado con la tabla exterior de diccionarios planos en CPython, la memoria física total queda estrictamente acotada por $O(\max_{\tau \le t}|S_\tau| + 1)$.
- **Coste temporal amortizado:** Cuando se dispara la reconstrucción en $p$ con grado actual $d = \deg_S(p)$, necesariamente se expulsaron al menos $\texttt{children\_peak}[p] - d > d + 8$ hijos de $p$ desde la creación o última reconstrucción de `children_res[p]`. El coste $O(d + 1)$ de `set(ch)` se amortiza a **$O(1)$ por expulsión**, sin alterar la cota Word-RAM $O\big((H + \log(N+1))\sum_{t=1}^T |P_t|\big)$.

### 5.4 Verificación comparativa en subclase (sin modificar v1.1)

| $K$ | `v1.1` $\sum \texttt{getsizeof}(s)$ | Fix mínimo $\sum \texttt{getsizeof}(s)$ | Fix / $K$ | `v1.1` `tracemalloc` (KiB) | Fix `tracemalloc` (KiB) |
|---:|---:|---:|---:|---:|---:|
| 64 | 79.360 B | 15.872 B | 248,0 B | 154,5 | 94,1 |
| 256 | 1.103.872 B | 128.512 B | 502,0 B | 1.339,5 | 392,1 |
| 512 | 2.207.744 B | 184.064 B | 359,5 B | 2.650,0 | 683,3 |
| 1024 | 16.998.400 B | 384.768 B | 375,8 B | 17.633,3 | 1.427,6 |
| 2048 | 33.996.800 B | 737.024 B | 359,9 B | 35.171,4 | 2.727,3 |

---

## 6. Prompt para Auditoría Externa (ChatGPT)

```text
Actúa como auditor independiente de algoritmos y estructuras de datos en CPython.
Te presento el cierre técnico de Rent-Passing Landlord (RPL) v1.1 respecto a la memoria física de `children_res: dict[int, set[int]]`:

1. Construcción adversarial: capacidad K par, m = K/2 padres raíz con s=1 y c_0=10^9, cada uno con q = K/2 hijos con s=1 y c_0=1. Se cargan los m padres y luego se piden secuencialmente los q hijos de cada padre p=0..m-1.
2. En RPL exacto, al pasar del padre p-1 al padre p, los q hijos de p-1 agotan su crédito con Delta=1 y son expulsados mientras todos los m padres permanecen residentes.
3. En CPython 3.11, `children_res[p-1].remove(u)` no encoge el `set`, acumulando sum(getsizeof(s)) = 33.996.800 B (~32,4 MiB) para K=2048 (crecimiento Theta(K^2)).
4. Corrección mínima propuesta: mantener `children_peak[p]` y ejecutar `self.children_res[p] = set(ch); self.children_peak[p] = len(ch)` cuando `children_peak[p] > 2 * len(ch) + 8`.

Audita críticamente:
(a) ¿Es válida y compatible con RPL exacto la construcción adversarial?
(b) ¿Existe algún caso borde donde la corrección `children_peak` falle en garantizar sum(cap(children_res[p])) = O(|S|+1) o rompa el coste amortizado O(1) por expulsión?
(c) ¿Queda alguna otra estructura interna en `CompactFastRPLForestV11` (excluyendo la capacidad histórica O(max |S|) de diccionarios planos en CPython) capaz de acumular superlinealmente en K?
```
