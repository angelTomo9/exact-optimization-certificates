# Certificados exactos para el *donut* ponderado de Boyd–Sebő ($k = 4$, $n = 40$) y el corte levantado $a_{\max}$

**Ámbito:** optimización combinatoria, poliedro del Problema del Viajante Simétrico ($\operatorname{STSP}(40)$), certificados primales-duales en aritmética racional exacta.

---

## Resumen

Para el *donut* ponderado de Boyd–Sebő con $k = 4$ ($n = 40$ vértices, $780$ aristas métricas, grupo de automorfismos $D_4 \times C_2$ de orden $16$, $63$ órbitas de aristas), se presenta una suite autocontenida de cuatro certificados exactos en `fractions.Fraction` (con *min-cut* global exacto de Stoer–Wagner) que demuestran:

1. **Techo con 32 *combs* de 3 dientes:** $\operatorname{LP}(\text{SEP} + 32\text{ 3-combs}) = 56$.
2. **El corte $a_{\max}$ por sí solo sobre SEP:** $\operatorname{LP}(\text{SEP} + a_{\max}) = 56$.
3. **Ruptura del techo al combinar *combs* + $a_{\max}$:** $\operatorname{LP}(\text{SEP} + 56\text{ combs} + a_{\max}) = 57$ exactamente.
4. **Geometría de la cara óptima simétrica tras $a_{\max}$:** dimensión afín exacta igual a $4$ (rango $6$ en $10$ variables activas, con $5$ puntos factibles racionales afínmente independientes).

---

## Definición y validez del corte levantado $a_{\max}$

El corte $D_4 \times C_2$-invariante $a_{\max}^\top x \ge 6$ asigna coeficientes en $\{0, 1, 2\}$ sobre las $63$ órbitas de aristas:
- **Coeficiente $0$ ($6$ órbitas, $72$ aristas):** $\{1, 33, 36, 37, 38, 39\}$.
- **Coeficiente $1$ ($15$ órbitas, $172$ aristas):** $\{0, 2, 11, 12, 13, 16, 31, 32, 34, 35, 40, 41, 55, 57, 58\}$.
- **Coeficiente $2$ ($42$ órbitas, $536$ aristas):** las órbitas restantes.

### Demostración elemental de validez ($a_{\max}^\top x \ge 6$ para todo ciclo hamiltoniano)

1. El grafo de coste $0$ se descompone en $4$ componentes conexas disjuntas de $10$ vértices ($C_i = L_i \cup M_i \cup R_i$, con $|L_i| = |R_i| = 4$ y $|M_i| = 2$), cada una formada por $K_4(L_i)$, $K_4(R_i)$ y dos triángulos $L\text{-}M\text{-}R$ donde los dos vértices de $M_i$ tienen grado $2$ en el grafo de coste $0$.
2. Toda arista interna de coste no nulo tiene peso $1$, y todas las aristas de cruce de peso $1$ forman exactamente los $4$ haces $R_i \times L_{i+1 \pmod 4}$ ($16$ aristas por haz, $64$ en total).
3. Sea $m$ el número de aristas de cruce entre las $4$ componentes en un ciclo hamiltoniano ($m \ge 4$, pues cada componente tiene grado par positivo):
   - Si $m \ge 6$, el coste de cruce ya es $\ge 6$.
   - Si $m = 5$: si alguna arista de cruce vale $2$, el coste es $\ge 6$; si todas valen $1$, las multiplicidades $q_i$ sobre el $C_4$ cociente satisfacen $q_{i-1} + q_i \equiv 0 \pmod 2$, luego todas tienen la misma paridad y $\sum q_i = m$ debe ser par, contradiciendo $m = 5$.
   - Si $m = 4$: con $\ge 2$ aristas de cruce de peso $2$, el coste es $\ge 6$. Con $1$ arista de cruce de peso $2$ y $3$ de peso $1$, los $3$ haces unitarios forman un camino de $3$ aristas cuyas $2$ componentes interiores tienen un puerto en $L_i$ y otro en $R_i$. Por paridad en el corte $(L_i \cup M_i, R_i)$ (los dos vértices de grado $2$ en $M_i$ fuerzan un número par de cruces, mientras que un camino $L_i \to R_i$ requiere un número impar), **no existe ningún camino hamiltoniano de coste $0$ entre $L_i$ y $R_i$**. Por tanto, cada componente interior paga $\ge 1$ internamente (coste total $\ge 5 + 2 = 7$). Con $4$ haces unitarios, las $4$ componentes pagan $\ge 1$ internamente (coste total $\ge 4 + 4 = 8$).
4. Existe un ciclo hamiltoniano explícito con coste exacto $6$, probando que la cota es ajustada. $\blacksquare$

---

## Certificados ejecutables en esta carpeta

- `verify_kdonut4_32combs_exact.py` — certifica $\operatorname{LP}(\text{SEP} + 32\text{ 3-combs}) = 56$.
- `audit_kdonut4_amax_sep56_exact.py` — certifica $\operatorname{LP}(\text{SEP} + a_{\max}) = 56$.
- `audit_kdonut4_amax_exact.py` — certifica $\operatorname{LP}(\text{SEP} + 56\text{ combs} + a_{\max}) = 57$ (con dual usando solo $8$ $B$-combs y $8$ SECs).
- `audit_kdonut4_amax_optimal_face.py` — certifica que la cara óptima simétrica tras $a_{\max}$ tiene dimensión exacta $4$.
