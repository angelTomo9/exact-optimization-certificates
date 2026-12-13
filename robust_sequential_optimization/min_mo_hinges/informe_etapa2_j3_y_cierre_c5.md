# Informe de Investigación MIN-MO-HINGES — Etapa 2 (Fase C)
## Realización exacta del plano proyectivo degenerado $J_3$ (clutter MNI no semi-entero), existencia constructiva del corte de cierre $\{0,4\}$ y balance de la búsqueda de $C_5$

**Fecha:** 12 de diciembre de 2026  
**Proyecto:** MIN-MO-HINGES (compresión mínima de políticas de recourse robustamente óptimas mediante bisagras canónicas)  
**Archivos reproducibles adjuntos:**
- `verify_j3_mni.py` (verificador racional exacto independiente, sin punto flotante, solo biblioteca estándar de Python)
- `j3_certificates.json` (4 políticas primales exactas + 4 certificados duales atómicos exactos en $\mathbb Q$)
- `informe_acumulativo_min_mo_hinges.md` (informe acumulativo actualizado)

---

## 1. Correcciones y auditoría previa de $K_3$

1. **Resolución de la discrepancia de átomos en $K_3$ (6, 8, 8 vs 10, 14, 14):**
   Se verificó exactamente sobre los vectores duales completos de la instancia $K_3$ ($L = 3, d = 3, \Gamma = 5/2, C^* = 107$) que no existe discrepancia aritmética:
   - Base $\{0\}$ ($g = 12604/117$, $N = \{1,2\}$): **6 puntos de soporte distintos** $\xi \in \mathcal U_{5/2}$, correspondientes a **10 multiplicadores escalares no nulos** $(\xi, \text{restricción})$ entre $(\mu_j^-, \mu_j^+, \mu^D, \mu^C)$.
   - Base $\{1\}$ ($g = 112$, $N = \{0,2\}$): **8 puntos de soporte distintos**, **14 multiplicadores escalares no nulos**.
   - Base $\{2\}$ ($g = 3754292/34751$, $N = \{0,1\}$): **8 puntos de soporte distintos**, **14 multiplicadores escalares no nulos**.
   (No se afirma minimalidad en soporte sin demostración adicional.)

2. **Corrección geométrica de caras de capacidad nula:**
   - En $K_3$, sobre la cara $S_1 = 0$ ($\xi_1 = \xi_3 = 0$) se tiene $\phi_0 = \phi_1 = -17 + 10\xi_2 \le -7 < 0$, luego $\theta_0 = \theta_1 = 0$: es un **estrangulamiento de capacidad** ($y_1 = 0$), no una coincidencia activa positiva.
   - En cambio, en $\xi^* = (1, 1, 1/2)$ se tiene $S_2(\xi^*) = 0$ con $\phi_1(\xi^*) = \phi_2(\xi^*) = 3 > 0$, lo cual sí constituye una **coincidencia activa positiva** de bisagras.

---

## 2. Existencia constructiva del corte de cierre $\{0,4\} \in \mathcal H_{\min}$ en $L = 5$

Para responder a la prioridad de la Sección 7.4 (si existe una obstrucción algebraica a un corte dual ortogonal a $\theta_1, \theta_2, \theta_3$ con residuos no nulos únicamente en $\theta_0$ y $\theta_4$), se probó que **no existe tal obstrucción**.

Partiendo de $K_3$ ($d = 3, \Gamma = 5/2, d(\xi) = -17 + 25\xi_1 + 10\xi_2 + 10\xi_3, S_1 = 10\xi_1 + 20\xi_3, S_2 = 50 - 30\xi_1 - 15\xi_2 - 10\xi_3$) y dividiendo $S_2$ asimétricamente en tres niveles $S_2' = \alpha S_2$, $S_3' = \alpha S_2$, $S_4' = (1 - 2\alpha)S_2$ con $c = (4, 5, 5.1, 5.2, 9)$ y $\alpha = 1/10$:
- Todas las 5 bisagras son activas ($E = \{0,1,2,3,4\}$) y $C^* = 107$.
- $C(\{1,2,3\}) \approx 109.0696 > 107$, mientras que $C(\{0,1,2,3\}) = C(\{1,2,3,4\}) = 107$.
- El clutter minimal completo es $\mathcal H_{\min} = \big\{\{0,4\},\ \{0,1,2,3\},\ \{1,2,3,4\}\big\}$ (replicación paralela del vértice central de $K_3$, con brecha de integralidad $4/3$).

Esto demuestra constructivamente que las cancelaciones con signo de $\nu_j$ sí permiten realizar el corte de cierre $\{0,4\}$ (y, análogamente, $\{0, L-1\}$ para $L \ge 3$ arbitrario).

---

## 3. Teorema principal: realización exacta del clutter MNI $J_3$ (plano proyectivo degenerado)

### Instancia entera ($L = 4$, $d = 3$, $\Gamma = 5/2$)
Sobre el politopo presupuestado $\mathcal U_{5/2} = \{\xi \in [0,1]^3 : \xi_1 + \xi_2 + \xi_3 \le 5/2\}$ (10 vértices), definimos:
$$d(\xi) = -17 + 25\xi_1 + 10\xi_2 + 10\xi_3,$$
$$S_1(\xi) = 10\xi_1 + 20\xi_3, \qquad S_2(\xi) = 3 - \xi_1 - 2\xi_2, \qquad S_3(\xi) = 43 - 27\xi_1 - 10\xi_2 - 11\xi_3,$$
$$c = (8,\ 10,\ 11,\ 18).$$

Sobre los 10 vértices de $\mathcal U_{5/2}$:
- Las tres capacidades son no negativas y ajustadas: $S_1 \in [0, 30]$, $S_2 \in [0, 3]$, $S_3 \in [0, 43]$.
- Las cuatro bisagras son estrictamente activas: $\phi_0 \in [-17, 23]$, $\phi_1 \in [-27, 8]$, $\phi_2 \in [-30, 8]$, $\phi_3 \in [-63, 5/2]$, luego $E = A_{\mathrm{act}} = \{0,1,2,3\}$.
- El coste robusto óptimo es $C^* = 421/2 = 210.5$, alcanzado únicamente en $\xi^* = (1, 1, 1/2)$.

### Enunciado y demostración
**Teorema (Realización exacta de $J_3$ en MIN-MO-HINGES).** *En la instancia anterior se cumple exactamente:*
$$\mathcal F_{\min} = \mathcal H_{\min} = J_3 := \big\{\{0,1\},\ \{0,2\},\ \{0,3\},\ \{1,2,3\}\big\}.$$
*En particular, MIN-MO-HINGES bajo incertidumbre presupuestada realiza el plano proyectivo degenerado $J_3$: un clutter **minimalmente no ideal (MNI)**, **autobloqueante** ($b(J_3) = J_3$), con matriz de incidencia de determinante $|\det M(J_3)| = 3$, vértice fraccionario **no semi-entero** $z^* = \left(\frac{2}{3}, \frac{1}{3}, \frac{1}{3}, \frac{1}{3}\right)$ y brecha de integralidad $\frac{2}{5/3} = \frac{6}{5}$.*

*Demostración.*
1. **Cuatro políticas primales racionales exactas ($C(F) = 421/2$ para $F \in J_3$):**
   En `j3_certificates.json` se proporcionan explícitamente cuatro políticas racionales exactas para las bases $\{0,1\}$ (19 vértices celulares), $\{0,2\}$ (19 vértices), $\{0,3\}$ (19 vértices) y $\{1,2,3\}$ (22 vértices). El verificador independiente `verify_j3_mni.py` (en `fractions.Fraction`, sin punto flotante) comprueba en cada vértice celular $0 \le y_j \le S_j$ ($j \le 3$), $y_4 \ge 0$, $\sum_j y_j \ge d$ y $\sum_j c_j y_j \le 421/2$. Por tanto, $J_3 \subseteq \mathcal F$.

2. **Cuatro certificados duales atómicos exactos ($C(A_e) > 421/2$ para $A_e = E \setminus e$, $e \in J_3$):**
   Todo subconjunto propio de cualquier $F \in J_3$ está contenido en al menos una de las cuatro bases maximales $\{2,3\}, \{1,3\}, \{1,2\}, \{0\}$. Los cuatro certificados duales en `j3_certificates.json` verifican exactamente soporte en $\mathcal U_{5/2}$, $\mu \ge 0$, $\sum \mu^C = 1$, estacionariedad afín, ortogonalidad en $A_e$ y:

| Base $A_e$ | Puntos de soporte | Multiplicadores $>0$ | Cota dual exacta $g(\mu)$ | Comparación con $C^* = 421/2$ | Soporte residual $N(\mu)$ |
|---|---:|---:|---:|---:|---|
| $\{2,3\}$ | 12 | 22 | $3090920/14673 \approx 210.6536$ | $> 210.5$ | $\{0,1\}$ |
| $\{1,3\}$ | 10 | 21 | $12465628/59081 \approx 210.9922$ | $> 210.5$ | $\{0,2\}$ |
| $\{1,2\}$ | 6 | 12 | $2884/13 \approx 221.8462$ | $> 210.5$ | $\{0,3\}$ |
| $\{0\}$ | 7 | 13 | $24956/117 \approx 213.2991$ | $> 210.5$ | $\{1,2,3\}$ |

   Por dualidad débil y monotonía de $C(\cdot)$, ningún subconjunto propio de los elementos de $J_3$ es RO-óptimo.

3. **Estructura poliédrica de $Q(J_3)$:**
   De (1) y (2) resulta $\mathcal F_{\min} = J_3$ y $\mathcal H_{\min} = b(J_3) = J_3$. La matriz de incidencia $M(J_3)$ tiene determinante exacto $+3$. La enumeración exacta de vértices de $Q(J_3) = \{z \ge 0 : M(J_3) z \ge \mathbf 1\}$ produce un único vértice fraccionario $z^* = (2/3, 1/3, 1/3, 1/3)$, con valor LP $\mathbf 1^\top z^* = 5/3$ frente al óptimo entero $2$, dando brecha de integralidad exacta $6/5$. $\square$

---

## 4. Balance estructurado de la búsqueda de $C_5$ (Fase C)

Se ejecutaron cuatro familias estructuradas sobre $L = 5$:
1. **Holguras de faceta puras en $d = 4, \Gamma = 3$ ($\mathcal U_3$, 15 vértices):** 1186 instancias con $E = \{0,1,2,3,4\}$; 1176 tuvieron $C(\{1,2,3\}) = C^*$, 10 tuvieron $C(\{1,2,3\}) > C^*$, pero 0 satisficieron simultáneamente $C(\{0,1,2,3\}) = C(\{1,2,3,4\}) = C^*$.
2. **Levantamiento de $K_3$ a $d = 4$ ($\Gamma \in \{5/2, 3, 7/2\}$):** 600 instancias; 5 con $C(\{1,2,3\}) > C^*$ y $E = \{0,\dots,4\}$, distancia mínima a cualquier $C_5$: `sym_diff = 3`.
3. **Perturbación controlada del $K_3$-split conservando $\{0,4\}$ ($d = 3, 4$):** 500 instancias produjeron **43 clutters distintos** con $C(\{1,2,3\}) > C^*$, de los cuales **12 son no ideales** (incluyendo extensiones de $J_3$ y $K_4 - e$), pero **0 realizaciones de $C_5$**.
4. **Caras disjuntas con ecualización de $C^*$ en $d = 4$:** al separar $P_3^{(A)}$ ($\theta_3 = \theta_4 = 0$) y $P_3^{(B)}$ ($\theta_0, \theta_1$ afines), la activación de $\theta_4$ en la Cara B eleva $C^*(B)$ por encima de $C^*(A)$ debido al coste acumulado de $S_1 + S_2$, rompiendo la simultaneidad de los dos bloques.

**Diagnóstico de obstrucción observada (no demostrada como imposibilidad):** en todas las familias exploradas en $d \in \{3, 4\}$, los cortes que cierran $\{0,4\}$ tienden a generar dominancia en estrella desde el ápice $0$ (o $4$), produciendo clutters tipo $J_3$ o extensiones de $K_3$ en lugar de la simetría cíclica homogénea de $C_5$. Esto **no** demuestra imposibilidad de $C_5$, pero sí aconseja no prolongar indefinidamente la búsqueda en $d \in \{3, 4\}$ sin una construcción algebraica explícita de simetría de orden 5 (probablemente en $d \ge 5$).

---

## 5. Evaluación científica y utilidad

1. **Corrección matemática:** Demostración completa del Teorema de $J_3$ con verificación racional exacta independiente (`verify_j3_mni.py`: `ALL EXACT RATIONAL CHECKS FOR J_3 PASSED 100%`, sin punto flotante).
2. **Novedad frente a la literatura:** Demuestra que la no idealidad en MIN-MO-HINGES **no** es un fenómeno aislado de $K_3$ ni está restringida a vértices semi-enteros (determinante 2): realiza el plano proyectivo degenerado $J_3$ (clutter MNI con determinante 3 y vértice $(2/3, 1/3, 1/3, 1/3)$). Además, en la misma familia $L = 4$ apareció evidencia numérica del clutter uniforme $\binom{[4]}{3}$ (vértice $(1/3,1/3,1/3,1/3)$, brecha $3/2$).
3. **Relevancia para optimización robusta:** Muestra que el poliedro de selección mínima de bisagras en recourse robusto por orden de mérito exhibe complejidad combinatoria genuinamente más rica que los grafos (hipergrafos MNI no binarios / planos proyectivos degenerados).
4. **Utilidad algorítmica:** Confirma que los cortes de cobertura simples del algoritmo Dual-Cut Hitting-Set no solo pueden tener vértices semi-enteros ($K_3$), sino vértices con denominadores $\ge 3$ ($J_3$), justificando el uso de cortes de Gomory/Chvátal o ramificación en el problema maestro.
5. **Posible utilidad económica o comercial:** En mercados eléctricos y despacho de reservas multi-nivel bajo incertidumbre acoplada (por ejemplo, correlación entre generación renovable y disponibilidad de interconexiones), cuantifica exactamente que las relajaciones continuas de selección mínima de reglas de despacho por tramos pueden subestimar el número mínimo de tramos activos necesarios (brechas de $4/3$, $6/5$ y potencialmente $3/2$).
