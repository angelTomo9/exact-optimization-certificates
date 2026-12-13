# Informe de Investigación MIN-MO-HINGES — Etapa 3A
## Certificación racional completa del clutter de cierre $\{0,4\}$ en $L = 5$, $d = 3$, $\Gamma = 5/2$

**Fecha:** 12 de diciembre de 2026  
**Archivos reproducibles adjuntos:**
- `verify_closing_cut_04.py` (verificador independiente sin punto flotante, solo biblioteca estándar)
- `closing_cut_04_certificates.json` (7 políticas primales exactas + 3 certificados duales atómicos exactos)

---

## 1. Instancia y enunciado

Sobre $\mathcal U_{5/2} = \{\xi \in [0,1]^3 : \xi_1 + \xi_2 + \xi_3 \le 5/2\}$ (10 vértices), sean:
$$d(\xi) = -17 + 25\xi_1 + 10\xi_2 + 10\xi_3, \qquad S_1(\xi) = 10\xi_1 + 20\xi_3,$$
$$T(\xi) = 50 - 30\xi_1 - 15\xi_2 - 10\xi_3, \qquad S_2' = \frac{1}{10}T, \quad S_3' = \frac{1}{10}T, \quad S_4' = \frac{4}{5}T,$$
$$c = \left(4,\ 5,\ \frac{51}{10},\ \frac{26}{5},\ 9\right).$$

**Teorema (Certificación completa del clutter con corte de cierre $\{0,4\}$).** *En la instancia anterior se cumple $E = \{0,1,2,3,4\}$, $C^* = 107$, y exactamente:*
$$\mathcal F_{\min} = \big\{\{0,4\},\{0,1\},\{0,2\},\{0,3\},\{1,4\},\{2,4\},\{3,4\}\big\},$$
$$\mathcal H_{\min} = b(\mathcal F_{\min}) = \big\{\{0,4\},\ \{0,1,2,3\},\ \{1,2,3,4\}\big\}.$$

## 2. Demostración certificada (`fractions.Fraction`)

1. **Rangos exactos y $C^*$:** sobre los 10 vértices de $\mathcal U_{5/2}$, $S_j \ge 0$ para $j \le 4$, $\phi_0 \in [-17,23]$, $\phi_1 \in [-27,8]$, $\phi_2 \in [-31,15/2]$, $\phi_3 \in [-35,7]$, $\phi_4 \in [-67,3]$, y $C^* = 107$.
2. **Siete políticas primales exactas:** `closing_cut_04_certificates.json` entrega políticas racionales factibles con coste máximo $107$ para cada una de las 7 parejas $\{0,4\},\{0,1\},\{0,2\},\{0,3\}$ (verificadas en 19 vértices celulares cada una) y $\{1,4\},\{2,4\},\{3,4\}$ (18 vértices celulares cada una).
3. **Tres certificados duales exactos (incluyendo el certificado explícito de cierre $\{0,4\}$):**
   - $A = \{1,2,3\}$ (7 puntos de soporte, certificado exacto de la Parte II recalculado desde cero): $\sum \mu^C = \frac{5}{13} + \frac{8}{13} = 1$, estacionariedad afín exacta, $r_1 = (-\frac{140}{13}, 0, 0, 0, -\frac{480}{91})$, $r_{2..5} = 0$, $g(\mu) = \frac{29776}{273} = 107 + \frac{565}{273} > 107$, $N(\mu) = \{0,4\}$.
   - $A = \{0\}$ (6 puntos de soporte): $g(\mu) = \frac{12604}{117} = 107 + \frac{85}{117} > 107$, $N(\mu) = \{1,2,3,4\}$.
   - $A = \{4\}$ (9 puntos de soporte): $g(\mu) = \frac{75133219}{695020} = 107 + \frac{766079}{695020} > 107$, $N(\mu) = \{0,1,2,3\}$.

   Todo subconjunto propio de cualquiera de las 7 parejas primales está contenido en $\{1,2,3\}$, $\{0\}$ o $\{4\}$, por lo que ningún subconjunto propio es RO-óptimo. $\square$

## 3. Verificación, hipótesis, limitaciones y novedad

- **Verificación exacta:** `verify_closing_cut_04.py` ejecuta todas las comprobaciones desde cero en `fractions.Fraction` (`ALL EXACT RATIONAL CHECKS FOR CLOSING-CUT {0,4} FULL CLUTTER PASSED 100%`).
- **Limitaciones y novedad:** El clutter es una replicación paralela del vértice central de $K_3$ (no ideal, brecha $4/3$, **no** MNI). Su valor específico es certificar de forma completa que el corte de cierre $\{0,4\}$ que salta tres bisagras intermedias $\{1,2,3\}$ es realizable en $\mathcal H_{\min}$ sin obstrucción algebraica.
