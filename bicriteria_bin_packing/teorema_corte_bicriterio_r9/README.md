# Cotas conjuntas exactas en corte lineal bicriterio con dos pedidos (Cierre definitivo — Ronda 9)

Este repositorio reúne la demostración definitiva, dos verificadores exactos independientes en Python, resultados crudos, referencias primarias y controles de integridad del teorema extremal sobre la pérdida de la escalarización lineal en empaquetamiento unidimensional (corte lineal) bicriterio con dos pedidos (colores) no vacíos $X, Y$.

## Enunciado principal

Sean $n \ge 2$ piezas repartidas en dos pedidos no vacíos $X, Y$ con longitudes reales en $(0, L]$, barras idénticas ilimitadas de capacidad $L$, $b$ barras no vacías y $m$ barras mixtas. Fijado un tope entero $M \ge 0$, sean $b^\star = \min\{b : m \le M\}$ y $b_{\mathrm S} = \min\{b : (b, m) \text{ soportado sin tope}, m \le M\}$, con pérdida $r = b_{\mathrm S} - b^\star$.

- **Teorema 1 (Región factible exacta):** Para $r \ge 1$ entero existe una instancia con exactamente $(n, M, r)$ si y solo si:
  $$M \ge 2r + 1 \qquad \text{y} \qquad n \ge \max\{5r + 6,\; 2M + r + 2\}.$$
- **Teorema 2 (Máximos exactos):** Para $(n, M)$ fijos:
  $$R(n, M) = \max\left\{0,\, \min\left\{\left\lfloor\frac{n-6}{5}\right\rfloor,\, \left\lfloor\frac{M-1}{2}\right\rfloor,\, n - 2M - 2\right\}\right\}, \qquad \max \frac{b_{\mathrm S}}{b^\star} = 1 + \frac{R(n, M)}{\max\{M + 2,\, 2R(n, M) + 4\}}.$$
  Con $(n, M)$ libres, $\sup b_{\mathrm S}/b^\star = 3/2$ sin alcanzarse, y $U_{\max}(n) = \max\{0, \lfloor(n-6)/5\rfloor\}$.

## Estructura del paquete

```text
.
├── README.md
├── LICENSE                                  # Pendiente de elección del autor
├── REFERENCES.bib                           # Bibliografía primaria con DOIs y URLs
├── SHA256SUMS.txt                           # Sumas SHA-256 de todo el repositorio
├── paper/
│   ├── teorema_corte_bicriterio_cierre_r9.pdf
│   └── teorema_corte_bicriterio_cierre_r9.tex
├── verifiers/
│   ├── verify_integrity.py                  # Comprueba SHA256SUMS + 5 testigos exactos (<0.2s)
│   ├── dot_verifica_r8.py                   # Verificador 1 (DP por cantidades + DP por subconjuntos)
│   ├── dot_adversarios_cerca.py             # Perturbaciones fuera de familia (semilla 16122027)
│   ├── gemini_exact_dp_verifier.py          # Verificador 2 (DP canónica sobre multiconjuntos + Fraction)
│   └── gemini_adversarial_outside_family.py # 5 baterías independientes incl. Barkel IJOC SM1 Ej. 4
└── results/
    ├── dot_brutos_r8.json.gz
    ├── dot_ejemplos_r8.json
    ├── dot_perturbaciones.json
    ├── dot_log_r8.txt
    ├── gemini_verification_summary.json
    └── gemini_non_family_witnesses.csv
```

## Reproducción rápida y comprobación de integridad

Requisitos: Python 3.10+ (solo biblioteca estándar; sin solvers externos).

```bash
# Comprobación de integridad SHA-256 y 5 testigos clave (< 0.2 s)
python3 verifiers/verify_integrity.py

# Reproducción del Verificador 2 (~3.8 s)
python3 verifiers/gemini_adversarial_outside_family.py

# Reproducción del Verificador 1 (modo rápido ~82 s; completo ~2 min 28 s)
python3 verifiers/dot_verifica_r8.py --mode quick
python3 verifiers/dot_adversarios_cerca.py
```

Para recompilar el informe desde LaTeX:

```bash
cd paper
lualatex -interaction=nonstopmode teorema_corte_bicriterio_cierre_r9.tex
lualatex -interaction=nonstopmode teorema_corte_bicriterio_cierre_r9.tex
```

## Separación de planos (cierre de la línea)

1. **Corrección matemática:** Demostración completa y verificada (corregidas las dos erratas de la Ronda 8: signo de componentes con $e < 0$ eliminada y ubicación de pequeñas sobrantes en el Paso 4 precisada con el contraejemplo $L=7$). Más de 360.000 verificaciones exactas con 0 violaciones en dos implementaciones independientes.
2. **Novedad científica:** La no convexidad de la curva barras–fragmentación en BPPMCF ya constaba explícitamente en Barkel, Delorme, Malaguti y Monaci (*INFORMS Journal on Computing*, DOI `10.1287/ijoc.2024.0972`, Suplemento Online `ijoc.2024.0972.sm1.pdf`, Sección I, Ejemplo 4, Figura 11, p. 9; $C=4$ colores, $n=15$ piezas, $W=24$, $\bar{z}(6)=12, \bar{z}(7)=11, \bar{z}(8)=9$; enlace público directo en `REFERENCES.bib`, SHA-256 `d4806b54cad97d597e18a31171b78195fed86d2bd19c10bf613be932c3c2c459`). En las búsquedas realizadas (incluyendo la búsqueda dirigida final sobre $R(n,M)$, $U_{\max}(n)$ y $\max b_{\mathrm S}/b^\star$ para dos colores) no se halló la caracterización conjunta para $C=2$; esto indica novedad abierta y no constituye certificado de prioridad mundial.
3. **Rentabilidad económica:** Veredicto negativo sin cambios. En D1 solo 28/184.394 proyecciones cumplían $n \ge 11$ y $Q \ge 2$ (sin pérdidas observadas), y en producción basta imponer $m \le M$ directamente como restricción $\varepsilon$-constraint.

**Estado:** Línea de investigación cerrada definitivamente.
