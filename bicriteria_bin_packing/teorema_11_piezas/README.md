# Paquete Científico Reproducible: Minimalidad y Caracterización de Puntos Pareto sin Soporte en Empaquetado Bicriterio de Dos Colores

**Autor:** Angel Moreno Gutierrez  
**ORCID:** 0009-0007-3643-4328  
**Estado:** Borrador técnico / informe de auditoría independiente (sin revisión por pares; sin afirmación de prioridad bibliográfica demostrada).

## Contenido del paquete

1. `teorema_11_piezas_informe.pdf` — Manuscrito científico completo compilado en PDF (incluye definiciones, demostraciones completas para longitudes reales, caracterización exacta C1–C4, familia paramétrica, relación con BPPMCF, evaluación de novedad y bibliografía verificable).
2. `teorema_11_piezas_informe.tex` — Código fuente LaTeX editable.
3. `fig_frontier_and_region.pdf` — Figura vectorial de la frontera bicriterio para $L=11$ y la región exacta de la familia paramétrica $(a/L, b/L)$.
4. `verify_11piece_theorem.py` — Código independiente de verificación exacta por generación de patrones y programación lineal entera (HiGHS vía `scipy.optimize.milp` con `mip_rel_gap=0.0`).
5. `certificates_tables.json` — Certificados exactos de los planes óptimos, intervalos de $\lambda$ y resumen de auditorías computacionales (2.700 instancias de 11 piezas + 400 instancias de $\le 10$ piezas).
6. `parametric_audit.csv` — Tabla tabular de los 10 casos interiores y de frontera de la familia paramétrica.

## Reproducción

Requisitos: Python 3.9+, `numpy`, `scipy >= 1.9`, y `pdflatex` (TeX Live) si desea recompilar el PDF.

```bash
# 1. Ejecutar verificación exacta independiente
python3 verify_11piece_theorem.py

# 2. Recompilar el manuscrito PDF desde el fuente LaTeX
pdflatex -interaction=nonstopmode teorema_11_piezas_informe.tex
pdflatex -interaction=nonstopmode teorema_11_piezas_informe.tex
```

## Nota sobre asistencia de IA y alcance

Las demostraciones, la auditoría de casos frontera, la verificación computacional en Python y la maquetación LaTeX se desarrollaron con asistencia explícita de modelos de inteligencia artificial (ChatGPT y Gemini), con verificación algorítmica independiente mediante MILP exacto. Este paquete cierra definitivamente la línea de investigación sobre el teorema de 11 piezas; su explotación comercial independiente ha quedado descartada.
