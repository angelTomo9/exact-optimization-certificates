# Paquete Científico Reproducible — Ronda 3: Checkpointing Adaptativo en GPU Spot

**Autor:** Angel Moreno Gutierrez (ORCID: 0009-0007-3643-4328)  
**Nota de transparencia:** Investigación asistida por IA (auditoría dual independiente). Documento de trabajo sin revisión por pares.

## Contenido del paquete
- `spot_checkpointing_ronda3_informe.pdf` / `.tex`: Informe científico completo con demostraciones exactas (Bloques B y C), auditoría bibliográfica (Bloque D), resultados en trazas reales (Bloque E), decisión económica NO-GO y prueba alternativa en AWS S3 (Bloque F).
- `verify_blocks_bc.py`: Verificación en aritmética racional exacta (`fractions.Fraction`) de los teoremas de los Bloques B y C (incluyendo el ejemplo $8{,}40$ vs $10{,}60$, la razón asintótica $A_{\max}/P_{\max}\to 2$ y la transición de fase en $S_{\mathrm{crit}} = \frac{v}{v-1}c$).
- `run_spot_experiment.py`: Simulador reproducible de 7 políticas sobre las trazas reales de `skypilot-org/spot-traces` con partición cronológica 50/50 y trabajos independientes no solapados.
- `make_figures.py`: Genera `fig1_theory_capacity_phase.png` y `fig2_real_traces_benchmark.png`.
- `test_alt_s3_tiering.py`: Primera prueba cuantitativa de refutación sobre almacenamiento multi-clase en AWS S3 (`us-east-1`, tarifas verificadas dic. 2026).
- `results/spot_benchmark_results.csv`: Tabla completa de resultados numéricos de todos los escenarios, trazas y regímenes.

## Reproducción de datos y experimentos
```bash
git clone https://github.com/skypilot-org/spot-traces.git spot_research/spot-traces
python3 spot_research/verify_blocks_bc.py
python3 spot_research/run_spot_experiment.py
python3 spot_research/make_figures.py
python3 spot_research/test_alt_s3_tiering.py
```
