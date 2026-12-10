# Rent-Passing Landlord (RPL) — Paquete de Reproducibilidad (v1.0-frozen)

Este paquete congela todos los artefactos de la investigación determinista de **Rent-Passing Landlord (RPL)** sobre DAGs con dependencias, tamaños enteros positivos y costes incrementales positivos, junto con la auditoría de `FastRPLForest` / `CompactFastRPLForest` y el benchmark sobre las trazas oficiales de Mooncake FAST'25.

> **Estado de verificación:** Todas las pruebas matemáticas se han auditado manualmente y contrastado con verificadores racionales exactos (`fractions.Fraction`). **No** se ha realizado formalización mecanizada en Lean 4, Coq ni Isabelle.

## 1. Entorno y Dependencias

- **Sistema operativo verificado:** Linux 6.12.105+ x86_64
- **Intérprete:** Python 3.11.2
- **Dependencias externas:** **Ninguna** (100% biblioteca estándar de Python: `fractions`, `heapq`, `json`, `pathlib`, `random`, `time`, `tracemalloc`).
- **Compilación LaTeX (opcional):** TeX Live (`lualatex` con `lmodern`, `amsmath`, `amssymb`, `amsthm`, `mathtools`, `booktabs`, `tabularx`, `hyperref`, `xcolor`, `microtype`, `fancyhdr`, `enumerate`).

## 2. Manifiesto de Artefactos Congelados (SHA-256)

| Archivo | Rol | SHA-256 |
| :--- | :--- | :--- |
| `rpl_reference.py` | Implementación exacta en DAGs (`Fraction`) + DP exacto `OPT_h` + batería de 2.696 instancias | `66b89ffe5a4c497c2bd165e4af29a6eee4f8a16cbc6cd6f41b8105744f427c13` |
| `rpl_fast_forest.py` | Implementación rápida dirigida por eventos en bosques (`min_id`, sin compactación) + test diferencial 497 bosques | `c9b6d0590da57b55a95cc6859a181975d812b0e9df400abfd44d296c4e8976af` |
| `mooncake_benchmark.py` | `CompactFastRPLForest` (compactación en `push` y `_evict_leaf`, tolerancia relativa `1e-12*max(1,|t|)`) + `FastLeafHeapPolicy` + benchmark Mooncake completo | `dc01918e450a808c06697f60006479f4b10739f999e3d4d9906f91a6523a2340` |
| `mooncake_results.txt` | Salida completa congelada de las 240 ejecuciones Mooncake + 3 ventanas `OPT_h` | `567c640df3f3babc4f906a4aba5adc8d1e89ac9240631d43782e4a7331a96356` |
| `rpl_deterministic_technical_report.tex` | Informe técnico definitivo para revisión externa (9–10 págs. LaTeX autocontenido) | `319fc857ee5a827a9b60173beee0f26749273b2c1ddf9ea78f1da4c260e3814b` |

### Trazas Oficiales de Mooncake FAST'25

Descargar desde el repositorio oficial de [Mooncake FAST'25](https://www.google.com/search?q=https%3A%2F%2Fgithub.com%2Fkvcache-ai%2FMooncake) (`FAST25-release/traces/`):
- `https://raw.githubusercontent.com/kvcache-ai/Mooncake/main/FAST25-release/traces/conversation_trace.jsonl`
  - SHA-256: `b8cbb061a85206d729d91cdc2981f43c9e0d99209dce588d3af5f7934408b9df` (12.031 líneas)
- `https://raw.githubusercontent.com/kvcache-ai/Mooncake/main/FAST25-release/traces/toolagent_trace.jsonl`
  - SHA-256: `48a2db1a13d3bc05e6330140c64f6004ba366df20d3c9e128b5c35a01c1fa5f71` (23.608 líneas)
- `https://raw.githubusercontent.com/kvcache-ai/Mooncake/main/FAST25-release/traces/synthetic_trace.jsonl`
  - SHA-256: `bd070915a98fc0ed264d7cfef2ce746002eb3076a695ec31ba2674c0111ec131` (3.993 líneas)

## 3. Comandos Exactos de Reproducción

### A. Experimentos Sintéticos (Verificación Racional Exacta y Diferencial)

1. **Verificador racional exacto en DAGs (2.696 instancias, semillas deterministas internas en `rpl_reference.py`):**
   ```bash
   python3 rpl_reference.py
   ```
   **Resultado esperado:** `0` violaciones de invariantes de masa, potencial y cota competitiva $\frac{k}{k-h+1}$ en 93.868 eventos (7.447 pasos de renta, 3.695 transferencias de masa, 2.922 eventos $Z_P$).

2. **Comparación diferencial `FastRPLForest` vs. `rpl_reference.py` (497 bosques aleatorios + benchmark sintético de aceleración):**
   ```bash
   python3 rpl_fast_forest.py
   ```
   **Resultado esperado:** `0/497` discrepancias en coste racional exacto (`Fraction`) y aceleración $\sim 136\times$ frente a `RPL-min_id` ingenuo.

### B. Experimentos sobre Trazas Reales (Mooncake FAST'25)

Colocar los tres `.jsonl` en la ruta configurada en `mooncake_benchmark.py` (por defecto `../intermediate/mooncake_traces/`) y ejecutar:
```bash
python3 mooncake_benchmark.py > mooncake_results_repro.txt 2>&1
```
**Resultados esperados clave (ver `mooncake_results.txt` completo):**
- Ventanas reales pequeñas vs. $\text{OPT}_h$ exacto ($m=9$ nodos radix, $k=h=60\%$, 0 violaciones): `conversation` `1.5491x`, `toolagent` `1.4821x` (`LL-leaf` `1.3525x`), `synthetic` `1.6094x`.
- Trazas completas (Modelo C, FLOPs Llama-3.1-8B, 10% de capacidad, `Cost/Compulsory`):
  - `conversation`: `LRU = 1.1422`, `LL-all = 1.1340`, `RPL = 1.1382` (`0.168 ms/req`, `32.9 MB`).
  - `toolagent`: `LRU = 1.1042`, `LL-all = 1.0953`, `RPL = 1.1001` (`0.080 ms/req`, `32.6 MB`).
  - `synthetic`: `LRU = 2.1320`, `LL-all = 2.0371`, `RPL = 2.0677` (`0.145 ms/req`, `8.1 MB`).

### C. Compilación del Informe Técnico

```bash
lualatex -interaction=nonstopmode -halt-on-error rpl_deterministic_technical_report.tex
lualatex -interaction=nonstopmode -halt-on-error rpl_deterministic_technical_report.tex
```

## 4. Limitaciones Conocidas

1. **DAG general vs. bosque rápido:** `CompactFastRPLForest` solo cubre bosques enraizados bajo `min_id`. Para DAGs arbitrarios con caminos convergentes debe usarse `rpl_reference.py`.
2. **Diccionario `ver` en Python:** los heaps globales y locales están acotados estrictamente a $O(|S|+1)$ tras compactación en inserciones y expulsiones, pero el diccionario `ver` de `CompactFastRPLForest` no elimina claves de nodos expulsados ($O(|\text{vistos}|) \le O(|V|)$); la memoria total incluyendo el grafo estático es $O(|V|+|E|+|S|)$.
3. **Aritmética `float64` vs. `Fraction`:** con tolerancia relativa `1e-12 * max(1.0, abs(first_t))`, las 12 ventanas reales auditadas (300 reqs $\times$ 3 trazas $\times$ 4 modelos) coinciden al 100% con `Fraction`, pero para verificación formal de empates adversariales debe usarse `Fraction`.
4. **Modelo A vs. Modelo B:** los percentiles `p50/p95/p99` reportados por `mooncake_benchmark.py` miden coste simulado aditivo por petición (bloques o GFLOPs), no TTFT real en GPU.
