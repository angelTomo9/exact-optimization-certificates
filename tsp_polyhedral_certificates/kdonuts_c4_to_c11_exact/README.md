# Paquete Reproducible Congelado: Desigualdades de Exceso Métrico Truncado en los $k$-Donuts de Boyd–Sebő ($c(4)\dots c(11)$)

## Estructura de directorios
- `data/instancias_c4_c11_esperado.json`: Tabla congelada de valores de referencia certificados para $c(4)\dots c(11)$ (parámetros del grafo, $\mathrm{LP}_{\mathrm{BS}}$, $\mathrm{OPT}_{\mathrm{BS}}$, $B$, $\beta_{\min}^{\mathbb{R}}(k)$, $\beta_{\min}(k)$, conteos de costes reducidos duales y evaluaciones de los tours críticos).
- `src/verificar_paquete_kdonuts.py`: Script autónomo en Python 3 (solo biblioteca estándar) que reconstruye desde cero cada instancia $c(k)$ ($k=4\dots 11$), calcula el cierre métrico $W^{(k)}$, verifica el camino Hamiltoniano explícito $P^*(s,t)$ para $D_0(s,t)=W^{(k)}(s,t)-1$, certifica el dual racional $(y_v=1/2, \lambda=1)$, comprueba la independencia de $\operatorname{span}(W^{(k)},\deg)$ mediante los dos 4-ciclos, audita $T_{\mathrm{opt}}^{(k)}$ y el tour crítico ($T_{\mathrm{match}}^{(k)}$ o $T_{\mathrm{odd}}^{(k)}$), y ejecuta aserciones de regresión estrictas contra `data/instancias_c4_c11_esperado.json`.
- `out/salida_verificacion_congelada.txt`: Salida literal de la ejecución del verificador.
- `out/resumen_certificado_c4_c11.json`: Resumen estructurado generado por el verificador, incluyendo las aristas `NON-ADJ` de cierre de cada tour crítico.

## Reproducción
Desde la raíz del paquete:

```bash
python3 src/verificar_paquete_kdonuts.py
```

Si cualquier cifra certificada en $c(4)\dots c(11)$ cambia respecto a `data/instancias_c4_c11_esperado.json`, el script termina con `AssertionError` y código de salida distinto de cero.
