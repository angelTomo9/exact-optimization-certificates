# Informe de investigación: separación exacta en el cociente de 21 órbitas para TSP con 18 vértices

**Fecha:** 30 de noviembre de 2026  
**Instancia:** cierre métrico del grafo formado por tres caminos de seis vértices y dos triángulos en sus extremos.

## 1. Objetivo y contexto

Se estudia la instancia métrica de 18 vértices formada por los caminos

\[
(0,1,2,3,4,5),\quad(6,7,8,9,10,11),\quad(12,13,14,15,16,17),
\]

con los triángulos \(\{0,6,12\}\) y \(\{5,11,17\}\), y costes iguales a las distancias mínimas en el grafo base. El óptimo entero de esta familia para \(k=5\) es \(22\).

La relajación simétrica que se había estudiado tenía un segmento de soluciones óptimas

\[
x(t),\qquad 0\le t\le1,
\]

con coste \(64/3\). La segunda opinión recomendó abandonar la búsqueda de plantillas individuales y trabajar directamente en el cociente por las simetrías.

## 2. Cociente de 21 órbitas

El grupo de automorfismos usado es \(S_3\times C_2\), de orden 12: permuta los tres caminos y permite la inversión simultánea de su orientación.

La acción sobre las 153 aristas de \(K_{18}\) produce 21 órbitas. Si \(O_j\) es una órbita y \(m_j=|O_j|\), una solución invariante tiene un valor común \(z_j\) en todas sus aristas. Los tamaños, en el orden reproducido por el verificador, son

\[
(6,6,6,6,3,6,12,12,12,12,6,6,6,3,6,12,12,6,3,6,6).
\]

Para un tour hamiltoniano \(C\), definimos \(N_j(C)=|C\cap O_j|\). Su proyección promediada en el cociente tiene coordenadas \(q_j(C)=N_j(C)/m_j\).

## 3. Nueva desigualdad invariante

La búsqueda numérica de un hiperplano candidato mediante columnas de tours produjo una lista de coeficientes por arista constante en cada órbita. A continuación se racionalizó el candidato y se validó de forma independiente mediante Held–Karp exacto.

Los coeficientes por arista, ordenados por órbitas, son

\[
\begin{aligned}
c'={}&(2,13,20,23,22,1,2,13,20,23,22,\\
&0,7,14,14,14,21,24,3,14,17).
\end{aligned}
\]

Por tanto, el vector de coeficientes en las 21 variables del cociente es \(a_j=m_jc'_j\):

\[
\begin{aligned}
a={}&(12,78,120,138,66,6,24,156,240,276,132,\\
&0,42,42,84,168,252,144,9,84,102).
\end{aligned}
\]

La desigualdad en el espacio de aristas original es

\[
\boxed{\sum_{e\in E(K_{18})} c'_{\operatorname{orb}(e)}x_e\ge44.}
\]

En coordenadas del cociente equivale a

\[
\boxed{\sum_{j=0}^{20}m_jc'_jz_j\ge44.}
\]

### Validez exacta

Se aplicó Held–Karp al TSP completo \(K_{18}\), usando como coste de arista \(c'_{\operatorname{orb}(e)}\). La recurrencia es

\[
D(S,j)=\min_{i\in S\setminus\{j\}}\{D(S\setminus\{j\},i)+c'_{ij}\},
\]

con el caso base correspondiente a la arista desde el vértice raíz 0, y se cierra el ciclo sumando la arista de retorno a 0.

El resultado exacto es

\[
\boxed{\min_{C\text{ hamiltoniano}}\sum_{e\in C}c'_{\operatorname{orb}(e)}=44.}
\]

Un tour que alcanza la igualdad es

\[
0-13-12-6-7-8-9-14-15-16-17-11-10-5-4-3-2-1-0.
\]

Su coste auxiliar es exactamente 44. La desigualdad es, por tanto, válida para todos los vértices del politopo TSP de 18 vértices, y no solo para los tours óptimos de la métrica original.

### Separación del segmento

Al evaluar el lado izquierdo en los extremos del segmento simétrico se obtiene

\[
L(x(0))=36,\qquad L(x(1))=36.
\]

Por linealidad, \(L(x(t))=36\) para todo \(t\in[0,1]\). Así, la nueva desigualdad separa todo el segmento con violación constante

\[
\boxed{44-36=8.}
\]

Además, un cálculo exacto de rango muestra que el vector \(c'\) no es combinación de la métrica original y de potenciales de vértice (filas de grado): rango de la matriz de coeficientes 4, rango de la matriz aumentada 5.

## 4. Qué significa el procedimiento de separación

La generación de columnas y la búsqueda geométrica se usaron para proponer un vector candidato. Esa fase fue numérica y no se afirma que haya convergido a la separación global óptima.

La certificación final, en cambio, es exacta: una vez fijados los 21 coeficientes enteros, Held–Karp demuestra que ningún tour tiene coste auxiliar inferior a 44. Por tanto, tenemos un hiperplano separador válido, aunque no hemos demostrado que sea el hiperplano más fuerte ni que la búsqueda de columnas haya agotado todas las posibilidades.

Held–Karp tiene complejidad \(O(n^2 2^n)\); para 18 vértices es una herramienta de certificación práctica, pero es exponencial y no da un separador polinómico general.

## 5. Nueva cota inferior exacta: \(65/3\)

Se construyó un LP núcleo de 21 variables con:

- las tres ecuaciones de grado representativas del espacio simétrico, cada una con lado derecho 2;
- la desigualdad PWB\(_5\), con lado derecho 26;
- dos desigualdades *comb* de tres dientes ya especificadas en el verificador, cada una con lado derecho 10;
- la nueva desigualdad invariante, con lado derecho 44;
- no negatividad de las 21 variables.

Un certificado dual exacto usa multiplicadores de grado

\[
y=(-1/7,\;11/7,\;11/14),
\]

y multiplicadores no negativos

\[
\lambda_{PWB}=1/2,\quad
\lambda_{comb,1}=1/7,\quad
\lambda_{comb,2}=1/14,\quad
\lambda_{new}=1/21.
\]

Los costes reducidos son todos no negativos y, en el orden de las 21 órbitas, valen

\[
(0,0,1,12/7,27/7,0,0,0,2,24/7,54/7,0,3/7,0,20/7,12,14,54/7,0,109/7,124/7).
\]

El valor dual exacto es

\[
\begin{aligned}
2\sum_i y_i+26\lambda_{PWB}
+10\lambda_{comb,1}+10\lambda_{comb,2}+44\lambda_{new}
&=\frac{65}{3}.
\end{aligned}
\]

El LP núcleo tiene también una solución primal exacta de valor \(65/3\), por lo que el óptimo de ese LP reducido es exactamente \(65/3\).

**Limitación importante:** esa solución primal tiene \(z_{11}=10/9>1\), y por ello viola la cota que se deduce de las SEC. No es una solución factible del LP completo con SEC. En consecuencia, no afirmamos que el óptimo del LP completo después de añadir la nueva desigualdad sea exactamente \(65/3\). Lo que sí queda certificado por el dual es que la relajación más fuerte que contiene las filas usadas (con cierre por simetría de las desigualdades necesarias) tiene cota inferior al menos \(65/3\). Su óptimo exacto aún no se ha determinado.

Como el tour original de coste 22 sigue siendo factible, el valor del LP fortalecido está en el intervalo

\[
\boxed{65/3\le LP\le22.}
\]

La nueva cota mejora \(64/3\) en exactamente \(1/3\).

## 6. Reproducibilidad

El archivo `verify_n18_orbit_separator.py` utiliza únicamente la biblioteca estándar de Python. Reconstruye el grafo, las 12 simetrías, las 21 órbitas, la desigualdad, la verificación Held–Karp, la separación del segmento y el certificado primal-dual del LP núcleo.

Ejecución:

```bash
python verify_n18_orbit_separator.py
```

El verificador termina con `VERIFICATION PASSED`.

## 7. Qué está demostrado y qué sigue abierto

### Demostrado exactamente

1. Hay 21 órbitas de aristas bajo el grupo de simetrías indicado.
2. La desigualdad con coeficientes \(c'\) es válida para todos los tours hamiltonianos de \(K_{18}\).
3. La desigualdad corta todos los puntos del segmento simétrico \(x(t)\), con violación 8.
4. El vector de coeficientes no se reduce a la métrica original más potenciales de vértice.
5. El LP núcleo de 21 variables tiene óptimo exactamente \(65/3\), con certificados primal y dual racionales.
6. El certificado dual proporciona una cota inferior \(65/3\) para cualquier fortalecimiento que incluya las desigualdades empleadas (y sus imágenes necesarias por simetría).

### No demostrado

1. Que el hiperplano sea una faceta del politopo TSP o del politopo proyectado por órbitas.
2. Que la búsqueda numérica de columnas haya encontrado el mejor separador.
3. Que el LP completo con SEC, *2-matching*, familias de *comb* y la nueva desigualdad tenga óptimo exactamente \(65/3\).
4. Que exista una regla de coeficientes que se generalice a \(k=7,9,\ldots\).
5. Que el procedimiento proporcione una mejora computacional frente a separadores y solvers existentes.

## 8. Próximas pruebas

1. Resolver exactamente o certificar el LP completo fortalecido, con SEC, *2-matching* y las familias de cortes previas, usando la nueva desigualdad.
2. Estudiar el conjunto de tours que hacen igualdad en la nueva desigualdad y comprobar su dimensión en el cociente; esto ayudará a saber si es una faceta o una cara de codimensión mayor.
3. Repetir la construcción en \(k=3,7,9\) y comparar si los coeficientes por órbita siguen algún patrón.
4. Revisar la literatura sobre desigualdades TSP equivalentes o dominantes antes de plantear cualquier afirmación de novedad.

## 9. Valoración

El resultado es un certificado válido y no trivial para una instancia concreta. La novedad científica no está establecida: cualquier vector de costes auxiliares cuyo mínimo tour sea \(b\) produce una desigualdad válida, y la idea de usar un oráculo de optimización para separar puntos tiene antecedentes generales. El avance aquí es haber encontrado una desigualdad orbit-invariante explícita que separa el segmento persistente y haber certificado su validez exactamente.

No se ha obtenido una implicación para P vs NP. Tampoco hay aún una ventaja comercial demostrada. Una aplicación económica solo tendría sentido si la metodología produjera cortes útiles sistemáticamente y mejorara el rendimiento en instancias reales frente a software de optimización existente.
