# Validación del experimento

## Carrera A=(0,0), B=(4,3) m

| Pista | T (s) | L (m) | v final (m/s) |
|---|---:|---:|---:|
| Recta | 1.303436478 | 5.00000000 | 7.67202711 |
| Parábola | 1.171361323 | 5.19856889 | 7.67202711 |
| Descenso pronunciado | 1.161676470 | 5.71926163 | 7.67202711 |

La recta difiere de la predicción cinemática en 0.00e+00 s.
La integración de la aceleración tangencial en el descenso quíntico da 1.1616760938 s y difiere en 3.76e-07 s.
Se resuelve dx/dt=v/√(1+y′²), dv/dt=g y′/√(1+y′²) desde reposo y se detecta el evento x=X.

| Pista | Cambio de T al refinar (s) | Cambio máximo de posición (m) | Cambio máximo de rapidez (m/s) | Error de interpolación temporal en puntos medios (m) | Residuo energético (J) |
|---|---:|---:|---:|---:|---:|
| Recta | 0.00e+00 | 0.00e+00 | 0.00e+00 | 1.39e-07 | 1.07e-14 |
| Parábola | 2.83e-07 | 2.17e-06 | 2.71e-06 | 5.57e-07 | 1.07e-14 |
| Descenso pronunciado | 3.29e-07 | 2.52e-06 | 3.71e-06 | 8.50e-07 | 1.07e-14 |

La comparación usa 4096 frente a 16384 tramos. El residuo energético es un chequeo de consistencia del modelo que impone conservación.

## Comparación posterior con la cicloide

| X/Y | Tramos | Mejor T (s) | T analítico (s) | Error (%) | RMSE en profundidad (m) | Iteraciones totales | Evaluaciones totales | Éxitos / intentos |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.333 | 12 | 1.136580549 | 1.135856564 | 0.063739 | 4.694e-03 | 97 | 117 | 3 / 3 |
| 1.333 | 32 | 1.135958186 | 1.135856564 | 0.008947 | 6.796e-04 | 282 | 340 | 3 / 3 |
| 1.333 | 80 | 1.135872816 | 1.135856564 | 0.001431 | 1.098e-04 | 1005 | 1345 | 3 / 3 |
| 0.5 | 12 | 0.850043139 | 0.849921556 | 0.014305 | 2.776e-03 | 89 | 115 | 3 / 3 |
| 0.5 | 32 | 0.849938603 | 0.849921556 | 0.002006 | 4.038e-04 | 282 | 354 | 3 / 3 |
| 0.5 | 80 | 0.849924282 | 0.849921556 | 0.000321 | 6.603e-05 | 930 | 1363 | 3 / 3 |
| 3 | 12 | 1.766570906 | 1.763769759 | 0.158816 | 1.141e-02 | 85 | 105 | 3 / 3 |
| 3 | 32 | 1.764166237 | 1.763769759 | 0.022479 | 1.626e-03 | 290 | 357 | 3 / 3 |
| 3 | 80 | 1.763833256 | 1.763769759 | 0.003600 | 2.621e-04 | 904 | 1143 | 3 / 3 |

En X/Y=3 la polilínea de 80 tramos alcanza 3.7181 m de profundidad para una meta a 3 m.
L-BFGS-B emplea derivadas analíticas, tres inicializaciones deterministas por malla y profundidades interiores entre 10⁻¹⁰Y y 4(X+Y).
La menor profundidad interior relativa al extremo, entre los mejores estados de las 27 corridas, es 2.046e-04 de Y. El límite inferior queda inactivo en esos resultados.
La razón de agrupación x/X=u³ refina el arranque. Los tiempos de cada iteración aceptada y los mejores candidatos están en el NPZ. Las evaluaciones de búsqueda de línea se cuentan en el JSON.
El RMSE compara en los nodos con la profundidad de una cicloide tabulada en 2049 muestras y evaluada por interpolación lineal.
El éxito del optimizador y la concordancia con la cicloide son evidencia numérica para estas mallas y geometrías.

[Derivación de la braquistócrona, notas de cálculo de variaciones de UCL](https://www.homepages.ucl.ac.uk/~ucahmto/latex_html/chapter2_latex2html/node7.html)
