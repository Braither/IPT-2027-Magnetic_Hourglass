# C0.1 · Caracterización estadística del flujo granular sin campo

Se analizaron **50 realizaciones**, cinco por abertura. **32** vaciaron el recipiente, **18** alcanzaron el horizonte de 2 s y **0** finalizaron por escape superior. Las 49 simulaciones nuevas sumaron **39.1 min** de cálculo y **1.29 GB** de archivos fuente.

Se conservaron **42,574 intervalos internos entre descensos**. Con el umbral de 50 escalas gravitacionales hubo **0** recuperaciones internas observadas y **18** pausas terminales censuradas en el conjunto posterior al primer descenso. **0** recuperaciones cumplieron además el criterio de diez cruces adicionales en los siguientes 100 ms.

| D/d | Descargas completas | Arrestos operativos | Pausas internas o terminales | Caudal medio (granos/s) |
|---:|---:|---:|---:|---:|
| 3.5 | 0/5 | 5/5 | 5 | 27.7 |
| 3.75 | 0/5 | 5/5 | 5 | 88.4 |
| 4 | 2/5 | 3/5 | 3 | 434.2 |
| 4.125 | 3/5 | 2/5 | 2 | 504.8 |
| 4.25 | 4/5 | 1/5 | 1 | 771.0 |
| 4.375 | 4/5 | 1/5 | 1 | 726.3 |
| 4.5 | 4/5 | 1/5 | 1 | 778.7 |
| 4.75 | 5/5 | 0/5 | 0 | 1028.8 |
| 5 | 5/5 | 0/5 | 0 | 1157.8 |
| 6 | 5/5 | 0/5 | 0 | 1630.8 |

Los extremos observados de la matriz pasan de arresto en las cinco preparaciones a vaciado en las cinco. Los desenlaces mixtos entre D/d = 4 y 4,5 delimitan la zona de interés para estudiar la transición. Los intervalos binomiales de G10 expresan la incertidumbre con cinco preparaciones por abertura.

Con el umbral más corto de 10 escalas gravitacionales, la corrida C008_D4p75_seed2054_dt5us_try01 registró una pausa interna de 89.7 ms y 106 descensos adicionales en los siguientes 100 ms.

## Interpretación y alcance

El bloqueo operativo se define como un intervalo terminal sin descensos de al menos 50 escalas gravitacionales. La categoría depende del umbral y de la duración observada. La censura se mantiene explícita en el análisis de pausas y avalanchas. El efecto del vaciado es terminar la exposición al siguiente bloqueo. Los descensos de una misma realización están correlacionados y los intervalos binomiales usan el número de preparaciones.

El análisis del caudal usa ventanas de 5 a 200 ms. La ventana rectangular se corrige por la exposición en los bordes. La gaussiana usa desviación estándar igual a la mitad de la ventana nominal y se renormaliza sobre el intervalo observado. Los estimadores de variación y autocorrelación distinguen el tramo colectivo interior del curso completo de descarga.

La energía de fluctuaciones usa la media instantánea de velocidad ponderada por masa en celdas de 3d ancladas en el orificio. Para eventos se conservó la cadencia nativa de cada trayectoria. La energía elástica reconstruida cubre la contribución normal de Hertz entre granos. Las reacciones de pared y la historia tangencial requieren medición directa. Se mantienen los límites numéricos de N4 para el paso de 5 µs.

Las gráficas de supervivencia comparan peso por evento y por realización. Se exportan curvas de riesgo por umbral, conteos resueltos y censurados, y medias restringidas de tamaño de avalancha a 200 granos cuando se observa soporte. Las cotas muestrales corresponden al mismo límite. La relación con la escala mgd es descriptiva. La dependencia con la gravedad y la energía de barrera de Nicolas, Garcimartín y Zuriguel quedan para un contraste independiente.

[Figuras vectoriales](REPORT.pdf) · [Distribución por corrida](derived/run_level_distribution.csv) · [Contrastes pareados](derived/paired_bootstrap.csv) · Propuesta C0.2 (archivo local, `PROPOSAL_C02.md`) · Base consolidada (archivo local, `derived/observables.sqlite`)
