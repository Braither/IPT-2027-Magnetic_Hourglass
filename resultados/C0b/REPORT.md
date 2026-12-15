# C0.1b · Dinámica activa, avalanchas y pausa recuperada

Postprocesamiento de las 50 realizaciones archivadas de C0.1. Cinco preparaciones emparejadas por abertura. La base C0.1 se abrió en solo lectura.

## 1. ¿Describe Beverloo el flujo activo?

| Medida | Corridas | C | k | RMS (granos/s) | RMS relativo |
|---|---:|---:|---:|---:|---:|
| total | 42 | 1.8652 | 2.295 | 216.5 | 149.03% |
| active | 42 | 1.1380 | 1.075 | 29.8 | 3.60% |
| Q_count | 33 | 1.3442 | 1.374 | 40.3 | 3.99% |
| active_segment_rate | 42 | 1.1380 | 1.075 | 29.8 | 3.60% |

Ajuste directo de referencia con 100 descensos, rango completo y umbral 50 t_g. La tabla muestra un ajuste empírico condicional al soporte de cruces. La linealización minimiza una pérdida diferente. Los residuos, el umbral, el rango de aberturas y la exclusión de una semilla orientan la validez. La ventana colectiva excluye las realizaciones que quedan fuera de 85–30%.

## 2–3. ¿Cuándo dominan las interrupciones y cuánto explican?

| D/d | Caudal total medio | Caudal activo medio | Fracción activa media | Covarianza (granos/s) |
|---:|---:|---:|---:|---:|
| 3.5 | 27.7 | 463.7 | 0.050 | 4.55 |
| 3.75 | 88.4 | 597.8 | 0.136 | 7.37 |
| 4 | 434.2 | 741.0 | 0.592 | -4.70 |
| 4.125 | 504.8 | 817.9 | 0.641 | -19.20 |
| 4.25 | 771.0 | 836.1 | 0.923 | -0.44 |
| 4.375 | 726.3 | 804.3 | 0.801 | 82.17 |
| 4.5 | 778.7 | 941.2 | 0.826 | 1.60 |
| 4.75 | 1028.8 | 1028.8 | 1.000 | 0.00 |
| 5 | 1157.8 | 1157.8 | 1.000 | 0.00 |
| 6 | 1630.8 | 1630.8 | 1.000 | 0.00 |

Las 2.100 combinaciones cierran la identidad donde existe exposición activa. El mayor residuo absoluto es 2.27e-13 granos/s. Con pausa completa de 50 t_g, la fracción activa cae a 5.0% y 13.6% en D/d = 3,5 y 3,75. La covarianza importa proporcionalmente más allí, donde unas pocas descargas con distinta duración activa dominan el promedio.

## 4–5. Escala temporal y colas

Para intervalos activos con umbral 50 t_g, la mediana KS entre aberturas pasa de 0.154 en Δt/t_g a 0.043 al normalizar por la media de cada corrida. La referencia entre semillas de la misma abertura para esa normalización es 0.033. Esto respalda una semejanza descriptiva para el grueso de los intervalos en el conjunto con soporte. La media, la mediana y el producto con caudal se comparan por tramo en B05–B09. El soporte de los cuantiles 99 y 99,9 se controla por corrida. Las pausas más largas y las colas terminales se presentan por separado.

## 6–7. Avalanchas y riesgo por grano

En D/d = 4 y 50 t_g, los tamaños archivados son 306, 363, 784, 1.200 y 1.200 granos. Las medias restringidas son 200 y 770,6 a los dos límites pedidos. Los vaciados contribuyen como censuras a 1.200. B10 compara con un riesgo geométrico constante y B13 muestra los tamaños en riesgo. Cinco realizaciones y pocos eventos dejan amplio margen para dependencia con el tamaño, la población o la energía. Cero interrupciones se representa con una cota del modelo de Bernoulli, aplicable solo bajo su hipótesis de ensayos independientes.

## 8–9. Censura, saturación y energía

El límite de 200 granos satura en 6/10 aberturas y fuerza ln(media) = 5,298 en esos puntos. Las cotas de muestra y el soporte de Kaplan–Meier se muestran a cada límite. Las relaciones con E/(mgd) se separan por región, energía y condición activa. D/d modifica al mismo tiempo la geometría y la energía. El análisis es descriptivo y la energía de barrera requiere una estimación independiente.

## 10. Pausa recuperada

Inicio 0.56095010 s, fin 0.65068191 s, población inicial 574. Se verificaron 106 descensos posteriores en 100 ms. La descarga fue 1.23703 s, o 1.14730 s al descontar la pausa, frente a 1.15034 s en promedio de los otros cuatro casos.
En la banda de población 514–634, el caso recuperado dio 990 granos/s fuera de la pausa frente al rango 946–1160 granos/s. La red local cruza las dos paredes en 88/90 cuadros durante la pausa. Los contactos son candidatos de solapamiento. El recorte de cuello a 1 ms conserva posiciones, IDs, velocidades y rotación; las fuerzas netas en snapshots globales no identifican las fuerzas por enlace.

## 11–12. Observables para magnetismo y siguiente diseño

El caudal activo a población comparable y la fracción de tiempo detenido permiten detectar efectos magnéticos distintos. Los complementan el riesgo por grano con exposición, la tasa de recuperación con censura y las energías regionales antes de detenerse. La propuesta C0.2 escalonada concentra nuevas semillas alrededor de la transición y conserva una prueba de recuperación a D/d = 4,75.

## Registro de figuras

- **B01 · Caudal total y activo**. Puntos pequeños por preparación. Cruces netos con umbral de 50 t_g. Las cruces en el primer panel marcan la media activa.
- **B02 · Tiempo activo y arresto operativo**. Cinco preparaciones por abertura. La fracción detenida incorpora las pausas terminales en su exposición observada.
- **B03 · Linealización de Beverloo**. Exposición mínima de 100 descensos. Los parámetros y las pruebas por exclusión de semilla se guardan en la tabla de ajustes.
- **B04 · Ajuste directo y residuos**. La forma de los residuos y su escala se comparan junto con la sensibilidad a la exposición.
- **B05 · Supervivencia de intervalos interiores**. Peso igual por realización con intervalos disponibles. Las colas censuradas se guardan aparte.
- **B06 · Intervalos normalizados por la media**. Comparación de intervalos completos, activos y de la ventana colectiva. El promedio puede depender de una cola extrema.
- **B07 · Normalización por mediana y caudal activo**. Los intervalos se escalan por su mediana o mediante el producto del caudal activo y su duración.
- **B08 · Distancias entre distribuciones**. Las distancias son descriptivas y los pares de realizaciones comparten muestras.
- **B09 · Cuantiles por abertura**. Se requieren cinco intervalos esperados por encima del cuantil para mostrar un valor por preparación.
- **B10 · Supervivencia y exposición de avalanchas**. Marcas verticales para censura. La referencia geométrica punteada usa el riesgo por grano de cada grupo.
- **B11 · Sensibilidad de la media restringida**. Las bandas muestran cotas de censura en la muestra para cada límite.
- **B12 · Riesgo por grano**. Las barras binomiales describen un modelo de ensayos independientes. Los triángulos marcan límites derivados para cero eventos.
- **B13 · Riesgo discreto a lo largo de la avalancha**. Tamaño discreto y soporte. Con cinco preparaciones, un solo evento puede dominar un punto.
- **B14 · Tamaño y energía activa**. Puntos claros para límites menores. Cruces: límite saturado. Cuadrados: menos de 200 descensos expuestos.
- **B15 · Riesgo y energía activa**. Puntos claros para límites menores. Cruces: límite saturado. Cuadrados: menos de 200 descensos expuestos.
- **B16 · Energía en torno al inicio**. La tabla de alineación conserva cada instante nativo y el número de realizaciones y eventos por bin.
- **B17 · Energía en torno a la recuperación**. La tabla de alineación conserva cada instante nativo y el número de realizaciones y eventos por bin.
- **B18 · Pausa de 89,7 ms y controles de población**. Las otras cuatro preparaciones se alinean en la población más próxima a 574 granos.
- **B19 · Secuencia de posiciones archivadas**. Los enlaces se infieren por solapamiento geométrico y la red está limitada a la región local guardada.
- **B20 · Sensibilidad de las conclusiones**. Incluye el reloj de pausas, el tamaño de celda, la covarianza y la exposición usada para ajustar Beverloo.
