# IPT 2027 · Campaña M.IV

Informe de cierre · 2026-12-11 08:43:50 (Bogotá). Vencimiento original a las 08:49:59.

## Ejecución y control de calidad

De 128 realizaciones, 128 válidas, 0 en cola, 0 activas, 0 interrumpidas, 0 con vencimiento técnico, 0 fallidas y 0 con escape superior. Hay 3 intentos archivados, contados por separado de las realizaciones.

La reanudación conservó las seis salidas válidas y el presupuesto original. Se usa Python 3.12.14 del entorno ipt-mag con NumPy 2.5.3 y SciPy 1.18.1. La caché original y los antecedentes del proyecto respaldan la elección del entorno, aunque los registros M.IV no conservan la ruta exacta del intérprete anterior.

- poly · 24 VALID
- long · 20 VALID
- stat · 60 VALID
- time · 12 VALID
- large · 12 VALID

El ejecutor verifica IDs, tipos, radios, masas, balance y el registro del campo. El posproceso vuelve a contar cruces y verifica el balance, los saltos de frames y la diferencia de Bo. La prueba de dos dipolos polidispersos de Bo 30 reprodujo la fuerza teórica con cierre cero. La comparación con campo registrado y el ensayo de fuerza son comprobaciones complementarias.

Corridas con incidencias en esas verificaciones o avisos de construcción de vecinos · 2.
Polidispersas · máximo muestreado entre partículas 0.762%, contra pared inclinada 0.591%.
Bo 25–30 y periódicas · máximo muestreado entre partículas 0.939%, contra pared inclinada 0.945%.
Se inspeccionan los estados asentado y final, los cuadros globales disponibles y el cuello a 5 ms. Los máximos muestreados dan cotas inferiores de los máximos instantáneos. La convergencia a un paso menor queda pendiente.

## Supervivencia y carga · láminas 04, 05 y 12

Un primer intervalo sin descenso de al menos 50 t_g cuenta como evento, incluida una espera inicial que alcance el umbral. Un intervalo aún abierto se censura a la derecha para el análisis de su duración. El agotamiento compite con la primera pausa. El horizonte con carga restante censura si no hubo pausa. La tabla de curvas incluye Kaplan–Meier neta y la incidencia acumulada con agotamiento competidor. La media restringida de cada condición usa como máximo 1.200 granos y declara su soporte efectivo. La supervivencia de intervalos es descriptiva y los intervalos de una corrida están correlacionados.

| Etapa | N | D/d | Distribución | Campo | Válidas | Vaciados | Primera pausa | Bloqueo al corte |
|---|---:|---:|---|---|---:|---:|---:|---:|
| large | 6000 | 4.5 | mono | C0 | 3 | 2 | 1 | 1 |
| large | 6000 | 6 | mono | C0 | 3 | 3 | 0 | 0 |
| large | 6000 | 6 | mono | H30 | 3 | 1 | 2 | 2 |
| large | 6000 | 6 | mono | V30 | 3 | 2 | 1 | 1 |
| long | 3600 | 4 | mono | C0 | 4 | 0 | 4 | 4 |
| long | 3600 | 4.5 | mono | C0 | 4 | 3 | 1 | 1 |
| long | 3600 | 6 | mono | C0 | 4 | 4 | 0 | 0 |
| long | 3600 | 6 | mono | H30 | 4 | 1 | 3 | 3 |
| long | 3600 | 6 | mono | V30 | 4 | 1 | 3 | 3 |
| poly | 1200 | 4 | mono | C0 | 3 | 1 | 2 | 2 |
| poly | 1200 | 4 | poly | C0 | 3 | 1 | 2 | 2 |
| poly | 1200 | 6 | mono | C0 | 3 | 3 | 0 | 0 |
| poly | 1200 | 6 | mono | H25 | 3 | 2 | 1 | 1 |
| poly | 1200 | 6 | mono | H30 | 3 | 0 | 3 | 3 |
| poly | 1200 | 6 | poly | C0 | 3 | 3 | 0 | 0 |
| poly | 1200 | 6 | poly | H25 | 3 | 3 | 0 | 0 |
| poly | 1200 | 6 | poly | H30 | 3 | 0 | 3 | 3 |
| stat | 1200 | 6 | mono | C0 | 12 | 12 | 0 | 0 |
| stat | 1200 | 6 | mono | H25 | 12 | 8 | 4 | 4 |
| stat | 1200 | 6 | mono | H30 | 12 | 1 | 11 | 11 |
| stat | 1200 | 6 | mono | V25 | 12 | 12 | 0 | 0 |
| stat | 1200 | 6 | mono | V30 | 12 | 9 | 3 | 3 |
| time | 3600 | 6 | mono | H15 | 3 | 3 | 0 | 0 |
| time | 3600 | 6 | mono | P30f1 | 3 | 3 | 0 | 0 |
| time | 3600 | 6 | mono | P30f25 | 3 | 3 | 0 | 0 |
| time | 3600 | 6 | mono | P30f5 | 3 | 3 | 0 | 0 |

H30, D/d=6, N=1200 · 14/15 alcanzaron una primera pausa de 50 t_g. Mediana de granos observados antes de la pausa o el corte 1096. Con soporte común de 1200 granos, la incidencia acumulada fue 93.3% y la media neta restringida 935 granos.

H30, D/d=6, N=3600 · 3/4 alcanzaron una primera pausa de 50 t_g. Mediana de granos observados antes de la pausa o el corte 3465. Con soporte común de 1200 granos, la incidencia acumulada fue 0.0% y la media neta restringida 1200 granos.

H30, D/d=6, N=6000 · 2/3 alcanzaron una primera pausa de 50 t_g. Mediana de granos observados antes de la pausa o el corte 5829. Con soporte común de 1200 granos, la incidencia acumulada fue 0.0% y la media neta restringida 1200 granos.

La altura de llenado cambia con N. La comparación a población relativa común y el contraste entre 1.200 y N granos ayudan a evaluar la saturación de la lámina 12. Un horizonte, una abertura o un agotamiento distintos limitan el contraste directo de proporciones.

## Distribución, transición y orientación · láminas 05 y 07

- large, D/d=6, mono H30 frente a mono V30 · 3 pares, 2 frente a 1 primeras pausas y cambio mediano de caudal activo 15.1 granos/s. Diferencia mediana de población restante 0 granos.
- long, D/d=6, mono H30 frente a mono V30 · 4 pares, 3 frente a 3 primeras pausas y cambio mediano de caudal activo 55.7 granos/s. Diferencia mediana de población restante 500 granos.
- poly, D/d=4, mono C0 frente a poly C0 · 3 pares, 2 frente a 2 primeras pausas y cambio mediano de caudal activo 26.9 granos/s. Diferencia mediana de población restante 82 granos.
- poly, D/d=6, mono C0 frente a poly C0 · 3 pares, 0 frente a 0 primeras pausas y cambio mediano de caudal activo 33.6 granos/s. Diferencia mediana de población restante 0 granos.
- poly, D/d=6, mono H25 frente a poly H25 · 3 pares, 1 frente a 0 primeras pausas y cambio mediano de caudal activo -5.3 granos/s. Diferencia mediana de población restante 0 granos.
- poly, D/d=6, mono H30 frente a poly H30 · 3 pares, 3 frente a 3 primeras pausas y cambio mediano de caudal activo -13.4 granos/s. Diferencia mediana de población restante -68 granos.
- stat, D/d=6, mono H25 frente a mono H30 · 12 pares, 4 frente a 11 primeras pausas y cambio mediano de caudal activo -127.3 granos/s. Diferencia mediana de población restante 75 granos.
- stat, D/d=6, mono H25 frente a mono V25 · 12 pares, 4 frente a 0 primeras pausas y cambio mediano de caudal activo 100.4 granos/s. Diferencia mediana de población restante 0 granos.
- stat, D/d=6, mono H30 frente a mono V30 · 12 pares, 11 frente a 3 primeras pausas y cambio mediano de caudal activo 144.8 granos/s. Diferencia mediana de población restante -74 granos.
- stat, D/d=6, mono V25 frente a mono V30 · 12 pares, 0 frente a 3 primeras pausas y cambio mediano de caudal activo -83.0 granos/s. Diferencia mediana de población restante 0 granos.
- Referencia histórica H20 · 0/20 bloqueos al corte.
- Referencia histórica V20 · 1/20 bloqueos al corte.
- Referencia histórica H30 · 14/20 bloqueos al corte.
- Referencia histórica V30 · 9/20 bloqueos al corte.

La referencia de Bo=20 proviene de la campaña anterior. La inferencia acerca de la transición depende de las réplicas de Bo=25 y Bo=30 por orientación y de la comparabilidad entre protocolos.

## Frecuencia y fase · lámina 11

H15 estático · 0/3 falsos positivos elegibles.
- 1 Hz · 3 series, 3 elegibles, 3 aciertos, 4.7 ciclos de Bo medianos observados.
- 5 Hz · 3 series, 3 elegibles, 3 aciertos, 23.1 ciclos de Bo medianos observados.
- 25 Hz · 3 series, 3 elegibles, 3 aciertos, 116.5 ciclos de Bo medianos observados.

Se aplica el detector ciego archivado en M.III, con bins de 1 ms y evaluación en 2f. Se informa la exposición observada, sin completar el horizonte con ceros tras el vaciado. La fase media de cruces es descriptiva.

## Energía y población · lámina 12

Las tablas por corrida usan muestras activas antes de la primera pausa de 50 t_g y omiten esperas de 10 t_g o más. Se estratifica por cuartos de población relativa. El riesgo se resume como primeras pausas y primeros descensos expuestos por estrato, con las corridas como unidades experimentales. La energía del cuello se expresa en unidades de mgd. Las energías globales de traslación y rotación se informan por partícula presente. Estas asociaciones son descriptivas, con posible confusión por campo, geometría y altura.

- H30, N=1200, carga 0%–25% · 9 primeras pausas, 2241 primeros descensos expuestos, K del cuello mediana 0.710 mgd (10 corridas).
- H30, N=1200, carga 25%–50% · 3 primeras pausas, 3448 primeros descensos expuestos, K del cuello mediana 0.945 mgd (13 corridas).
- H30, N=1200, carga 50%–75% · 1 primeras pausas, 4117 primeros descensos expuestos, K del cuello mediana 1.055 mgd (14 corridas).
- H30, N=1200, carga 75%–100% · 1 primeras pausas, 4215 primeros descensos expuestos, K del cuello mediana 1.228 mgd (15 corridas).
- H30, N=3600, carga 0%–25% · 3 primeras pausas, 2469 primeros descensos expuestos, K del cuello mediana 0.904 mgd (4 corridas).
- H30, N=3600, carga 25%–50% · 0 primeras pausas, 3601 primeros descensos expuestos, K del cuello mediana 1.263 mgd (4 corridas).
- H30, N=3600, carga 50%–75% · 0 primeras pausas, 3600 primeros descensos expuestos, K del cuello mediana 1.259 mgd (4 corridas).
- H30, N=3600, carga 75%–100% · 0 primeras pausas, 3602 primeros descensos expuestos, K del cuello mediana 1.469 mgd (4 corridas).
- H30, N=6000, carga 0%–25% · 1 primeras pausas, 2828 primeros descensos expuestos, K del cuello mediana 1.026 mgd (2 corridas).
- H30, N=6000, carga 25%–50% · 1 primeras pausas, 4427 primeros descensos expuestos, K del cuello mediana 1.336 mgd (3 corridas).
- H30, N=6000, carga 50%–75% · 0 primeras pausas, 4497 primeros descensos expuestos, K del cuello mediana 1.473 mgd (3 corridas).
- H30, N=6000, carga 75%–100% · 0 primeras pausas, 4504 primeros descensos expuestos, K del cuello mediana 1.558 mgd (3 corridas).

## Archivos

- Inventario y archivos de intentos en `resultados_miv/`.
- Curvas de supervivencia, incidencia, contrastes emparejados y validación numérica en la misma carpeta.
- El protocolo y las ideas del modelo de trampas se conservan en `PLAN.md`.
