# Consolidación numérica e instrumental

## Full-discharge comparison

N1 now uses the zero-grain stopping rule. Its 12 matched rows require observations through full discharge or the 2 s cap. The four prior references and the legacy attempts remain useful for local flow and timing benchmarks over their observed window. They are auxiliary evidence for this protocol. Add final grain count, the final-crossing timestamp, its population bracket, and right-censoring to the comparison of the three DEM steps. Compare discharge durations only for complete, compatible observations and report censored outcomes separately.

The reuse counts in the original plan below apply to the legacy cutoff. [Current plan](../../campanas/plan_simulaciones.csv) · [Current status](../../resultados/README.md).

## Matriz y secuencia

Se comparan los perfiles `production_fast_v1` (5 µs), `production_precision_v1` (1 µs) y `reference_fine_v1` (0,2 µs). Este último es la referencia candidata dentro del modelo DEM. Se conserva el mismo diámetro de 0,575 mm, cutoff, método de preparación, horizonte nominal, excitación, instrumentación y definiciones de medición.

| Etapa | Condiciones | Preparaciones | Filas en los tres pasos | Reutilizables | Nuevas |
|---|---|---|---:|---:|---:|
| N1 | A01 control y A03 H10, ambas D/d = 6 | 2026 y 2027 | 12 | 4 | 8 |
| N2 | B05 espacial G = −0,1 y B06 espacial G = +0,1 T/m, ambas D/d = 6 | 2026 y 2027 | 12 | 0 | 12 |
| N3 | C02 periódico D/d = 6, A05 control, A06 H10 y C05 periódico D/d = 4,5 | 2026 y 2027 | 24 | 0 | 24 |
| N4 | Evaluación integral, incluyendo submuestreo y costes | Las mismas | 48 revisadas | — | — |
| **Total** | **8 condiciones** | **2 por condición** | **48** | **4** | **44** |

Las 16 filas de 5 µs pertenecen también a producción. Cada paso asienta por separado, con el campo apagado y el mismo método, asignación y semilla. Se comparan sensibilidades tanto del asentamiento como de la descarga. El estado asentado puede cambiar con el paso. Una coincidencia de coordenadas en un dump o restart no acredita equivalencia de los historiales de contacto. El perfil especifica un proceso MPI y un hilo OpenMP. Registrar cualquier cambio de versión, plataforma o binario.

## Evidencia existente

| Evidencia | Alcance |
|---|---|
| A01 y A03, semilla 2027, a 1 y 5 µs | Cuatro referencias de la misma geometría y composición. El hash del mapa y los parámetros coinciden. Tienen franja de ±2d a 10 µs, eventos, estados inicial y final, series globales, IDs del colector y cierre por agotamiento con balance exacto (~0,70–0,79 s). El horizonte antiguo de 3 s y la parada por pausa no intervinieron en su terminación. Admiten diagnóstico local y siguen pendientes de QA. |
| Otras corridas del estudio de paso, incluida la referencia de 0,2 µs en control | Evidencia auxiliar de estabilidad, flujo y costes. El registro compacto a 1 ms limita la validación instrumental fina en las corridas correspondientes. |
| Pilotos espaciales, de fuerza prescrita y periódicos | Evidencia auxiliar para signos, órdenes de magnitud y elección de controles. El diámetro de 0,5 mm, la calibración o la amplitud de la modulación varían entre pilotos. |
| Vaciado visual total a 5 µs | Coste y visualización auxiliares. El criterio de agotamiento es distinto al protocolo de campaña. |

Los cuatro directorios reutilizados siguen en su ubicación original. Su alias `OPT_…` y ruta figuran por fila en el plan. Carecen de una trayectoria global para medir máximos de solapamiento en todo el interior y de un registro separado del campo. Los inputs, estados guardados, región fina y series permiten comprobar el alcance común. Una restricción global que requiera datos ausentes se declara pendiente y, si resulta indispensable, se propone una reproducción con nuevo ID antes de aprobar ese alcance.

En el estudio a 5 µs frente a 1 µs el tiempo de pared bajó por un factor de **3,07–4,06** en las dos preparaciones D/d = 6. La máxima discrepancia de caudal fue **1,83 %**, mientras la supresión magnética se desplazó **1,66–2,65 puntos porcentuales**. Las dos diferencias justifican evaluar directamente el contraste físico. En los casos ensayados a 10 µs hubo una desviación de caudal de hasta aproximadamente 4,5 % y el ensayo de colisión estimó restitución ~0,54. A 12,5 µs falló el criterio de asentamiento. A partir de 16,67 µs hubo pérdida de granos en los casos probados. [Informe de optimización](../../resultados/paso_temporal/informe.md), [comparación de pasos](../../resultados/paso_temporal/comparacion_pasos.csv).

## Comparaciones DEM

Por preparación y condición, registrar los valores de los tres perfiles y la diferencia con 0,2 µs. Para magnitudes positivas con denominador bien resuelto usar `ε_X = (X_dt − X_0.2)/X_0.2`. Para denominadores próximos a cero, medidas con signo, retardos y censura, usar diferencias absolutas con sus unidades.

- **Calidad numérica.** Cierre y balance total y por especie, conteos del colector y pérdidas inesperadas. Seguir sobreposición positiva `δij/d = max(0, 1 − rij/d)` con percentil 95, máximo, región y cadencia. Para paredes, medir penetración respecto a la geometría si se guardó posición suficiente, distinguiendo pared, borde y tapón. Comparar energías traslacional y rotacional, percentiles de velocidad y picos persistentes. Verificar magnitud, dirección, signo, activación, fase y continuidad temporal del campo. El contacto disipativo, el colector y la modulación introducen intercambio de energía. Usar la energía para diagnosticar estabilidad y atribuir transitorios.
- **Flujo.** Caudales por conteo, global y colectivo 85–30 %, conteo por especie, fracción descargada, series de población, velocidades media, armónica y RMS, ocupación efectiva y contraste magnético por preparación. Mostrar las subventanas colectivas y los horizontes comunes.
- **Intermitencia.** Comparar distribuciones de intervalos entre primeros cruces, duración y fracción en pausa, avalanchas, pausas prolongadas, reanudaciones y censura. Usar las seis escalas del protocolo y conservar desenlaces con ventana colectiva incompleta.
- **Recursos.** Registrar segundos de pared y físicos, asentamiento y descarga, segundos de pared por segundo físico, bytes por grupo de archivos y tiempos de análisis si se midieron por separado. Comparar costes de I/O separadamente del paso cuando cambien los archivos.

Para el flujo uniforme, calcular `η_Q(dt) = 1 − Q_m(dt)/Q_control(dt)` por preparación. Examinar también B05 frente a A03, B06 frente a A03, C02 frente a A03 y C05 frente a A06. La respuesta de H10 a la apertura se mide por `η_Q(A06/A05) − η_Q(A03/A01)`. Comparar las tres resoluciones para cada contraste, conservando controles y exposición equivalentes. Presentar el signo, la magnitud y la diferencia con la referencia en puntos porcentuales.

## Criterios candidatos para fijar antes de N1

Los siguientes límites son propuestas previas. Su objetivo es detectar discrepancias grandes en N1–N3 y reservar mayor precisión para efectos del orden de **3 %**, como los espaciales históricos. La revisión N4 aplicará los límites fijados antes de conocer los nuevos resultados.

| Observable o requisito | Criterio por preparación y condición |
|---|---|
| Integración, balances y excitación | Sin abortos, pérdida imprevista, no finitos ni errores de balance total o por especie. Protocolo, activación y fase verificados. Investigar picos localizados y exigir evidencia instrumental suficiente para cada conclusión. |
| Solapamientos | Referencia inicial del piloto en orden de milésimas de d en percentil 95. Como límites de revisión, proponer p95 ≤ 0,5 % de d y máximo ≤ 2 % de d con diagnóstico y cadencia comparables. Revisar contacto con pared/borde por separado. Documentar máximos omitidos entre muestras. |
| Caudal y cinemática | Para exploración, diferencias ≤ 2 % en caudal por conteo, caudal 85–30 %, velocidad armónica y ocupación, con ventana válida. Para análisis de efectos alrededor de 3 %, proponer ≤ 1 % en los caudales emparejados y en cinemática cuando fundamente el efecto. Reportar media, RMS y distribuciones. |
| Conteos y población | Balance exacto. Para corridas comparables, diferencias de primeros cruces y población por especie en horizontes comunes de hasta 0,5 % de su población inicial o 3 granos, el mayor valor. Informar por separado cambios de desenlace. |
| Pausas | En el submuestreo, conservar el desenlace operacional, reanudaciones y censura. Proponer hasta 2 puntos porcentuales de diferencia en fracción de tiempo en pausa, con intervalos que cruzan un umbral identificados. Entre integraciones, desacuerdo de desenlace o de pausas prolongadas restringe conclusiones con ese perfil. |
| Contrastes | Para un efecto de ~3 %, proponer que la diferencia absoluta de η_Q frente a 0,2 µs sea ≤ 1 punto porcentual y que el signo coincida cuando el efecto de referencia supere ese margen. Reportar el contraste con sus pares individuales y disponer comparaciones adicionales si el margen impide resolverlo. |

Usar los estados `PENDING`, `ACCEPTED_EXPLORATORY`, `ACCEPTED_FOR_OBSERVABLES`, `RESTRICTED` y `REJECTED`. Aceptación por observable, condición e instrumento. Dos preparaciones permiten detectar discrepancias, con potencia insuficiente para demostrar equivalencia, igualdad en las distribuciones de pausas o ausencia de sesgo. Reservar replicación adicional para tasas de arresto u observables sensibles. Un resultado robusto en caudal mantiene abiertas las pruebas de intermitencia. Las partículas, ventanas y periodos son mediciones dentro de una preparación.

## Ensayo de submuestreo

1. Conservar la trayectoria de ±2d a 10 µs por corrida de consolidación. Cada frame representa 2, 10 o 50 pasos a 5, 1 o 0,2 µs, respectivamente. Obtener 100 µs y 1 ms por factores 10 y 100 sobre los mismos frames, alineados al origen de apertura. Registrar salto de frames, exposición y fase de decimación. Evaluar fases adicionales cuando un resultado dependa de la alineación.
2. Mantener fijos el ancho físico y el detector. Vincular primeros cruces por ID y retornos por ID, dirección y orden observado. Calcular IDs perdidos/adicionales y cambios de orden. Sobre eventos emparejados, registrar diferencias de tiempo, x y velocidad vertical, mediana, p95 y máximo absolutos, y error relativo cuando el denominador lo permita.
3. Comparar caudal total y por especie, velocidades, ocupación, intervalos, pausas, fracción en pausa, retornos y reanudaciones con idéntica exposición. Proponer que los primeros IDs coincidan para aceptar conteo en la trayectoria examinada. Aplicar los márgenes de observable de la tabla. Etiquetar intervalos a distancia ≤ 0,25 del umbral más corto (~0,957 ms) de cualquiera de los seis cortes. Informar reclasificaciones aun si el error medio es pequeño.
4. Evaluar la sensibilidad de procesamiento por separado con el mismo registro, por ejemplo interpolación, criterio de borde y reglas de deduplicación. Versionar el detector y las reglas. Una franja a 10 µs es referencia instrumental con resolución finita.
5. Aplicar la resolución más económica que conserve los observables y las condiciones aceptadas. Usar 100 µs o 10 µs en las condiciones que necesiten mayor detalle. El submuestreo de las 48 solo se hará después de autorizar las corridas y el análisis de sus resultados.

En las cuatro referencias a 10 µs, el submuestreo a 1 ms recuperó el mismo conjunto de primeros IDs y el mismo caudal de la métrica histórica. El error medio absoluto de tiempo varió entre **7,18 y 8,91 µs**, con máximo observado de **149,46 µs**. La franja comprimida en C0/H10 a 5 µs pasó de aproximadamente **42,63/54,19 MB a 0,571/0,642 MB**. Quedan por medir 100 µs, el orden, la cinemática, los retornos y la clasificación de pausas en el protocolo nuevo, así como la respuesta a geometría estrecha y campos variables. [Submuestreo del piloto](../../resultados/paso_temporal/submuestreo_1ms.csv).
