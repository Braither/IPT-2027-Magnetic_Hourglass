# Protocolo de simulación, medición y almacenamiento

## Active full-discharge rule

Use `h2s_zero_above_v2` for new runs. A run discharges fully once zero grains remain with centers at or above `y = 0`. It can stop with grains already below that plane. If the opening still has grains above it at 2 s, record the count and mark the discharge time as right-censored. The last downward crossing after opening is the measured discharge time when the net crossing count equals the initial population and the event agrees with the terminal zero interval in the population series. Keep the population time bracket and the solver stop time separately. At 10 µs, the recorded final crossing is interpolated from the fine trajectory. Reduced recording rates must be tested for the last-crossing measurement as well as for flow and pauses.

The original protocol text below documents the legacy 20-grain stopping rule and pilot cost estimates. Use the active rule above for new runs. [Current operating instructions](../../campanas/README.md).

## Referencia física

Se usa el input del estudio de optimización y su generador de segmentos GRANSURF. Las tres integraciones conservan la misma física.

| Propiedad | Valor o procedimiento |
|---|---|
| Dimensión y unidades | SI, centros de esferas en XY, `nve/sphere` y `enforce2d` |
| Población y material | 1200 esferas, 600 magnetizables, d = 0,575 mm, ρ = 7870 kg/m³, g = 9,81 m/s² |
| Contacto | Hertz–Mindlin–Tsuji, E efectivo del modelo = 50 MPa, Poisson = 0,3, restitución = 0,5, fricción = 0,5. Paredes GRANSURF con los mismos parámetros |
| Tolva y cuello | Semiángulo = 30°, altura de las paredes = 30 mm desde el orificio en y = 0. Aberturas de 3,450 y 2,5875 mm para D/d = 6 y 4,5 |
| Caja x, y, z | [−41, 41] × [−100, 30] × [−0,5, 0,5] mm. Bordes f f p |
| Llenado y especies | Centros y ∈ [0,575, 29,7125] mm y entre los planos de inserción. Separación mínima 1,02d. Intento principal 2000 y refuerzo 200000 con semilla 812026. Mapa inmutable de semilla 73026 |
| Interacción magnética | Cutoff 7,5d = 4,3125 mm. Los parámetros derivados y los controles de fuerza se especifican en el diseño |
| Masa y momento de inercia | `m=ρπd³/6=7,8338795×10⁻⁷ kg`, `I=(2/5)m(d/2)²=2,5900764×10⁻¹⁴ kg·m²` |
| Escala gravitacional | `t_g=√(d/g)=7,655956 ms` |

La referencia antigua de 0,5 mm tiene `m=5,1509030×10⁻⁷ kg`, `t_g=7,1392 ms`, cutoff 3,75 mm y aberturas de 3,000 y 2,250 mm. En la plantilla anterior la inserción usaba y entre 3 y 29 mm. El cambio de diámetro exige recalcular masa, longitudes y calibración magnética. Algunos pilotos usaron otra rigidez, otros métodos de preparación o finales diferentes. El barrido a D/d = 6 confirmó la región ampliada. Con la región antigua se observaron 1146/1200 granos en una prueba de d = 0,575 mm. Un prechequeo D/d = 4 llenó 1161/1200. Falta comprobar los cinco llenados con D/d = 4,5. Registrar la discrepancia de preparación y revisar el perfil si no se alcanzan N = 1200 y Nm = 600. [Input del estudio](../../simulacion/inputs/campana_mezcla_paso7_3.in), [generador GRANSURF](../../simulacion/scripts/generar_geometria.py).

## Preparación, apertura y final

1. Generar paredes para la apertura física y conservar el archivo geométrico, input y parámetros. Insertar granos con la semilla mecánica y aplicar el mapa de especies por ID. Registrar población, altura inicial y altura asentada. Mantener campo y fuerza externa desactivados durante el asiento y sostener el lecho con el tapón plano y = 0.
2. Asentar en bloques de 36 ms, hasta un máximo de 25, con `K* = (K_trasl + K_rot)/(Nmgd)`. Se exige que el máximo muestreado del bloque sea menor que 10⁻⁴, con serie cada 0,5 ms. Registrar tiempo, condición de convergencia, estados y sus hashes cuando se comparen preparaciones. Ejecutar el asiento a cada paso DEM con la misma regla.
3. Fijar el origen temporal de descarga en el retiro del tapón. Activar el protocolo magnético y la fuerza prescrita, según corresponda, en ese instante. Usar el origen absoluto del motor para el plugin periódico. Registrar excitación cada 0,5 ms y su expresión exacta en metadatos.
4. Observar en bloques de 5 ms hasta **2 s físicos desde apertura** o hasta que queden **menos de 20 granos con y ≥ 0** al cierre de un bloque. Guardar y quitar los granos que llegan al colector y ≤ −40 mm sin renumerar IDs. Registrar retirados, presentes, población sobre el cuello y estados antes de interpretar caudales.
5. Conservar los controles de error. Un aborto por pérdida de partículas, no finitos o falta de asentamiento se clasifica como fallo. Una interrupción externa tiene su estado propio. La ausencia de flujo se observa hasta agotamiento, horizonte o fin técnico para medir reanudaciones. Separar desenlace físico, motivo de terminación, estado técnico y calidad.

## Descarga, cinemática y ventanas

Definir el primer cruce por ID cuando el centro atraviesa y = 0 hacia abajo con x interpolada dentro de la abertura. Conservar cruces ascendentes, descensos posteriores y cruces fuera de la abertura como eventos diferenciados. Derivar la especie del mapa. Registrar separación real entre frames, fallos de detección, criterio de borde y versión del detector. Inspeccionar discrepancias con estados y eliminados antes de interpretar un aparente desbalance.

- **Descarga.** Guardar primeros cruces acumulados, fracción sobre N inicial, población remanente real y tiempo hasta agotamiento o último instante observado. Para una ventana con duración T, `Q_count=k/T`, con k primeros eventos en esa ventana. Calcular por especie con la misma exposición. El caudal global usa la exposición de descarga observada. El caudal por regresión es la pendiente de la serie acumulada en una ventana declarada, con su incertidumbre y método por separado.
- **Ventana colectiva.** Tomar desde el primer descenso de población real sobre el cuello al 85 % de N inicial hasta el primer descenso posterior al 30 %. Registrar los extremos y el criterio de interpolación con la serie de 0,5 ms. Marcar desvíos y repoblaciones. Subventanas **85–75, 75–65, 65–55, 55–45, 45–35 y 35–30 %**. Contar los eventos en intervalos contiguos con una sola convención de borde. El flujo colectivo es una medida distinta del flujo temprano 85–60 % del registro histórico. Una ventana incompleta queda ausente con su motivo y exposición observada.
- **Horizontes comunes.** Guardar fracción descargada, población y conteos a **0,1, 0,2, 0,3, 0,5, 1 y 2 s** cuando estén observados. Después de agotamiento, registrar el desenlace y último conteo. Para tiempos posteriores, distinguir cualquier resumen que utilice ese cierre del dato observado. Conservar censura por fin técnico, final anticipado y horizonte.
- **Cinemática.** En la misma ventana y sobre los primeros cruces válidos, usar la rapidez vertical descendente `uᵢ=−v_y,i`, `v_media=Σuᵢ/k`, `v_eff=k/Σ(1/uᵢ)` y `v_RMS=√(Σuᵢ²/k)`. Guardar distribución y especie. La ocupación lineal efectiva `λ_eff=Σ(1/uᵢ)/T` queda en granos/m, de modo que `Q_count=λ_eff v_eff`. Declarar sensibilidad a velocidades cercanas a cero o inconsistentes y reportar eventos afectados. Si se usa un subconjunto para cinemática, informar también su propio conteo y caudal con la misma exposición.
- **Fluctuaciones.** Conteo en intervalos no superpuestos de **5, 10 y 20 ms**, con anclaje y exclusión de intervalos finales incompletos declarados. Guardar media, varianza muestral, CV = desviación estándar/media y Fano = varianza/media cuando la media sea positiva. Las ventanas pertenecen a una preparación.
- **Estructura.** En las corridas seleccionadas, usar observables de movilidad, contactos geométricos, redes y agregados. Identificar proximidad geométrica y fuerza de contacto como medidas distintas. Los diagnósticos de 0,2 ms cerca del cuello y 10 ms en toda la caja muestrean, con cobertura limitada entre frames.

## Pausas, avalanchas y campo temporal

| Escala | Umbral nominal |
|---:|---:|
| 0,5 t_g | 3,828 ms |
| 1 t_g | 7,656 ms |
| 2 t_g | 15,312 ms |
| 5 t_g | 38,280 ms |
| 10 t_g | 76,560 ms |
| 50 t_g | 382,798 ms |

Usar diferencias entre primeros cruces válidos, más el tiempo hasta el primer cruce y la exposición después del último, con etiquetas de borde. Para cada umbral, tratar la parte sin eventos de los intervalos que lo alcanzan como pausa. Registrar inicio, tiempo de cruce del umbral, fin, duración observada, recorte a la ventana, contacto con su borde, reanudación y seguimiento posterior. Un cruce que cierra una pausa cuenta en la parte activa. Las avalanchas son secuencias de primeros cruces delimitadas por pausas a la escala elegida. Etiquetar segmentos censurados y registrar tamaño y duración.

Para cada escala y ventana, usar la unión disjunta de pausas recortadas `T_pause`, `χ_pause=T_pause/T` y `T_active=T−T_pause`. Entonces `Q_eff=Q_active(1−χ_pause)`, con `Q_active=k/T_active` para los mismos k eventos. Si no hay exposición activa, informar `Q_eff=0` y `Q_active` indefinido. Analizar cada escala por separado. El tiempo observado y los eventos se contabilizan una sola vez.

A los **50 t_g**, etiquetar interrupción prolongada operacional. Distinguir la que reanuda de la que llega al fin observado sin reanudar. Para población ≥20 y una interrupción vigente ≥50 t_g, registrar arresto operacional en curso al cierre, exposición adicional y censura de la reanudación. Una cola más corta al horizonte sigue siendo una observación censurada de ese intervalo. Mantener en columnas distintas agotamiento, llegada a horizonte, fallos y desenlaces de pausa. Una afirmación sobre atasco mecánico requiere evidencia estructural y de movilidad específica.

Para el periódico, registrar fase de B y de `cos²` en inicio, umbral y reanudación, Bond instantáneo y medio durante pausas, y duración en unidades del periodo dipolar. Conservar el posible recorte del episodio. Informar modulaciones y exposiciones completas o parciales. La excitación periódica depende explícitamente del tiempo y el contacto es disipativo. La energía cinética y sus picos son diagnósticos numéricos junto con los balances y el campo.

## Almacenamiento y costes

| Modalidad | Artefactos |
|---|---|
| `compact` | Input, metadatos, logs, asiento y mapa, franja comprimida, eventos, series globales y de campo, retirados y estado final, balances y observables. Sin trayectorias globales. |
| `diagnostic` | Lo anterior más región local y ∈ [−d, 5d] cada 0,2 ms y snapshots globales cada 10 ms para muestrear solapamientos, movilidad y configuraciones. |
| `visual` | Salida diagnóstica con trayectoria global cada 2 ms para OVITO. Conserva preparación y descarga. |

Durante consolidación, conservar la franja ±2d a 10 µs en todas las filas. Las cuatro reutilizadas tienen cobertura fina local y se documenta su menor alcance global. Usar gzip para las trayectorias y preservar los archivos finos después de extraer observables. La cadencia efectiva se registra en TOML, plan y `run.json`. El detector espera el nombre de entrada heredado `franja_10us.dump.gz`.

La producción parte con 1 ms como candidato. Están preseleccionadas diez filas diagnósticas de 2028 (A01, A03, A05, A06, B05, B06, B07, B08, C02, C05) y cuatro visuales de 2030 (A03, A06, B05, C02), con condiciones y criterios fijados antes de observar desenlaces. Una repetición diagnóstica conserva la etiqueta de repetición. Su trayectoria puede variar por binarios, plataforma o preparación.

| Paso | Pared por descarga ordinaria en el piloto | Escenario ordinario (s) | Escenario nominal de 2 s (s) |
|---|---|---:|---:|
| 5 µs | 25,09–29,02 s en control y 39,22–55,50 s en H10 | 25,09–55,50 | 60–145 |
| 1 µs | 80,30–96,95 s en control y 159,15–170,58 s en H10 | 80,30–170,58 | 195–445 |
| 0,2 µs | 373,74 s en control D/d = 6 | 373,74–853 | 960–2200 |

Las mediciones incluyen llenado, asentamiento y descarga, con modalidades de salida y cargas diferentes entre semillas. El extremo alto ordinario de 0,2 µs extrapola cinco veces el tiempo superior observado a 1 µs. Los escenarios de horizonte escalan aproximadamente las descargas de 0,7–0,8 s a 2 s, con redondeo y consideración del asiento fijo. Son presupuestos seriales, sensibles a hardware, campos, tipo de salida y dinámica. Registrar tiempos de pared y de descarga por separado, coste por segundo físico y bytes de cada familia. [Barrido temporal](../../resultados/paso_temporal/comparacion_pasos.csv).

Usar 2–10 MB compact, 45–120 MB diagnostic y 55–150 MB visual para el presupuesto inicial por corrida. La franja a 1 ms del submuestreo histórico comprimió a 0,571–0,642 MB. Existe un ejemplo visual total de aproximadamente 52 MB y 24,12 s a 5 µs, con criterio de agotamiento diferente. Las producciones a 2 s y en otras modalidades pueden superar los tamaños. [Estado generado de costes](../../resultados/README.md).

## Incorporación de resultados

En `analysis/` de cada intento, producir artefactos por corrida compatibles con los seis esquemas auditados. `observables_corridas.csv` conserva desenlace, exposición y métricas. `eventos_cruce.csv` conserva eventos e identificadores. `intervalos_pausas.csv` guarda escala, ventanas, reanudaciones y censuras. `observables_ventanas.csv` distingue ventanas de población y de tiempo. `series_globales.csv` conserva población, energía y campo. `cobertura_experimental.csv` aporta cobertura por condición y preparación. Conservar las columnas históricas para los observables comparables y adjuntar los identificadores de perfil, paso, cadencias, asignación, salida, grupo numérico, protocolo y alcance de aceptación. [Esquemas del análisis auditado](../../campanas/inputs/esquemas/).

El detector existente exporta cruces y metadatos. El ejecutor prepara `analysis/registro_para_incorporar.csv` por intento para que un responsable consolide el lote tras QA y complete los observables. Los otros productos científicos quedan para la etapa de análisis autorizada. Para el seguimiento local se puede generar `analysis/cobertura.json` tras clasificar cada corrida con cuatro booleanos `prolonged_pause`, `resumed`, `right_censored` y `collective_window_complete`. Los resultados por lote se reúnen en `analisis/`. El registro maestro sigue en la auditoría.
