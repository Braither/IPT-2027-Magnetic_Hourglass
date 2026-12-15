# Del campo magnético al bloqueo

En dos ensayos con los mismos granos, ¿por qué se vacía la tolva con el campo vertical y quedan 328 granos con el horizontal? Seguiremos la misma preparación desde el código hasta la gráfica para distinguir lo que observamos de lo que suponemos.

## Guion para discutir

**IPT 2027 · Simulación del reloj de arena magnético.** Propongo siete láminas y 12 minutos de exposición. Llevaría un PDF, un video MP4 de 10 a 15 segundos con dos descargas sincronizadas y una imagen de ambas al corte por si falla la reproducción. En pantalla bastan dos fragmentos de código. El equipo puede consultar el resto en esta guía.

| Tiempo | Pregunta que responde la lámina | Qué mostrar y qué explicar |
|---|---|---|
| 0:00–1:00 | 1. ¿Qué cambia al girar el campo? | Dos vistas sincronizadas de B01. Con campo vertical la tolva se vacía. Con el horizontal quedan 328 granos a los 2 s. Preguntar qué tendríamos que mantener igual para comparar. |
| 1:00–2:30 | 2. ¿Cómo nace una corrida? | Seguir una fila del manifiesto. Python genera la geometría, las posiciones y las especies, prepara la entrada, llama al motor y registra parámetros y resultados. |
| 2:30–4:30 | 3. ¿Qué calcula LAMMPS? | Un grano, un vecino y una pared. Explicar peso, contacto, fricción, giro y avance temporal. Mostrar el tapón durante el asentamiento y fijar el cero del reloj al retirarlo. |
| 4:30–6:00 | 4. ¿Cómo añadimos magnetismo? | Mostrar tres líneas de la entrada y dos del código C++. Explicar qué pares sienten la fuerza dipolar y por qué la dirección relativa importa. |
| 6:00–8:00 | 5. ¿Qué distingue a los campos? | Comparar campo uniforme, fuerza externa, campo espacial y modulación temporal. Mostrar B01 antes y después de cambiar el campo a los 2 s. |
| 8:00–10:00 | 6. ¿Cómo se mide la descarga? | Seguir el grano 1151 en tres cruces. Calcular el saldo de B01, comprobar la población restante y distinguir una pausa del bloqueo al corte. |
| 10:00–12:00 | 7. ¿Qué podemos afirmar? | Recuperar la gráfica de la lámina 04 de avances. Contrastar caudal activo y bloqueo en 20 preparaciones. Cerrar con la prueba de sensibilidad al paso y los límites de la extrapolación experimental. |

**Versión de 10 minutos.** Usar 0:30, 1:00, 1:30, 1:30, 1:30, 2:00 y 2:00. Abrir con dos fotogramas, resumir la preparación en una fila y mencionar la polidispersidad solo al hablar de los límites.

**Versión de 15 minutos.** Usar 1:00, 2:00, 2:30, 2:00, 2:30, 2:30 y 2:30. Añadir cómo se comprueban las semillas, el paso temporal, la fuerza entre dos granos, el control con fuerza externa, la censura y el alcance de las pruebas numéricas.

**Reservar para preguntas.** Compilación, rutas de bibliotecas, deducción completa del dipolo, Kaplan–Meier, ajuste de Beverloo y modelo de trampas. El objetivo de esta reunión es que el equipo sepa localizar una decisión física y seguir su efecto hasta el dato.

## El caso que conecta toda la charla

**B01 identifica la preparación. H30 y V30 son dos condiciones con el mismo número de Bond, Bo = 30.** Los 1.200 granos tienen diámetro de 0,575 mm y densidad de 7.870 kg/m³. Hay 600 magnetizables. La abertura mide D = 3,45 mm, es decir, D/d = 6. La semilla mecánica es 2026 y la de especies es 73026. El control C0, H30 y V30 comparten la misma huella digital del archivo de granos asentados. Todos los tiempos de cruce se miden desde que se retira el tapón.

| Condición de B01 | Último descenso | Granos arriba | Desenlace |
|---|---:|---:|---|
| C0, sin campo | 0,730 s | 0 | Vaciado. |
| V30, vertical | 1,004 s | 0 | Vaciado. |
| H30, horizontal | 0,789 s | 328 | La espera seguía abierta a los 2 s. |

En H30, el motor retira el tapón en el paso 43.200, tras 0,216 s de asentamiento. Ahí empieza el reloj de descarga. Al corte han pasado 1,211 s desde el último descenso. **El último descenso de H30 ocurrió antes que el de V30 porque el flujo se detuvo con carga.** Solo tiene sentido llamar a ese instante tiempo de vaciado cuando la tolva realmente se vacía.

### El grano 1151 cruza tres veces

| Tiempo | Sentido | Aporte al saldo | ¿Primera bajada? |
|---:|---|---:|---|
| 4,877 ms | Baja | +1 | Sí |
| 7,022 ms | Sube | −1 | No |
| 7,271 ms | Baja | +1 | No |

**Pregunta para el equipo.** ¿Descargamos dos granos? El detector registró dos descensos, un ascenso y un solo grano distinto. En toda la corrida hubo 874 descensos y 2 ascensos. El saldo es 872, y 1.200 − 872 = 328. El balance concuerda con el registro de población.

**Dos caudales para la misma corrida.** El caudal medio de B01 con H30 fue 872/2 = **436 granos/s**. La única pausa de al menos 10 t_g (76,6 ms) fue la espera final de 1,211 s. Al descontarla quedan 0,789 s activos y el mismo saldo. El caudal activo fue de **1.105 granos/s**. Aquí t_g = √(d/g) es el tiempo gravitacional, d el diámetro nominal y g la aceleración de la gravedad. El caudal medio mide el rendimiento durante la observación completa. El activo describe el ritmo mientras fluye.

El cruce se identifica cuando el centro atraviesa el plano y = 0 y la posición horizontal interpolada cumple |x| ≤ D/2. Un nuevo descenso del mismo ID cuenta para el flujo y cierra una espera. Solo su primer descenso suma a la meta de granos distintos.

**Tres relojes.** En B01 H30 la integración avanza cada 5 µs, la franja de cruces se guarda cada 100 µs y la trayectoria completa cada 10 ms. Los tres pasos del grano 1151 caben entre dos imágenes del video. Para medir se usa la franja fina. Aunque la franja se llame `franja_10us.dump.gz`, en esta corrida `detector.json` registra 0,0001 s entre muestras. Los tiempos de cruce se interpolan. Mostrar tres decimales en milisegundos permite reconocer el registro y no garantiza precisión de un microsegundo.

## El código que vale la pena explicar

### De una fila del manifiesto a una figura

1. **Elegir la comparación.** En `manifest.csv`, la fila `B01_H30` fija condición y semillas. `launch.py` comprueba que el estado asentado coincide con el del control.
2. **Preparar la entrada.** `parametrizar.py` adapta la plantilla. Se leen juntos `input.in` y los parámetros efectivos de `run.json`, porque los valores de la llamada pueden sustituir los predeterminados.
3. **Simular y observar.** LAMMPS aplica gravedad, contactos y fuerzas magnéticas. Guarda el campo en `campo.dat`, la población en `descarga.dat` y las trayectorias cerca de la abertura en `franja_10us.dump.gz`.
4. **Medir y comprobar.** `detectar_cruces.py` convierte las trayectorias en `eventos_cruce.csv`. Se compara el saldo con la población que sigue arriba y se revisa el balance de granos presentes y recogidos.
5. **Comparar preparaciones.** `analyze.py` produce una fila por corrida en `realizations.csv`. `consolidar.py` reúne las campañas en `comparacion_campos.csv`. El denominador para estimar el bloqueo es el número de preparaciones, aquí 20 por condición.

### Qué hace cada parte del programa

**Python organiza los ensayos.** El manifiesto identifica cada preparación y condición. El programa combina la plantilla de LAMMPS con los parámetros, genera el archivo de entrada y registra la llamada al motor. El archivo de geometría física es `tolva.line`. La malla `tolva.obj` sirve para visualizar.

**LAMMPS calcula el movimiento.** El método de elementos discretos (DEM) lleva la posición, velocidad y rotación de cada grano. En un paso de Verlet, el motor actualiza parcialmente las velocidades y avanza las posiciones, revisa si hace falta reconstruir la lista de vecinos, calcula fuerzas y torques, completa la actualización y escribe las salidas que corresponden. Cada paso representa 5 µs de tiempo físico en este caso. Dos segundos simulados requieren 400.000 pasos después de abrir.

**Los contactos disipan energía.** Hertz determina la respuesta normal al solapamiento, Mindlin modela el contacto tangencial con historia y Tsuji aporta amortiguamiento. Se incluye fricción y se modelan las paredes con segmentos GRANSURF. La orden `nve/sphere` integra traslación y rotación. Con fricción y amortiguamiento la energía mecánica puede disminuir.

**El inicio del experimento.** Un tapón retiene el material mientras el campo permanece apagado. En B01, la energía cinética de traslación y giro, dividida por N₀mgd, debe mantenerse por debajo de 10⁻⁴ en las muestras de una ventana de 36 ms. Tras el asentamiento, se retira el tapón y se activa el campo de la condición.

### Los dos fragmentos para proyectar

**1. LAMMPS combina contacto y magnetismo.** En la entrada efectiva de H30, las líneas 44 a 46 mantienen el contacto granular entre todos los pares y asignan factores magnéticos 1 y 0 a las dos especies.

```
pair_style hybrid/overlay granular magnetic/dipole/mix ${Bo_m} ${theta_rad} ${r_cut} ${d} ${m} ${grav}
pair_coeff * * granular ${gran}
pair_coeff * * magnetic/dipole/mix 1.0 0.0
```

**2. El complemento de C++ selecciona los pares.** En el método `compute()`, las líneas 131 y 132 multiplican los factores de las dos especies. Si uno vale cero se omite el cálculo dipolar de ese par. El contacto granular sigue activo.

```cpp
const double factor = type_factor_[type[i]] * type_factor_[type[j]] * special;
if (factor == 0.0) continue;  // Skip nonmagnetic pairs before distance/kernel work.
```

El archivo `plugin.cpp` registra el nombre de la interacción en LAMMPS. El complemento recibe Bo y la orientación, recorre la lista de vecinos y añade las fuerzas calculadas a cada grano.

En el modelo uniforme, dos granos magnéticos alineados con el campo se atraen. Si la línea entre sus centros es perpendicular al campo, se repelen. La fuerza varía como 1/r⁴ a orientación fija y se corta a 7,5 diámetros. El número de Bond es la razón Bo = |F axial a distancia d|/(mg). En H30, dos granos magnetizables alineados a un diámetro de centro a centro se atraen con una fuerza equivalente a 30 veces el peso de uno. El ángulo se mide desde la vertical hacia abajo. V30 usa 0° y H30 usa 90°. 

### Cómo se conectan las campañas

| Ensayo | Qué modifica el código | Qué permite preguntar |
|---|---|---|
| C0.1, sin campo | Mantiene el contacto y la gravedad con la interacción magnética desactivada. Varía D/d. | ¿Cuánto cambia la descarga por geometría? |
| M.I, uniforme | El complemento `mix` asigna factores por especie y una dirección común. El anterior `fixed` es el antecedente para dipolos paralelos. | A igual Bo, ¿qué cambia al girar el campo? |
| M.II, fuerza F y HF | `fix addforce` actúa sobre los magnetizables. F aplica solo esa fuerza adicional. HF la combina con el campo uniforme horizontal H20. | ¿Cuánto explica una fuerza vertical prescrita? |
| M.II, espacial S | `spatial` usa B(x,y) = (B₀ + Gy, Gx), momentos locales y fuerzas debidas al gradiente. Incluye la dependencia de los momentos con la posición. | ¿Qué cambia al variar el campo en el espacio? La equivalencia de fuerza con HF se fija en el origen. |
| M.III, temporal | `mix/time` conserva la dirección e introduce Bo(t) = Bo máximo × cos²(2π f_B (t − t₀) + fase). En esta ley la interacción oscila a 2 f_B. | ¿Se reanuda el flujo al mantener, reducir, apagar o modular el mismo campo? |
| M.IV, ampliación | Reutiliza los complementos. Varía población, orientación, intensidad, frecuencia o tamaño según la serie. En la mezcla de tamaños, masa y momento inducido de los magnetizables escalan con el cubo del diámetro. | ¿Qué conclusiones se mantienen al cambiar el sistema? Los ensayos polidispersos son pilotos. |

**Intervención de B01.** En M.III se reproduce el bloqueo bajo H30 y se cambia el protocolo a los 2 s con los contactos en memoria. Mantener H30 dejó la espera abierta durante los 5 s de seguimiento. En la otra rama, el mismo campo horizontal pasó de constante a periódico de 1 Hz, sin añadir un segundo campo. El primer descenso llegó 133 ms después del cambio y hubo otros 120 en los 100 ms siguientes. Las dos ramas comparten el estado previo. Estas cifras describen un caso de los 14 estados bloqueados emparejados. Para exigir recuperación sostenida pedimos otros 10 descensos o vaciado en 100 ms. Formar un bloqueo geométrico sin campo y aplicar después la modulación es un ensayo pendiente.

## Qué muestran los resultados y dónde parar

| Condición | Mediana del caudal activo relativo a C0 | Con bloqueo a los 2 s |
|---|---:|---:|
| H30 | 0,610 | 14/20 |
| V30 | 0,674 | 9/20 |
| Campo espacial, Bo central = 20 y G = +0,30 T/m | 0,614 | 7/20 |

**Conclusión para decir en voz alta.** «H30 y el campo espacial dieron casi el mismo ritmo de descarga durante el flujo. A los dos segundos, en H30 seguían bloqueadas 14 preparaciones y en el campo espacial, 7. Por eso medimos por separado cuánto fluye, cuándo se detiene y cuánto tarda en volver a fluir».

En cada preparación se divide el caudal activo con campo por el del control y luego se toma la mediana de esas 20 razones. H30 y V30 aíslan el cambio de orientación. H30 y el campo espacial ilustran que el caudal activo por sí solo no determina la frecuencia observada de bloqueo. Esta última comparación cambia también la configuración del campo. Los recuentos describen la muestra y no establecen por sí solos un mecanismo causal.

### Cuatro definiciones para las preguntas

- **Caudal medio.** Saldo de cruces dividido por el tiempo observado desde la apertura hasta el vaciado o el corte.
- **Caudal activo de M.I y M.II.** Se descuenta todo el intervalo sin descensos si alcanza 10 tiempos gravitacionales (76,6 ms). Se divide el saldo de cruces fuera del interior de esas pausas por el tiempo activo, conservando los extremos. El control C0.1b de la lámina 01 utiliza el saldo completo.
- **Bloqueo al corte.** A los 2 s quedan granos y se acumulan al menos 50 tiempos gravitacionales (383 ms) sin descensos. La duración final de la espera está censurada. Una descarga incompleta todavía puede tener flujo.
- **Primera pausa.** Jₙ es la probabilidad de que una espera alcance 50 t_g antes de que bajen n granos distintos, aunque el flujo se recupere después. Si al corte no se observó la pausa ni se alcanzó la meta, la observación está censurada. Los umbrales son convenciones del análisis. En B01, t_g = √(d/g) ≈ 7,66 ms.

### Límites que sí deben oírse en la charla

1. **Geometría y material.** Los centros se mueven en XY, pero conservamos masa e inercia de esferas 3D. En el caso base, las especies tienen igual diámetro y densidad. Un 50 % de partículas magnetizables por número no reproduce automáticamente una mezcla real de arena y hierro al 50 % en masa.
2. **Magnetismo idealizado.** Los momentos siguen el campo prescrito. Se omiten magnetización mutua, histéresis, saturación y torque magnético mecánico. Un grupo de granos próximos no demuestra que un arco soporte carga.
3. **Resolución y estadística.** En la prueba N4, 5 µs y 0,2 µs coincidieron en el desenlace de 16/16 comparaciones, pero solo en 7 de las 15 comparaciones con caudal de referencia suficiente el caudal medio quedó dentro del 2 %. La prueba cubrió ocho condiciones y dos semillas. Falta repetir la convergencia en Bo altos y en polidispersidad. Una corrida ilustra el mecanismo de conteo y las preparaciones independientes sustentan las proporciones.

Una simulación interrumpida o con fallo numérico queda fuera del conteo de bloqueos físicos. El vaciado exige que no queden centros en o por encima del plano de la abertura.

**Para el respaldo técnico.** Revisamos identidad y tipo, radio y masa, balance entre partículas presentes y recogidas, saltos de registro, solapamientos muestreados y campo programado frente al registrado. En dos V30 de 3.600 granos hubo cruces fuera de la abertura. Al incluirlos como prueba de sensibilidad no cambiaron el saldo, la primera pausa ni el bloqueo al corte. La coincidencia del campo registrado se complementa con pruebas de fuerza entre partículas.

## Dónde revisar cada decisión

Las rutas son relativas a la copia de trabajo. **DEM** corresponde a `lammps/reloj/2d/` dentro del repositorio. **Campañas** corresponde a `DEM/resultados/campana_estadistica_01/`. **Estudio** corresponde a la carpeta de trabajo `2027 Problema IPT 1/`, externa al repositorio. Los números de línea se refieren a los archivos locales revisados el 14 de diciembre de 2026.

### 01. Preparación y comparación

Se puede reconstruir la lógica del diseño empezando por el manifiesto. Para conocer los valores efectivos de B01 hay que mirar el registro de la corrida.

- Campañas · `uniform_constant_overnight/manifest.csv`. Una fila por preparación y condición. Las filas B01 enlazan el control reutilizado y las ramas magnéticas.
- Campañas · `control_estadistico_C01/run_c01.py`. placement() y species(), líneas 49–80. Posiciones y especies tienen semillas separadas.
- DEM · `scripts/generar_geometria.py`. main(), líneas 17–27. Construye los segmentos de las paredes y distingue el archivo visual.
- Campañas · `uniform_constant_overnight/launch.py`. prepare(), render() y run_case(), líneas 108–226. Generación, ejecución, verificación de estado y detector.
- Campañas · `uniform_constant_overnight/runs/B01_H30_try01/run.json`. Valores físicos, cadencias, línea de ejecución, tiempos y balance observados.

launch.py (líneas 203 a 206)

```python
digest = campaign.digest(folder/"estados/asentado.dump")
row["settled_sha256"] = digest
assert not expected or digest == expected, "Settled state does not match the preparation control"
assert int(present)+int(removed)==1200 and 0<=int(above)<=int(present)
```

### 02. El archivo que realmente lee LAMMPS

La plantilla cambia según la condición. En una auditoría se lee la entrada generada junto con las variables que Python pasó al ejecutable.

- DEM · `inputs/campana_mezcla_paso7_3.in`. Plantilla común, anterior a las adaptaciones de las campañas estadísticas.
- Campañas · `inputs/parametrizar.py`. render_input(), líneas 10–86. Elige el estilo de par, ajusta el corte de vaciado y configura los registros.
- Campañas · `uniform_constant_overnight/runs/B01_H30_try01/input.in`. Líneas 43–63 para las interacciones, 86–107 para el asentamiento y la apertura, 112–148 para las mediciones y el colector.
- Campañas · `uniform_constant_overnight/runs/B01_H30_try01/logs/lammps.log`. Buscar FIELD_ACTIVATED, PRIMARY_CUTOFF y FIN_DESCARGA para contrastar la entrada con la ejecución.

input.in (líneas 58 a 63)

```
fix paredes grains surface/global input mol tolva model 1 1 granular ${gran} model 2 1 granular ${gran} neighbor nsq
fix gravedad grains gravity ${grav} vector 0 -1 0
fix integracion grains nve/sphere
fix plano grains enforce2d
fix tapon grains wall/gran granular ${gran} yplane 0.0 NULL
timestep ${dt}
```

input.in (líneas 102 a 107)

```
variable t0 equal ${now}
variable opening_step equal $(step)
variable elapsed equal time-v_t0
unfix tapon
pair_coeff * * magnetic/dipole/mix activate
print "FIELD_ACTIVATED step=$(step) time=$(time) Bo_m=${Bo_m} theta_deg=${theta_deg}"
```

### 03. El motor y el complemento uniforme

En la charla basta explicar el bucle de integración. Para revisar su implementación se puede seguir la llamada a compute() desde el motor hasta el par magnético.

- Repositorio · `herramientas/lammps_30Sep2026_source/src/verlet.cpp`. Verlet::run(), líneas 229–356. Secuencia de un paso de tiempo.
- Repositorio · `herramientas/lammps_30Sep2026_source/src/fix_nve_sphere.cpp`. initial_integrate() y final_integrate(), líneas 98 y 276. Velocidades, posiciones y rotación.
- DEM · `plugins/magnetic_dipole_fixed/pair_magnetic_dipole_fixed.cpp`. Estilo original de dipolos paralelos, compute() en la línea 106.
- DEM · `plugins/magnetic_dipole_mix/plugin.cpp`. Registro del estilo magnetic/dipole/mix, líneas 7–20.
- DEM · `plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp`. settings() fija escala y orientación, coeff() define los tipos, compute() acumula las fuerzas.
- DEM · `plugins/magnetic_dipole_mix/test_mixture_pairs.in`. Prueba con pares pequeños para separar contacto y magnetismo.

pair_magnetic_dipole_mix.cpp (líneas 50 a 52)

```cpp
cm_ = 0.5 * bo_ * mass_ * gravity_ * std::pow(diameter_, 4);
bx_ = std::sin(theta_);
by_ = -std::cos(theta_);
```

pair_magnetic_dipole_mix.cpp (líneas 140 a 150)

```cpp
const double invr = 1.0 / std::sqrt(rsq);
const double q = bx_*dx + by_*dy;
const double a = 1.0 - 5.0*q*q/rsq;
const double scale = factor * cm_ * invr*invr*invr*invr*invr;
const double fx = scale * (a*dx + 2.0*q*bx_);
const double fy = scale * (a*dy + 2.0*q*by_);
const double fz = scale * a*dz;
f[i][0] += fx; f[i][1] += fy; f[i][2] += fz;
if (newton_pair || j < nlocal) {
  f[j][0] -= fx; f[j][1] -= fy; f[j][2] -= fz;
}
```

### 04. Gradiente e intervención temporal

El gradiente espacial actúa sobre cada grano y modifica la interacción de los pares. El caso periódico actualiza la intensidad usando el tiempo físico del motor.

- Campañas · `gradient_mii/run_mii.py`. setup() organiza los controles y tratamientos F, HF y S.
- Campañas · `inputs/parametrizar.py`. Líneas 73–79. Fuerza externa adicional solo para magnetizables en F y HF.
- DEM · `plugins/magnetic_dipole_spatial/pair_magnetic_dipole_spatial.cpp`. Líneas 133–155 para la fuerza externa y 156–198 para pares y dependencia espacial.
- DEM · `plugins/magnetic_dipole_mix_time/pair_magnetic_dipole_mix_time.cpp`. Líneas 128–134. El cuadrado de la onda multiplica la amplitud dipolar.
- Campañas · `temporal_miii/run_miii.py`. render(), líneas 99–135. Cambia la condición en la misma trayectoria tras verificar el bloqueo.
- Campañas · `temporal_miii/analyze_miii.py`. intervention(), líneas 53–86. Primer descenso, seguimiento y recuperación sostenida.
- Campañas · `temporal_miii/report/intervenciones.csv`. B01_keep y B01_P1. Comparar prestate_sha256, first_recovery_s y first_censored.

pair_magnetic_dipole_spatial.cpp (líneas 137 a 140)

```cpp
const double bx = b0_ + g*x[i][1];
const double by = g*x[i][0];
f[i][0] += a*alpha_*g*by;
f[i][1] += a*alpha_*g*bx;
```

pair_magnetic_dipole_mix_time.cpp (líneas 132 a 134)

```cpp
const double physical_time = update->atime + (update->ntimestep - update->atimestep) * update->dt;
const double wave = periodic_ ? std::cos(2.0 * std::acos(-1.0) * frequency_ * (physical_time - time_origin_) + phase_) : 1.0;
const double cm_now = cm_ * wave * wave;
```

### 05. Cruces, balance y figuras

Para rehacer el ejemplo sin ejecutar el motor, filtrar el CSV de cruces por particle_id = 1151 y ordenar por time_s. Al contar toda la corrida, conservar solo los cruces dentro de la abertura.

- DEM · `scripts/detectar_cruces.py`. detect(), líneas 47–88. Interpola el cruce, comprueba el ancho y conserva el primer descenso por ID.
- Campañas · `uniform_constant_overnight/runs/B01_H30_try01/datos/eventos_cruce.csv`. Tiempo, identificación, sentido, primer cruce y pertenencia a la abertura.
- Campañas · `uniform_constant_overnight/runs/B01_H30_try01/datos/detector.json`. Resumen de eventos, imágenes perdidas y cadencia de muestreo.
- DEM · `scripts/instrumentation/data.py`. final_balance(), desde la línea 184. Balance de presentes y recogidos.
- Campañas · `uniform_constant_overnight/analyze.py`. summarize(), líneas 23–126. Umbrales, tiempo activo, censura y primera pausa.
- Campañas · `uniform_constant_overnight/report/realizations.csv`. Filas B01_C0, B01_H30 y B01_V30.
- Campañas · `gradient_mii/report/realizaciones.csv`. Controles y gradientes por preparación.
- Estudio · `analisis_20261210_final/consolidar.py`. Líneas 308–328. Razones emparejadas y recuentos de bloqueo.
- Estudio · `analisis_20261210_final/comparacion_campos.csv`. Tabla que respalda los tres contrastes del cierre.

detectar_cruces.py (líneas 66 a 78)

```python
y0, y1 = before[1], values[1]
if y0 > 0 and y1 <= 0:
    direction = 'descendente'
elif y0 <= 0 and y1 > 0:
    direction = 'ascendente'
else:
    continue
alpha = y0 / (y0-y1)
crossing = before + alpha*(values-before)
events.append({'time_s': (previous_step+alpha*(step-previous_step))*DT-t0,
               'particle_id': ident, 'direction': direction,
               'x_cross_m': float(crossing[0]), 'vx_m_s': float(crossing[2]),
               'vy_m_s': float(crossing[3]), 'in_opening': bool(abs(crossing[0]) <= OPENING/2)})
```

detectar_cruces.py (líneas 80 a 87)

```python
events.sort(key=lambda e: (e['time_s'], e['particle_id'], e['direction']))
seen = set()
for number, e in enumerate(events, 1):
    first = e['direction'] == 'descendente' and e['in_opening'] and e['particle_id'] not in seen
    if first:
        seen.add(e['particle_id'])
    e['event_id'] = number
    e['first_crossing'] = first
```

### 06. Sensibilidad numérica y M.IV

Comprobar que una corrida terminó correctamente es una pregunta distinta de comprobar la precisión de cada observable.

- Campañas · `analisis/N4/REPORT.md`. Comparaciones de paso de integración y de frecuencia de muestreo.
- Estudio · `refuerzo_MIV_20261211/run_miv.py`. plan(), prepare() y run_case(). Las líneas 96–125 asignan tamaños, masas y factores magnéticos.
- Estudio · `refuerzo_MIV_20261211/analizar_miv.py`. overlaps(), physical_metrics() y survival() comprueban la geometría y separan eventos, censura y agotamiento.
- Estudio · `refuerzo_MIV_20261211/INFORME_MIV.md`. 128 realizaciones válidas de 128. Convergencia adicional pendiente en condiciones exigentes.
- Estudio · `output/pdf/Auditoria_cruces_V30.csv`. Sensibilidad a los cruces exteriores en las dos corridas V30 de 3.600 granos.

### 07. Recursos para la futura presentación

Reservar el video para ilustrar el flujo. Para los instantes exactos conviene usar el registro de cruces. Las trayectorias y los PDF están en el archivo de trabajo y no se incluyen en este plan.

- Campañas · `uniform_constant_overnight/runs/B01_H30_try01/dumps/granos.dump.gz`. H30. Alinear la apertura con el origen de la descarga.
- Campañas · `uniform_constant_overnight/runs/B01_V30_try01/dumps/granos.dump.gz`. V30. Usar la misma escala, encuadre y velocidad que en H30.
- Campañas · `temporal_miii/runs/B01_P1_try01/dumps/granos.dump.gz`. Rama de 1 Hz. Marcar la intervención a los 2 s de descarga.
- Estudio · `output/pdf/Avances_IPT2027_flujo_bloqueo_y_trampas.pdf`. Reutilizar la lámina 04 y guardar A1–A3 para preguntas.
- Estudio · `output/pdf/Guia_IPT2027_mediciones_y_preguntas.pdf`. Consultar cómo se calcula cada magnitud y qué se puede comparar con el experimento.

### Acceso y material de consulta

**Formato para el equipo.** Dejar juntos el PDF de la futura charla, el MP4 y la guía HTML. El equipo podrá leer esta última sin instalar LAMMPS ni acceder al repositorio. Para mantenerla al día, conservar también la versión en Markdown. Al compartir una revisión conviene identificar la fecha del análisis y la versión del código.

La copia local de `origin/main` revisada en `9ff80678` contiene las fuentes de los complementos fijo, de mezcla y espacial. La plantilla y el detector locales tienen diferencias con esa referencia. La campaña estadística y el complemento temporal no aparecen en ese árbol. M.IV está en la carpeta externa. Esta guía incluye extractos de lectura y datos seleccionados para consultar sin conexión. Reproducir las corridas requiere además los archivos locales, el motor y los complementos compatibles.

**Documentación técnica de LAMMPS.** [Ciclo de integración](https://docs.lammps.org/Developer_flow.html), [integración de esferas](https://docs.lammps.org/fix_nve_sphere.html), [contacto granular](https://docs.lammps.org/pair_granular.html) y [suma de interacciones](https://docs.lammps.org/pair_hybrid.html). El registro de B01 identifica LAMMPS del 30 de septiembre de 2026, actualización 1. El manual en línea puede corresponder a otra versión.
