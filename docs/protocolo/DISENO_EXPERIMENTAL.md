# Diseño experimental

## Full-discharge endpoint

The treatment matrix and matched comparisons remain applicable. Use the same zero-grain endpoint for all paired runs. Report discharge time from plug removal to the last grain crossing through the opening, when verified, and retain the 2 s right-censored results. The legacy observations that ended with grains above the opening support earlier flow measurements. [Current operating instructions](../../campanas/README.md).

## Preguntas físicas

- **Uniforme.** Medir cómo intensidad y orientación modifican caudal, velocidad, ocupación, estabilidad y movilidad. La hipótesis de trabajo es que la organización inducida depende de la dirección del campo respecto al cuello. Comparar también pausas y recuperaciones en ambas aberturas.
- **Gradiente.** Separar la fuerza vertical prescrita, la interacción dipolar uniforme, su combinación y los efectos de variar el campo en el espacio. Contrastar signos y aperturas. Un cambio del caudal puede proceder tanto de la velocidad de paso como de la organización cerca del cuello.
- **Temporal.** Contrastar caudal medio, fluctuaciones, pausas prolongadas, arrestos operacionales y reanudaciones con excitación periódica. Evaluar si la modulación cambia la descarga incluso a igual Bond medio. Usar la fase registrada y la escala de cada episodio.
- **Problema inverso.** Tras caracterizar las distribuciones por condición, estudiar qué magnitudes del campo se pueden distinguir a partir de observables del flujo. La identificación de frecuencia por espectro del caudal queda como análisis opcional.

## Matriz candidata a 5 µs

Cada condición tiene cinco preparaciones mecánicas, **2026, 2027, 2028, 2029 y 2030**. Todas llevan 1200 granos, 600 magnetizables, la asignación de especies 73026 y asiento sin campo. El factor `f = Nm/N = 0,5` se mantiene fijo. H10 denota campo horizontal con Bond 10. V10 es el campo vertical alineado con la gravedad según la convención del plugin.

| ID | D/d | Intervención | Control principal |
|---|---:|---|---|
| A01 | 6 | Sin campo | — |
| A02 | 6 | Horizontal Bo = 5 | A01 |
| A03 | 6 | Horizontal Bo = 10 | A01 |
| A04 | 6 | Vertical Bo = 10 | A01 |
| A05 | 4,5 | Sin campo | — |
| A06 | 4,5 | Horizontal Bo = 10 | A05 |
| A07 | 4,5 | Vertical Bo = 10 | A05 |
| B01 | 6 | Fuerza descendente, Bo = 0 | A01 |
| B02 | 6 | Fuerza ascendente, Bo = 0 | A01 |
| B03 | 6 | H10 y fuerza descendente | A03 |
| B04 | 6 | H10 y fuerza ascendente | A03 |
| B05 | 6 | Espacial, G = −0,1 T/m | A03 |
| B06 | 6 | Espacial, G = +0,1 T/m | A03 |
| B07 | 4,5 | Espacial, G = −0,1 T/m | A06 |
| B08 | 4,5 | Espacial, G = +0,1 T/m | A06 |
| C01 | 6 | Periódico H, Bo máx. 20, medio 10, νB = 5 Hz | A03 |
| C02 | 6 | Periódico H, Bo máx. 20, medio 10, νB = 10 Hz | A03 |
| C03 | 6 | Periódico H, Bo máx. 20, medio 10, νB = 25 Hz | A03 |
| C04 | 6 | Periódico H, Bo máx. 10, medio 5, νB = 10 Hz | A02 |
| C05 | 4,5 | Periódico H, Bo máx. 20, medio 10, νB = 10 Hz | A06 |

Bloque A **35**, B **40**, C **25**. Total **100** candidatas a 5 µs, de las cuales **16** pertenecen a consolidación. Se agregan 16 a 1 µs y 16 a 0,2 µs, para **132** únicas. El paso de las 84 filas P1 se revisará si 5 µs queda restringido. N4 evalúa la evidencia de N1, N2 y N3 antes de liberar el alcance autorizado. [Matriz y criterios de consolidación](CONSOLIDACION_NUMERICA.md).

## Parámetros magnéticos y contrastes

El eje y apunta hacia arriba. En el plugin uniforme, `θ=0°` orienta hacia −y y `θ=90°` hacia +x. En el espacial, `B(x,y)=(B₀+Gy, Gx, 0)`, con Bo = 10 en el origen. La calibración candidata conserva la convención del kernel, con volumen esférico `V=πd³/6`, polarizabilidad prescrita `α=3V/μ₀` y coeficiente `Cₘ=Bo₀·mgd⁴/2`. Entonces `B₀ = √[Cₘ/(3(μ₀/4π)α²)]` y `F_ext,y(0)=αGB₀`. La fuerza prescrita actúa solo en los granos magnetizables.

| G de calibración | Fuerza prescrita | F_ext,y | b_grad = −F_ext,y/(mg) |
|---:|---|---:|---:|
| −0,1 T/m | Descendente | −3,742 × 10⁻⁷ N | +0,04869 |
| +0,1 T/m | Ascendente | +3,742 × 10⁻⁷ N | −0,04869 |

Para d = 0,575 mm, `α=2,3763672×10⁻⁴ A·m²/T` y `B₀=15,7460 mT`. El valor histórico de módulo `b_grad≈0,0454` y `B₀≈14,6832 mT` corresponde a d = 0,5 mm. La equivalencia se refiere a la fuerza vertical en el origen. El campo espacial modifica ambas componentes de la fuerza y los momentos fuera de ese punto. `Gd/B₀` es el gradiente adimensional local, aquí ±0,003652. Registrar versiones y parámetros efectivos. [Código espacial](../../simulacion/plugins/magnetic_dipole_spatial/pair_magnetic_dipole_spatial.cpp).

El campo periódico se activa al abrir, con fase 0 y dirección horizontal fija. En tiempo medido desde la apertura, `Bo(t)=Bo_max cos²(2πνB t)`. La frecuencia dipolar es `2νB` y su periodo es `1/(2νB)`, 100, 50 o 20 ms. Registrar tanto Hz como `νB·t_g` y el doble para la escala dipolar. Los controles A02, A03 y A06 conservan el Bond medio por ciclo. Comparar también la exposición inicial y la fracción de ciclos observada cuando termina la descarga. [Plugin periódico](../../simulacion/plugins/magnetic_dipole_mix_time/README.md).

- Los contrastes de A02 y A03 con A01 miden intensidad. A04 contra A03 y A07 contra A06 miden orientación a Bo = 10. Los controles por apertura permiten comparar la supresión relativa entre D/d = 6 y 4,5.
- B01−A01 y B02−A01 miden la contribución de fuerza sola. B03−A03 y B04−A03 muestran la fuerza sobre el fondo H10. El contraste `(B03−A03)−(B01−A01)`, y su análogo ascendente, mide interacción entre mecanismos para la magnitud elegida. B05−B03 y B06−B04 miden el residuo espacial con fuerza calibrada en el origen. B07/B08 se comparan con A06 y por signo. Aislar el efecto espacial a D/d = 4,5 requeriría la combinación de fuerza y H10 a esa abertura.
- C01/C02/C03 forman la serie de frecuencia a igual amplitud. C02 y C04 comparten frecuencia y cambian amplitud. Comparar a la vez sus respectivos controles estáticos. C02 y C05 prueban la respuesta periódica según abertura con el control correspondiente. Para caudal, `η_Q=1−Q_tratamiento/Q_control` por preparación válida. Dar diferencias absolutas si el denominador carece de resolución.

## Diseño estadístico y ampliaciones

Abertura, Bo, dirección, G, fuerza, frecuencia, amplitud y fase son variables potenciales. La etapa actual varía solo lo indicado en la matriz. Masa, densidad, d, E, contacto, gravedad, paredes, preparación, apertura y observación se controlan dentro de cada contraste. N, fracción y procedimiento de llenado se fijan, y la altura asentada se mide como resultado de la preparación. La unidad experimental es la preparación por geometría, emparejada con su control a la misma semilla, asignación, paso y protocolo. Al comparar aperturas, la semilla es un bloqueo de diseño con un asiento nuevo para cada tolva. La asignación 73026 condiciona esta etapa. Su variabilidad requiere asignaciones adicionales en el futuro.

Distinguir variación entre preparaciones, entre asignaciones, entre partículas, dentro de la descarga, numérica e instrumental. Reportar valores individuales, medias, medianas, desviaciones estándar, diferencias emparejadas, distribuciones empíricas e intervalos por preparación cuando el tamaño muestral lo permita. En n = 2 o n = 5 mostrar siempre los datos por preparación y los denominadores de cobertura. Unidades dentro de una corrida, ventanas, partículas, ciclos y reintentos aportan observaciones correlacionadas. Para pausas y desenlaces conservar la exposición y la censura. Las corridas que no alcancen 85–30 % contribuyen a los desenlaces y medidas a horizonte común.

Ampliaciones candidatas, fuera de la lista activa:

| Factor | Niveles o criterio |
|---|---|
| D/d | 4, 4,5, 5, 5,5, 6 y 7 |
| Bo | 0, 1, 2,5, 5, 7,5, 10, 15 y 20 |
| Fracción | 0,25, 0,5, 0,75 y 1 |
| Ángulo | 0°, 30°, 45°, 60° y 90° |
| Gradiente y temporal | Elegir magnitudes y signos, o frecuencias y amplitudes, según respuesta y escalas medidas |
| Replicación | 10, 20, 50 o 100 preparaciones en condiciones seleccionadas, incluyendo nuevas asignaciones magnéticas cuando se estime su efecto |

El tamaño de las siguientes campañas se decide por la resolución necesaria para los efectos y por el coste observado. Priorizar contrastes informativos y ampliar selectivamente antes de una campaña de cientos o miles. 
