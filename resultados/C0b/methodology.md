# Métodos y auditoría C0.1b

La fuente es la base SQLite consolidada C0.1, abierta en solo lectura. Los eventos provienen de M1 y de la campaña original. Para el cuello se usan las posiciones, velocidades y rotación del dump local. Las métricas energéticas y de contacto reutilizan las definiciones de M2–M3, el archivo pasivo y la cuadrícula instantánea de 3d. N4 detectó sensibilidad al paso y a la adquisición. El 7,54% es una diferencia máxima observada en una comparación de caudal colectivo, con alcance dependiente de la configuración.

## Exposición, caudal y agregación

La exposición termina en el vaciado validado o en el fin registrado. El criterio de pausa se aplica a intervalos de primeros descensos o de descensos brutos. El reloj del balance neto usa los descensos brutos como referencia. Una pausa completa elimina el intervalo abierto entre sus extremos del tiempo activo. En la alternativa de exceso, solo se elimina la parte posterior al umbral. La demora de apertura y el tramo terminal forman parte de la exposición si superan el umbral. Un cruce en un extremo sigue en el numerador. Los ascensos conservan signo negativo. El estimador de cierre divide el mismo recuento por tiempo observado y por tiempo activo. El estimador por ubicación temporal usa solo cruces fuera del interior de pausas y deja explícito el saldo de cruces dentro de pausas. La variante de segmentos activos exige 100 ms por tramo continuo.

La transformación de Beverloo usa Y = (Q t_g)^(2/3) y estima C = a^(3/2) y k = −b/a. El ajuste directo opera en unidades de caudal. La selección por 30, 100 o 200 cruces afecta únicamente los ajustes. Se registran exclusiones, rango de aperturas, error RMS, RMS relativo y bloque de semilla. Los intervalos de remuestreo usan conjuntos emparejados de semillas en la especificación de rango completo y 100 cruces. Los tres relojes de cruce permanecen separados en la descomposición. El ajuste principal usa caudal neto y el indicador colectivo disponible es el detector original de primeros descensos en población 85–30%.

## Supervivencia y riesgo

Se guardan intervalos interiores, iniciales y terminales en sus grupos de exposición. Las curvas de intervalos interiores comparan escala gravitacional, media, mediana y producto por caudal activo. KS y Wasserstein se informan como distancias descriptivas por pares de preparaciones. Los cuantiles extremos requieren cinco valores esperados por encima del cuantil en una trayectoria. El tamaño de avalancha se mide por descensos brutos o primeros descensos, con una categoría para la primera avalancha. Las cotas empíricas a L usan min(tamaño, L) como mínimo para un dato censurado y L como máximo. Kaplan–Meier discreto usa la suma de la supervivencia antes de L y requiere soporte en ese horizonte o supervivencia que ya llegó a cero. Un vaciado censura el siguiente bloqueo potencial.

El riesgo por descarga usa interrupciones observadas divididas por descensos expuestos, incluidos los que preceden un desenlace censurado. El riesgo discreto usa eventos sobre el número en riesgo a cada tamaño. La referencia geométrica usa P(S>n) = (1−p)^n para una variable que cuenta el ensayo terminal. Los límites binomiales por grano son condicionales a la hipótesis de ensayos independientes. La probabilidad operativa por corrida usa cinco preparaciones como denominador.

## Energía, tiempos y estructuras

La comparación de energías usa el punto guardado más próximo a cada tic de 10 ms y conserva los tiempos reales en las series. La energía de fluctuaciones se vuelve a calcular a 2d y 3d en el subconjunto archivado. Las curvas alineadas usan ventanas relativas al inicio y a la recuperación, con soporte limitado por la exposición real. La comparación de caudal usa ventanas centradas de 10 ms sobre la serie acumulada archivada a 1 ms. La energía regional usa su cadencia nativa y la energía del motor conserva la serie global. Las medianas de eventos se calculan sobre bins de 10 ms y se acompañan de los números de eventos y preparaciones. Los controles activos se eligen dentro de la misma corrida, lejos de pausas y con diferencia de hasta 60 granos restantes. Los enlaces del cuello se infieren con radios y posiciones a 1 ms. Una cadena que cruza ambas paredes en la región guardada es una propiedad geométrica, y su carga requiere observables directos.

## Separación de dinámica y formación de pausas

Para una muestra de duración T, sean N_a los cruces firmados en flujo activo y N_p el saldo dentro de las pausas. Si Q_a = N_a/T_a, el balance exacto es

$$
\overline Q = Q_a\,T_a/T + N_p/T.
$$

Cuando el saldo pausado es nulo, se obtiene el producto de los dos factores. La versión contable de este informe asigna el recuento completo al denominador activo y preserva el término residual en la versión localizada. Al agrupar preparaciones, la media del producto incluye la covarianza entre la tasa activa y la fracción activa. Beverloo puede contrastar el primer factor a población comparable. Para pronosticar el segundo hacen falta exposición al bloqueo, distribución de pausas y recuperación, observación terminal y condiciones iniciales. Si el estado cambia al vaciarse el recipiente, la descomposición se evalúa por ventanas de población o tiempo. El modelo de trampas requiere una estimación independiente de barreras y un protocolo que identifique recuperación; C0.1b usa mgd como referencia dimensional.

[Fuentes C0.1](../C0/REPORT.md) · [N4](../N4/REPORT.md) · [Métodos M1–M3](../../simulacion/README.md)
