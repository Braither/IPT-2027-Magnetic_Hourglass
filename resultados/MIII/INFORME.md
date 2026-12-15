# M.III · Campo oscilatorio y recuperación del flujo

**264/264** realizaciones nuevas válidas. Bloques completos de formación **20/20** e intervención **14/14**. Escapes superiores **0**, fallos técnicos **0**, ramas sin estado bloqueado emparejable **0**, casos cortados por presupuesto **0**, casos sin iniciar **0**, errores de posproceso **0**.

Se reutilizaron **80/80** controles. En intervención se documentaron **5/14** estados con archivo de partículas idéntico al de H30. Cuando el archivo difiere, se exige un bloqueo reproducible y hash idéntico entre ramas. El motor conserva los contactos al cambiar el campo en la misma sesión. El archivo de estado compara posiciones, velocidades, rotación e IDs.

## Formación de interrupciones

| Condición | Válidas | Vaciadas a 2 s | Censuradas | Bloqueos a 2 s | Pausa ≥50 tg | Persistencia ≥1 s | Bo efectivo mediano | Activo vs. igual media |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| C0 | 20 | 20 | 0 | 0 | 0 | — | 0.00 | — (0) |
| H10 | 20 | 20 | 0 | 0 | 0 | — | 10.00 | — (0) |
| H15 | 20 | 20 | 0 | 0 | 0 | — | 15.00 | — (0) |
| H20 | 20 | 20 | 0 | 0 | 0 | — | 20.00 | — (0) |
| H30 | 20 | 6 | 14 | 14 | 14 | 14/14 | 30.00 | — (0) |
| P20_f1 | 20 | 20 | 0 | 0 | 0 | — | 9.37 | +0.3 % (20) |
| P20_f5 | 20 | 20 | 0 | 0 | 0 | — | 9.97 | +1.3 % (20) |
| P20_f10 | 20 | 20 | 0 | 0 | 0 | — | 10.00 | +1.3 % (20) |
| P20_f25 | 20 | 20 | 0 | 0 | 0 | — | 10.00 | +0.6 % (20) |
| P30_f1 | 20 | 20 | 0 | 0 | 0 | — | 13.68 | +1.8 % (20) |
| P30_f5 | 20 | 20 | 0 | 0 | 0 | — | 14.84 | +0.3 % (20) |
| P30_f10 | 20 | 20 | 0 | 0 | 0 | — | 14.96 | +3.2 % (20) |
| P30_f25 | 20 | 20 | 0 | 0 | 0 | — | 15.00 | +2.6 % (20) |

**Caudal y frecuencia.** Los cambios son medianas de razones dentro de cada preparación. El caudal activo excluye pausas de 10 tiempos gravitacionales o más. El Bond efectivo se integra desde la apertura hasta el vaciado o corte principal. El Bond medio por ciclo es 10 o 15.

- Pico 20, 1 Hz: activo +0.3 % frente a igual media (n=20) y +19.1 % frente a igual pico (n=20); bloqueos 0/20.
- Pico 20, 5 Hz: activo +1.3 % frente a igual media (n=20) y +20.8 % frente a igual pico (n=20); bloqueos 0/20.
- Pico 20, 10 Hz: activo +1.3 % frente a igual media (n=20) y +20.6 % frente a igual pico (n=20); bloqueos 0/20.
- Pico 20, 25 Hz: activo +0.6 % frente a igual media (n=20) y +21.1 % frente a igual pico (n=20); bloqueos 0/20.
- Pico 30, 1 Hz: activo +1.8 % frente a igual media (n=20) y +41.3 % frente a igual pico (n=20); bloqueos 0/20.
- Pico 30, 5 Hz: activo +0.3 % frente a igual media (n=20) y +40.2 % frente a igual pico (n=20); bloqueos 0/20.
- Pico 30, 10 Hz: activo +3.2 % frente a igual media (n=20) y +41.5 % frente a igual pico (n=20); bloqueos 0/20.
- Pico 30, 25 Hz: activo +2.6 % frente a igual media (n=20) y +40.6 % frente a igual pico (n=20); bloqueos 0/20.

## Recuperación de bloqueos establecidos

| Intervención | Estados | Primer descenso | Sostenidas / clasificadas | Vaciadas | Mediana al primer descenso observado (s) |
|---|---:|---:|---:|---:|---:|
| keep | 14 | 0 | 0/14 | 0 | — |
| half | 14 | 11 | 11/14 | 11 | 0.008 |
| off | 14 | 14 | 14/14 | 14 | 0.004 |
| P01 | 14 | 14 | 11/14 | 14 | 1.044 |
| P1 | 14 | 14 | 14/14 | 14 | 0.111 |
| P10 | 14 | 14 | 14/14 | 14 | 0.018 |

Un primer descenso ausente al final se censura a la exposición observada. La recuperación sostenida exige diez descensos adicionales en 100 ms o que se vacíe en esa ventana. La tabla conserva los casos sin tiempo suficiente.

**Contrastes con continuación, usando solo estados comunes.**
- half: 11 recuperaciones exclusivas de la intervención y 0 exclusivas de continuación, en 14 pares.
- off: 14 recuperaciones exclusivas de la intervención y 0 exclusivas de continuación, en 14 pares.
- P01: 14 recuperaciones exclusivas de la intervención y 0 exclusivas de continuación, en 14 pares.
- P1: 14 recuperaciones exclusivas de la intervención y 0 exclusivas de continuación, en 14 pares.
- P10: 14 recuperaciones exclusivas de la intervención y 0 exclusivas de continuación, en 14 pares.

## Fase y reconstrucción de frecuencia

La fase dipolar es (4πft) con el cero en el máximo de Bond. El mínimo ocurre en π. La tasa de recuperación divide el número de eventos por el tiempo disponible en cada fase con una pausa en riesgo.
- 0.1 Hz: **4/14** primeros descensos en la mitad de Bond bajo. Esa mitad representó **5.4 %** de la exposición total en riesgo. Bond mediano al recuperar **18.83**.
- 1 Hz: **6/14** primeros descensos en la mitad de Bond bajo. Esa mitad representó **7.6 %** de la exposición total en riesgo. Bond mediano al recuperar **17.70**.
- 10 Hz: **12/14** primeros descensos en la mitad de Bond bajo. Esa mitad representó **34.6 %** de la exposición total en riesgo. Bond mediano al recuperar **5.10**.

El estimador ciego usa el pico de mayor potencia entre 1,5 y 125 Hz con al menos tres ciclos del pico y una razón de potencia a fondo de 15. Infiere (f) como la mitad de esa frecuencia y se puntúa dentro de media separación de Fourier para (2f). Los ensayos con menos de tres ciclos dipolares informan la respuesta transitoria. La prueba se aplica igual a controles estáticos.

- Falsos positivos estáticos: **26/100**.
- 1 Hz: **0/0** aciertos evaluables. 40 realizaciones cubrieron menos de tres ciclos dipolares.
- 5 Hz: **30/40** aciertos evaluables. 0 realizaciones cubrieron menos de tres ciclos dipolares.
- 10 Hz: **26/40** aciertos evaluables. 0 realizaciones cubrieron menos de tres ciclos dipolares.
- 25 Hz: **3/40** aciertos evaluables. 0 realizaciones cubrieron menos de tres ciclos dipolares.

Los resultados por preparación incluyen comparación con ambos controles, autocorrelación, potencia en f y sus armónicos, y fase de los eventos. Las curvas de supervivencia identifican los intervalos terminales censurados. Los agregados del cuello se definen por distancia entre centros de hasta 1,05 diámetros; sus métricas son geométricas y no miden fuerzas de contacto. Beverloo y el modelo de trampas sirven como referencias conceptuales. La precisión a 5 µs y la variación entre semillas limitan la interpretación de diferencias pequeñas.

[Caudal](MIII-01.png) · [Interrupciones](MIII-02.png) · [Recuperación](MIII-03.png) · [Fase](MIII-04.png) · [Espectros](MIII-05.png)
