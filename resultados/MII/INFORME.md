# M.II · Gradiente magnético y flujo granular

**240/240** realizaciones nuevas válidas para comparaciones; **40/40** bloques completos por magnitud. Controles reutilizados **40/40**. Escapes superiores **0**, fallos técnicos **0**, cortes por presupuesto **0** y errores de posproceso **0**.

La calibración da **B₀ = 22,268 mT**, con fuerzas en el origen de ±0,529 µN y ±1,588 µN para 0,10 y 0,30 T/m. El gradiente negativo añade fuerza descendente. El positivo añade fuerza ascendente. Para el campo espacial, la fuerza y los momentos se evaluaron en la nube ocupada; la equivalencia de fuerza vertical se fija en el origen.

| Condición | Válidas | Vaciado a 2 s | Mediana completa (s) | Censura de vaciado | Caudal activo vs. control | Bloqueos al corte | Persistencia ≥1 s |
|---|---:|---:|---:|---:|---:|---:|---:|
| C0 | 20 | 20 | 0.732 | 0 | — (0) | 0 | — |
| H20 | 20 | 20 | 0.967 | 0 | — (0) | 0 | — |
| F_m30 | 20 | 20 | 0.699 | 0 | +4.6 % (20) | 0 | — |
| F_m10 | 20 | 20 | 0.715 | 0 | +2.8 % (20) | 0 | — |
| F_p10 | 20 | 20 | 0.746 | 0 | -1.7 % (20) | 0 | — |
| F_p30 | 20 | 20 | 0.775 | 0 | -5.2 % (20) | 0 | — |
| HF_m30 | 20 | 20 | 0.881 | 0 | +9.7 % (20) | 0 | — |
| HF_m10 | 20 | 20 | 0.938 | 0 | +3.3 % (20) | 0 | — |
| HF_p10 | 20 | 20 | 1.001 | 0 | -4.6 % (20) | 0 | — |
| HF_p30 | 20 | 15 | 1.077 | 5 | -9.8 % (20) | 4 | 4/5 |
| S_m30 | 20 | 20 | 0.851 | 0 | +11.8 % (20) | 0 | — |
| S_m10 | 20 | 20 | 0.909 | 0 | +5.2 % (20) | 0 | — |
| S_p10 | 20 | 19 | 1.034 | 1 | -5.1 % (20) | 1 | 1/1 |
| S_p30 | 20 | 13 | 1.211 | 7 | -19.4 % (20) | 7 | 7/7 |

[Caudal](01_caudal.png) · [Interrupciones](02_interrupciones.png) · [Intervalos](03_supervivencia.png) · [Especies](04_especies.png)

**F** indica fuerza prescrita sobre granos magnéticos, **HF** añade la fuerza a H20, y **S** representa el campo espacial. Los sufijos m/p indican el signo. Los cambios del caudal son medianas de razones emparejadas. El caudal activo excluye pausas de al menos 10 tiempos gravitacionales. La ventana 85–30 % exige soporte en ambas realizaciones. Los signos + de la figura de intervalos señalan censura derecha.

## Respuestas

**1. Efecto de cada signo sobre el flujo.**
- Fuerza sola, -0.30 T/m: caudal activo **+4.6 %** y neto medio **+4.6 %**, 20 pares; intervalo intercuartílico activo +2.8 % a +7.2 %.
- Fuerza sola, -0.10 T/m: caudal activo **+2.8 %** y neto medio **+2.8 %**, 20 pares; intervalo intercuartílico activo +0.3 % a +4.2 %.
- Fuerza sola, +0.10 T/m: caudal activo **-1.7 %** y neto medio **-1.7 %**, 20 pares; intervalo intercuartílico activo -3.3 % a -0.5 %.
- Fuerza sola, +0.30 T/m: caudal activo **-5.2 %** y neto medio **-5.2 %**, 20 pares; intervalo intercuartílico activo -6.5 % a -4.3 %.
- H20 + fuerza, -0.30 T/m: caudal activo **+9.7 %** y neto medio **+9.7 %**, 20 pares; intervalo intercuartílico activo +8.3 % a +11.6 %.
- H20 + fuerza, -0.10 T/m: caudal activo **+3.3 %** y neto medio **+3.3 %**, 20 pares; intervalo intercuartílico activo +0.5 % a +5.6 %.
- H20 + fuerza, +0.10 T/m: caudal activo **-4.6 %** y neto medio **-4.6 %**, 20 pares; intervalo intercuartílico activo -5.8 % a -2.1 %.
- H20 + fuerza, +0.30 T/m: caudal activo **-9.8 %** y neto medio **-11.5 %**, 20 pares; intervalo intercuartílico activo -12.9 % a -6.5 %.
- Espacial, -0.30 T/m: caudal activo **+11.8 %** y neto medio **+11.8 %**, 20 pares; intervalo intercuartílico activo +11.1 % a +18.6 %.
- Espacial, -0.10 T/m: caudal activo **+5.2 %** y neto medio **+5.2 %**, 20 pares; intervalo intercuartílico activo +3.1 % a +8.1 %.
- Espacial, +0.10 T/m: caudal activo **-5.1 %** y neto medio **-5.8 %**, 20 pares; intervalo intercuartílico activo -8.6 % a -4.3 %.
- Espacial, +0.30 T/m: caudal activo **-19.4 %** y neto medio **-22.7 %**, 20 pares; intervalo intercuartílico activo -21.6 % a -17.3 %.

**2. Bloqueos e interrupciones.**
- -0.30 T/m, bloqueos al corte: Fuerza sola 0/20; H20 + fuerza 0/20; Espacial 0/20.
- -0.10 T/m, bloqueos al corte: Fuerza sola 0/20; H20 + fuerza 0/20; Espacial 0/20.
- +0.10 T/m, bloqueos al corte: Fuerza sola 0/20; H20 + fuerza 0/20; Espacial 1/20.
- +0.30 T/m, bloqueos al corte: Fuerza sola 0/20; H20 + fuerza 4/20; Espacial 7/20.
- HF_p30: mediana de 95 granos arriba al comenzar la primera pausa larga.
- S_p10: mediana de 13 granos arriba al comenzar la primera pausa larga.
- S_p30: mediana de 33 granos arriba al comenzar la primera pausa larga.
- Como referencia, la primera pausa larga de H30 empezó con una mediana de 113/1200 granos arriba (14 preparaciones).

La población al inicio de cada pausa y los J200/J600/J1200, con sus denominadores y censura, se conservan para distinguir cambios de caudal de un mayor riesgo al final de la descarga. H30 de la campaña uniforme sirve como referencia externa de bloqueos tardíos; esta matriz usa H20 como control dipolar.

**3. Interacción entre fuerza y cohesión dipolar.**
- -0.30 T/m: (HF−H20)−(F−C0) = **+45.2 granos/s** de caudal activo, o **+4.5 puntos porcentuales** entre contrastes relativos, en 20 bloques.
- -0.10 T/m: (HF−H20)−(F−C0) = **-4.1 granos/s** de caudal activo, o **+0.6 puntos porcentuales** entre contrastes relativos, en 20 bloques.
- +0.10 T/m: (HF−H20)−(F−C0) = **-22.2 granos/s** de caudal activo, o **-2.2 puntos porcentuales** entre contrastes relativos, en 20 bloques.
- +0.30 T/m: (HF−H20)−(F−C0) = **-17.0 granos/s** de caudal activo, o **-3.9 puntos porcentuales** entre contrastes relativos, en 20 bloques.

**4. Campo espacial frente a la fuerza equivalente.**
- -0.30 T/m: S frente a HF, activo **+4.1 %**, neto **+4.1 %**, cambio neto de bloqueos **+0** en 20 pares.
- -0.10 T/m: S frente a HF, activo **+2.8 %**, neto **+2.8 %**, cambio neto de bloqueos **+0** en 20 pares.
- +0.10 T/m: S frente a HF, activo **-2.9 %**, neto **-2.9 %**, cambio neto de bloqueos **+1** en 20 pares.
- +0.30 T/m: S frente a HF, activo **-9.6 %**, neto **-12.3 %**, cambio neto de bloqueos **+3** en 20 pares.
- S, -0.30 T/m: rango ocupado muestreado de 15.15 a 35.97 mT, Bo local de 9.26 a 52.17, y fuerza vertical de -2.562 a -1.026 µN.
- S, -0.10 T/m: rango ocupado muestreado de 19.76 a 26.77 mT, Bo local de 15.75 a 28.91, y fuerza vertical de -0.636 a -0.468 µN.
- S, +0.10 T/m: rango ocupado muestreado de 17.81 a 24.91 mT, Bo local de 12.80 a 25.02, y fuerza vertical de +0.423 a +0.591 µN.
- S, +0.30 T/m: rango ocupado muestreado de 9.00 a 30.59 mT, Bo local de 3.26 a 37.73, y fuerza vertical de +0.639 a +2.156 µN.

**5. Indicios por especie.**
- Fuerza sola, -0.30 T/m: magnética +4.6 % (n=20); no magnética +3.8 % (n=20) en la ventana 85–30 %.
- Fuerza sola, -0.10 T/m: magnética +1.3 % (n=20); no magnética +1.1 % (n=20) en la ventana 85–30 %.
- Fuerza sola, +0.10 T/m: magnética -3.8 % (n=20); no magnética -2.6 % (n=20) en la ventana 85–30 %.
- Fuerza sola, +0.30 T/m: magnética -7.5 % (n=20); no magnética -7.6 % (n=20) en la ventana 85–30 %.
- H20 + fuerza, -0.30 T/m: magnética +9.8 % (n=20); no magnética +8.2 % (n=20) en la ventana 85–30 %.
- H20 + fuerza, -0.10 T/m: magnética +2.6 % (n=20); no magnética +3.3 % (n=20) en la ventana 85–30 %.
- H20 + fuerza, +0.10 T/m: magnética -4.1 % (n=20); no magnética -3.3 % (n=20) en la ventana 85–30 %.
- H20 + fuerza, +0.30 T/m: magnética -11.0 % (n=19); no magnética -10.9 % (n=19) en la ventana 85–30 %.
- Espacial, -0.30 T/m: magnética +12.6 % (n=20); no magnética +10.8 % (n=20) en la ventana 85–30 %.
- Espacial, -0.10 T/m: magnética +5.8 % (n=20); no magnética +3.1 % (n=20) en la ventana 85–30 %.
- Espacial, +0.10 T/m: magnética -4.3 % (n=20); no magnética -4.3 % (n=20) en la ventana 85–30 %.
- Espacial, +0.30 T/m: magnética -17.4 % (n=20); no magnética -17.1 % (n=20) en la ventana 85–30 %.

Las tasas y velocidades por especie permiten evaluar indicios del signo bajo estas condiciones. La composición acumulada, las energías y los rangos de campo y fuerza quedan en las tablas. Los contrastes de esta matriz son empíricos; Beverloo y el modelo de trampas se usan como referencias conceptuales.
