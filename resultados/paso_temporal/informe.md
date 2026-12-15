# Resolución de contactos y costo de integración en el reloj 2D

## Por qué falla un paso de 200 µs

El integrador explícito avanza las esferas con las fuerzas calculadas al evaluar cada paso. En el contacto de Hertz, la fuerza normal elástica crece como E* × δ³ᐟ², donde δ es el solapamiento y E* el módulo efectivo. Un paso comparable con la duración del contacto puede dejar avanzar demasiado a los granos antes de evaluar esa fuerza. La aceleración resultante puede producir un rebote espurio e inyectar energía aun en presencia de amortiguamiento. La resolución depende del módulo efectivo, la masa y el radio reducidos, la velocidad del choque y el tipo de contacto. El amortiguamiento, la fricción y la carga simultánea de varios contactos también influyen.

Para un choque elástico de Hertz, manteniendo masas, radios y velocidad, la duración y el solapamiento máximo escalan aproximadamente como E*⁻²ᐟ⁵. Ablandar multiplica ambas escalas. Incluso en reposo, el solapamiento a carga fija varía como E*⁻²ᐟ³. Un módulo menor cambia la deformación física del lecho.

Se ensayó un choque frontal con las esferas de 0,575 mm, velocidad relativa de 0,1 m/s y el contacto Hertz–Mindlin–Tsuji del proyecto. Con E=50 MPa, el paso fino de 0,2 µs dio una duración de contacto muestreada de 84,2 µs y un solapamiento máximo de 0,359 % del diámetro.

| Paso (µs) | Duración muestreada del contacto (µs) | Restitución observada |
|---:|---:|---:|
| 0,2 | 84,2 | 0,49995 |
| 1 | 84 | 0,49954 |
| 5 | 80 | 0,50362 |
| 10 | 70 | 0,53976 |
| 200 | Una sola muestra de contacto | 28,90–135,63 según la fase inicial |

La duración muestreada cuenta los pasos con solapamiento, por lo que su error incluye la resolución temporal del registro. Los dos casos de 200 µs difieren solo en la separación inicial de 5 o 15 µm. La restitución aparente mayor que uno indica energía espuria.

En el mismo choque, la referencia de 0,2 µs con E=5; 0,5 y 0,05 MPa dio duraciones de 212; 532,6 y 1338 µs, y solapamientos máximos de 0,902 %; 2,267 % y 5,694 % del diámetro. En la tolva, a 200 µs, estos tres módulos retrasaron la pérdida de átomos hasta 3,6; 12,8 y 108,8 ms de asentamiento, respectivamente. Ninguno completó la preparación. Este estudio conserva 50 MPa para comparar los pasos.

Choques aislados y datos (archivo local, `choques/resumen.csv`) · Diagnósticos con módulos reducidos (archivo local, `diagnosticos/`) · Intento de 200 µs y 50 MPa (archivo local, `../estudio_dt_200us_d0p575mm/desde_insercion/lammps.log`)

## Descarga completa con E=50 MPa

Las corridas de la semilla 2026 usaron 1200 granos de 0,575 mm, abertura de 3,45 mm (D/d=6), franja cada 1 ms, cuello cada 0,2 ms y trayectoria general cada 2 ms. Se probaron el control sin campo y Bo=10 horizontal con una misma preparación para cada paso. Los tiempos de pared incluyen inserción, asentamiento y descarga. Son mediciones separadas de un proceso y un hilo por corrida, con solapamiento parcial entre ejecuciones. Los caudales se calcularon por primeros cruces en la ventana de 85 % a 30 % de población sobre el cuello.

| Paso (µs) | Pared sin campo / con campo (s) | Caudal sin campo / con campo (granos/s) | Primeros cruces sin campo / con campo | Descarga simulada sin campo / con campo (s) |
|---:|---:|---:|---:|---:|
| 1 | 80,30 / 159,15 | 1758,30 / 1609,76 | 1183 / 1186 | 0,705 / 0,780 |
| 2 | 47,05 / 79,53 | 1683,67 / 1679,39 | 1184 / 1186 | 0,720 / 0,755 |
| 4 | 28,25 / 47,34 | 1720,99 / 1543,33 | 1184 / 1183 | 0,710 / 0,780 |
| 5 | 25,09 / 39,22 | 1727,75 / 1627,62 | 1186 / 1182 | 0,715 / 0,780 |
| 10 | 17,05 / 25,29 | 1679,39 / 1603,89 | 1181 / 1185 | 0,725 / 0,780 |

De 1 a 5 µs, el ahorro medido fue 69 % sin campo y 75 % con campo. El caudal cambió −1,74 % y +1,11 %, respectivamente. El tiempo físico de descarga cambió 10 ms y 0 ms, y los primeros cruces cambiaron en +3 y −4; en cada caso esos conteos coinciden con la población que alcanzó el umbral de salida registrado. La reducción de caudal entre campo y control pasó de 8,45 % a 5,80 %. Esta diferencia en el contraste es pertinente si se busca resolver un efecto magnético pequeño. La variación de resultados entre pasos no es monótona.

El percentil 95 del solapamiento entre granos en los frames generales de la ventana colectiva fue 0,182 % sin campo y 0,170 % con campo a 1 µs, frente a 0,175 % y 0,158 % a 5 µs. Estas son muestras cada 2 ms; los máximos transitorios entre frames quedan fuera de esa medición. El ensayo aislado muestra una pérdida de resolución del contacto a 10 µs, aunque este fue el mayor paso ensayado que completó ambas descargas.

A 12,5 µs el lecho no cumplió el criterio de asentamiento dentro de 0,9 s. A 16,67 µs se perdieron partículas. Las primeras pruebas de 20 y 25 µs terminaron por un error del diagnóstico RMS tras desaparecer la población; se repitieron con una salida termo por paso y se observó la pérdida de átomos a 20,66 y 15,85 ms, respectivamente. A 50, 100 y 200 µs se observó pérdida de átomos.

[Datos del barrido](comparacion_pasos.csv) · Lanzador del barrido (archivo local, `barrer_pasos.py`) · Diagnósticos de 20 y 25 µs (archivo local, `diagnosticos/`)

## Segunda preparación y resolución del registro

Se repitieron los dos casos con semilla de preparación 2027, a 1 y 5 µs. Esta serie guardó la franja cada 10 µs para poder reprocesarla a 1 ms sobre las mismas trayectorias. Se omitieron la trayectoria general y el dump del cuello en las cuatro corridas de esta segunda serie; los tiempos se comparan dentro de la misma semilla y configuración de salida.

| Caso, semilla 2027 | Pared a 1 / 5 µs (s) | Caudal a 1 / 5 µs (granos/s) | Cambio de caudal al usar 5 µs |
|---|---:|---:|---:|
| Sin campo | 96,95 / 29,02 | 1757,66 / 1725,49 | -1,83 % |
| Campo horizontal | 170,58 / 55,50 | 1588,45 / 1587,95 | -0,03 % |

Las cuatro corridas cerraron normalmente con balance exacto. En esta preparación, el contraste de caudal entre campo y control pasó de 9,63 % a 7,97 %. Sobre las dos preparaciones y ambos estados de campo, el perfil de 5 µs redujo el tiempo de pared por factores de 3,1 a 4,1. La variación máxima observada de caudal frente a 1 µs fue 1,8 %.

Submuestrear de 10 µs a 1 ms conservó todos los IDs de primeros cruces en las cuatro trayectorias. La diferencia temporal media por corrida estuvo entre 7,2 y 8,9 µs, con un máximo individual de 149,5 µs. La diferencia máxima de caudal entre las dos cadencias sobre la misma trayectoria fue 0,000 %. El resultado cubre conteo y tiempo de primeros cruces; la franja a 1 ms no tiene resolución para reconstruir la forma de un choque de 84 µs.

[Mediciones del submuestreo](submuestreo_1ms.csv) · Lanzador de la segunda semilla (archivo local, `verificar_semilla.py`)

## Configuración disponible

El perfil `screening` usa 5 µs y una franja cada 1 ms para los barridos de caudal de D/d=6 con granos de 0,575 mm. El perfil de referencia `fast` usa 1 µs. El paso de 10 µs ofrece mayor velocidad, con una desviación de caudal de hasta 4,49 % en la semilla 2026 y una restitución aparente de 0,54 en el choque aislado. La validación de 5 µs cubre dos semillas, un control sin campo y Bo=10 horizontal; la resolución de fuerzas y contactos transitorios merece el paso de referencia.

```sh
python lammps/reloj/2d/scripts/magnetismo/ejecutar_paso7_4.py --profile screening
```
