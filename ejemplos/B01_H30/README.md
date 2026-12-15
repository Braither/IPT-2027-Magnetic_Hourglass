# Caso B01 con campo horizontal y Bo = 30

En [parámetros](parametros.json) se pueden consultar las semillas, las propiedades físicas y la cadencia efectiva. [La entrada](input.in) conserva el protocolo de la corrida con las rutas de ejecución adaptadas. Para una repetición hacen falta también las variables de la llamada, el mapa de tipos y el motor.

1. Filtra [eventos de cruce](eventos_cruce.csv) por `particle_id = 1151`. Observa los dos descensos separados por un ascenso.
2. Cuenta las filas con `in_opening = True` por sentido. Compara con [el resumen del detector](detector.json).
3. Verifica que 1.200 − (874 − 2) = 328. Busca `B01_H30` en la [tabla de M.I](../../resultados/MI/realizations.csv).
4. Desde la raíz del repositorio ejecuta `python3 analisis/comprobar.py` para revisar este ejemplo y los controles emparejados.

Los archivos representan una preparación. La comparación estadística usa 20 por condición.
