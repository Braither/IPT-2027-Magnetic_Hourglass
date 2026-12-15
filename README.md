# IPT 2027 · Reloj de arena magnético

Estudiamos la descarga de una mezcla de granos magnetizables y no magnetizables a través de una abertura. Este repositorio reúne las simulaciones por elementos discretos (DEM), la instrumentación, los datos experimentales y los resultados que usamos para discutirlos en equipo.

**Para empezar**, abre la [presentación de avances](docs/equipo/Avances_IPT2027_flujo_bloqueo_y_trampas.pdf) y su [guía de mediciones](docs/equipo/Guia_IPT2027_mediciones_y_preguntas.pdf). El [guion de la charla técnica](docs/equipo/Plan_DEM_IPT2027.md) explica una corrida paso a paso. También puedes descargar la [versión interactiva](docs/equipo/Plan_DEM_IPT2027.html) y abrirla sin conexión. El guion anterior a la reorganización conserva las rutas históricas. El [mapa de correspondencias](docs/README.md) permite ubicarlas aquí.

## Del código al dato

| Quiero… | Punto de entrada |
|---|---|
| Seguir un grano a través de la abertura | [Ejemplo B01 H30](ejemplos/B01_H30/README.md) |
| Entender cómo implementamos las interacciones | [Entradas, complementos y detectores](simulacion/README.md) |
| Encontrar el protocolo, las semillas o los ejecutores | [Campañas](campanas/README.md) |
| Comparar orientaciones, gradientes o campos periódicos | [Índice de resultados y tablas](resultados/README.md) |
| Consultar las mediciones de laboratorio | [Experimentos](experimentos/README.md) |
| Revisar la metodología o preparar una charla | [Documentación del equipo](docs/README.md) |

## Primera comprobación en un minuto

Desde la raíz de esta carpeta, con Python 3.12, ejecuta

```sh
python3 analisis/comprobar.py
```

Solo usa la biblioteca estándar. Revisa el balance de B01, las razones de caudal activo frente a los controles, los bloqueos al corte, las ramas de M.III y las tablas de M.IV. Como control de lectura, B01 H30 tiene 874 descensos y dos ascensos. Al restar los 872 cruces netos a la carga de 1.200 granos quedan 328.

La [batería ampliada](pruebas.sh) se ejecuta con `./pruebas.sh`. Requiere NumPy, SciPy, Matplotlib y pandas. Valida las entradas en memoria y ejecuta las pruebas unitarias sin lanzar una campaña. Con un clon sin compilar aparecerán avisos sobre binarios locales ausentes. Consulta [preparación y alcance](simulacion/README.md).

## Qué se conserva

La selección del 14 de diciembre de 2026 procede de la copia de trabajo del proyecto anterior y del estudio externo que contiene M.IV. Incluye cambios locales que todavía no figuraban en la referencia anterior `9ff80678`. [Procedencia](docs/procedencia.csv) registra la ruta y el SHA-256 de cada fuente seleccionada, e indica las adaptaciones de ruta o formato. El historial previo sigue en el proyecto original.

Las trayectorias completas, bases de datos, bibliografía, intentos interrumpidos y herramientas compiladas se conservan en el archivo local, separado de Git. Las únicas muestras de trayectorias incluidas aquí son ocho pruebas pequeñas de fuerzas. La carpeta [resultados](resultados/) contiene cortes de datos para consulta. Las nuevas ejecuciones se preparan en un directorio de trabajo independiente para conservar esos cortes.

Para incorporar otra campaña, registra su protocolo, semillas, estado final y controles reutilizados. Guarda la evidencia completa localmente, añade el resumen y actualiza el índice con los alcances y las limitaciones.
