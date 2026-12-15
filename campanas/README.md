# Campañas y protocolos

[Diseño experimental](../docs/protocolo/DISENO_EXPERIMENTAL.md) · [Protocolo](../docs/protocolo/PROTOCOLO.md) · [Consolidación numérica](../docs/protocolo/CONSOLIDACION_NUMERICA.md) · [Plan M.IV e ideas del modelo de trampas](../docs/protocolo/PLAN_MIV.md)

| Serie | Preparación y ejecución | Datos compartidos |
|---|---|---|
| Base y N1–N3 | [Ejecutor general](ejecutar_campana.py), [perfiles](perfiles.toml) y [matriz original](plan_simulaciones.csv) | [Evaluación N4](../resultados/N4/REPORT.md) |
| Sin campo | [C0.1](control_estadistico_C01/run_c01.py) | [C0.1](../resultados/C0/REPORT.md) y [reanálisis C0.1b](../resultados/C0b/REPORT.md) |
| M.I | [Campo uniforme](uniform_constant_overnight/launch.py) | [Informe](../resultados/MI/REPORT.md) |
| M.II | [Fuerza adicional y gradiente](gradient_mii/run_mii.py) | [Informe](../resultados/MII/INFORME.md) |
| M.III | [Campo temporal e intervenciones](temporal_miii/run_miii.py) | [Informe](../resultados/MIII/INFORME.md) |
| M.IV | [Ampliación de la matriz](miv/run_miv.py) | [Informe](../resultados/MIV/INFORME_MIV.md) |

Los directorios `extreme_fields_01`, `clogging_flow_01` y `production_p11` contienen ejecutores previos y funciones que reutilizan las campañas posteriores. Se conservaron los nombres para mantener las importaciones.

## Lectura segura de las matrices

`python3 campanas/ejecutar_campana.py --validate` comprueba las 132 filas del diseño inicial y genera las entradas en memoria. Se solapan 16 filas de consolidación y producción. Esa cifra expresa el diseño inicial, no el total histórico de simulaciones. Para M.IV, `pruebas.sh` compara los parámetros generados con los de los 128 registros cerrados. La referencia de M.IV incluye exclusivamente las cinco secciones de configuración que toma de B01 H10.

Las tablas en `resultados/` son copias para lectura. Los manifiestos de M.I a M.III omiten rutas privadas y campos operativos. Las seis plantillas en [esquemas](inputs/esquemas/) son solo cabeceras. El [registro histórico](inputs/registro_historico.csv) conserva identificadores y rutas de las primeras campañas.

## Reproducción de una campaña completa

Los ejecutores producen archivos junto al directorio de ejecución y algunos generan planes nuevos si faltan sus registros. Trabaja en una copia separada para cada ensayo. Para reproducir una serie histórica se necesitan sus manifiestos operativos, asignaciones, estados y trayectorias del archivo local. Hay que resolver las rutas absolutas antiguas en la copia de trabajo y verificar los hashes de los controles antes de reutilizarlos. M.III requiere además reconstruir la historia de contactos. Los cortes de datos del repositorio no sirven para reanudar trabajos. El presupuesto de M.IV está cerrado y su registro se conserva en [budget.json](../resultados/MIV/budget.json).
