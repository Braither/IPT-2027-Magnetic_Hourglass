# Simulación DEM e instrumentación

En el caso de referencia, [la plantilla](inputs/campana_mezcla_paso7_3.in) combina contacto granular, gravedad, paredes y magnetismo. [El generador de geometría](scripts/generar_geometria.py) produce los segmentos que lee el motor. [El generador de entradas](../campanas/inputs/parametrizar.py) adapta el protocolo a cada campo. Para ver el resultado de la preparación consulta [B01 H30](../ejemplos/B01_H30/README.md).

| Interacción | Código que añade la fuerza | Referencia para la revisión |
|---|---|---|
| Dipolos paralelos | [fixed](plugins/magnetic_dipole_fixed/pair_magnetic_dipole_fixed.cpp) | [Fuerza analítica](scripts/magnetismo/fuerza_dipolar_analitica.py) |
| Mezcla por especie | [mix](plugins/magnetic_dipole_mix/pair_magnetic_dipole_mix.cpp) | [Prueba de pares](plugins/magnetic_dipole_mix/test_mixture_pairs.in) |
| Gradiente espacial | [spatial](plugins/magnetic_dipole_spatial/pair_magnetic_dipole_spatial.cpp) | [Ocho casos de referencia](pruebas/espacial/) |
| Campo prescrito en el tiempo | [mix/time](plugins/magnetic_dipole_mix_time/pair_magnetic_dipole_mix_time.cpp) | [Pruebas de fase y activación](pruebas/temporal/) |

Los archivos de energía de las ocho pruebas conservan solo la línea `TEST_ENERGY` del registro original. [Las pruebas de instrumentación](scripts/instrumentation/test_instrumentation.py) comparan fuerzas y energías guardadas con una reconstrucción independiente. La prueba de carga de un complemento comprueba la compatibilidad del binario. La validez de la ley física requiere evidencia adicional.

## Cómo se mide

- [Cruces](scripts/detectar_cruces.py) interpola el paso por la abertura y distingue descensos, ascensos y primera bajada por ID.
- [Eventos](scripts/instrumentation/events.py) construye intervalos, pausas y observaciones censuradas. [M.I](../campanas/uniform_constant_overnight/analyze.py) implementa el cálculo específico del caudal activo de esa serie.
- [Validación N4](scripts/instrumentation/review_n4.py) revisa el paso temporal y el muestreo. [M.IV](../campanas/miv/analizar_miv.py) trata los tamaños, las poblaciones y los controles adicionales de esa campaña.

## Entorno y alcance

El [entorno propuesto](../environment.yml) describe dependencias para macOS. En la reorganización se probaron las 40 pruebas de Python con Python 3.12, NumPy 2.5.1, SciPy 1.18.0, Matplotlib 3.11.1 y pandas 3.0.5. El entorno histórico de ejecución carece de pandas. Se usó un entorno separado para las pruebas, sin alterar el de las campañas.

El motor local es LAMMPS 30 Sep 2026 Update 1. La referencia de fuentes del proyecto es `098ffdefa525cabc82272925de02e9884f58c657`. La compilación está preparada para macOS y produce bibliotecas `.dylib`. Desde la raíz del repositorio, define `LAMMPS_SOURCE_DIR` con la carpeta que contiene `src/version.h` y ejecuta

```sh
./simulacion/compilar_macos.sh "$LAMMPS_SOURCE_DIR"
```

Se pueden definir `CXX` y `CMAKE` para elegir las herramientas. El ejecutable compatible se busca en `motor/lmp`. Esta ruta y las compilaciones son locales. En el Mac de trabajo se compilaron y cargaron los cuatro complementos con Clang 19.1.7. No se hicieron nuevas simulaciones ni se probó una instalación en otro equipo. Las series completas requieren las entradas y estados históricos que señala el [índice de campañas](../campanas/README.md).
