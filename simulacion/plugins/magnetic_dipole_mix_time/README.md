# magnetic/dipole/mix/time

Extensión independiente de `magnetic/dipole/mix`; conserva el código y binario originales. Se compila con `-O3 -DNDEBUG`, sin `fast-math`, para LAMMPS 30 Sep 2026 Update 1.

```lammps
plugin load ruta/magnetic_dipole_mix_time.dylib
pair_style hybrid/overlay granular magnetic/dipole/mix/time Bo_max theta_rad cutoff d mass gravity
pair_coeff * * granular ${gran}
pair_coeff * * magnetic/dipole/mix/time 1.0 0.0
pair_coeff * * magnetic/dipole/mix/time deactivate
# Después del asentamiento y en el instante físico de referencia t0:
pair_coeff * * magnetic/dipole/mix/time periodic frequency_Hz phase_rad t0_seconds
pair_coeff * * magnetic/dipole/mix/time activate
```

Con `periodic`, `Bo(t)=Bo_max cos²(2π frequency_Hz (t-t0_seconds)+phase_rad)`. La frecuencia es estrictamente positiva. Por defecto, y al aplicar `pair_coeff * * magnetic/dipole/mix/time static`, el estilo es estático, sin parámetros temporales. `activate`/`deactivate` solo controlan la interacción magnética, sin redefinir el par granular. `t0_seconds` es tiempo físico absoluto de LAMMPS, no el tiempo transcurrido de un bloque `run`.

La fase se evalúa una sola vez por llamada de fuerzas mediante el tiempo acumulado (`atime`, `atimestep`, `ntimestep`, `dt`) y multiplica fuerza y energía. El campo permanece uniforme y su dirección fija; la componente dipolar varía al doble de la frecuencia del campo. No se añade torque magnético ni hay magnetización mutua, histéresis o saturación. Un proceso, un hilo, centros XY, `newton off`; cutoff abrupto. No se serializan parámetros temporales en restart y el potencial depende explícitamente del tiempo.

Construcción reproducible, desde la raíz del proyecto:

```sh
cmake -S simulacion/plugins/magnetic_dipole_mix_time -B simulacion/plugins/magnetic_dipole_mix_time/build-release -DLAMMPS_SOURCE_DIR="$LAMMPS_SOURCE_DIR" -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE='-O3 -DNDEBUG'
cmake --build simulacion/plugins/magnetic_dipole_mix_time/build-release -j 2
```

Pruebas y resultados: campaña periódica (archivo local, `../../resultados/temporal_periodico_01/`).
