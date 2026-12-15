# IPT 2027 · Magnetic hourglass

How do grain contacts and magnetic fields change the flow through a narrow opening? This repository brings together the discrete element method (DEM) simulations, magnetic extensions, laboratory measurements and selected results.

**Start with the [English simulation guide](docs/equipo/Plan_DEM_IPT2027.md).** It follows a single preparation from the input file to the measured discharge. For the interactive version, download the repository and open [Plan_DEM_IPT2027.html](docs/equipo/Plan_DEM_IPT2027.html) in a browser. Choose a 10-, 12- or 15-minute talk and compare the measured flow at four field frequencies. No installation is needed to read it.

## What can I do with a download?

| Goal | Where to start | Requirements |
|---|---|---|
| Follow one grain through the opening | [B01 H30 example](ejemplos/B01_H30/README.md) | Included files |
| Compare conditions and inspect the evidence | [Results by campaign](resultados/README.md) and [team documents](docs/README.md) | Included tables, figures and PDFs |
| Check the shared summaries | [Lightweight analysis](analisis/comprobar.py) | Python 3.12 standard library |
| Check the plans and run the 40 tests | [Test entry point](pruebas.sh) | Bash, Python, NumPy, SciPy, Matplotlib and pandas |
| Inspect the implementation | [Simulation code](simulacion/README.md), [campaigns](campanas/README.md) and [experiments](experimentos/README.md) | Source files are included |
| Launch DEM or rebuild historical plots | [Requirements and file map](docs/equipo/Plan_DEM_IPT2027.md#download-and-file-map) | Engine and compiled plugins for DEM. Full reports, operational manifests, trajectories and preparation files for historical analyses. |

Many original reports, scripts and column labels remain in Spanish. The directory and file names have been retained so links and existing commands keep working.

## Check the shared dataset

In a terminal at the repository root, run

```sh
python3 analisis/comprobar.py
```

For B01 H30 you should find 874 downward and two upward crossings. The 872 net crossings leave 328 grains above the opening. This command also checks the six field comparisons, the M.III intervention groups and the M.IV records, including the V30 audit.

For the extended checks, activate an environment with the packages above and run `bash pruebas.sh`. The suite validates inputs in memory and runs unit tests without launching a simulation. A clean download may report missing local binaries. See the [proposed environment](environment.yml) and [macOS build helper](simulacion/compilar_macos.sh). A successful test run verifies the included checks. Full campaign reproduction on a second computer remains untested.

## Scope and provenance

The 14 December 2026 selection came from the original working tree and the external M.IV study, including changes absent from the older reference `9ff80678`. [Source inventory](docs/procedencia.csv) maps imported files to their original paths and SHA-256 checksums. The earlier Git history stays with the original project.

The local archive holds production trajectories, large databases, bibliography, interrupted attempts and installed tools. The only trajectory samples in Git are eight small force-test cases. Shared manifests are analysis snapshots. Keep historical evidence separate from new runs, document the protocol, seeds, status and reused controls, and update the [results index](resultados/README.md) when adding a campaign.
