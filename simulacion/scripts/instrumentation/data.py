"""Read completed campaign runs and stream their saved diagnostics in SI."""

from dataclasses import dataclass
from pathlib import Path
import csv
import gzip
import json
import math
import re
import sys

import numpy as np

TWO_D = Path(__file__).resolve().parents[2]
ROOT = TWO_D.parent
LEGACY = TWO_D / "scripts/medicion"
CAMPAIGN = ROOT / "campanas"
for directory in (LEGACY, CAMPAIGN, TWO_D / "scripts/magnetismo"):
    sys.path.insert(0, str(directory))

VERSION = "1.0.0"


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows, columns=()):
    fields = tuple(dict.fromkeys((*columns, *(key for row in rows for key in row))))
    if not fields:
        return
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def read_table(path, columns):
    values = np.loadtxt(path, ndmin=2)
    if values.shape[1] != len(columns):
        raise ValueError(f"{path}: expected {len(columns)} columns")
    return dict(zip(columns, values.T))


@dataclass
class Run:
    folder: Path
    metadata: dict
    source: Path
    diameter: float
    opening: float
    mass: float
    gravity: float
    dt: float
    t0: float
    opening_step: int
    stop: float
    initial: int
    species: dict

    @property
    def tg(self):
        return math.sqrt(self.diameter / self.gravity)

    @property
    def speed(self):
        return math.sqrt(self.gravity * self.diameter)

    @property
    def force(self):
        return self.mass * self.gravity

    @property
    def energy(self):
        return self.force * self.diameter

    @property
    def ident(self):
        return self.metadata.get("actual_run_id") or self.folder.name

    @property
    def outcome(self):
        return self.metadata["termination_reason"]

    @classmethod
    def load(cls, folder, override=None):
        folder = Path(folder).resolve()
        source = Path(override).resolve() if override else folder / "run.json"
        meta = json.loads(source.read_text())
        if meta["status"] != "COMPLETED":
            raise ValueError(f"{folder}: select a completed run with an observed endpoint")
        physical = meta["physical"]
        input_path = folder/"input.in"
        if input_path.is_file():
            source_text=input_path.read_text()
            factors=re.findall(r"^pair_coeff\s+\*\s+\*\s+magnetic/dipole/(?:mix(?:/time)?|spatial)\s+(\S+)\s+(\S+)\s*$",
                               source_text,re.M)
            if len(factors)!=1 or tuple(map(float,factors[0]))!=(1.,0.):
                raise ValueError(f"{folder}: the passive adapter supports pinned type factors (1, 0)")
        elif not override:
            raise ValueError(f"{folder}: input.in is required to verify magnetic type factors")
        segments=[float(s["start_s"]) for s in meta.get("field_segments",())]
        if any(a>=b for a,b in zip(segments,segments[1:])):
            raise ValueError(f"{folder}: field segment start times must increase")
        m = meta["derived"]["mass_kg"]
        species_rows = read_csv(folder / "estados/especies.csv")
        species = {int(row["id"]): int(row["type"]) for row in species_rows}
        n = int(meta["N_initial"])
        if (len(species_rows) != n or len(species) != n or set(species.values()) - {1, 2}
                or sum(kind == 1 for kind in species.values()) != int(meta["N_magnetic_initial"])):
            raise ValueError(f"{folder}: initial species map disagrees with run metadata")
        if (physical["dimension"] != 2 or not meta["effective_lammps_vars"].get("cutoff_ratio")
                or not math.isfinite(m) or m <= 0):
            raise ValueError(f"{folder}: instrument requires the pinned 2D sphere protocol")
        run = cls(folder, meta, source, float(meta["grain_diameter_m"]), float(meta["opening_m"]),
                  float(m), float(physical["gravity_m_s2"]), float(meta["dt_s"]),
                  float(meta["settling_time_s"]), int(meta["activation_step"]),
                  float(meta["observed_time_s"]),n,species)
        if min(run.stop,run.dt,run.opening,run.diameter,run.gravity) <= 0:
            raise ValueError(f"{folder}: invalid time, gravity, or geometry")
        return run

    def measurements(self):
        return read_table(self.folder/"datos/descarga.dat",
                          ("time_s","present","above","removed","kt_J","kr_J","ymax_m","ug_J","near","near_kstar"))

    def field_log(self):
        file = self.folder/"datos/campo.dat"
        return (read_table(file, ("time_s","bond","gradient_T_m","external_bond")) if file.is_file() else None)

    def geometry(self):
        filename = self.folder/"tolva.line"
        lines = filename.read_text().splitlines()
        first = lines.index("Lines") + 1
        return np.asarray([list(map(float,line.split()[3:7])) for line in lines[first:] if line.strip()]).reshape(-1,2,2)

    def trajectory(self):
        for filename in ("dumps/granos.dump.gz","dumps/granos.dump"):
            path=self.folder/filename
            if path.is_file():
                return path
        return None


def frames(path, accept=lambda step: True):
    """Read a full atom dump without materializing skipped frames."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as stream:
        previous = None
        while line := stream.readline():
            if line.strip() != "ITEM: TIMESTEP":
                raise ValueError(f"{path}: invalid frame marker")
            step = int(stream.readline())
            if previous is not None and step <= previous:
                raise ValueError(f"{path}: non-increasing timeline")
            previous = step
            if stream.readline().strip() != "ITEM: NUMBER OF ATOMS":
                raise ValueError(f"{path}: missing atom count")
            n = int(stream.readline())
            if not stream.readline().startswith("ITEM: BOX BOUNDS"):
                raise ValueError(f"{path}: missing box")
            for _ in range(3):
                stream.readline()
            header = stream.readline().split()
            if header[:2] != ["ITEM:", "ATOMS"]:
                raise ValueError(f"{path}: missing atom columns")
            keys = header[2:]
            if not accept(step):
                for _ in range(n):
                    if not stream.readline():
                        raise ValueError(f"{path}: truncated frame")
                continue
            values = np.fromstring(" ".join(stream.readline() for _ in range(n)),sep=" ")
            if values.size != n*len(keys):
                raise ValueError(f"{path}: truncated atom rows")
            yield step,dict(zip(keys,values.reshape(n,len(keys)).T))


def final_balance(run):
    folder = run.folder
    _, final = next(frames(folder/"dumps/final.dump"))
    final_ids = final["id"].astype(int).tolist()
    removed = []
    for path in (folder/"datos").glob("eliminados_*.dump"):
        _, frame = next(frames(path))
        removed.extend(frame["id"].astype(int).tolist())
    ids = final_ids+removed
    if any(int(kind)!=run.species[ident] for ident,kind in zip(final_ids,final["type"])):
        raise ValueError(f"{folder}: final snapshot species do not match the initial map")
    n_above = int(np.sum(final["y"]>=0))
    if n_above!=run.metadata["N_above_neck_at_stop"]:
        raise ValueError(f"{folder}: final snapshot and reported outlet population disagree")
    if (len(ids)!=len(set(ids)) or set(ids)!=set(run.species)
            or len(removed)!=int(run.metadata["N_removed"])):
        raise ValueError(f"{folder}: particle and mass balance failed")
    return {"final_present":len(final_ids),"final_above":n_above,"collected":len(removed),
            "initial_mass_kg":run.initial*run.mass,"final_mass_kg":len(final_ids)*run.mass,
            "collected_mass_kg":len(removed)*run.mass,"mass_residual_kg":0.0,
            "collected_magnetic":sum(run.species[i]==1 for i in removed),
            "collected_normal":sum(run.species[i]==2 for i in removed)}
