"""Incremental verification and characterization for the P1.1 sweep."""
from pathlib import Path
import hashlib
import time

import numpy as np

from data import ROOT, Run, read_csv, write_csv, write_json
from measure import field_checks
from review_archive import audited_run, process
from review_n4 import overlaps


def analyze(row, work, strict=False):
    run=Run.load(ROOT/row["result_path"])
    dest=work/"derived/runs"/run.ident
    if (dest/"manifest.json").exists():
        return
    start=time.monotonic()
    meta=run.metadata
    assert run.dt==5e-6 and run.initial==1200 and run.diameter==.000575
    assert meta["physical"]["dimension"]==2 and meta["physical"]["walls"]=="GRANSURF"
    assert meta["return_code"]==0 and not meta.get("analysis_error")
    field=field_checks(run)
    assert field["field_log_samples"] and field["field_log_max_bond_error"]<1e-7, field
    assert field["field_log_max_gradient_error_T_m"]<1e-8
    assert all(np.isfinite(values).all() for values in run.measurements().values())
    audit=audited_run(dict(study="P1.1",run_id=run.ident,source=row["result_path"],end_state=run.outcome,
                          observation_s=run.stop,experimental_block=row["experimental_block"]),run)
    audit["observed_drive_cycles"]=run.stop*float(row["field_frequency_Hz"] or 0)
    audit["observed_bond_cycles"]=run.stop*float(row["dipolar_frequency_Hz"] or 0)
    tables=process(run,audit,row["condition_id"])
    tables["overlap_checks"]=overlaps(run)
    if strict:
        for check in tables["overlap_checks"]:
            if check["p95_over_d"] is not None:
                assert check["p95_over_d"]<=.005 and check["max_over_d"]<=.02, check
    for log,meta_key in (("full_dump","output"),("species_map","instrument")):
        if log=="full_dump":
            audit[log]=str(run.trajectory().relative_to(ROOT))
    audit["settled_verified"]=hashlib.sha256((run.folder/"estados/asentado.dump").read_bytes()).hexdigest()==meta["settled_sha256"]
    audit["species_verified"]=hashlib.sha256((run.folder/"estados/especies.csv").read_bytes()).hexdigest()==meta["species_sha256"]
    assert audit["settled_verified"] and audit["species_verified"]
    tables["run_inventory"]=[audit]
    dest.mkdir(parents=True,exist_ok=True)
    for name,rows in tables.items():
        write_csv(dest/f"{name}.csv",rows)
    write_json(dest/"manifest.json",{"run_id":run.ident,"descriptive_wall_s":time.monotonic()-start,
        "rows":{key:len(value) for key,value in tables.items()}})
    print(f"Verified and characterized {run.ident} ({run.outcome}, {audit['final_above']} grains above)",flush=True)


def finalize(work):
    from finish_p11 import finish
    finish(work)
