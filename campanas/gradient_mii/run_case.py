"""Gradient-specific adaptation of the validated overnight case runner."""
import gzip
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

from overnight import base, campaign, ROOT, DT, OPENING, csv_out, utc
from data import Run, final_balance
from review_n4 import overlaps

def render(source, row, physical, instrument, output, observation, plugin):
    source = source.replace("# The magnetic sub-style stays deactivated throughout C0.1.",
                            "pair_coeff * * magnetic/dipole/mix activate")
    return base.render(source,row,physical,instrument,output,observation,plugin)

def run_case(config, source, row, expected, deadline):
    row = row.copy()
    start = time.monotonic()
    folder = Path(row["result_path"])
    resources = config["resources"]
    try:
        physical, integration, instrument, output, observation = campaign.components(config,row)
        physical = {**physical, "assignment_seed": int(row["magnetic_assignment_seed"])}
        plugin = ROOT/resources[campaign.plugin_key(row)]
        exe = ROOT/resources["lammps"]
        script = folder/"input.in"
        log = folder/"logs/lammps.log"
        if log.exists() and campaign.FINISH.search(log.read_text()):
            m = json.loads((folder/"run.json").read_text())
            params = m["effective_lammps_vars"]
        else:
            folder.mkdir(parents=True)
            for name in ("estados","datos","analysis","logs","dumps"):
                (folder/name).mkdir()
            for key, target in (("placement","placement.in"),("species_input","asignacion.in"),("species_csv","especies.csv")):
                shutil.copy2(row[key],folder/"estados"/target)
            params = campaign.parameters(config,row,folder,plugin)
            params.pop("plugin")
            script.write_text(render(source,row,physical,instrument,output,observation,plugin))
            command = [str(exe),"-screen","none","-log",str(log),"-in",str(script)]
            for name,value in params.items():
                command.extend(("-var",name,str(value)))
            m = {**row,"actual_run_id":folder.name,"physical":physical,"integration":integration,
                 "instrument":instrument,"output":output,"observation":observation,"D_m":OPENING,"dt_s":DT,
                 "crossing_interval_s":.0001,"N_initial":1200,"N_magnetic_initial":600,"derived":campaign.derived(physical),"started_at":utc(),"command":command,"effective_lammps_vars":params,"plugin_sha256":campaign.digest(plugin)}
            campaign.save_json(folder/"run.json",m)
            subprocess.run([sys.executable,str(ROOT/resources["geometry"]),"--D",str(OPENING),"--H",str(physical["hopper_height_m"]),
                            "--angulo",str(physical["semiangle_deg"]),"--salida",str(folder)],cwd=ROOT,check=True)
            with (folder/"logs/console.log").open("w") as out:
                subprocess.run(command,cwd=ROOT,env={**os.environ,"OMP_NUM_THREADS":"1"},stdout=out,stderr=subprocess.STDOUT,
                               timeout=max(1,deadline-time.time()),check=True)
        raw = log.read_text()
        t,present,above,removed,code = campaign.FINISH.search(raw).groups()
        step,settled_time = campaign.OPEN.search(raw).groups()[:2]
        activated = re.search(r"^FIELD_ACTIVATED step=\d+ time=\S+ Bo_m=(\S+) theta_deg=(\S+)",raw,re.M)
        assert activated and tuple(map(float,activated.groups())) == (float(row["magnetic_Bond"]), float(row["field_orientation_deg"]))
        reason = {"0":"HORIZON","1":"EXHAUSTED","3":"UPPER_ESCAPE"}[code]
        digest = campaign.digest(folder/"estados/asentado.dump")
        row["settled_sha256"] = digest
        assert not expected or digest == expected, "Settled state does not match the preparation control"
        assert int(present)+int(removed)==1200 and 0<=int(above)<=int(present)
        settled = (folder/"estados/asentado.dump").read_text().splitlines()[9:]
        ids = {int(r[0]):int(r[1]) for line in settled if (r:=line.split())}
        species = {int(r["id"]):int(r["type"]) for r in campaign.read_csv(folder/"estados/especies.csv")}
        assert ids == species and len(ids)==1200 and sum(s==1 for s in ids.values())==600
        field = [list(map(float,line.split())) for line in (folder/"datos/campo.dat").read_text().splitlines() if not line.startswith("#")]
        applied = [float(row["magnetic_Bond"]),float(row["gradient_G_T_m"]),float(row["external_Bond_signed"])]
        assert field and all(len(r)==4 and all(map(math.isfinite,r)) and
                             all(math.isclose(a,b,rel_tol=1e-12,abs_tol=1e-14) for a,b in zip(r[1:],applied)) for r in field)
        if row["field_type"]=="spatial":
            assert "magnetic/dipole/spatial ${Bo_m} ${G}" in script.read_text()
        else:
            assert "fix fexternal magnetizable addforce" in script.read_text()
            assert math.isclose(-float(params["b_grad"])*float(params["m"])*physical["gravity_m_s2"], float(row["equivalent_force_y_N"]),rel_tol=1e-12)
            assert "group magnetizable type 1" in script.read_text()
        data = [list(map(float,line.split())) for line in (folder/"datos/descarga.dat").read_text().splitlines() if not line.startswith("#")]
        assert data and all(all(map(math.isfinite, r)) for r in data)
        m.update(status="COMPLETED", termination_reason=reason, observed_time_s=float(t), settling_time_s=float(settled_time),
                 activation_step=int(step), N_above_neck_at_stop=int(above), settled_sha256=digest,
                 N_removed=int(removed), particle_balance_error=0, finished_at=utc())
        campaign.save_json(folder/"run.json",m)
        run = Run.load(folder)
        final_balance(run)
        with (folder/"analysis/detector.log").open("w") as out:
            subprocess.run([sys.executable,str(ROOT/resources["detector"]),"--carpeta",str(folder),"--dt",str(DT),
                            "--D",str(OPENING),"--pasos-registro","20"],stdout=out,stderr=subprocess.STDOUT,check=True,
                           timeout=max(1,deadline+120-time.time()))
        if int(row["block"])==1:
            check = overlaps(run)
            csv_out(folder/"analysis/overlaps.csv",check)
            assert check and all(r["max_over_d"] is None or math.isfinite(r["max_over_d"]) and r["max_over_d"]<.10 for r in check)
        from diagnostics import record
        record(run,row)
        strip = folder/"datos/franja_10us.dump"
        if strip.exists():
            with strip.open("rb") as inp, gzip.open(strip.with_suffix(".dump.gz"),"wb",compresslevel=1) as out:
                shutil.copyfileobj(inp,out)
            strip.unlink()
        row["status"] = "ESCAPE" if reason=="UPPER_ESCAPE" else "VALID"
    except (OSError,ValueError,AssertionError,AttributeError,KeyError,RuntimeError,TypeError,subprocess.SubprocessError) as exc:
        row.update(status="BUDGET" if time.time()>=deadline else "FAILED",error=f"{type(exc).__name__}: {exc}")
    row.update(wall_s=round(time.monotonic()-start,2),bytes=campaign.nbytes(folder) if folder.exists() else 0)
    return row

