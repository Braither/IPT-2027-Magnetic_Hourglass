"""Run matched constant-field preparations within one wall-clock budget."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import csv
from datetime import datetime, timezone
import fcntl
import gzip
import json
import math
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "control_estadistico_C01")]
import run_c01 as c01
from data import Run, final_balance
from review_n4 import overlaps

campaign = c01.campaign
ROOT = campaign.ROOT
PLAN = HERE / "manifest.csv"
OBS = c01.archive.screen.OBSERVATION
CONDITIONS = [("C0", 0, 0)] + [(f"{name}{bo}", bo, theta) for bo in (10, 20, 30) for name, theta in (("H", 90), ("V", 0))]
FINAL = {"VALID", "REUSED", "ESCAPE", "FAILED"}
DT = 5e-6
D = .000575
OPENING = 6 * D


def utc():
    return datetime.now(timezone.utc).isoformat()


def csv_out(path, rows, columns=None):
    if not rows and not columns:
        return
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def archive_inputs(config):
    controls = [r for r in campaign.read_csv(c01.PLAN) if r["condition_id"] == "C010"]
    audit = []
    eligible = {}
    for row in controls:
        folder = ROOT / row["result_path"]
        m = json.loads((folder / "run.json").read_text())
        script = (folder / "input.in").read_text()
        seed = int(row["mechanical_seed"])
        p = {**config["physical"][c01.PROFILE], "assignment_seed": int(row["magnetic_assignment_seed"])}
        ok = (
            m["physical"] == p and m["observation"] == config["observation"][OBS]
            and m["integration"] == config["integration"]["production_fast_v1"]
            and float(m["D_m"]) == OPENING and m["crossing_interval_s"] == .0001
            and m["field_type"] == "none" and m["termination_reason"] == "EXHAUSTED"
            and m["particle_balance_error"] == 0
            and m["engine"]["sha256"] == campaign.digest(ROOT / config["resources"]["lammps"])
            and m["plugin"]["sha256"] == campaign.digest(ROOT / config["resources"]["mix_plugin"])
            and campaign.digest(folder/"estados/asentado.dump") == m["settled_sha256"]
            and campaign.digest(folder/"estados/especies.csv") == m["species_sha256"]
            and campaign.digest(folder/"estados/placement.in") == m["placement_sha256"]
            and "magnetic/dipole/mix deactivate" in script and "magnetic/dipole/mix activate" not in script
            and (folder/"datos/eventos_cruce.csv").exists()
        )
        audit.append(dict(candidate=folder.name, decision="REUSED" if ok else "REJECTED",
                          reason="Verified C010 mechanics, field-off protocol, IDs, species and settled state" if ok else "C010 checks failed",
                          settled_sha256=m.get("settled_sha256")))
        if ok:
            eligible[seed] = (row, m)
    expected = {m["settled_sha256"] for _, m in eligible.values()}
    seen = set()
    manifests = [HERE.parent/name for name in ("plan_simulaciones.csv", "production_p11/manifest.csv",
                                                "extreme_fields_01/plan.csv", "clogging_flow_01/plan.csv")]
    for path in manifests:
        if not path.exists():
            continue
        for r in campaign.read_csv(path):
            try:
                relevant = (r["field_type"] == "uniform" and float(r["opening_over_d"]) == 6
                            and float(r["magnetic_Bond"]) in (10, 20, 30) and float(r["magnetic_fraction"]) == .5)
            except (KeyError, ValueError):
                continue
            if not relevant or not r.get("result_path") or r["result_path"] in seen:
                continue
            seen.add(r["result_path"])
            folder = ROOT / r["result_path"]
            if not (folder/"run.json").is_file():
                continue
            m = json.loads((folder/"run.json").read_text())
            state = m.get("settled_sha256")
            audit.append(dict(candidate=folder.name, decision="REJECTED",
                              reason="Settled state differs from selected C010 preparations" if state not in expected else
                              "Archive requires additional compatibility verification", settled_sha256=state))
    csv_out(HERE/"reuse_audit.csv", audit)
    return eligible


def prepare(config):
    if PLAN.exists():
        return campaign.read_csv(PLAN)
    prep = HERE/"preparation"
    prep.mkdir(exist_ok=True)
    c01.PREP = prep
    eligible = archive_inputs(config)
    rows = []
    seeds = [*c01.SEEDS, *((2060+i, 73200+i) for i in range(15))]
    for block, (seed, assignment) in enumerate(seeds, 1):
        path = prep/f"seed{seed}.in"
        archive = eligible.get(seed)
        if archive:
            archived_row, original = archive
            folder = ROOT/archived_row["result_path"]
            shutil.copyfile(folder/"estados/placement.in",path)
            species = (folder/"estados/asignacion.in",folder/"estados/especies.csv")
        else:
            path.write_text(c01.placement(D, 6, seed, config["physical"][c01.PROFILE]["fill_y_m"][1]))
            species = c01.species(config, assignment)
        for condition, bo, theta in CONDITIONS:
            reuse = bool(archive and bo == 0)
            rows.append(dict(block=block, condition_id=condition, planned_run_id=f"B{block:02d}_{condition}",
                mechanical_seed=seed, magnetic_assignment_seed=assignment, opening_m=OPENING,
                grain_diameter_m=D, field_type="uniform" if bo else "none", magnetic_Bond=bo, magnetic_Bond_max="",
                field_orientation_deg=theta, gradient_G_T_m="", external_Bond_signed="", field_frequency_Hz="", field_phase_rad="",
                physical_profile_id=c01.PROFILE, integration_profile_id="production_fast_v1", instrument_profile_id=c01.INSTRUMENT,
                output_profile_id="diagnostic" if block == 1 else "overnight_neck", observation_protocol_id=OBS,
                placement=str(path), species_input=str(species[0]), species_csv=str(species[1]),
                status="REUSED" if reuse else "READY", attempt=0, result_path=str(folder) if reuse else "",
                settled_sha256=original["settled_sha256"] if reuse else "", wall_s="", bytes="", error=""))
    csv_out(PLAN, rows)
    return rows


def render(source, row, physical, instrument, output, observation, plugin):
    if int(row["magnetic_Bond"]):
        source = source.replace("# The magnetic sub-style stays deactivated throughout C0.1.",
                                "pair_coeff * * magnetic/dipole/mix activate")
    rendered = campaign.render_input(source,row,physical,instrument,output,observation)
    rendered = rendered.replace("plugin load ${plugin}",f'plugin load "{plugin}"')
    rendered = rendered.replace("dump medida grains custom/gz", "dump medida grains custom")
    rendered = rendered.replace("/datos/franja_10us.dump.gz", "/datos/franja_10us.dump")
    rendered = rendered.replace("first yes compression_level 1", "first yes flush yes")
    rendered = rendered.replace("variable j loop ${maxblocks}", "variable j loop 620")
    rendered = rendered.replace("variable t0 equal ${now}", "variable t0 equal ${now}\nvariable opening_step equal $(step)")
    monitor = (HERE/"followup.py").relative_to(ROOT)
    follow = f'''if "${{j}} == ${{maxblocks}}" then "print 'PRIMARY_CUTOFF t=$(v_elapsed:%.9f) above=$(v_above)'"
if "${{j}} < ${{maxblocks}}" then "jump SELF flow_next"
shell {sys.executable} -S {monitor} ${{out}} ${{opening_step}} ${{dt}} ${{D}} ${{elapsed}}
include ${{out}}/analysis/followup.in
if "${{follow_stop}} == 1" then "jump SELF finished"
label flow_next
'''
    return rendered.replace("next j\njump SELF flow", follow+"next j\njump SELF flow")


def run_case(config, source, row, expected, deadline):
    row = row.copy()
    start = time.monotonic()
    folder = Path(row["result_path"])
    resources = config["resources"]
    try:
        physical, integration, instrument, output, observation = campaign.components(config,row)
        physical = {**physical, "assignment_seed": int(row["magnetic_assignment_seed"])}
        plugin = ROOT/resources["mix_plugin"]
        exe = ROOT/resources["lammps"]
        folder.mkdir(parents=True)
        for name in ("estados","datos","analysis","logs","dumps"):
            (folder/name).mkdir()
        for key, target in (("placement","placement.in"),("species_input","asignacion.in"),("species_csv","especies.csv")):
            shutil.copy2(row[key],folder/"estados"/target)
        params = campaign.parameters(config,row,folder,plugin)
        params.pop("plugin")
        script = folder/"input.in"
        script.write_text(render(source,row,physical,instrument,output,observation,plugin))
        log = folder/"logs/lammps.log"
        command = [str(exe),"-screen","none","-log",str(log),"-in",str(script)]
        for name,value in params.items():
            command.extend(("-var",name,str(value)))
        m = {**row,"actual_run_id":folder.name,"physical":physical,"integration":integration,
             "instrument":instrument,"output":output,"observation":observation,"D_m":OPENING,"dt_s":DT,
             "crossing_interval_s":.0001,"N_initial":1200,"N_magnetic_initial":600,"derived":campaign.derived(physical),"started_at":utc(),"command":command,"effective_lammps_vars":params}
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
        assert field and all(all(map(math.isfinite, r)) and r[1:]==[float(row["magnetic_Bond"]),0.,0.] for r in field)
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
        strip = folder/"datos/franja_10us.dump"
        with strip.open("rb") as inp, gzip.open(strip.with_suffix(".dump.gz"),"wb",compresslevel=1) as out:
            shutil.copyfileobj(inp,out)
        strip.unlink()
        row["status"] = "ESCAPE" if reason=="UPPER_ESCAPE" else "VALID"
    except (OSError,ValueError,AssertionError,AttributeError,KeyError,subprocess.SubprocessError) as exc:
        row.update(status="BUDGET" if time.time()>=deadline else "FAILED",error=f"{type(exc).__name__}: {exc}")
    row.update(wall_s=round(time.monotonic()-start,2),bytes=campaign.nbytes(folder) if folder.exists() else 0)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hours",type=float,default=7)
    parser.add_argument("--prepare",action="store_true")
    args=parser.parse_args()
    with (HERE/"runner.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        config,source=c01.config_and_source()
        config["output"]["overnight_neck"]={**config["output"]["compact"],"near_dump":True}
        rows=prepare(config)
        if args.prepare:
            return
        clock=HERE/"budget.json"
        if not clock.exists():
            campaign.save_json(clock,dict(started_utc=utc(),cutoff_epoch=time.time()+min(7,args.hours)*3600))
        deadline=json.loads(clock.read_text())["cutoff_epoch"]-300
        runs=HERE/"runs"
        runs.mkdir(exist_ok=True)
        for r in rows:
            if r["status"]=="RUNNING":
                r["status"]="READY"
        for block in range(1,21):
            if time.time()>=deadline:
                break
            items=[r for r in rows if int(r["block"])==block]
            control=items[0]
            pilot=[float(r["wall_s"]) for r in rows if int(r["block"])==1 and r["status"]=="VALID" and r["wall_s"]]
            workers=1 if block==1 else 2 if pilot and statistics.median(pilot)>10 else 1
            with ThreadPoolExecutor(max_workers=workers) as pool:
                queue=[r for r in items if r["status"] not in FINAL]
                while queue and time.time()<deadline:
                    batch=[queue.pop(0) for _ in range(min(workers if control["status"] in {"REUSED","VALID"} else 1,len(queue)))]
                    for r in batch:
                        attempt=int(r["attempt"])+1
                        r.update(status="RUNNING",attempt=attempt,result_path=str(runs/f"{r['planned_run_id']}_try{attempt:02d}"))
                    csv_out(PLAN,rows)
                    futures=[pool.submit(run_case,config,source,r,control["settled_sha256"],deadline) for r in batch]
                    for r,future in zip(batch,futures):
                        r.update(future.result())
                        csv_out(PLAN,rows)
                        with (HERE/"progress.jsonl").open("a") as out:
                            print(json.dumps({**r,"updated":utc()}),file=out)
                        print(utc(),r["planned_run_id"],r["status"],r["wall_s"],r["bytes"],r["error"],flush=True)
                    if control["status"] not in {"VALID","REUSED"}:
                        break
        from analyze import analyze
        analyze(HERE,rows)


if __name__=="__main__":
    main()
