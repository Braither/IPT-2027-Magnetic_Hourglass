"""Execute the bounded, matched M.III campaign and retain one result per branch."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import fcntl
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

import numpy as np

HERE=Path(__file__).resolve().parent
U=HERE.parent/"uniform_constant_overnight"
sys.path.insert(0,str(U))
import launch as previous
from launch import ROOT, DT, D, OPENING, OBS, campaign, c01, csv_out, utc
from data import frames, Run
from review_n4 import overlaps

PLAN=HERE/"manifest.csv"
INTERVENTIONS=(("keep",30,0),("half",15,0),("off",0,0),("P01",30,.1),("P1",30,1),("P10",30,10))


def setup(config):
    old=campaign.read_csv(U/"manifest.csv")
    selected={(int(r["block"]),r["condition_id"]):r for r in old if r["condition_id"] in {"C0","H10","H20","H30"}}
    audit=[]
    for (block,condition),row in sorted(selected.items()):
        f=Path(row["result_path"])
        m=json.loads((f/"run.json").read_text())
        control=selected[block,"C0"]
        assert row["status"] in {"REUSED","VALID"} and m["particle_balance_error"]==0
        assert float(m["dt_s"])==DT and float(m["D_m"])==OPENING and m["crossing_interval_s"]==.0001
        assert m["physical"]=={**config["physical"][c01.PROFILE],"assignment_seed":int(control["magnetic_assignment_seed"])}
        assert m["observation"]==config["observation"][OBS]
        assert campaign.digest(f/"estados/asentado.dump")==control["settled_sha256"]
        assert campaign.digest(f/"estados/especies.csv")==campaign.digest(Path(control["species_csv"]))
        assert campaign.digest(f/"estados/placement.in")==campaign.digest(Path(control["placement"]))
        assert int(m["magnetic_Bond"])==(0 if condition=="C0" else int(condition[1:]))
        assert int(m.get("field_orientation_deg") or 0)==(0 if condition=="C0" else 90)
        audit.append(dict(block=block,condition=condition,folder=str(f),settled_sha256=control["settled_sha256"],
                          species_sha256=campaign.digest(f/"estados/especies.csv")))
    csv_out(HERE/"controls.csv",audit)
    known=[r for r in campaign.read_csv(U/"report"/"realizations.csv")
           if r["condition"]=="H30" and r["blocked_at_cut"]=="True"]
    assert len(known)==14
    archived={int(r["block"]):r for r in known}
    csv_out(HERE/"archived_blockages.csv",known)
    if PLAN.exists():
        return campaign.read_csv(PLAN)
    rows=[]
    def add(stage,block,cond,bond,freq,kind="A",intervention=""):
        ref=selected[block,"C0"]
        old_h30=selected[block,"H30"]
        rows.append(dict(stage=stage,block=block,experiment=kind,condition_id=cond,planned_run_id=f"{kind}{block:02d}_{cond}",
            mechanical_seed=ref["mechanical_seed"],magnetic_assignment_seed=ref["magnetic_assignment_seed"],
            opening_m=OPENING,grain_diameter_m=D,field_type="periodic" if freq and kind=="A" else "uniform",
            magnetic_Bond=30 if kind=="B" else bond,magnetic_Bond_max="",
            field_orientation_deg=90,gradient_G_T_m=0,external_Bond_signed=0,
            field_frequency_Hz=freq,field_phase_rad=0,intervention=intervention,post_Bo=bond,
            physical_profile_id=c01.PROFILE,integration_profile_id="production_fast_v1",instrument_profile_id=c01.INSTRUMENT,
            output_profile_id="miii_pilot" if block==1 else "miii_neck",observation_protocol_id=OBS,
            placement=ref["placement"],species_input=ref["species_input"],species_csv=ref["species_csv"],
            expected_settled_sha256=ref["settled_sha256"],archive_final=str(Path(old_h30["result_path"])/"dumps/final.dump"),
            archived_above_2s=archived.get(block,{}).get("primary_above",""),
            status="READY",attempt=0,result_path="",wall_s="",bytes="",error=""))
    for stage,blocks in ((1,range(1,11)),(3,range(11,21))):
        for block in blocks:
            add(stage,block,"H15",15,0)
            for peak in (20,30):
                for f in (1,5,10,25):
                    add(stage,block,f"P{peak}_f{f}",peak,f)
    for block in sorted(archived):
        for name,bond,f in INTERVENTIONS:
            add(2,block,name,bond,f,"B",name)
    rows.sort(key=lambda r:(r["stage"],r["block"]))
    assert len(rows)==264
    csv_out(PLAN,rows)
    return rows


def render(source,row,params,config,physical,instrument,output,observation,plugin,folder):
    src=previous.render(source,row,physical,instrument,output,observation,plugin)
    # Additional high-precision logging uses the same absolute clock as the kernel.
    if row["experiment"]=="A":
        hz=float(row["field_frequency_Hz"])
        phase=f"2*PI*{hz}*v_elapsed"
    else:
        style="magnetic/dipole/mix/time"
        src=src.replace("magnetic/dipole/mix",style)
        arguments="${theta_rad} ${r_cut} ${d} ${m} ${grav}"
        src=src.replace(f"{style} ${{Bo_m}} {arguments}",f"{style} 30 {arguments} {style} 15 {arguments}")
        src=src.replace(f"pair_coeff * * {style} 1.0 0.0",f"pair_coeff * * {style} 1 1.0 0.0\npair_coeff * * {style} 2 1.0 0.0")
        src=src.replace(f"pair_coeff * * {style} deactivate",f"pair_coeff * * {style} 1 deactivate\npair_coeff * * {style} 2 deactivate")
        src=src.replace(f"pair_coeff * * {style} activate",f"pair_coeff * * {style} 1 activate")
        src=src.replace("variable j loop 620","variable j loop 1400")
        src=src.replace("variable bo_applied equal ${Bo_m}","variable intervened internal 0\nvariable ti internal 0\nvariable bo_applied equal 30")
        hz=float(row["field_frequency_Hz"])
        phase=f"v_intervened*2*PI*{hz}*(time-v_ti)"
        lo=src.index('if "${j} == ${maxblocks}"')
        hi=src.index("next j\njump SELF flow",lo)
        name=row["intervention"]
        switch=[]
        if name in ("half","off"):
            switch.append(f"pair_coeff * * {style} 1 deactivate")
            if name=="half":
                switch.append(f"pair_coeff * * {style} 2 activate")
        elif hz:
            switch.append(f"pair_coeff * * {style} 1 periodic {hz} 0 ${{ti}}")
        bond=float(row["post_Bo"])
        expression=f"{bond}*cos(2*PI*{hz}*(time-v_ti))^2" if hz else str(bond)
        pre=(HERE/"prestate.py").relative_to(ROOT)
        monitor_env=str(U.relative_to(ROOT))
        archived=Path(row["archive_final"]).relative_to(ROOT)
        signature=(HERE/"prestates").relative_to(ROOT)
        branch=f'''if "${{j}} != ${{maxblocks}}" then "jump SELF flow_next"
print "PRIMARY_CUTOFF t=$(v_elapsed:%.9f) above=$(v_above)"
write_dump grains custom ${{out}}/estados/pre_intervention.dump id type x y z radius mass vx vy vz omegax omegay omegaz modify sort id
write_dump grains custom ${{out}}/estados/pre_neck.dump id type x y vx vy omegaz modify region cuello_estructura sort id
shell env PYTHONPATH={monitor_env} {sys.executable} -S {pre} ${{out}} {archived} {signature} ${{opening_step}} ${{dt}} ${{D}} ${{above}}
include ${{out}}/analysis/intervene.in
if "${{can_intervene}} == 0" then "variable motivo internal 4" "jump SELF finished"
variable ti internal $(time:%.17g)
variable intervened internal 1
'''+ "\n".join(switch)+f'''
variable bo_applied equal {expression}
print "INTERVENTION time=$(time:%.17g) step=$(step) elapsed=$(v_elapsed:%.12g) Bo={bond:g} f={hz:g} phase=0 above=$(v_above)"
label flow_next
'''
        src=src[:lo]+branch+src[hi:]
    fieldline=next(line for line in src.splitlines() if line.startswith("fix fieldlog "))
    src=src.replace(fieldline,fieldline+f'''
variable phase_angle equal {phase}
fix sync all print 20 "$(step) $(time:%.17g) $(v_elapsed:%.17g) $(v_bo_applied:%.17g) $(v_phase_angle:%.17g)" file ${{out}}/datos/field_clock.dat screen no title "# step absolute_s discharge_s Bo field_phase_rad"
''')
    return src


def validate(folder,row,data,origin,stop):
    raw=np.loadtxt(folder/"datos/field_clock.dat",ndmin=2)
    assert len(raw)>1 and np.isfinite(raw).all() and (np.diff(raw[:,0])<=20).all()
    assert (np.diff(raw[:,0])>=0).all() and abs(raw[-1,2]-stop)<.00011
    absolute,elapsed,bo,phase=raw[:,1:].T
    assert np.max(np.abs(absolute-elapsed-origin))<1e-10
    hz=float(row["field_frequency_Hz"])
    post=float(row["post_Bo"])
    if row["experiment"]=="B":
        phase_expected=np.where(elapsed>2+1e-10,2*np.pi*hz*(elapsed-2),0.)
        expected=np.where(elapsed>2+1e-10,post*np.cos(phase_expected)**2,30.)
        # At the switching step LAMMPS may write both pre-change and post-change samples.
        boundary=np.isclose(elapsed,2,atol=1e-10,rtol=0)
        expected[boundary & np.isclose(bo,post,rtol=0,atol=1e-9)]=post
    else:
        phase_expected=2*np.pi*hz*elapsed
        expected=post*np.cos(phase_expected)**2
    error=float(np.max(np.abs(bo-expected)))
    assert error<1e-8 and np.max(np.abs(phase-phase_expected))<1e-8
    assert np.isfinite(data).all()
    return error


def execute(config,source,row,deadline):
    row=row.copy()
    started=time.monotonic()
    folder=Path(row["result_path"])
    try:
        p,i,ins,o,obs=campaign.components(config,row)
        p={**p,"assignment_seed":int(row["magnetic_assignment_seed"])}
        resources=config["resources"]
        plugin=ROOT/resources["time_plugin" if row["experiment"]=="B" or row["field_type"]=="periodic" else "mix_plugin"]
        folder.mkdir(parents=True)
        for name in ("estados","datos","analysis","logs","dumps"):
            (folder/name).mkdir()
        for col,name in (("placement","placement.in"),("species_input","asignacion.in"),("species_csv","especies.csv")):
            shutil.copy2(row[col],folder/"estados"/name)
        params=campaign.parameters(config,row,folder,plugin)
        params.pop("plugin")
        script=folder/"input.in"
        script.write_text(render(source,row,params,config,p,ins,o,obs,plugin,folder))
        log=folder/"logs/lammps.log"
        command=[str(ROOT/resources["lammps"]),"-screen","none","-log",str(log),"-in",str(script)]
        for k,v in params.items():
            command.extend(("-var",k,str(v)))
        meta={**row,"actual_run_id":folder.name,"N_initial":1200,"N_magnetic_initial":600,"D_m":OPENING,"dt_s":DT,
              "physical":p,"integration":i,"instrument":ins,"output":o,"observation":obs,"effective_lammps_vars":params,
              "crossing_interval_s":.0001,"derived":campaign.derived(p),"started_at":utc(),"plugin_sha256":campaign.digest(plugin)}
        campaign.save_json(folder/"run.json",meta)
        subprocess.run([sys.executable,str(ROOT/resources["geometry"]),"--D",str(OPENING),"--H",str(p["hopper_height_m"]),
                        "--angulo",str(p["semiangle_deg"]),"--salida",str(folder)],cwd=ROOT,check=True)
        with (folder/"logs/console.log").open("w") as out:
            subprocess.run(command,cwd=ROOT,env={**os.environ,"OMP_NUM_THREADS":"1"},stdout=out,stderr=subprocess.STDOUT,
                           timeout=max(.1,deadline-time.time()),check=True)
        raw=log.read_text()
        t,present,above,removed,code=campaign.FINISH.search(raw).groups()
        step,origin=campaign.OPEN.search(raw).groups()
        stop=float(t)
        assert int(present)+int(removed)==1200 and 0<=int(above)<=int(present)
        settled=folder/"estados/asentado.dump"
        assert campaign.digest(settled)==row["expected_settled_sha256"], "Settled state mismatch"
        _,s=next(frames(settled))
        kinds={int(r["id"]):int(r["type"]) for r in campaign.read_csv(folder/"estados/especies.csv")}
        assert dict(zip(s["id"].astype(int),s["type"].astype(int)))==kinds and sum(v==1 for v in kinds.values())==600
        _,final=next(frames(folder/"dumps/final.dump"))
        ids=final["id"].astype(int).tolist()
        assert all(kinds[a]==b for a,b in zip(ids,final["type"].astype(int))) and int((final["y"]>=0).sum())==int(above)
        for f in (folder/"datos").glob("eliminados_*.dump"):
            _,gone=next(frames(f))
            ids.extend(gone["id"].astype(int).tolist())
        assert len(ids)==len(set(ids))==1200 and set(ids)==set(kinds)
        error=validate(folder,row,np.loadtxt(folder/"datos/descarga.dat",ndmin=2),float(origin),stop)
        reason={"0":"HORIZON","1":"EXHAUSTED","3":"UPPER_ESCAPE","4":"NOT_REPRODUCED"}[code]
        meta.update(status="COMPLETED",activation_step=int(step),settling_time_s=float(origin),
                    field_reference_absolute_s=float(origin),observed_time_s=stop,N_above_neck_at_stop=int(above),
                    N_removed=int(removed),termination_reason=reason,particle_balance_error=0,field_max_error=error,
                    settled_sha256=campaign.digest(settled),finished_at=utc())
        pre=folder/"analysis/prestate.json"
        if pre.is_file():
            meta["prestate"]=json.loads(pre.read_text())
        match=re.search(r"^INTERVENTION time=(\S+) step=(\d+) elapsed=(\S+) Bo=(\S+) f=(\S+) phase=0 above=(\d+)",raw,re.M)
        if match:
            meta["intervention_absolute_s"]=float(match[1])
            meta["intervention_step"]=int(match[2])
            assert abs(float(match[3])-2)<1e-9
        if row["experiment"]=="B" and not match and reason=="EXHAUSTED":
            reason="NOT_REPRODUCED"
            meta["termination_reason"]=reason
        if row["experiment"]=="B" and reason not in {"NOT_REPRODUCED","UPPER_ESCAPE"}:
            assert match and meta["prestate"]["paired"] and meta["prestate"]["replay_blocked"]
        campaign.save_json(folder/"run.json",meta)
        with (folder/"analysis/detector.log").open("w") as out:
            subprocess.run([sys.executable,str(ROOT/resources["detector"]),"--carpeta",str(folder),"--dt",str(DT),
                            "--D",str(OPENING),"--pasos-registro","20"],stdout=out,stderr=subprocess.STDOUT,check=True,
                           timeout=max(1,deadline+120-time.time()))
        det=json.loads((folder/"datos/detector.json").read_text())
        assert det["saltos_de_frames"]==0
        if int(row["block"])==1 and row["experiment"]=="A":
            checks=overlaps(Run.load(folder))
            csv_out(folder/"analysis/overlaps.csv",checks)
            assert all(r["max_over_d"] is None or r["max_over_d"]<.10 for r in checks)
        strip=folder/"datos/franja_10us.dump"
        with strip.open("rb") as inp,gzip.open(strip.with_suffix(".dump.gz"),"wb",compresslevel=1) as out:
            shutil.copyfileobj(inp,out)
        strip.unlink()
        row["status"]={"UPPER_ESCAPE":"ESCAPE","NOT_REPRODUCED":"UNMATCHED"}.get(reason,"VALID")
    except (OSError,AssertionError,AttributeError,KeyError,ValueError,TypeError,subprocess.SubprocessError) as exc:
        row.update(status="BUDGET" if time.time()>=deadline else "FAILED",error=f"{type(exc).__name__}: {exc}")
    row.update(wall_s=round(time.monotonic()-started,2),bytes=campaign.nbytes(folder) if folder.exists() else 0)
    return row


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--prepare",action="store_true")
    parser.add_argument("--retry-failed",action="store_true")
    args=parser.parse_args()
    with (HERE/"runner.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        config,source=c01.config_and_source()
        config["output"]["miii_pilot"]={**config["output"]["diagnostic"]}
        config["output"]["miii_neck"]={**config["output"]["compact"],"near_dump":True}
        rows=setup(config)
        if args.prepare:
            return
        budget=HERE/"budget.json"
        if not budget.exists():
            campaign.save_json(budget,dict(started_utc=utc(),cutoff_epoch=time.time()+4*3600,analysis_reserve_s=600))
        deadline=json.loads(budget.read_text())["cutoff_epoch"]-600
        for name in ("runs","prestates"):
            (HERE/name).mkdir(exist_ok=True)
        groups=defaultdict(list)
        for r in rows:
            if r["status"]=="RUNNING" or args.retry_failed and r["status"]=="FAILED":
                r["status"]="READY"
            groups[int(r["stage"]),int(r["block"])].append(r)
        for group,members in groups.items():
            queue=[r for r in members if r["status"]=="READY"]
            if time.time()>=deadline: break
            # Serialize the first block and each continuation until its baseline is pinned.
            workers=1 if group==(1,1) else min(2,max(1,(os.cpu_count() or 1)//2))
            with ThreadPoolExecutor(max_workers=workers) as pool:
                while queue and time.time()<deadline:
                    n=1 if queue[0]["intervention"]=="keep" else workers
                    batch,queue=queue[:n],queue[n:]
                    for r in batch:
                        attempt=int(r["attempt"])+1
                        r.update(status="RUNNING",attempt=attempt,result_path=str(HERE/"runs"/f"{r['planned_run_id']}_try{attempt:02d}"))
                    csv_out(PLAN,rows)
                    waits={pool.submit(execute,config,source,r,deadline):r for r in batch}
                    for f in as_completed(waits):
                        r=waits[f]
                        r.update(f.result())
                        with (HERE/"progress.jsonl").open("a") as s:
                            print(json.dumps({**r,"updated":utc()}),file=s)
                        print(utc(),r["planned_run_id"],r["status"],r["wall_s"],r["bytes"],r["error"],flush=True)
                    if batch[0]["intervention"]=="keep" and batch[0]["status"]=="UNMATCHED":
                        for r in queue:
                            r.update(status="UNMATCHED",error="Continuation did not reproduce an eligible blocked state")
                        queue=[]
                    csv_out(PLAN,rows)
        from analyze_miii import analyze
        analyze(rows)


if __name__=="__main__":
    main()
