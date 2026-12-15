"""Prepare and execute the authorized M.II matched gradient matrix."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import fcntl
import json
import math
import os
from pathlib import Path
import time

from overnight import HERE, UNIFORM, c01, campaign, csv_out, utc, DT, D, OPENING, OBS
from run_case import run_case

PLAN=HERE/"manifest.csv"
KINDS=(("F","force_only"),("HF","uniform_force"),("S","spatial"))


def controls(config):
    prior=campaign.read_csv(UNIFORM/"manifest.csv")
    indexed={(int(r["block"]),r["condition_id"]):r for r in prior if r["condition_id"] in {"C0","H20"}}
    assert len(indexed)==40
    audit=[]
    for block in range(1,21):
        c,h=(indexed[block,name] for name in ("C0","H20"))
        expected=c["settled_sha256"]
        assert expected and h["settled_sha256"]==expected
        for row in (c,h):
            folder=Path(row["result_path"])
            m=json.loads((folder/"run.json").read_text())
            p={**config["physical"][c01.PROFILE],"assignment_seed":int(c["magnetic_assignment_seed"])}
            assert m["physical"]==p and float(m["D_m"])==OPENING and float(m["dt_s"])==DT
            assert m["observation"]==config["observation"][OBS] and m["crossing_interval_s"]==.0001
            assert campaign.digest(folder/"estados/asentado.dump")==expected
            assert campaign.digest(folder/"estados/placement.in")==campaign.digest(Path(c["placement"]))
            assert campaign.digest(folder/"estados/especies.csv")==campaign.digest(Path(c["species_csv"]))
            assert m["particle_balance_error"]==0
            expected_theta=90 if row["condition_id"]=="H20" else 0
            assert int(m["magnetic_Bond"])==(20 if expected_theta else 0) and int(m.get("field_orientation_deg") or 0)==expected_theta
            audit.append(dict(block=block,condition=row["condition_id"],source=str(folder),settled_sha256=expected,
                              species_sha256=campaign.digest(folder/"estados/especies.csv"),status="REUSED"))
    csv_out(HERE/"controls.csv",audit)
    return indexed


def setup(config):
    reference=controls(config)
    physical=config["physical"][c01.PROFILE]
    alpha=3*(math.pi*D**3/6)/physical["mu0_H_m"]
    mg=campaign.derived(physical)["mass_kg"]*physical["gravity_m_s2"]
    b0=math.sqrt(20*mg*D**4/2/(3*(physical["mu0_H_m"]/(4*math.pi))*alpha**2))
    calibration=[]
    for g in (-.3,.3,-.1,.1):
        force=alpha*g*b0
        calibration.append(dict(G_T_m=g,B0_T=b0,alpha_A_m2_T=alpha,mg_N=mg,force_y_N=force,b_grad=-force/mg))
    csv_out(HERE/"calibration.csv",calibration)
    if PLAN.exists():
        return campaign.read_csv(PLAN)
    rows=[]
    for group,magnitude,blocks in ((1,.3,range(1,11)),(2,.1,range(1,11)),(3,.3,range(11,21)),(4,.1,range(11,21))):
        for block in blocks:
            origin=reference[block,"C0"]
            for prefix,kind in KINDS:
                for g in (-magnitude,magnitude):
                    cond=f"{prefix}_{'m' if g<0 else 'p'}{round(magnitude*100):02d}"
                    force=alpha*g*b0
                    rows.append(dict(stage=group,block=block,condition_id=cond,planned_run_id=f"B{block:02d}_{cond}",
                        mechanical_seed=origin["mechanical_seed"],magnetic_assignment_seed=origin["magnetic_assignment_seed"],
                        opening_m=OPENING,grain_diameter_m=D,field_type=kind,magnetic_Bond=0 if kind=="force_only" else 20,
                        magnetic_Bond_max="",field_orientation_deg=0 if kind=="force_only" else 90,
                        gradient_G_T_m=g if kind=="spatial" else 0,external_Bond_signed=0 if kind=="spatial" else -force/mg,
                        field_frequency_Hz="",field_phase_rad="",equivalent_G_T_m=g,equivalent_force_y_N=force,
                        reference_B0_T=b0,alpha_A_m2_T=alpha,physical_profile_id=c01.PROFILE,
                        integration_profile_id="production_fast_v1",instrument_profile_id=c01.INSTRUMENT,
                        output_profile_id="mii_pilot" if block==1 else "mii_sampled",observation_protocol_id=OBS,
                        placement=origin["placement"],species_input=origin["species_input"],species_csv=origin["species_csv"],
                        expected_settled_sha256=origin["settled_sha256"],status="READY",attempt=0,result_path="",
                        settled_sha256="",wall_s="",bytes="",error=""))
    assert len(rows)==240
    csv_out(PLAN,rows)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare",action="store_true")
    parser.add_argument("--retry-failed",action="store_true")
    args=parser.parse_args()
    with (HERE/"runner.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        config,source=c01.config_and_source()
        config["output"]["mii_pilot"]={**config["output"]["diagnostic"]}
        config["output"]["mii_sampled"]={**config["output"]["diagnostic"],"global_period_s":.05}
        rows=setup(config)
        if args.prepare:
            return
        budget=HERE/"budget.json"
        if not budget.exists():
            campaign.save_json(budget,dict(started_utc=utc(),cutoff_epoch=time.time()+4*3600,analysis_reserve_s=600))
        deadline=json.loads(budget.read_text())["cutoff_epoch"]-600
        runs=HERE/"runs"
        runs.mkdir(exist_ok=True)
        groups=defaultdict(list)
        for row in rows:
            if row["status"]=="RUNNING" or args.retry_failed and row["status"]=="FAILED":
                row["status"]="READY"
            groups[int(row["stage"]),int(row["block"])].append(row)
        for group,members in groups.items():
            if time.time()>=deadline:
                break
            queue=[r for r in members if r["status"]=="READY"]
            pilot=[r for r in rows if int(r["stage"])==1 and int(r["block"])==1 and r["status"] in {"VALID","ESCAPE"}]
            available=len(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else (os.cpu_count() or 1)
            workers=1 if group==(1,1) or not pilot else min(2,max(1,available//2))
            with ThreadPoolExecutor(max_workers=workers) as pool:
                while queue and time.time()<deadline:
                    batch=queue[:workers]
                    queue=queue[workers:]
                    for row in batch:
                        prior_log=Path(row["result_path"])/"logs/lammps.log"
                        if row["result_path"] and prior_log.is_file() and campaign.FINISH.search(prior_log.read_text()):
                            row["status"]="RUNNING"
                            continue
                        attempt=int(row["attempt"])+1
                        row.update(status="RUNNING",attempt=attempt,result_path=str(runs/f"{row['planned_run_id']}_try{attempt:02d}"))
                    csv_out(PLAN,rows)
                    futures={pool.submit(run_case,config,source,row,row["expected_settled_sha256"],deadline):row for row in batch}
                    for future in as_completed(futures):
                        row=futures[future]
                        row.update(future.result())
                        csv_out(PLAN,rows)
                        with (HERE/"progress.jsonl").open("a") as stream:
                            print(json.dumps({**row,"updated":utc()}),file=stream)
                        print(utc(),row["planned_run_id"],row["status"],row["wall_s"],row["bytes"],row["error"],flush=True)
        from analyze_mii import analyze
        analyze(rows)


if __name__=="__main__":
    main()
