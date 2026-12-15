"""Inspect or run the campaign. The default mode reads the plan."""
from __future__ import annotations

import argparse
from contextlib import contextmanager
import csv
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import socket
import statistics
import subprocess
import sys
import time
import tomllib

from inputs.parametrizar import plugin_key, render_input
from whole_flow import write_whole_flow

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PLAN = HERE/"plan_simulaciones.csv"
PROFILES = ("production_fast_v1", "production_precision_v1", "reference_fine_v1")
DT_TAGS = dict(zip(PROFILES, ("5", "1", "0p2")))
PURPOSES = {
    "A": "Field strength, orientation, and flow controls",
    "B": "Prescribed force, dipoles, and spatial variation",
    "C": "Frequency and amplitude at matched mean magnetic Bond number",
}
STATUSES = {"PLANNED","BLOCKED","READY","RUNNING","COMPLETED","FAILED",
            "INTERRUPTED","REUSED","EXCLUDED","CANCELLED"}
APPROVED = {"ACCEPTED_FOR_OBSERVABLES","RESTRICTED"}
FINISH = re.compile(r"^FIN_DESCARGA t=(\S+) N=(\d+) N_sobre=(\d+) eliminados=(\d+) motivo=(\d+)",re.M)
OPEN = re.compile(r"^FIELD_ACTIVATED step=(\d+) time=(\S+)",re.M)


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    temp = path.with_name(path.name+".tmp")
    with temp.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temp.replace(path)


def save_json(path, data):
    temp = path.with_name(path.name+".tmp")
    temp.write_text(json.dumps(data,ensure_ascii=False,indent=2)+"\n")
    temp.replace(path)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def nbytes(folder):
    return sum(f.stat().st_size for f in folder.rglob("*") if f.is_file())


def derived(physical):
    d = physical["grain_diameter_m"]
    volume = math.pi*d**3/6
    mass = physical["density_kg_m3"]*volume
    gravity = physical["gravity_m_s2"]
    mu0 = physical["mu0_H_m"]
    alpha = 3*volume/mu0
    bo = physical["spatial_Bond_origin"]
    b0 = math.sqrt(.5*bo*mass*gravity*d**4/(3*(mu0/(4*math.pi))*alpha**2))
    return {"mass_kg":mass,"inertia_kg_m2":.4*mass*(d/2)**2,
            "tg_s":math.sqrt(d/gravity),"cutoff_m":d*physical["cutoff_d"],
            "alpha_A_m2_T":alpha,"B0_T":b0}


def is_yes(row, field):
    return row[field]=="YES"


def fmt_id(condition, seed, integration):
    tags = {"none":"C0","uniform":("H" if condition.get("theta")==90 else "V")+str(condition.get("bo",0)),
            "force_only":"F"+("down" if condition.get("equivalent_gradient",0)<0 else "up"),
            "uniform_force":"H10F"+("down" if condition.get("equivalent_gradient",0)<0 else "up"),
            "spatial":"G"+("m" if condition.get("gradient",0)<0 else "p")+str(abs(condition.get("gradient",0))).replace(".","p"),
            "periodic":f"P{condition.get('bo_max')}_F{condition.get('frequency')}"}
    aperture = str(condition["dd"]).replace(".","p")
    return f"{condition['id']}_D{aperture}_{tags[condition['field']]}_f50_seed{seed}_dt{DT_TAGS[integration]}us"


def historical(config, row, folder, master):
    run = json.loads((folder/"run.json").read_text())
    args = run["command"]
    values = {args[i+1]:args[i+2] for i,x in enumerate(args[:-2]) if x=="-var"}
    p = config["physical"][row["physical_profile_id"]]
    obs = config["observation"][row["observation_protocol_id"]]
    eq = {"D":row["opening_m"],"d":row["grain_diameter_m"],"semilla":row["mechanical_seed"],
          "semilla_extra":p["extra_fill_seed"],"N":p["N_initial"],"E":p["young_Pa"],
          "m":derived(p)["mass_kg"],"cutoff_ratio":p["cutoff_d"],"dt":row["dt_s"],
          "Bo_m":row["magnetic_Bond"],"full":0,"registro_dt":row["crossing_sampling_interval_s"],
          "fill_ymin":p["fill_y_m"][0],"fill_ymax":p["fill_y_m"][1]}
    if row["field_orientation_deg"]!="":
        eq["theta_deg"]=row["field_orientation_deg"]
    if any(not math.isclose(float(values.get(k,"nan")),float(v),rel_tol=1e-11) for k,v in eq.items()):
        raise ValueError(f"Referencia incompatible {folder}")
    assignment = ROOT/values["type_map"]
    if digest(assignment)!=digest(ROOT/config["resources"]["type_map"]):
        raise ValueError(f"Mapa de tipos incompatible {folder}")
    base_input = ROOT/config["resources"]["source_input"]
    past_input = folder/"caso.in"
    expected = [s for s in base_input.read_text().splitlines()
                if not s.startswith(("dump traj ","dump_modify traj "))]
    if past_input.read_text().splitlines()!=expected:
        raise ValueError(f"Cambió el input histórico. Revisar {folder}")
    if not (run["status"]=="complete" and run["termination_code"]==1
            and run["discharge_time_s"]<=obs["horizon_s"] and run["particle_balance_error"]==0
            and run["N_above_neck_at_stop"]<obs["exhaustion_above_lt"]):
        raise ValueError(f"Cierre histórico incompatible {folder}")
    files = ("datos/franja_10us.dump.gz","datos/eventos_cruce.csv","datos/primeros_cruces.csv",
             "datos/descarga.dat","datos/detector.json","estados/asentado.dump","dumps/final.dump")
    if not all((folder/name).is_file() for name in files):
        raise ValueError(f"Evidencia incompleta en {folder}")
    relative = folder.relative_to(ROOT).as_posix()
    # Estas corridas recientes aún no figuran en el registro histórico.
    actual = next((m["run_id"] for m in master if m["run_path"]==relative),f"OPT_{row['planned_run_id']}")
    return {"status":"REUSED","reused_run_id":actual,"actual_run_id":actual,
            "wall_time_s":run["wall_time_s"],"storage_bytes":nbytes(folder),"result_path":relative,
            "quality_status":"AVAILABLE_PENDING_NUMERICAL_QA","termination_reason":"EXHAUSTED",
            "notes":"Referencia fina de cruces a 10 µs. La franja permite diagnóstico local común; la trayectoria global histórica no se registró."}


def build_plan(config):
    design = config["design"]
    physical = config["physical"][design["physical"]]
    m = derived(physical)
    master=read_csv(ROOT/config["resources"]["master_registry"])
    cases={c["id"]:c for c in design["conditions"]}
    rows=[]
    for case in design["conditions"]:
        for seed in design["seeds"]:
            stage=case.get("consolidation","") if seed in design["consolidation_seeds"] else ""
            for profile in PROFILES if stage else PROFILES[:1]:
                planned=fmt_id(case,seed,profile)
                control=fmt_id(cases[case["control"]],seed,profile) if "control" in case else ""
                tag=str(case["dd"]).replace(".","p")
                external=-m["alpha_A_m2_T"]*case["equivalent_gradient"]*m["B0_T"]/(m["mass_kg"]*physical["gravity_m_s2"]) if "equivalent_gradient" in case else ""
                output = "diagnostic" if stage or (seed==design["diagnostic_seed"] and case["id"] in design["diagnostic_cases"]) else "compact"
                if seed==design["visual_seed"] and case["id"] in design["visual_cases"]:
                    output="visual"
                instrument=design["consolidation_instrument"] if stage else design["production_instrument"]
                row=dict(planned_run_id=planned,condition_id=case["id"],campaign_stage="CONSOLIDATION" if stage else "P1",
                         consolidation_stage=stage,experimental_block=case["id"][0],
                         experimental_purpose=PURPOSES[case["id"][0]],priority=int(stage[1]) if stage else 4,
                         belongs_to_consolidation="YES" if stage else "NO",
                         belongs_to_production="YES" if profile==PROFILES[0] else "NO",
                         preparation_id=f"D{tag}_seed{seed}",species_assignment_id=f"N1200_f50_seed{physical['assignment_seed']}",
                         matched_control_id=control,matched_resolution_group_id=f"{case['id']}_D{tag}_seed{seed}",
                         physical_profile_id=design["physical"],integration_profile_id=profile,
                         instrument_profile_id=instrument,output_profile_id=output,observation_protocol_id=design["observation"],
                         N_initial=physical["N_initial"],N_magnetic_initial=physical["N_magnetic_initial"],
                         magnetic_fraction=physical["N_magnetic_initial"]/physical["N_initial"],
                         grain_diameter_m=physical["grain_diameter_m"],opening_m=case["dd"]*physical["grain_diameter_m"],
                         opening_over_d=case["dd"],mechanical_seed=seed,magnetic_assignment_seed=physical["assignment_seed"],
                         field_type=case["field"],magnetic_Bond=case.get("bo",""),magnetic_Bond_max=case.get("bo_max",""),
                         magnetic_Bond_mean=case["bo_max"]/2 if "bo_max" in case else case.get("bo",""),
                         field_orientation_deg=case.get("theta",""),gradient_G_T_m=case.get("gradient",""),
                         force_equivalent_G_T_m=case.get("equivalent_gradient",""),external_Bond_signed=external,
                         external_force_y_N=-external*m["mass_kg"]*physical["gravity_m_s2"] if external!="" else "",
                         field_frequency_Hz=case.get("frequency",""),dipolar_frequency_Hz=2*case["frequency"] if "frequency" in case else "",
                         field_phase_rad=case.get("phase",""),dt_s=config["integration"][profile]["dt_s"],
                         crossing_sampling_interval_s=config["instrument"][instrument]["crossing_period_s"],
                         observation_horizon_s=config["observation"][design["observation"]]["horizon_s"],
                         save_full_trajectory="YES" if config["output"][output]["save_full_trajectory"] else "NO",
                         status="PLANNED" if stage else "BLOCKED",
                         blocked_reason="" if stage else "Awaiting numerical and measurement validation and profile approval",
                         assigned_operator="",assigned_computer="",assigned_os="",actual_run_id="",reused_run_id="",
                         attempt_count=0,started_at="",finished_at="",wall_time_s="",storage_bytes="",result_path="",
                         quality_status="PENDING",termination_reason="",notes="",previous_actual_run_id="",
                         previous_result_path="",previous_observation_protocol_id="",previous_grains_above_opening="")
                if (design["observation"]==design["reuse_observation"] and seed==design["reuse_seed"]
                        and case["id"] in design["reuse_cases"] and profile in design["reuse_source_steps"]):
                    folder=ROOT/config["resources"]["temporal_study"]/f"semilla{seed}"/design["reuse_source_steps"][profile]/design["reuse_cases"][case["id"]]
                    row.update(historical(config,row,folder,master))
                rows.append(row)
    return sorted(rows,key=lambda r:(r["priority"],r["condition_id"],r["mechanical_seed"],PROFILES.index(r["integration_profile_id"])))


def step_count(period, dt):
    steps = round(period/dt)
    if steps <= 0 or not math.isclose(steps*dt,period,rel_tol=1e-10):
        raise ValueError(f"La cadencia de {period:g} s no es múltiplo de {dt:g} s")
    return steps


def components(config,row):
    return tuple(config[part][row[key]] for part,key in (
        ("physical","physical_profile_id"),("integration","integration_profile_id"),
        ("instrument","instrument_profile_id"),("output","output_profile_id"),
        ("observation","observation_protocol_id")))


def parameters(config,row,folder,plugin):
    physical,integration,instrument,output,observation = components(config,row)
    dt = integration["dt_s"]
    m = derived(physical)
    visual = output.get("global_period_s",.002)
    for period in (instrument["crossing_period_s"],instrument["global_period_s"],
                   instrument["field_period_s"],instrument["local_period_s"],visual,
                   observation["flow_block_s"],observation["settle_window_s"],observation["horizon_s"]):
        step_count(period,dt)
    params = dict(out=folder.relative_to(ROOT).as_posix(),plugin=str(plugin),
                dt=dt,E=physical["young_Pa"],D=row["opening_m"],d=row["grain_diameter_m"],
                m=m["mass_kg"],cutoff_ratio=physical["cutoff_d"],semilla=row["mechanical_seed"],
                semilla_extra=physical["extra_fill_seed"],N=physical["N_initial"],full=0,
                type_map=(folder/"estados/asignacion.in").relative_to(ROOT).as_posix(),
                fill_ymin=physical["fill_y_m"][0],fill_ymax=physical["fill_y_m"][1],
                Bo_m=row["magnetic_Bond_max"] or row["magnetic_Bond"] or 0,
                theta_deg=row["field_orientation_deg"] or 0,G=row["gradient_G_T_m"] or 0,
                b_grad=row["external_Bond_signed"] or 0,frequency=row["field_frequency_Hz"] or 0,
                phase=row["field_phase_rad"] or 0,registro_dt=instrument["crossing_period_s"],
                visual_dt=visual,near_step=step_count(instrument["local_period_s"],dt) if output["near_dump"] else 0,
                global_period=instrument["global_period_s"],field_period=instrument["field_period_s"],
                flow_block=observation["flow_block_s"],settle_window=observation["settle_window_s"],
                settle_samples=step_count(observation["settle_window_s"],instrument["global_period_s"])+1,
                settle_windows=observation["settle_windows_max"],settle_max_Kstar=observation["settle_max_Kstar"],
                maxblocks=step_count(observation["horizon_s"],observation["flow_block_s"]),
                exhaustion=observation["exhaustion_above_lt"],collector_y=observation["collector_y_m"])
    if "upper_escape_y_m" in observation:
        params["upper_escape_y"]=observation["upper_escape_y_m"]
    return params


def validate(config,rows,source):
    species=read_csv(ROOT/config["resources"]["species_csv"])
    physical=config["physical"][config["design"]["physical"]]
    counts=Counter(r["type"] for r in species)
    assert {int(r["id"]) for r in species}==set(range(1,physical["N_initial"]+1))
    assert counts=={"1":physical["N_magnetic_initial"],"2":physical["N_initial"]-physical["N_magnetic_initial"]}
    ids={r["planned_run_id"] for r in rows}
    assert len(ids)==len(rows)==132
    by_id={r["planned_run_id"]:r for r in rows}
    production=[r for r in rows if is_yes(r,"belongs_to_production")]
    consolidation=[r for r in rows if is_yes(r,"belongs_to_consolidation")]
    assert len(production)==100 and len(consolidation)==48
    assert len(set(r["planned_run_id"] for r in production)&set(r["planned_run_id"] for r in consolidation))==16
    assert Counter(r["experimental_block"] for r in production)=={"A":35,"B":40,"C":25}
    assert Counter(r["consolidation_stage"] for r in consolidation)=={"N1":12,"N2":12,"N3":24}
    assert Counter(r["integration_profile_id"] for r in consolidation)==dict.fromkeys(PROFILES,16)
    assert sum(r["campaign_stage"]=="P1" for r in rows)==84
    for c in config["design"]["conditions"]:
        assert {int(r["mechanical_seed"]) for r in production if r["condition_id"]==c["id"]}==set(config["design"]["seeds"])
    groups={}
    for row in consolidation:
        groups.setdefault(row["matched_resolution_group_id"],set()).add(row["integration_profile_id"])
    assert len(groups)==16 and all(p==set(PROFILES) for p in groups.values())
    for row in rows:
        assert row["status"] in STATUSES
        p,i,q,o,h=components(config,row)
        assert math.isclose(float(row["opening_m"]),float(row["opening_over_d"])*p["grain_diameter_m"])
        assert float(row["grain_diameter_m"])==p["grain_diameter_m"]
        assert float(row["dt_s"])==i["dt_s"]
        assert float(row["crossing_sampling_interval_s"])==q["crossing_period_s"]
        assert float(row["observation_horizon_s"])==h["horizon_s"]
        if row["status"]=="REUSED":
            assert (ROOT/row["result_path"]/"run.json").is_file()
        if row["matched_control_id"]:
            control=by_id[row["matched_control_id"]]
            assert all(control[k]==row[k] for k in ("preparation_id","species_assignment_id","dt_s"))
        if row["field_type"]=="periodic":
            assert float(row["dipolar_frequency_Hz"])==2*float(row["field_frequency_Hz"])
            assert float(row["magnetic_Bond_mean"])==float(row["magnetic_Bond_max"])/2
            assert float(control["magnetic_Bond"])==float(row["magnetic_Bond_mean"])
        if row["external_Bond_signed"]:
            force=float(row["external_force_y_N"])
            gradient=float(row["force_equivalent_G_T_m"])
            assert math.copysign(1,force)==math.copysign(1,gradient)
            assert math.isclose(-force/(derived(p)["mass_kg"]*p["gravity_m_s2"]),float(row["external_Bond_signed"]))
        if row["gradient_G_T_m"]:
            assert abs(float(row["gradient_G_T_m"]))==.1 and float(row["magnetic_Bond"])==p["spatial_Bond_origin"]
        key=plugin_key(row)
        plugin=Path(config["resources"][key])
        parameters(config,row,HERE/"corridas"/"comprobacion",plugin)
        rendered=render_input(source,row,p,q,o,h)
        assert "jamcheck" not in rendered and "${maxblocks}" in rendered
    for key, value in config["resources"].items():
        if key!="engine_version" and not (ROOT/value).exists():
            if key in ("lammps","mix_plugin","spatial_plugin","time_plugin"):
                print(f"Recurso binario local no encontrado: {value}. Configurar una ruta compatible al ejecutar.",file=sys.stderr)
            else:
                raise FileNotFoundError(value)


def historical_coverage(config,row):
    folder=ROOT/row["result_path"]
    if not all((folder/name).is_file() for name in ("run.json","datos/primeros_cruces.csv","datos/descarga.dat")):
        return None
    run=json.loads((folder/"run.json").read_text())
    physical,_,_,_,observation=components(config,row)
    stop=run["discharge_time_s"]
    times=sorted(float(e["time_s"]) for e in read_csv(folder/"datos/primeros_cruces.csv")
                 if 0<=float(e["time_s"])<=stop)
    threshold=max(observation["pause_thresholds_tg"])*derived(physical)["tg_s"]
    gaps=[end-start for start,end in zip([0,*times],times)]
    terminal_gap=stop-(times[-1] if times else 0)
    resumed=any(gap>=threshold for gap in gaps)
    # Estas referencias tienen final por agotamiento y series globales completas.
    with (folder/"datos/descarga.dat").open() as stream:
        populations=[int(line.split()[2]) for line in stream if line.strip() and not line.startswith("#")]
    first,last=observation["collective_fraction_edges"][0],observation["collective_fraction_edges"][-1]
    enters=next((i for i,n in enumerate(populations) if n<=first*physical["N_initial"]),None)
    return {"prolonged_pause":resumed or terminal_gap>=threshold,"resumed":resumed,
            "right_censored":terminal_gap>=threshold,
            "collective_window_complete":enters is not None and any(
                n<=last*physical["N_initial"] for n in populations[enters+1:])}


def state_text(config,rows):
    master=read_csv(ROOT/config["resources"]["master_registry"])
    master_index={m["run_id"]:m for m in master}
    c=[r for r in rows if is_yes(r,"belongs_to_consolidation")]
    p=[r for r in rows if is_yes(r,"belongs_to_production")]
    good={"REUSED","COMPLETED"}
    pending=[r for r in rows if r["status"] not in good|{"CANCELLED","EXCLUDED"}]
    tally=Counter(r["status"] for r in rows)
    a=config["acceptance"]
    all_groups={r["matched_resolution_group_id"] for r in c}
    ready_groups={g for g in all_groups if all(r["status"] in good for r in c if r["matched_resolution_group_id"]==g)}
    lines=["# Statistical campaign 01 status","",
           "Counts are generated from the plan and central registry with `ejecutar_campana.py --refresh-status`.",
           "Each 5 µs consolidation row also counts toward production.","",
           f"**{len(rows)}** unique rows, **{len(pending)}** pending runs, and **{tally['REUSED']}** reused references under the active protocol.",
           "", "## Consolidation","",
           "| DEM step | Planned | Reused | Newly completed | Pending |",
           "|---|---:|---:|---:|---:|"]
    for label,group in [(f"{DT_TAGS[k].replace('p','.')} µs",[r for r in c if r["integration_profile_id"]==k]) for k in PROFILES]+[("Total",c)]:
        counts=Counter(r["status"] for r in group)
        lines.append(f"| {label} | {len(group)} | {counts['REUSED']} | {counts['COMPLETED']} | {sum(r in pending for r in group)} |")
    lines+=["",f"Groups with all three step sizes available **{len(ready_groups)}/{len(all_groups)}**.",
            "The pilot recovered first-crossing counts and flow rates from the same trajectories at 10 µs and 1 ms. The 100 µs comparison and sensitivity of velocities, returns, pauses, and full-discharge timing are pending.",
            "","| Profile | Decision |","|---|---|"]
    for key in (*PROFILES,*config["instrument"]):
        lines.append(f"| `{key}` | {a[key]} |")
    observed = ", ".join(a["accepted_fast_observables"]) or "pending"
    conditions = ", ".join(a["accepted_fast_conditions"]) or "pending"
    instruments = ", ".join(a["accepted_instrument_profiles"]) or "pending"
    instrumental = ", ".join(a["accepted_instrument_observables"]) or "pending"
    lines.extend(["",f"Approved 5 µs observables and conditions {observed} / {conditions}.",
                  f"Approved measurement profiles and observables {instruments} / {instrumental}."])
    lines += ["", "## Production", "",
             "| Block | Planned | Available | QA passed | Accepted | Pending runs |",
             "|---|---:|---:|---:|---:|---:|"]
    for label,group in [(b,[r for r in p if r["experimental_block"]==b]) for b in "ABC"]+[("Total",p)]:
        available=[r for r in group if r["status"] in good]
        quality=[r for r in available if r["quality_status"] in {"PASSED","SCIENTIFIC_ACCEPTED"}]
        accepted=[r for r in quality if r["quality_status"]=="SCIENTIFIC_ACCEPTED"]
        lines.append(f"| {label} | {len(group)} | {len(available)} | {len(quality)} | {len(accepted)} | {sum(r in pending for r in group)} |")
    lines += ["",f"Blocked P1 rows **{sum(r['campaign_stage']=='P1' and r['status']=='BLOCKED' for r in rows)}**.",
              "Acceptance is recorded by condition and observable.",
              "","## Resources","",
              "| Step | Runs timed | Total wall time (s) | Mean (s) | Median (s) | Wall s per simulated discharge s | Observed storage (MB) |",
              "|---|---:|---:|---:|---:|---:|---:|"]
    for k in PROFILES:
        kept=[r for r in rows if r["integration_profile_id"]==k and r["status"] in good]
        times=[float(r["wall_time_s"]) for r in kept if r["wall_time_s"]!=""]
        size=sum(int(r["storage_bytes"]) for r in kept if r["storage_bytes"]!="")
        mean=f"{statistics.mean(times):.2f}" if times else "—"
        median=f"{statistics.median(times):.2f}" if times else "—"
        timing=[]
        for r in kept:
            if r["wall_time_s"] and r["result_path"]:
                metadata=ROOT/r["result_path"]/"run.json"
                if metadata.is_file():
                    run=json.loads(metadata.read_text())
                    duration=run.get("observed_time_s",run.get("discharge_time_s"))
                    if duration and float(duration)>0:
                        timing.append((float(r["wall_time_s"]),float(duration)))
        rate=f"{sum(w for w,_ in timing)/sum(t for _,t in timing):.2f}" if timing else "—"
        lines.append(f"| {DT_TAGS[k].replace('p','.')} µs | {len(times)} | {sum(times):.2f} | {mean} | {median} | {rate} | {size/1e6:.2f} |")
    lines.extend(["","| Storage profile | Pending runs | Observed storage (MB) |","|---|---:|---:|"])
    for key in config["output"]:
        selected=[r for r in rows if r["output_profile_id"]==key]
        pending_count=sum(r in pending for r in selected)
        storage=sum(int(r["storage_bytes"]) for r in selected if r["storage_bytes"]!="")
        lines.append(f"| {key} | {pending_count} | {storage/1e6:.2f} |")
    budgets=config["budget"]
    for mode in ("ordinary","horizon"):
        amounts=[sum(budgets[f"wall_s_{tag}_{mode}"][i]*sum(r["integration_profile_id"]==k for r in pending)
                     for tag,k in zip(("fast","precision","fine"),PROFILES))/3600 for i in (0,1)]
        label="full discharge" if mode=="ordinary" else "the 2 s horizon"
        lines.append(f"\nSerial budget if all pending runs reach {label}: **{amounts[0]:.2f}–{amounts[1]:.2f} h**.")
    sizes=[sum(budgets[f"storage_MB_{r['output_profile_id']}"][i] for r in pending)/1000 for i in (0,1)]
    lines += [f"\nEstimated storage for pending runs **{sizes[0]:.2f}–{sizes[1]:.2f} GB**.",
              "The budget uses legacy pilot timings. Stopping at zero grains above the opening may increase time and storage.",
              "", "## Statistical coverage at 5 µs","",
              "| Condition | Planned | Available | Full discharges | Pauses ≥ 50 t_g | Resumptions | Right-censored discharges | Failures | Complete 85–30% windows |",
              "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for ident in sorted({r["condition_id"] for r in p}):
        group=[r for r in p if r["condition_id"]==ident]
        available=[r for r in group if r["status"] in good]
        metrics=[]
        for r in available:
            a=ROOT/r["result_path"]/"analysis"/"cobertura.json"
            if a.is_file():
                metrics.append(json.loads(a.read_text()))
            elif r["status"]=="REUSED":
                coverage=historical_coverage(config,r)
                if coverage is not None:
                    metrics.append(coverage)
        def observed(key):
            if available and len(metrics)==len(available) and all(key in x for x in metrics):
                return str(sum(bool(x[key]) for x in metrics))
            return "—"
        lines.append(f"| {ident} | {len(group)} | {len(available)} | {sum(r['termination_reason']=='EXHAUSTED' for r in available)} | {observed('prolonged_pause')} | {observed('resumed')} | {sum(r['termination_reason']=='HORIZON' for r in available)} | {sum(r['status'] in {'FAILED','INTERRUPTED'} for r in group)} | {observed('collective_window_complete')} |")
    links=sum(r["actual_run_id"] in master_index for r in rows if r["actual_run_id"])
    lines += ["",f"Active runs already linked to the central registry **{links}**.",
              "A dash indicates pending coverage. Previous-protocol evidence is linked in the plan.",
              ""]
    return "\n".join(lines)


def runtime_path(override, candidate):
    path = Path(override or ROOT/candidate).expanduser().resolve(strict=True)
    if not path.is_file():
        raise ValueError(f"Resource is not a file: {path}")
    return path


@contextmanager
def lock_plan():
    lock=HERE/".plan_en_ejecucion"
    try:
        lock.mkdir()
    except FileExistsError:
        raise SystemExit("The local plan has an active writer or an unfinished shutdown. Check the attempt before clearing the lock.")
    try:
        (lock/"propietario.txt").write_text(f"{socket.gethostname()} PID {os.getpid()}\n")
        yield
    finally:
        (lock/"propietario.txt").unlink(missing_ok=True)
        lock.rmdir()


def export_for_registry(config,folder,record):
    master=read_csv(ROOT/config["resources"]["master_registry"])
    extra=("planned_run_id","actual_run_id","physical_profile_id","integration_profile_id","instrument_profile_id",
           "output_profile_id","observation_protocol_id","matched_resolution_group_id",
           "matched_control_id","started_at","finished_at","assigned_computer","assigned_operator",
           "assigned_os","storage_bytes","quality_status","discharge_completed","discharge_right_censored",
           "discharge_time_s","discharge_time_lower_s","discharge_time_upper_s")
    values={key:"" for key in (*master[0],*extra)}
    values.update({k:record.get(k,"") for k in extra})
    rel=folder.relative_to(ROOT).as_posix()
    values.update(run_id=record["actual_run_id"],campaign=record.get("campaign_name",HERE.name),mechanical_seed=record["mechanical_seed"],
                  magnetic_seed=record["magnetic_assignment_seed"],D=record["opening_m"],
                  D_over_d=record["opening_over_d"],f=record["magnetic_fraction"],Bo_m=record["magnetic_Bond"],
                  theta_B=record["field_orientation_deg"],N_initial=record["N_initial"],
                  N_magnetic=record["N_magnetic_initial"],b_grad=record["external_Bond_signed"],
                  field_type=record["field_type"],gradient_T_per_m=record["gradient_G_T_m"],
                  temporal_protocol=f"cos², {record['field_frequency_Hz']} Hz" if record["field_type"]=="periodic" else "",
                  source_metadata=rel+"/run.json",input_file=rel+"/input.in",plugin_path=record["plugin"]["path"],
                  run_path=rel,status_audit=record["status"],dt_s=record["dt_s"],
                  runtime_wall_s=record["wall_time_s"],observation_time=record.get("observed_time_s",""),
                  settling_time_s=record.get("settling_time_s",""),N_remaining=record.get("N_above_neck_at_stop",""),
                  settled_sha256=record.get("settled_sha256",""),contact_histories_verified="NO",
                  final_state=record.get("termination_reason",""),
                  event_file=rel+"/datos/eventos_cruce.csv" if (folder/"datos/eventos_cruce.csv").is_file() else "",
                  dump_file=rel+"/datos/franja_10us.dump.gz" if (folder/"datos/franja_10us.dump.gz").is_file() else "")
    write_csv(folder/"analysis/registro_para_incorporar.csv",[values])


def discharge_timing(folder,record):
    """Bracket terminal emptying with population samples and check the last crossing."""
    samples=[]
    with (folder/"datos/descarga.dat").open() as stream:
        for line in stream:
            if line.strip() and not line.startswith("#"):
                t,_,above,*_=line.split()
                samples.append((float(t),int(above)))
    if not samples or samples[-1][1]!=0:
        raise ValueError("The population series does not confirm the empty opening.")
    last_occupied=next((i for i in reversed(range(len(samples))) if samples[i][1]>0),None)
    if last_occupied is None:
        raise ValueError("The population series has no occupied sample.")
    lower=samples[last_occupied][0]
    upper=samples[last_occupied+1][0]
    events=read_csv(folder/"datos/eventos_cruce.csv")
    through=[e for e in events if e["in_opening"]=="True"]
    descents=[float(e["time_s"]) for e in through if e["direction"]=="descendente"]
    ascents=sum(e["direction"]=="ascendente" for e in through)
    last=max(descents,default=None)
    interval=float(record["crossing_interval_s"])
    crossing_checks=(len(descents)-ascents==int(record["N_initial"])
                     and last is not None and lower-interval<=last<=upper+interval)
    return {"discharge_time_lower_s":lower,"discharge_time_upper_s":upper,
            "discharge_time_s":last if crossing_checks else None,
            "last_measured_downward_crossing_s":last,"net_opening_crossings":len(descents)-ascents}


def run_row(config,rows,row,args,source,*,plan_path=PLAN,runs_directory=HERE/"corridas",
            species_files=None,placement=None):
    resources=config["resources"]
    physical,integration,instrument,output,observation=components(config,row)
    candidate=resources[plugin_key(row)]
    override=Path(args.plugin_dir)/Path(candidate).name if args.plugin_dir else None
    plugin=runtime_path(override,candidate)
    executable=runtime_path(args.lammps or os.environ.get("IPT_LAMMPS"),resources["lammps"])
    attempt=int(row["attempt_count"] or 0)+1
    while (folder:=runs_directory/f"{row['planned_run_id']}_try{attempt:02d}").exists():
        attempt+=1
    folder.mkdir()
    for name in ("logs","datos","dumps","estados","analysis"):
        (folder/name).mkdir()
    species_input,species_csv=species_files or (ROOT/resources["type_map"],ROOT/resources["species_csv"])
    shutil.copy2(species_input,folder/"estados/asignacion.in")
    shutil.copy2(species_csv,folder/"estados/especies.csv")
    if physical.get("prepared_placements"):
        if placement is None:
            raise ValueError("This preparation requires a placement file.")
        shutil.copy2(placement,folder/"estados/placement.in")
    script=folder/"input.in"
    rendered=render_input(source,row,physical,instrument,output,observation)
    plugin_input=plugin.relative_to(ROOT) if plugin.is_relative_to(ROOT) else plugin
    # LAMMPS does not expand variables inside a quoted filename.
    script.write_text(rendered.replace("plugin load ${plugin}",f'plugin load "{plugin_input}"',1))
    log=folder/"logs/lammps.log"
    params=parameters(config,row,folder,plugin)
    params.pop("plugin")
    command=[str(executable),"-screen","none","-log",str(log),"-in",str(script)]
    for key,value in params.items():
        command.extend(("-var",key,str(value)))
    previous=row["actual_run_id"] or row.get("previous_actual_run_id","")
    row.update(status="RUNNING",actual_run_id=folder.name,attempt_count=str(attempt),
               result_path=folder.relative_to(ROOT).as_posix(),started_at=datetime.now(timezone.utc).isoformat(),
               finished_at="",wall_time_s="",storage_bytes="",quality_status="PENDING",termination_reason="",
               assigned_operator=args.operador or row["assigned_operator"] or os.environ.get("USER",""),
               assigned_computer=args.computador or socket.gethostname(),assigned_os=platform.platform())
    record={**row,"retry_of":previous,"physical":physical,"integration":integration,
            "instrument":instrument,"output":output,"observation":observation,
            "D_m":float(row["opening_m"]),"crossing_interval_s":instrument["crossing_period_s"],
            "effective_lammps_vars":params,"derived":derived(physical),"command":command,
            "engine":{"path":str(executable),"sha256":digest(executable),"reference_version":resources["engine_version"]},
            "plugin":{"path":str(plugin),"sha256":digest(plugin)},
            "input_sha256":digest(script),"species_sha256":digest(folder/"estados/especies.csv")}
    if physical.get("prepared_placements"):
        record["placement_sha256"]=digest(folder/"estados/placement.in")
    save_json(folder/"run.json",record)
    write_csv(plan_path,rows)
    start=time.monotonic()
    result=None
    final_status="FAILED"
    reason="TECHNICAL_FAILURE"
    quality="PENDING"
    try:
        subprocess.run([sys.executable,str(ROOT/resources["geometry"]),"--D",row["opening_m"],
                        "--H",str(physical["hopper_height_m"]),"--angulo",str(physical["semiangle_deg"]),
                        "--salida",str(folder)],cwd=ROOT,check=True)
        env={**os.environ,"OMP_NUM_THREADS":str(integration["omp_threads"])}
        with (folder/"logs/console.log").open("w") as out:
            result=subprocess.run(command,cwd=ROOT,env=env,stdout=out,stderr=subprocess.STDOUT)
        raw=log.read_text(errors="replace") if log.exists() else ""
        finish,opened=FINISH.search(raw),OPEN.search(raw)
        record["return_code"]=result.returncode
        record["engine_log_version"]=next((l for l in raw.splitlines() if l.startswith("LAMMPS (")),"")
        if result.returncode or not finish or not opened:
            record["error_excerpt"]=[l for l in raw.splitlines() if l.startswith("ERROR")][-8:]
            if "Lost atoms" in raw or "settling not reached" in raw or "Non-numeric" in raw:
                reason="NUMERICAL_FAILURE"
            if "INSERTION_INCOMPLETE" in raw:
                reason="PREPARATION_INCOMPLETE"
        else:
            t,present,above,removed,finish_code=finish.groups()
            balance=physical["N_initial"]-int(present)-int(removed)
            reason={"0":"HORIZON","1":"EXHAUSTED","3":"UPPER_ESCAPE"}.get(finish_code,"UNEXPECTED_TERMINATION")
            zero_above=int(above)==0
            valid_finish=(finish_code=="0" and int(above)>=observation["exhaustion_above_lt"]
                          or finish_code=="1" and int(above)<observation["exhaustion_above_lt"]
                          or finish_code=="3" and "upper_escape_y_m" in observation and not zero_above)
            if balance:
                reason="PARTICLE_BALANCE_FAILURE"
            elif not valid_finish:
                reason="UNEXPECTED_TERMINATION"
            final_status="COMPLETED" if valid_finish and balance==0 else "FAILED"
            quality="ANALYSIS_PENDING" if final_status=="COMPLETED" else "FAILED"
            record.update(observed_time_s=float(t),settling_time_s=float(opened[2]),
                          activation_step=int(opened[1]),N_above_neck_at_stop=int(above),
                          N_present_at_stop=int(present),N_removed=int(removed),particle_balance_error=balance,
                          discharge_completed=final_status=="COMPLETED" and zero_above,
                          discharge_right_censored=final_status=="COMPLETED" and not zero_above)
            settled=folder/"estados/asentado.dump"
            if settled.is_file():
                record["settled_sha256"]=digest(settled)
    except KeyboardInterrupt:
        final_status,reason="INTERRUPTED","TECHNICAL_INTERRUPTION"
    except (OSError,subprocess.SubprocessError) as exc:
        record["error_excerpt"]=[str(exc)]
    finally:
        row.update(status=final_status,termination_reason=reason,quality_status=quality,
                   finished_at=datetime.now(timezone.utc).isoformat(),wall_time_s=f"{time.monotonic()-start:.6f}")
        record.update(row)
        save_json(folder/"run.json",record)
        if final_status=="COMPLETED":
            try:
                with (folder/"analysis/detector.log").open("w") as out:
                    subprocess.run([sys.executable,str(ROOT/resources["detector"]),"--carpeta",str(folder),
                                    "--dt",str(params["dt"]),"--D",row["opening_m"],
                                    "--pasos-registro",str(step_count(params["registro_dt"],params["dt"]))],
                                   cwd=ROOT,stdout=out,stderr=subprocess.STDOUT,check=True)
                row["quality_status"]="BASIC_BALANCE_CHECKED"
                if record["discharge_completed"]:
                    record.update(discharge_timing(folder,record))
                write_whole_flow(folder,record["observed_time_s"])
            except (subprocess.SubprocessError,OSError,ValueError,KeyboardInterrupt) as exc:
                record["analysis_error"]=str(exc)
        row["storage_bytes"]=str(nbytes(folder))
        record.update(row)
        save_json(folder/"run.json",record)
        export_for_registry(config,folder,record)
        row["storage_bytes"]=str(nbytes(folder))
        record["storage_bytes"]=row["storage_bytes"]
        save_json(folder/"run.json",record)
        write_csv(plan_path,rows)
        if plan_path==PLAN:
            (HERE/"ESTADO_CAMPAÑA.md").write_text(state_text(config,rows))
    print(f"{row['planned_run_id']} {final_status} {reason}",flush=True)
    if final_status=="INTERRUPTED":
        raise SystemExit(130)


def select(rows,args):
    if args.id:
        missing=set(args.id)-{r["planned_run_id"] for r in rows}
        if missing:
            raise ValueError(f"Unknown IDs: {', '.join(sorted(missing))}")
    return [
        r for r in rows
        if (not args.id or r["planned_run_id"] in args.id)
        and (not args.bloque or r["experimental_block"]==args.bloque)
        and (not args.condicion or r["condition_id"]==args.condicion)
        and (not args.semilla or int(r["mechanical_seed"])==args.semilla)
        and (args.paso_us is None or math.isclose(float(r["dt_s"])*1e6,args.paso_us))
        and (not args.estado or r["status"]==args.estado)
        and (not args.etapa or args.etapa==r["consolidation_stage"] or args.etapa==r["campaign_stage"]
             or args.etapa=="N4" and is_yes(r,"belongs_to_consolidation"))
    ]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group()
    action.add_argument("--plan",action="store_true",help="Read the plan (default)")
    action.add_argument("--create-plan","--generar-plan",dest="generar_plan",action="store_true",help="Create the initial plan")
    action.add_argument("--validate","--validar",dest="validar",action="store_true",help="Check the plan and render inputs in memory")
    action.add_argument("--refresh-status","--actualizar-estado",dest="actualizar_estado",action="store_true",help="Regenerate the campaign status file")
    action.add_argument("--print-input","--ver-input",dest="ver_input",action="store_true",help="Print one rendered LAMMPS input")
    action.add_argument("--run","--ejecutar",dest="ejecutar",action="store_true",help="Run explicitly selected READY rows with --authorize")
    action.add_argument("--show-status","--ver-estado",dest="ver_estado",action="store_true",help="Show the current campaign status")
    parser.add_argument("--stage","--etapa",dest="etapa",choices=("N1","N2","N3","N4","P1","CONSOLIDATION"))
    parser.add_argument("--id",action="append")
    parser.add_argument("--block","--bloque",dest="bloque",choices=("A","B","C"))
    parser.add_argument("--condition","--condicion",dest="condicion")
    parser.add_argument("--seed","--semilla",dest="semilla",type=int)
    parser.add_argument("--step-us","--paso-us",dest="paso_us",type=float)
    parser.add_argument("--status","--estado",dest="estado",choices=sorted(STATUSES))
    parser.add_argument("--json",action="store_true")
    parser.add_argument("--authorize","--autorizar",dest="autorizar",action="store_true")
    parser.add_argument("--operator","--operador",dest="operador")
    parser.add_argument("--computer","--computador",dest="computador")
    parser.add_argument("--lammps")
    parser.add_argument("--plugin-dir")
    args=parser.parse_args()
    config=tomllib.loads((HERE/"perfiles.toml").read_text())
    source=(ROOT/config["resources"]["source_input"]).read_text()
    if args.generar_plan:
        if PLAN.exists():
            parser.error("The plan already exists.")
        rows=build_plan(config)
        validate(config,rows,source)
        write_csv(PLAN,rows)
        print(f"{len(rows)} unique rows.")
        return
    rows=read_csv(PLAN)
    picked=select(rows,args)
    if args.validar:
        validate(config,rows,source)
        print("Plan verified. 132 unique rows, 48 for consolidation and 100 for production, with 16 shared.")
    elif args.actualizar_estado:
        (HERE/"ESTADO_CAMPAÑA.md").write_text(state_text(config,rows))
    elif args.ver_estado:
        print(state_text(config,rows))
    elif args.ver_input:
        if len(picked)!=1:
            parser.error("--print-input must select exactly one ID")
        p,_,q,o,h=components(config,picked[0])
        print(render_input(source,picked[0],p,q,o,h),end="")
    elif args.ejecutar:
        if not args.autorizar or not args.id or not picked:
            parser.error("Provide --authorize and one or more explicit --id values.")
        if args.etapa=="N4" or any(r["status"]!="READY" for r in picked):
            parser.error("Only READY rows can run. N4 is an evaluation stage.")
        a=config["acceptance"]
        for r in picked:
            if r["campaign_stage"]=="P1" and not (
                a[r["integration_profile_id"]] in APPROVED
                and a[r["instrument_profile_id"]] in APPROVED
                and r["condition_id"] in a["accepted_fast_conditions"]
                and r["instrument_profile_id"] in a["accepted_instrument_profiles"]
                and a["accepted_fast_observables"] and a["accepted_instrument_observables"]
            ):
                parser.error(f"Production blocked pending profile approval: {r['planned_run_id']}")
        with lock_plan():
            latest=read_csv(PLAN)
            if latest!=rows:
                parser.error("The plan changed during authorization. Review the selection.")
            for r in picked:
                run_row(config,rows,r,args,source)
    elif args.json:
        print(json.dumps(picked,ensure_ascii=False,indent=2))
    else:
        for r in picked:
            print(f"{r['consolidation_stage'] or r['campaign_stage']:3} {r['status']:10} {r['planned_run_id']}")
        print(f"{len(picked)} rows. {dict(sorted(Counter(r['status'] for r in picked).items()))}")


if __name__=="__main__":
    main()
