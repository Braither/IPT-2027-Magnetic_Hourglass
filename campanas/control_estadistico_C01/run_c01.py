"""Run the authorized 50-realization C0.1 matrix, with a verification batch."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
from random import Random
import sys
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
sys.path.insert(0,str(HERE.parent/"clogging_flow_01"))
import run_cases as archive

campaign = archive.campaign
sys.path.insert(0,str(campaign.ROOT/"simulacion/scripts/instrumentation"))
from data import Run, final_balance, write_csv, write_json
from events import load_crossings
from measure import field_checks
from review_n4 import overlaps

PLAN=HERE/"campaign_manifest.csv"
PREP=HERE/"preparation"
PROFILE="c01_seeded_lattice_v1"
INSTRUMENT="c01_cross100us_v1"
REUSE="PA01_D4_seed2026_dt5us_try01"
APERTURES=(3.5,3.75,4.,4.125,4.25,4.375,4.5,4.75,5.,6.)
SEEDS=((2026,73026),(2051,73151),(2052,73152),(2053,73153),(2054,73154))
VERIFY={(3.5,2026),(4.125,2026),(6.,2026)}


def config_and_source():
    config,_=archive.settings()
    inherited=config["physical"][archive.PHYSICAL[4]]
    config["physical"][PROFILE]={**inherited}
    config["instrument"][INSTRUMENT]={**config["instrument"]["instrument_fine_v1"],"crossing_period_s":1e-4,
                                       "global_period_s":.001,"local_period_s":.001,"field_period_s":.001}
    source=(campaign.ROOT/config["resources"]["source_input"]).read_text()
    activation="pair_coeff * * magnetic/dipole/mix activate"
    if source.count(activation)!=1:
        raise ValueError("Expected one magnetic activation command")
    source=source.replace(activation,"# The magnetic sub-style stays deactivated throughout C0.1.")
    return config,source


def placement(d, dd, seed, ymax):
    # Reproduce the F13/PA01 seeded preparation and extend it to the full aperture grid.
    spacing=1.04*d
    jitter=.012*d
    rng=Random(seed)
    points=[]
    level=0
    while (y:=.5*d+2*jitter+level*spacing*math.sqrt(3)/2)<=ymax-jitter:
        for col in range(-50,51):
            x=(col+(level%2)/2)*spacing
            if abs(x)<=dd*d/2+y*math.tan(math.pi/6)-d/(2*math.cos(math.pi/6))-3*jitter:
                points.append((x+rng.uniform(-jitter,jitter),y+rng.uniform(-jitter,jitter)))
        level+=1
    centers=rng.sample(points,1200)
    for i,(x,y) in enumerate(centers):
        assert y>=d/2 and abs(x)<=dd*d/2+y*math.tan(math.pi/6)-d/(2*math.cos(math.pi/6))
        assert all((x-xx)**2+(y-yy)**2>=d*d for xx,yy in centers[:i])
    return f"# Nonoverlapping seeded placements for the D/d = {dd:g} hopper.\n"+"".join(
        f"create_atoms 1 single {x:.17g} {y:.17g} 0 units box\n" for x,y in centers)


def species(config, seed):
    if seed==73026:
        return tuple(campaign.ROOT/config["resources"][key] for key in ("type_map","species_csv"))
    prefix=PREP/f"species_{seed}"
    source,table=prefix.with_suffix(".in"),prefix.with_suffix(".csv")
    magnetic=set(Random(seed).sample(range(1,1201),600))
    source.write_text("# Species labels do not change mechanical grain properties.\n"+"".join(
        f"set atom {i} type 2\n" for i in range(1,1201) if i not in magnetic))
    write_csv(table,[{"id":i,"type":1 if i in magnetic else 2,
                      "magnetizable":"true" if i in magnetic else "false"} for i in range(1,1201)])
    return source,table


def prepare(config, source):
    if PLAN.exists():
        return
    PREP.mkdir(exist_ok=True)
    production=HERE.parent/"production_p11"
    original=campaign.read_csv(production/"manifest.csv")
    controls=[r for r in campaign.read_csv(production/"archive_inventory.csv")+original
              if r["field_type"]=="none" and r["status"]=="COMPLETED"]
    compatible=next(r for r in controls if r["actual_run_id"]==REUSE)
    prior=Run.load(campaign.ROOT/compatible["result_path"])
    physical=config["physical"][PROFILE]
    assert prior.metadata["physical"]==physical
    assert prior.dt==5e-6 and prior.opening/prior.diameter==4
    assert prior.initial==1200 and prior.metadata["observation"]==config["observation"][archive.screen.OBSERVATION]
    assert prior.metadata["field_type"]=="none" and float(prior.metadata["magnetic_Bond"])==0
    assert prior.metadata["engine"]["sha256"]==campaign.digest(campaign.ROOT/config["resources"]["lammps"])
    assert prior.metadata["plugin"]["sha256"]==campaign.digest(campaign.ROOT/config["resources"]["mix_plugin"])
    audit=[]
    for row in controls:
        details=json.loads((campaign.ROOT/row["result_path"]/"run.json").read_text())
        same=row["actual_run_id"]==REUSE
        reason=("Exact placement, species and mechanical protocol. Replay crossing strip at 100 µs." if same else
                "Historical only. Different opening, preparation, seed pairing, or DEM step.")
        audit.append({**row,"decision":"REUSED_REPROCESS" if same else "HISTORICAL",
                      "reason":reason,"observed_s":details.get("observed_time_s"),
                      "initial_sha256":details.get("placement_sha256"),"settled_sha256":details.get("settled_sha256"),
                      "species_sha256":details.get("species_sha256")})
    historical=campaign.ROOT/"simulacion/resultados"
    for name in ("referencia_2d","referencia_2d_E50MPa","paso4_beverloo","paso5_microatascos","T3_M_instrumentacion"):
        if (historical/name).exists():
            audit.append({"archive":name,"result_path":str((historical/name).relative_to(campaign.ROOT)),
                          "decision":"HISTORICAL_COLLECTION","reason":"Earlier geometry, grain size, or instrumentation studies retained as independent references."})
    write_csv(HERE/"reuse_audit.csv",audit)
    rows=[]
    for i,dd in enumerate(APERTURES,1):
        hashes=set()
        for seed,assignment in SEEDS:
            ident=f"C{i:03d}_D{dd:g}_seed{seed}_dt5us"
            name=ident.replace(".","p")
            chosen=PREP/f"{name}.in"
            chosen.write_text(placement(.000575,dd,seed,physical["fill_y_m"][1]))
            digest=campaign.digest(chosen)
            assert digest not in hashes
            hashes.add(digest)
            src,table=species(config,assignment)
            reuse=dd==4 and seed==2026
            if reuse:
                assert digest==prior.metadata["placement_sha256"]
                assert campaign.digest(table)==prior.metadata["species_sha256"]
            verify=(dd,seed) in VERIFY
            profile="visual" if verify else "diagnostic"
            row={**compatible,"campaign_name":"control_estadistico_C01","condition_id":f"C{i:03d}","campaign_stage":"C0.1",
                 "planned_run_id":name,"experimental_block":"C0","experimental_purpose":"Zero-field aperture comparison",
                 "priority":0 if verify or reuse else 1,"mechanical_seed":seed,"magnetic_assignment_seed":assignment,
                 "opening_m":dd*.000575,"opening_over_d":dd,"preparation_id":f"lattice_D{dd:g}_seed{seed}",
                 "species_assignment_id":f"1200_f50_seed{assignment}","matched_control_id":"","matched_resolution_group_id":"",
                 "physical_profile_id":PROFILE,"instrument_profile_id":INSTRUMENT,"output_profile_id":profile,
                 "crossing_sampling_interval_s":.0001,"save_full_trajectory":"YES" if verify else "NO",
                 "status":"REUSED" if reuse else "READY","quality_status":"ANALYSIS_PENDING" if reuse else "PENDING",
                 "actual_run_id":REUSE if reuse else "","result_path":compatible["result_path"] if reuse else "",
                 "termination_reason":prior.outcome if reuse else "","attempt_count":0,"wall_time_s":"","storage_bytes":"",
                 "started_at":"","finished_at":"","reused_run_id":REUSE if reuse else "",
                 "initial_sha256":digest,"species_sha256":campaign.digest(table),"settled_sha256":"",
                 "placement_file":str(chosen.relative_to(campaign.ROOT)),"species_input":str(src.relative_to(campaign.ROOT)),
                 "species_file":str(table.relative_to(campaign.ROOT)),"validation_run":str(verify)}
            campaign.parameters(config,row,HERE,Path(config["resources"]["mix_plugin"]))
            campaign.render_input(source,row,*[config[s][row[k]] for s,k in (
                ("physical","physical_profile_id"),("instrument","instrument_profile_id"),("output","output_profile_id"),
                ("observation","observation_protocol_id"))])
            rows.append(row)
    assert len(rows)==50 and sum(r["status"]=="REUSED" for r in rows)==1
    campaign.write_csv(PLAN,sorted(rows,key=lambda r:(r["priority"],r["condition_id"],r["mechanical_seed"])))


def validate(row):
    run=Run.load(campaign.ROOT/row["result_path"])
    metadata=run.metadata
    assert metadata["field_type"]=="none" and run.dt==5e-6 and run.initial==1200 and run.diameter==.000575
    assert not metadata.get("analysis_error")
    assert metadata["placement_sha256"]==row["initial_sha256"]
    assert metadata["species_sha256"]==row["species_sha256"]
    state_hash=campaign.digest(run.folder/"estados/asentado.dump")
    if metadata.get("settled_sha256"):
        assert metadata["settled_sha256"]==state_hash
    if row["status"]!="REUSED":
        script=(run.folder/"input.in").read_text()
        assert "magnetic/dipole/mix deactivate" in script and "magnetic/dipole/mix activate" not in script
    field=run.field_log()
    assert field is not None and all(not field[k].any() for k in ("bond","gradient_T_m","external_bond"))
    balance=final_balance(run)
    crossings=load_crossings(run)
    net=sum(1 if e["direction"]=="descendente" else -1 for e in crossings if e["in_opening"]=="True")
    assert 0<=net<=1200
    if run.outcome=="EXHAUSTED":
        assert balance["final_above"]==0 and metadata.get("discharge_time_s") is not None
    if run.outcome=="HORIZON":
        assert abs(run.stop-2)<1e-8 and balance["final_above"]>0
    if row["validation_run"]=="True":
        checks=overlaps(run)
        assert checks and all(r["max_over_d"] is None or r["max_over_d"]<=.02 for r in checks), checks
        write_csv(HERE/"validation"/f"{run.ident}_overlaps.csv",checks)
    return run,balance,crossings


def validate_and_progress(rows,row):
    run,balance,crossings=validate(row)
    row["verified_settled_sha256"]=campaign.digest(run.folder/"estados/asentado.dump")
    assert not any(r is not row and r["verified_settled_sha256"]==row["verified_settled_sha256"] for r in rows)
    row["quality_status"]="VERIFIED"
    campaign.write_csv(PLAN,rows)
    progress=HERE/"progress.csv"
    past=campaign.read_csv(progress) if progress.exists() else []
    if not any(r["run_id"]==run.ident for r in past):
        past.append({"run_id":run.ident,"D_over_d":row["opening_over_d"],"seed":row["mechanical_seed"],
                     "outcome":run.outcome,"remaining":balance["final_above"],"crossing_records":len(crossings),
                     "verified_at_utc":datetime.now(timezone.utc).isoformat()})
        campaign.write_csv(progress,past)
    print(f"VERIFIED {run.ident} {run.outcome} remaining={balance['final_above']}",flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",action="store_true")
    parser.add_argument("--retry-interrupted",action="store_true")
    args=parser.parse_args()
    config,source=config_and_source()
    prepare(config,source)
    if not args.run:
        return
    (HERE/"runs").mkdir(exist_ok=True)
    (HERE/"validation").mkdir(exist_ok=True)
    runner=SimpleNamespace(plugin_dir=None,lammps=None,operador=None,computador=None)
    from c01_analysis import analyze, finalize
    with campaign.lock_plan():
        rows=campaign.read_csv(PLAN)
        for row in rows:
            if row["status"]=="READY" or args.retry_interrupted and row["status"]=="INTERRUPTED":
                config["physical"][PROFILE]["assignment_seed"]=int(row["magnetic_assignment_seed"])
                campaign.run_row(config,rows,row,runner,source,plan_path=PLAN,runs_directory=HERE/"runs",
                                 species_files=tuple(campaign.ROOT/row[x] for x in ("species_input","species_file")),
                                 placement=campaign.ROOT/row["placement_file"])
            if row["status"] not in {"COMPLETED","REUSED"}:
                raise RuntimeError(f"Check {row['planned_run_id']} before continuing: {row['status']}")
            if row["quality_status"]!="VERIFIED":
                validate_and_progress(rows,row)
            analyze(row,HERE)
        finalize(HERE)


if __name__=="__main__":
    main()
