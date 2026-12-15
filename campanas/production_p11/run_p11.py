"""Build and execute the authorized P1.1 sweep with the existing campaign runner."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import sys
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"clogging_flow_01"))
sys.path.insert(0,str(HERE.parent))
import ejecutar_campana as campaign
import run_cases as archive
sys.path.insert(0,str(campaign.ROOT/"simulacion/scripts/instrumentation"))

SOURCES = (campaign.PLAN, HERE.parent/"extreme_fields_01/plan.csv",
           HERE.parent/"clogging_flow_01/plan.csv")
PLAN = HERE/"manifest.csv"
RUNS = HERE/"runs"
CHECKS = {"PA01","PB01","PC01"}
BASE = "reloj_d0575_f50_v1"
NARROW = "reloj_d0575_f50_narrow_fill_v1"
D4 = archive.PHYSICAL[4]

A = [(4,bo,theta) for bo,theta in ((0,90),(15,90),(30,90),(10,0),(30,0),(10,90))]
A += [(4.5,bo,theta) for bo,theta in ((2,90),(2,0),(5,90),(5,0),(15,90),(10,0))]
A += [(6,2,90),(6,2,0)]
B = [(6,kind,g) for kind in ("force_only","uniform_force") for g in (-.1,.1)]
B += [(4.5,"spatial",g) for g in (-.1,.1)]
B += [(6,kind,g) for kind in ("force_only","spatial") for g in (-.05,.05)]
C = [(4,30,hz) for hz in (.5,5,10,25,50,200)]
C += [(4.5,20,5),(4.5,20,25),(6,20,5),(6,20,25),(6,20,50),(4,10,10)]


def setup():
    config,_ = archive.settings()
    for label,period in (("p11_general",.0001),("p11_fine",.00001)):
        config["instrument"][label] = {
            **config["instrument"]["instrument_fine_v1"],"field_period_s":.00005,
            "crossing_period_s":period}
    return config


def inventory():
    results=[]
    for path in SOURCES:
        for row in campaign.read_csv(path):
            if row["status"]!="COMPLETED":
                continue
            folder=campaign.ROOT/row["result_path"]
            meta=json.loads((folder/"run.json").read_text())
            results.append({**row,"archive":path.parent.name,"observed_s":meta["observed_time_s"],
                "remaining":meta["N_above_neck_at_stop"],"settled_sha256":meta.get("settled_sha256"),
                "species_sha256":meta.get("species_sha256"),"placement_sha256":meta.get("placement_sha256"),
                "independent_preparation":f'{row["preparation_id"]}/{row["magnetic_assignment_seed"]}',
                "reuse_role":("numerical validation / matched source" if path==campaign.PLAN else "exploratory / matched source"),
                "full_snapshots":bool(list((folder/"dumps").glob("granos.dump*"))),
                "crossings":(folder/"datos/eventos_cruce.csv").exists(),
                "field_series":(folder/"datos/campo.dat").exists(),
                "local_snapshots":bool(list((folder/"datos").glob("cuello*dump*")))})
    return results


def construct(config, old):
    template=campaign.read_csv(campaign.PLAN)[0]
    cases={"A":[(d,"none" if bo==0 else "uniform",bo,theta,0,0) for d,bo,theta in A],
           "B":[(d,kind,0 if kind=="force_only" else 10,90,g,0) for d,kind,g in B],
           "C":[(d,"periodic",bo,90,0,hz) for d,bo,hz in C]}
    results=[]
    for block,conditions in cases.items():
        for i,(d,kind,bo,theta,g,hz) in enumerate(conditions,1):
            ident=f"P{block}{i:02d}"
            physical=D4 if d==4 else NARROW if d==4.5 and block!="A" else archive.screen.NARROW_PHYSICAL if d==4.5 else BASE
            observation=archive.screen.OBSERVATION if physical in (D4,archive.screen.NARROW_PHYSICAL) else config["design"]["observation"]
            fast=config["integration"]["production_fast_v1"]["dt_s"]
            mechanics=config["physical"][physical]
            derived=campaign.derived(mechanics)
            force=g if kind in {"force_only","uniform_force"} else None
            external=(-derived["alpha_A_m2_T"]*force*derived["B0_T"]/(derived["mass_kg"]*mechanics["gravity_m_s2"])
                      if force is not None else "")
            exact=[r for r in old if r["field_type"]==kind and float(r["opening_over_d"])==d
                   and int(r["mechanical_seed"])==2026 and float(r["dt_s"])==fast
                   and r["physical_profile_id"]==physical and r["observation_protocol_id"]==observation
                   and float(r["magnetic_Bond_max"] or r["magnetic_Bond"] or 0)==bo
                   and float(r["field_orientation_deg"] or 0)==(theta if kind not in {"none","force_only"} else 0)
                   and float(r["field_frequency_Hz"] or 0)==hz
                   and float(r["gradient_G_T_m"] or r["force_equivalent_G_T_m"] or 0)==g
                   and float(r["magnetic_fraction"])==.5]
            if exact:
                raise ValueError(f"{ident} duplicates {exact[0]['actual_run_id']}")
            purpose={"A":"Static field strength and orientation","B":"Separate prescribed force from dipolar and spatial effects",
                     "C":"Matched frequency sweep and outlet recovery"}[block]
            row={**template,"campaign_name":"production_p11","planned_run_id":f"{ident}_D{str(d).replace('.','p')}_seed2026_dt5us",
                 "condition_id":ident,"campaign_stage":"P1.1","consolidation_stage":"","experimental_block":block,
                 "experimental_purpose":purpose,"priority":0 if ident in CHECKS else 1,"belongs_to_consolidation":"NO",
                 "physical_profile_id":physical,"preparation_id":f"{physical}_D{d}_seed2026","matched_control_id":"",
                 "matched_resolution_group_id":"","instrument_profile_id":"p11_fine" if ident in CHECKS or block=="C" else "p11_general",
                 "output_profile_id":"visual" if hz>=50 or ident in CHECKS else "diagnostic","observation_protocol_id":observation,
                 "opening_m":d*mechanics["grain_diameter_m"],"opening_over_d":d,"field_type":kind,
                 "magnetic_Bond":"" if kind=="periodic" else bo,"magnetic_Bond_max":bo if kind=="periodic" else "",
                 "magnetic_Bond_mean":bo/2 if kind=="periodic" else bo,
                 "field_orientation_deg":theta if kind not in {"none","force_only"} else "",
                 "gradient_G_T_m":g if kind=="spatial" else "","force_equivalent_G_T_m":force if force is not None else "",
                 "external_Bond_signed":external,
                 "external_force_y_N":-external*derived["mass_kg"]*mechanics["gravity_m_s2"] if external!="" else "",
                 "field_frequency_Hz":hz or "","dipolar_frequency_Hz":2*hz if hz else "","field_phase_rad":0 if hz else "",
                 "dt_s":fast,"crossing_sampling_interval_s":.00001 if ident in CHECKS or block=="C" else .0001,
                 "save_full_trajectory":"YES" if hz>=50 or ident in CHECKS else "NO",
                 "status":"READY","blocked_reason":"","attempt_count":0,"actual_run_id":"","reused_run_id":"",
                 "result_path":"","started_at":"","finished_at":"","wall_time_s":"","storage_bytes":"",
                 "quality_status":"PENDING","termination_reason":"","notes":"","previous_actual_run_id":"",
                 "previous_result_path":"","previous_observation_protocol_id":"","previous_grains_above_opening":""}
            results.append(row)
    controls={(4,"none"):"PA01",(4,"uniform"):"PA02",(4.5,"none"):"A05",
              (4.5,"uniform"):"A06",(6,"none"):"A01",(6,"uniform"):"A03"}
    for row in results:
        d=row["opening_over_d"]
        kind=row["field_type"]
        if kind=="none":
            continue
        control="E01" if row["physical_profile_id"]==archive.screen.NARROW_PHYSICAL else controls[d,"uniform" if kind in {"periodic","spatial","uniform_force"} else "none"]
        if row["condition_id"]=="PC12":
            control="PA01"
        row["matched_control_id"]=control
    assert len(results)==len({r["planned_run_id"] for r in results})==36
    return sorted(results,key=lambda row:(row["priority"],row["condition_id"]))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",action="store_true")
    args=parser.parse_args()
    config=setup()
    source=(campaign.ROOT/config["resources"]["source_input"]).read_text()
    old=inventory()
    if not PLAN.exists():
        rows=construct(config,old)
        for r in rows:
            physical,_,instrument,output,observation=campaign.components(config,r)
            assert physical["dimension"]==2 and physical["N_initial"]==1200 and physical["grain_diameter_m"]==.000575
            campaign.render_input(source,r,physical,instrument,output,observation)
            campaign.parameters(config,r,HERE,Path(config["resources"]["mix_plugin"]))
        from data import write_csv
        write_csv(HERE/"archive_inventory.csv",old)
        campaign.write_csv(PLAN,rows)
    if not args.run:
        return
    sys.path.insert(0,str(campaign.ROOT/"simulacion/scripts/instrumentation"))
    from characterize_p11 import analyze
    RUNS.mkdir(exist_ok=True)
    runner_args=SimpleNamespace(plugin_dir=None,lammps=None,operador=None,computador=None)
    with campaign.lock_plan():
        rows=campaign.read_csv(PLAN)
        for row in rows:
            if row["status"]=="READY":
                campaign.run_row(config,rows,row,runner_args,source,plan_path=PLAN,runs_directory=RUNS,
                                 placement=archive.PLACEMENTS[4] if row["physical_profile_id"]==D4 else None)
            if row["status"]!="COMPLETED" or row["quality_status"]!="BASIC_BALANCE_CHECKED":
                raise RuntimeError(f"Review {row['planned_run_id']} before continuing: {row['status']}")
            analyze(row,HERE,strict=row["condition_id"] in CHECKS)
        from characterize_p11 import finalize
        finalize(HERE)


if __name__=="__main__":
    main()
