"""Run the follow-up clogging and intermittency cases."""

import argparse
from collections import Counter
import math
from pathlib import Path
from random import Random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from extreme_fields_01 import run_extreme_fields as screen

campaign = screen.campaign
PLAN = HERE / "plan.csv"
RUNS = HERE / "runs"
PREP = HERE / "preparation"
PLACEMENTS = {dd: PREP / f"D{dd}_seed2026.in" for dd in (3, 4)}
PHYSICAL = {dd: f"reloj_d0575_f50_D{dd}_prepared_v1" for dd in PLACEMENTS}
# ID, previous case, treatment, D/d, ferromagnetic count, control
CASES = (
    ("F01", "E04", "uniform", 4.5, 600, "E01"),
    ("F05", "E13", "none", 3, 600, ""),
    ("F06", "E13", "uniform", 3, 600, "F05"),
    ("F02", "E13", "periodic", 3, 600, "F06"),
    ("F03", "E13", "periodic", 3, 1200, "F05"),
    ("F04", "E13", "periodic", 3, 300, "F05"),
)
FREQUENCY_CASES = (
    ("F14", 4, "F02", 1), ("F10", 3, "F02", 1),
    ("F13", 4, "F02", 0.1), ("F07", 3, "F02", 0.1),
    ("F11", 3, "F03", 1), ("F12", 3, "F04", 1),
    ("F08", 3, "F03", 0.1), ("F09", 3, "F04", 0.1),
)


def settings():
    config, previous_design = screen.settings()
    for profile in PHYSICAL.values():
        config["physical"][profile] = {**config["physical"][screen.PHYSICAL], "prepared_placements": True}
    return config, previous_design


def write_placement(config, dd):
    physical = config["physical"][PHYSICAL[dd]]
    d = physical["grain_diameter_m"]
    spacing = 1.04*d
    jitter = .012*d
    w = dd*d
    n = physical["N_initial"]
    rng = Random(2026)
    points = []
    level = 0
    while (y := .5*d + 2*jitter + level*spacing*math.sqrt(3)/2) <= physical["fill_y_m"][1]-jitter:
        for col in range(-50,51):
            x = (col+(level%2)/2)*spacing
            if abs(x) <= w/2 + y*math.tan(math.pi/6) - d/(2*math.cos(math.pi/6)) - 3*jitter:
                points.append((x+rng.uniform(-jitter,jitter),y+rng.uniform(-jitter,jitter)))
        level += 1
    centers = rng.sample(points,n)
    for i,(x,y) in enumerate(centers):
        assert y >= d/2 and abs(x) <= w/2+y*math.tan(math.pi/6)-d/(2*math.cos(math.pi/6))
        assert all((x-xx)**2+(y-yy)**2 >= d*d for xx,yy in centers[:i])
    PLACEMENTS[dd].write_text(f"# Nonoverlapping seeded placements for the D/d = {dd} hopper.\n" +
                             "".join(f"create_atoms 1 single {x:.17g} {y:.17g} 0 units box\n" for x,y in centers))


def write_preparation(config):
    write_placement(config, 3)
    physical = config["physical"][PHYSICAL[3]]
    n = physical["N_initial"]
    base = campaign.read_csv(campaign.ROOT / config["resources"]["species_csv"])
    magnetizable = [int(row["id"]) for row in base if row["type"]=="1"]
    subset = set(Random(physical["assignment_seed"]).sample(magnetizable,300))
    for count, ids in ((300,subset),(1200,set(range(1,n+1)))):
        filename = PREP / f"species_{count}"
        records=[{"id":i,"type":1 if i in ids else 2,"magnetizable":"true" if i in ids else "false"}
                 for i in range(1,n+1)]
        campaign.write_csv(filename.with_suffix(".csv"),records)
        filename.with_suffix(".in").write_text("# Magnetic grains start as type 1.\n" +
                                              "".join(f"set atom {i} type 2\n" for i in range(1,n+1) if i not in ids))


def build_plan(config, design):
    previous = {r["condition_id"]:r for r in screen.build_plan(config,design)}
    rows=[]
    for rank,(ident,base,kind,dd,count,control) in enumerate(CASES,1):
        row=previous[base].copy()
        narrow=dd==3
        bo=0 if kind=="none" else 30 if narrow else 15
        prefix=f"{ident}_D3" if narrow else f"{ident}_D4p5"
        tag={"none":"C0","periodic":"P30_F0p01"}.get(kind,"H30" if narrow else "V15")
        fraction=count/1200
        row.update(campaign_name=HERE.name,condition_id=ident,
                   planned_run_id=f"{prefix}_{tag}_f{int(fraction*100)}_seed2026_dt5us",
                   priority=rank,experimental_purpose="Whole-discharge flow, clogging and intermittency",
                   preparation_id="D3_placement_seed2026" if narrow else row["preparation_id"],
                   physical_profile_id=PHYSICAL[3] if narrow else row["physical_profile_id"],
                   species_assignment_id=f"N1200_Nm{count}_seed73026",
                   matched_resolution_group_id=f"{prefix}_seed2026",
                   matched_control_id=control,opening_m=dd*float(row["grain_diameter_m"]),opening_over_d=dd,
                   N_magnetic_initial=count,magnetic_fraction=fraction,field_type=kind,
                   magnetic_Bond="" if kind=="periodic" else bo,magnetic_Bond_max=bo if kind=="periodic" else "",
                   magnetic_Bond_mean=bo/2 if kind=="periodic" else bo,
                   field_orientation_deg="" if kind=="none" else 90 if narrow else 0,
                   field_frequency_Hz=.01 if kind=="periodic" else "",
                   dipolar_frequency_Hz=.02 if kind=="periodic" else "",
                   field_phase_rad=0 if kind=="periodic" else "",
                   notes="Follow-up to E13 or E04. One preparation per setting.")
        rows.append(row)
    planned={r["condition_id"]:r["planned_run_id"] for r in rows}
    planned.update({ident:r["planned_run_id"] for ident,r in previous.items()})
    for row in rows:
        if row["matched_control_id"]:
            row["matched_control_id"]=planned[row["matched_control_id"]]
    return rows


def frequency_plan(config, design):
    baseline = {r["condition_id"]:r for r in build_plan(config, design)}
    rows = []
    for rank,(ident,dd,source,frequency) in enumerate(FREQUENCY_CASES, len(CASES)+1):
        row = baseline[source].copy()
        tag = str(frequency).replace(".","p")
        fraction = round(row["magnetic_fraction"]*100)
        row.update(condition_id=ident,
                   planned_run_id=f"{ident}_D{dd}_P30_F{tag}_f{fraction}_seed2026_dt5us",
                   priority=rank,experimental_purpose="Frequency sensitivity of discharge and flow resumption",
                   preparation_id=f"D{dd}_placement_seed2026",physical_profile_id=PHYSICAL[dd],
                   matched_resolution_group_id=f"{ident}_D{dd}_seed2026",
                   matched_control_id=baseline[source]["planned_run_id"] if dd==3 else "",
                   opening_over_d=dd,opening_m=dd*row["grain_diameter_m"],
                   field_frequency_Hz=frequency,dipolar_frequency_Hz=2*frequency,
                   notes="Matched frequency repeat of the earlier 0.01 Hz case." if dd==3
                   else "D/d = 4 frequency comparison at the reference magnetic fraction.")
        rows.append(row)
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group()
    action.add_argument("--prepare",action="store_true")
    action.add_argument("--prepare-frequency-sweep",action="store_true")
    action.add_argument("--run",action="store_true")
    parser.add_argument("--authorize",action="store_true")
    parser.add_argument("--id",action="append")
    parser.set_defaults(lammps=None,plugin_dir=None,operador=None,computador=None)
    args=parser.parse_args()
    config,design=settings()
    if args.prepare:
        if PLAN.exists():
            parser.error("The follow-up plan already exists.")
        write_preparation(config)
        campaign.write_csv(PLAN,build_plan(config,design))
        return
    rows=campaign.read_csv(PLAN)
    if args.prepare_frequency_sweep:
        additions=frequency_plan(config,design)
        if {r["condition_id"] for r in additions}&{r["condition_id"] for r in rows}:
            parser.error("The frequency sweep already exists in the plan.")
        with campaign.lock_plan():
            if rows!=campaign.read_csv(PLAN):
                parser.error("The plan changed.")
            write_placement(config,4)
            campaign.write_csv(PLAN,rows+additions)
        return
    selected=[row for row in rows if not args.id or row["condition_id"] in args.id]
    if args.id and len(selected)!=len(set(args.id)):
        parser.error("An ID did not match the plan.")
    if not args.run:
        for row in selected:
            print(row["condition_id"],row["status"],row["termination_reason"],row["planned_run_id"])
        print(dict(Counter(row["status"] for row in selected)))
        return
    if not args.authorize or not args.id or any(r["status"]!="READY" for r in selected):
        parser.error("Provide --authorize and explicit READY IDs.")
    source=(campaign.ROOT/config["resources"]["source_input"]).read_text()
    with campaign.lock_plan():
        if rows!=campaign.read_csv(PLAN):
            parser.error("The plan changed.")
        for row in selected:
            count=int(row["N_magnetic_initial"])
            files=None if count==600 else tuple(PREP/f"species_{count}.{suffix}" for suffix in ("in","csv"))
            dd=float(row["opening_over_d"])
            campaign.run_row(config,rows,row,args,source,plan_path=PLAN,runs_directory=RUNS,
                             species_files=files,placement=PLACEMENTS.get(dd))


if __name__=="__main__":
    main()
