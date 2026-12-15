"""Reproduce the passive review of the six measurement-validation runs."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import json
import time

from data import CAMPAIGN, ROOT, TWO_D, Run, read_csv, write_csv, write_json
from events import load_crossings
from review_events import aggregate_events, bridge_comparison, empirical, event_products
from review_sensitivity import characterize as cross_sensitivity
from review_snapshots import analyze_native, read_native

PILOT=TWO_D/"resultados/measurement_validation_01"


def candidates(pilot_names):
    out=[]
    for plan,label in ((CAMPAIGN/"plan_simulaciones.csv","N stages"),
                       (CAMPAIGN/"extreme_fields_01/plan.csv","Extremes"),
                       (CAMPAIGN/"clogging_flow_01/plan.csv","Clogging and frequency")):
        for row in read_csv(plan):
            if row["status"]!="COMPLETED":
                continue
            source=ROOT/row["result_path"]
            ident=row["actual_run_id"]
            canon={"study":label,"run_id":ident,"source":str(source.relative_to(ROOT)),
                   "in_pilot":ident in pilot_names,"d_over_diameter":row["opening_over_d"],
                   "magnetic_fraction":row["magnetic_fraction"],"seed":row["mechanical_seed"],
                   "dt_s":row["dt_s"],"end_state":row["termination_reason"]}
            try:
                run=Run.load(source)
            except (OSError,ValueError,KeyError) as exc:
                out.append({**canon,"availability":f"adapter_check_required: {exc}"})
                continue
            out.append({**canon,"availability":"full" if run.trajectory() else "macro_only",
                        "observation_s":run.stop,"full_dump":str(run.trajectory().relative_to(ROOT)) if run.trajectory() else "",
                        "crossing_csv":(source/"datos/eventos_cruce.csv").is_file(),
                        "crossing_strip":(source/"datos/franja_10us.dump.gz").is_file(),
                        "neck_dump":(source/"datos/cuello_0p2ms.dump.gz").is_file()})
    return out


def baseline_description(run, summary, prior, catalogue, tallies, regional):
    metadata=run.metadata
    instrument=metadata["instrument"]
    field=metadata["field_type"]
    orientation=float(metadata["field_orientation_deg"] or 0)
    label={0:"vertical",90:"horizontal"}.get(orientation,f"{orientation:g} degrees")
    bond=float(metadata["magnetic_Bond"] or 0)
    peak=float(metadata["magnetic_Bond_max"] or 0)
    desc={"none":"No field","uniform":f"Uniform {label}, Bo = {bond:g}",
          "spatial":f"Spatial, G = {float(metadata['gradient_G_T_m'] or 0):+g} T/m, Bo(origin) = {bond:g}",
          "periodic":f"Periodic {label}, {float(metadata['field_frequency_Hz'] or 0):g} Hz, peak Bo = {peak:g}"}
    variants=Counter(e["end_state"] for e in catalogue)
    row={"run":run.ident.split("_")[0],"run_id":run.ident,"field":desc[field],
         "d_m":run.diameter,"opening_m":run.opening,"D_over_d":run.opening/run.diameter,
         "magnetic_fraction":float(metadata["magnetic_fraction"]),"mechanical_seed":metadata["mechanical_seed"],
         "assignment_seed":metadata["magnetic_assignment_seed"],"initial_N":run.initial,
         "observed_s":run.stop,"full_discharge_s":metadata.get("discharge_time_s"),"end_state":run.outcome,
         "above_end":summary["final_above"],"first_crossings":summary["first_crossings"],"net_crossings":summary["net_crossings"],
         "integration_step_s":run.dt,"crossing_record_s":float(metadata["crossing_interval_s"]),
         "global_record_s":float(instrument["global_period_s"]),"neck_record_s":float(instrument["local_period_s"]),
         "field_record_s":float(instrument["field_period_s"]),"saved_full_record_s":float(metadata["output"]["global_period_s"]),
         "pilot_analysis_frames":summary["regional_samples"],"review_native_frames":sum(r["region"]=="neck" for r in regional),
         "distinct_pauses_any_basis":len(catalogue),"resolved_or_opening":variants["resumed"],
         "terminal_censored":variants["right_censored"],"competing":variants["competing"],
         "matched_active":sum(e["matched_active"] for e in catalogue),"source":str(run.folder.relative_to(ROOT)),
         "pilot_tables":str(prior.relative_to(ROOT)),
         "available_source_files":"; ".join(str(f.relative_to(run.folder)) for f in
             [run.trajectory(), run.folder/"datos/eventos_cruce.csv",run.folder/"datos/descarga.dat",
              run.folder/"datos/campo.dat",run.folder/"datos/cuello_0p2ms.dump.gz",
              run.folder/"dumps/final.dump",run.folder/"run.json"] if f and f.exists())}
    row.update({f"downward_pauses_{r['threshold_tg']:g}tg":r["reported_pauses"]
                for r in tallies if r["basis"]=="downward"})
    return row


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--pilot",type=Path,default=PILOT)
    args=cli.parse_args()
    args.pilot=args.pilot.resolve()
    args.output=args.output.resolve()
    if args.output.is_relative_to(args.pilot) or args.output.is_relative_to(CAMPAIGN):
        cli.error("Use a new directory outside archived results")
    args.output.mkdir(parents=True,exist_ok=False)
    start=time.perf_counter()
    tables=defaultdict(list)
    summary=read_csv(args.pilot/"runs_summary.csv")
    legacy=defaultdict(list)
    for row in read_csv(args.pilot/"event_catalog.csv"):
        legacy[row["run_id"]].append(row)
    for initial in summary:
        ident=initial["run_id"]
        old=args.pilot/ident
        run=Run.load(json.loads((old/"metadata.json").read_text())["source_folder"])
        snaps=read_native(run)
        regional,sizes,bridge=analyze_native(run,snaps)
        crossing=load_crossings(run)
        signals=run.measurements()
        gaps=legacy[ident]
        cat,mic,mac,phase,paired=event_products(run,gaps,regional,signals,crossing)
        distrib,stats,rates,risk,tallies=empirical(run,old,gaps,regional,sizes,crossing)
        cells,occupancy=cross_sensitivity(run,snaps,1000*float(run.metadata["output"]["global_period_s"]))
        joined={"native_regional":regional,"aggregate_sizes":sizes,"bridge_series":bridge,
                "events":cat,"event_microscopic":mic,"event_macroscopic":mac,"event_phase_summary":phase,
                "event_paired":paired,"empirical_distributions":distrib,"empirical_summary":stats,
                "active_intervals":rates,"pause_risk":risk,"pause_counts":tallies,
                "sensitivity":cells,"cell_occupancy":occupancy}
        if bridge:
            _,br=bridge_comparison(run,bridge,cat)
            joined["bridge_comparison"]=br
        for key,rows in joined.items():
            tables[key].extend(rows)
        tables["simulations"].append(baseline_description(run,initial,old,cat,tallies,regional))
        print(f"{ident}: {len(snaps)} native frames, {len(cat)} distinct episodes",flush=True)
    tables["event_aggregates"]=aggregate_events(tables["event_phase_summary"],tables["events"])
    tables["available_runs"]=candidates({row["run_id"] for row in summary})
    for table,rows in tables.items():
        write_csv(args.output/f"{table}.csv",rows)
    write_json(args.output/"review_metadata.json",{"pilot":str(args.pilot.relative_to(ROOT)),
                "instrumentation":"saved 2 ms frames, archived crossing and global series",
                "runtime_s":time.perf_counter()-start,"rows":{key:len(rows) for key,rows in tables.items()}})
    print(f"Completed passive review in {time.perf_counter()-start:.1f} s.",flush=True)


if __name__=="__main__":
    main()
