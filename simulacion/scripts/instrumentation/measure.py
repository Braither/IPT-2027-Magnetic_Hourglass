"""Postprocess saved runs. This command never launches LAMMPS."""

import argparse
import json
import math
from pathlib import Path
import time

import numpy as np

from data import Run, VERSION, frames, final_balance, read_csv, write_csv, write_json
from events import (DEFAULT_THRESHOLDS, avalanche_distribution, flow_series, gap_analysis,
                    load_crossings, outlet_velocities, population_windows, survival)
from join import probe_steps, synchronize
from magnetic import field_at
from spatial import DEFAULT_REGIONS, Measurements, Region
from temporal import correlations, filters, local_velocity_acf, spectra


def macro_rows(run, signals):
    result=[]
    for i,t in enumerate(signals["time_s"]):
        if not -1e-9<=t<=run.stop+1e-9:
            continue
        field=field_at(run.metadata,float(t))
        n=int(signals["above"][i])
        row={k:float(v[i]) for k,v in signals.items()}
        row.update(time_s=max(float(t),0.),time_star=float(t)/run.tg,mass_above_kg=n*run.mass,
                   height_star=row["ymax_m"]/run.diameter,kt_star=row["kt_J"]/run.energy,
                   kr_star=row["kr_J"]/run.energy,ug_star=row["ug_J"]/run.energy,
                   bond=field.bond,gradient_T_m=field.gradient,theta_deg=math.degrees(field.theta),
                   external_bond=field.external_bond,frequency_Hz=field.frequency,phase_rad=field.wave_phase)
        result.append(row)
    return result


def time_products(run, flow, crossings, width, interventions):
    full=[r for r in flow if r["species"]=="all" and
          math.isclose(r["exposure_s"],flow[0]["exposure_s"],rel_tol=1e-9)]
    time=np.asarray([(r["start_s"]+r["end_s"])/2 for r in full])
    flux=np.asarray([r["net_grains_per_s"] for r in full])
    bond=np.asarray([field_at(run.metadata,t).bond for t in time])
    downs=[float(e["time_s"]) for e in crossings if e["in_opening"]=="True" and e["direction"]=="descendente"]
    windows=filters(time,flux,downs,width)
    for row,b in zip(windows,bond):
        row["bond_at_center"]=b
    corr=correlations(time,flux,flux,"net_flow_grains_s","net_flow_grains_s",.5)
    corr+=correlations(time,bond,flux,"bond","net_flow_grains_s",.5)
    spec=spectra(time,flux,"net_flow_grains_s")+spectra(time,bond,"bond")
    # Include shifts explicitly recorded in metadata or supplied by the analyst.
    changes=[("opening",0.)]+[(f"field_segment_{i}",float(s["start_s"]))
                            for i,s in enumerate(run.metadata.get("field_segments",()),1)]
    changes.extend(interventions)
    responses=[]
    for name,change in changes:
        for i,t in enumerate(time):
            if abs(t-change)<=.5:
                responses.append({"intervention":name,"intervention_s":change,"time_s":t,
                                  "relative_time_s":t-change,"bond":bond[i],"net_grains_s":flux[i]})
    return windows,corr,spec,responses


def pause_survival(intervals):
    result=[]
    for basis in ("downward","first"):
        for threshold in DEFAULT_THRESHOLDS:
            cohort=[(r["duration_s"],r["end_state"]) for r in intervals
                    if r["threshold_tg"]==threshold and r["basis"]==basis and r["is_pause"]
                    and r["boundary"] in {"interior","terminal"}]
            for value in survival(cohort):
                result.append({"basis":basis,"threshold_tg":threshold,**value})
    return result


def microscopy(run, args, intervals, signals, downs):
    measurements=Measurements(run,args.regions,args.cell_d,args.link_d)
    trajectory=run.trajectory()
    if trajectory is None:
        return measurements,{},[]
    period=float(run.metadata["output"]["global_period_s"])
    native=round(period/run.dt)
    if native<=0 or not math.isclose(native*run.dt,period,rel_tol=1e-10):
        raise ValueError("Full dump cadence is inconsistent with the integration step")
    upper=math.floor(run.opening_step+run.stop/run.dt+1.e-5)
    stride=native*args.stride
    regular=set(range(math.ceil(run.opening_step/stride)*stride,upper+1,stride))
    selected=probe_steps(run,intervals,signals,sorted(regular),native,args.event_threshold_tg,args.max_events,downs)
    target={step for phases in selected.values() for step in phases.values() if step is not None}
    for step,frame in frames(trajectory,(regular|target).__contains__):
        measurements.frame(step,frame,field_at(run.metadata,(step-run.opening_step)*run.dt),
                           labelled=step in target,regular=step in regular)
    missing=sorted(regular-{s["step"] for s in measurements.structures})
    return measurements,selected,missing


def compare_engine(run, regional, signals):
    time=signals["time_s"]
    result=[]
    for row in regional:
        if row["region"]!="system" or row["species"]!="all":
            continue
        t=row["time_s"]
        i=int(np.argmin(abs(time-t)))
        if abs(time[i]-t)>1e-8:
            continue
        measures=(("present","N"),("kt_J","kt_J"),("kr_J","kr_J"),("ug_J","gravity_energy_J"))
        for logged,reconstructed in measures:
            value=float(signals[logged][i])
            other=row[reconstructed]
            result.append({"time_s":t,"quantity":logged,"logged":value,"reconstructed":other,
                           "difference":other-value,
                           "same_particle_count":int(signals["present"][i])==row["N"]})
    return result


def field_checks(run):
    logged=run.field_log()
    if logged is None:
        return {"field_log_samples":0}
    fields=[field_at(run.metadata,float(t)) for t in logged["time_s"]]
    return {"field_log_samples":len(fields),
            "field_log_max_bond_error":float(np.max(np.abs(logged["bond"]-[f.bond for f in fields]))),
            "field_log_max_gradient_error_T_m":float(np.max(np.abs(logged["gradient_T_m"]-[f.gradient for f in fields]))),
            "field_log_max_external_bond_error":float(np.max(np.abs(logged["external_bond"]-[f.external_bond for f in fields])))}


def measure(run,args):
    start=time.perf_counter()
    out=args.output/run.ident
    out.mkdir()
    crossings=load_crossings(run)
    flow=flow_series(run,crossings,args.flow_bin_s)
    first,outlet=outlet_velocities(run,crossings)
    intervals,gaps,avalanches=gap_analysis(run,crossings)
    signals=run.measurements()
    downs=[float(e["time_s"]) for e in crossings if e["in_opening"]=="True" and e["direction"]=="descendente"]
    measurements,probes,missing=microscopy(run,args,intervals,signals,downs)
    for interval in intervals:
        if interval["is_pause"]:
            interval["structural_evidence"]="not_selected_for_microscopy" if run.trajectory() else "no_full_snapshot_source"
    samples=synchronize(intervals,probes,measurements.structures,measurements.regional,args.link_d[0])
    comparisons=compare_engine(run,measurements.regional,signals)
    balance=final_balance(run)
    all_flow=[r for r in flow if r["species"]=="all"]
    net=all_flow[-1]["cumulative_net"]
    # Net outlet count and the change in grains above the outlet need not
    # agree when free particles leave the cross-section outside the aperture.
    summary={
        **balance,"run_id":run.ident,"outcome":run.outcome,"exposure_s":run.stop,
        "discharge_time_s":run.metadata.get("discharge_time_s"),
        "first_crossings":len(first),"downward_crossings":sum(r["downward_crossings"] for r in all_flow),
        "upward_crossings":sum(r["upward_crossings"] for r in all_flow),
        "net_crossings":net,"net_discharged_mass_kg":net*run.mass,
        "net_flow_grains_s":net/run.stop,
        "outlet_vs_above_count_residual":run.initial-balance["final_above"]-net,
        "peak_height_m":float(np.max(signals["ymax_m"])),
        "regional_samples":len(measurements.frame_times),
        "recorded_event_probes":sum(r["sampling"]=="full_snapshot" for r in samples),
        **field_checks(run),
    }
    windows,corr,spec,responses=time_products(run,flow,crossings,args.window_s,args.interventions)
    velocity_acf=[r for name,values in measurements.fluctuation_samples.items()
                  for r in local_velocity_acf(values,name,.5)]
    tables={
        "flow_by_species":flow,"outlet_crossings":crossings,"outlet_kinematics":outlet,
        "population_flow_windows":population_windows(run,signals,first),
        "gap_catalog":intervals,"flow_pause_summary":gaps,"avalanches":avalanches,
        "avalanche_ecdf":avalanche_distribution(avalanches),"pause_survival":pause_survival(intervals),
        "event_snapshots":samples,"macroscopic":macro_rows(run,signals),"regional":measurements.regional,
        "velocity_cells":measurements.velocity_cells,"velocity_fluctuation_acf":velocity_acf,
        "distributions":list(measurements.distribution_rows()),"spatial_correlations":list(measurements.correlation_rows()),
        "structures":measurements.structures,"aggregates":measurements.aggregates,
        "sampled_force_edges":measurements.force_edges,"sampled_particle_forces":measurements.particle_forces,
        "flow_windows":windows,"temporal_correlations":corr,"spectra":spec,
        "intervention_response":responses,"engine_crosscheck":comparisons,
    }
    for name,rows in tables.items():
        write_csv(out/f"{name}.csv",rows)
    metadata={"instrument_version":VERSION,"source_folder":str(run.folder),"source_metadata":str(run.source),
              "source_profiles":{key:value for key,value in run.metadata.items() if key.endswith("_profile_id")},
              "source_plugin":run.metadata.get("plugin"),
              "physical":run.metadata["physical"],"instrument":run.metadata["instrument"],
              "magnetic_parameters":{key:run.metadata.get(key) for key in (
                  "field_type","field_orientation_deg","magnetic_Bond","magnetic_Bond_max","gradient_G_T_m",
                  "field_frequency_Hz","field_phase_rad","field_segments","external_Bond_signed")},
              "opening_m":run.opening,"opening_over_d":run.opening/run.diameter,
              "seed":run.metadata["mechanical_seed"],"magnetic_fraction":run.metadata["magnetic_fraction"],
              "species_assignment_seed":run.metadata.get("magnetic_assignment_seed"),
              "n_initial":run.initial,"diameter_m":run.diameter,"gravity_m_s2":run.gravity,
              "integration_step_s":run.dt,"activation_step":run.opening_step,
              "observed_s":run.stop,"scales_SI":{"t_g":run.tg,"v_g":run.speed,"mg":run.force,"mgd":run.energy},
              "regions":[region.__dict__ for region in args.regions],"cell_d":args.cell_d,"link_d":args.link_d,
              "frame_stride":args.stride,"missing_nominal_frame_steps":missing,
              "flow_bin_s":args.flow_bin_s,"moving_window_s":args.window_s,
              "event_threshold_tg":args.event_threshold_tg,"max_structural_events":args.max_events,
              "output_row_counts":{name:len(content) for name,content in tables.items()}}
    write_json(out/"metadata.json",metadata)
    summary["postprocess_s"]=time.perf_counter()-start
    summary["derived_output_bytes"]=sum(f.stat().st_size for f in out.iterdir())
    write_json(out/"summary.json",summary)
    return summary


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--run",type=Path,action="append",required=True)
    cli.add_argument("--metadata",type=Path,help="Explicit canonical adapter for a single historical run")
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--regions-json",type=Path,help="Optional additional regions")
    cli.add_argument("--stride",type=int,default=10,help="Analyze every Nth saved global frame, plus event probes")
    cli.add_argument("--flow-bin-s",type=float,default=.01)
    cli.add_argument("--window-s",type=float,default=.05)
    cli.add_argument("--cell-d",type=float,default=3.)
    cli.add_argument("--link-d",type=float,nargs="+",default=[1.5,2.,2.5])
    cli.add_argument("--event-threshold-tg",type=float,choices=DEFAULT_THRESHOLDS,default=50.)
    cli.add_argument("--max-events",type=int,default=12)
    cli.add_argument("--intervention",action="append",default=[],help="LABEL:SECONDS since opening")
    args=cli.parse_args()
    if args.metadata and len(args.run)!=1:
        cli.error("--metadata must accompany one --run")
    if min(args.stride,args.flow_bin_s,args.window_s,args.cell_d,*args.link_d)<=0 or args.max_events<0:
        cli.error("Sampling, region scales, and connectivity cutoffs must be positive")
    args.interventions=[(part[0],float(part[1])) for x in args.intervention for part in [x.rsplit(":",1)]]
    args.regions=list(DEFAULT_REGIONS)
    if args.regions_json:
        args.regions.extend(Region(**v) for v in json.loads(args.regions_json.read_text()))
    if len({reg.name for reg in args.regions})!=len(args.regions):
        cli.error("Duplicate region name")
    runs=[Run.load(path,args.metadata) for path in args.run]
    if len({run.ident for run in runs})!=len(runs):
        cli.error("Duplicate analysis run ID")
    args.output=args.output.resolve()
    if any(args.output==run.folder or run.folder in args.output.parents for run in runs):
        cli.error("Write derived products outside source-run directories")
    args.output.mkdir(parents=True,exist_ok=False)
    summaries=[]
    for run in runs:
        value=measure(run,args)
        summaries.append(value)
        print(f"{run.ident}: {value['regional_samples']} snapshots, {value['first_crossings']} first crossings, "
              f"{value['postprocess_s']:.2f} s postprocessing",flush=True)
    write_csv(args.output/"runs_summary.csv",summaries)
    episodes=[]
    outcomes=[]
    for run in runs:
        directory=args.output/run.ident
        for item in ("gap_catalog","event_snapshots"):
            path=directory/f"{item}.csv"
            if not path.is_file():
                continue
            rows=read_csv(path)
            if item=="gap_catalog":
                episodes.extend({"run_id":run.ident,**r} for r in rows if r["is_pause"]=="True")
            else:
                outcomes.extend({"run_id":run.ident,**r} for r in rows)
    write_csv(args.output/"event_catalog.csv",episodes,("run_id","event_id","start_s","end_s"))
    write_csv(args.output/"event_snapshot_index.csv",outcomes,("run_id","event_id","phase","sampling"))


if __name__=="__main__":
    main()
