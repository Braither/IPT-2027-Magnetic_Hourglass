"""Compare the same saved crossing trajectories at 10, 100, and 1000 µs."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import time

import numpy as np

from data import Run, TWO_D, write_csv
from events import gap_analysis, load_crossings, population_windows

import sys
sys.path.insert(0,str(TWO_D/"scripts"))
import detectar_cruces as m1


def summarize(run, native, sample, facts, reference, period, seconds, archive_size):
    first={int(e["particle_id"]):e for e in sample if e["first_crossing"]}
    expected=set(reference)
    common=expected&first.keys()
    dt=np.array([abs(float(first[i]["time_s"])-float(reference[i]["time_s"])) for i in common])
    dx=np.array([abs(float(first[i]["x_cross_m"])-float(reference[i]["x_cross_m"])) for i in common])
    dv=np.array([abs(float(first[i]["vy_m_s"])-float(reference[i]["vy_m_s"])) for i in common])
    downs=sorted(e["time_s"] for e in sample if e["direction"]=="descendente" and e["in_opening"])
    ups=sum(e["direction"]=="ascendente" and e["in_opening"] for e in sample)
    ends=[0.,*downs,run.stop]
    intervals=np.diff(ends)
    observed=[a for a in intervals[1:-1] if a>=50*run.tg]
    ranked=[i for i in reference if i in common]
    resampled=[i for i in first if i in common]
    quantiles={f"{label}_{stat}":float(np.quantile(values,q)) if len(values) else None
               for label,values in (("time_error_s",dt),("x_error_m",dx),("vy_error_m_s",dv))
               for stat,q in (("median",.5),("p95",.95))}
    return {"run_id":run.ident,"native_s":native,"sample_s":period,"frames":facts["frames"],
            "first_rank_changes":sum(a!=b for a,b in zip(ranked,resampled)),**quantiles,
            "skipped_frames":facts["saltos_de_frames"],"first_crossings":len(first),
            "downward":len(downs),"upward":ups,"net":len(downs)-ups,
            "missing_first":len(expected-first.keys()),"extra_first":len(first.keys()-expected),
            "max_matched_time_error_s":dt.max() if len(dt) else None,
            "max_matched_x_error_m":dx.max() if len(dx) else None,
            "max_matched_vy_error_m_s":dv.max() if len(dv) else None,
            "interior_resumptions_50tg":len(observed),
            "terminal_no_downward_gap_s":intervals[-1],
            "terminal_gap_ge_50tg":bool(intervals[-1]>=50*run.tg),
            "postprocess_s":seconds,"original_compressed_strip_bytes":archive_size}


def compare(run, diagnostics=None):
    path=run.folder/"datos/franja_10us.dump.gz"
    if not path.is_file():
        raise FileNotFoundError(path)
    native=float(run.metadata["crossing_interval_s"])
    stride=round(native/run.dt)
    if not np.isclose(stride*run.dt,native) or native>1.e-5+1.e-12:
        raise ValueError("Select a run with a native 10 µs or finer strip")
    m1.DT,m1.OPENING=run.dt,run.opening
    original=load_crossings(run)
    reference={int(e["particle_id"]):e for e in original if e["first_crossing"]=="True"}
    signals=run.measurements() if diagnostics is not None else None
    output=[]
    for period in (1.e-5,1.e-4,1.e-3):
        subsample=round(period/native)
        if not np.isclose(subsample*native,period):
            raise ValueError("Target cadence is not a multiple of the saved cadence")
        start=time.perf_counter()
        events,details=m1.detect(path,run.t0,stride,subsample)
        output.append(summarize(run,native,events,details,reference,period,time.perf_counter()-start,path.stat().st_size))
        if diagnostics is not None:
            normalized=[{**e,"first_crossing":str(e["first_crossing"]),"in_opening":str(e["in_opening"]),
                         "species":"magnetic" if run.species[e["particle_id"]]==1 else "normal"}
                        for e in events if 0<=e["time_s"]<=run.stop+1e-9]
            _,pauses,_=gap_analysis(run,normalized)
            windows=population_windows(run,signals,[e for e in normalized if e["first_crossing"]=="True"])
            counts=Counter((e["species"],e["direction"]) for e in normalized if e["in_opening"]=="True")
            for table,records in (("pauses",pauses),("windows",windows),("species_counts",
                [{"species":s,"direction":d,"count":counts[s,d]} for s in ("magnetic","normal")
                 for d in ("descendente","ascendente")])):
                diagnostics[table].extend(dict(run_id=run.ident,sample_s=period,**r) for r in records)
        print(f"{run.ident}: {period*1e6:g} µs, {len(events)} events",flush=True)
    return output


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--run",action="append",required=True,type=Path)
    cli.add_argument("--output",required=True,type=Path)
    cli.add_argument("--details",action="store_true",help="Also export pause, population-window and species-count tables")
    args=cli.parse_args()
    if args.output.exists():
        cli.error("Select a new CSV path")
    rows=[]
    diagnostics=defaultdict(list) if args.details else None
    for folder in args.run:
        run=Run.load(folder)
        if args.output.resolve().is_relative_to(run.folder):
            cli.error("Write the comparison outside the source run")
        rows.extend(compare(run,diagnostics))
    write_csv(args.output,rows)
    if diagnostics is not None:
        for name,records in diagnostics.items():
            write_csv(args.output.with_name(f"sampling_{name}.csv"),records)


if __name__=="__main__":
    main()
