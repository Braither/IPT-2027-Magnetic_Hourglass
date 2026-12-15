"""Plot the passive pilot and summarize sampled aggregate and force evidence."""

import argparse
from collections import defaultdict
from itertools import groupby
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from data import ROOT, read_csv, write_csv

sys.path.insert(0,str(ROOT/"experimentos/scripts"))
from plots_style import apply_paper_style

BLUE="#175b88"
ORANGE="#ac5734"
SHADE="#d8e4ef"


def aggregate_tracks(rows, times=None, minimum=.5):
    previous={}
    next_id=1
    result=[]
    grouped={t:list(group) for t,group in groupby(rows,key=lambda r:r["time_s"])}
    for t in times if times is not None else grouped:
        group=grouped.get(t,[])
        current=[{int(i) for i in row["ids"].split()} for row in group]
        options=[]
        for i,ids in enumerate(current):
            for key,prev in previous.items():
                common=len(ids&prev)
                score=common/len(ids|prev)
                if score>=minimum:
                    options.append((score,common,key,i))
        assignment={}
        used=set()
        for score,_,key,i in sorted(options,key=lambda x:(-x[0],-x[1],x[2],x[3])):
            if key not in used and i not in assignment:
                assignment[i]=(key,score)
                used.add(key)
        for i,row in enumerate(group):
            if i not in assignment:
                assignment[i]=(next_id,None)
                next_id+=1
            track,score=assignment[i]
            result.append({"time_s":row["time_s"],"component":row["component"],"track_id":track,
                           "size":row["size"],"membership_jaccard_previous":score,
                           "overlapping_previous_tracks":sum(bool(current[i]&prev) for prev in previous.values()),
                           "ids":row["ids"]})
        previous={assignment[i][0]:ids for i,ids in enumerate(current)}
    return result


def force_statistics(rows):
    poses=defaultdict(list)
    for item in rows:
        for side in ("i","j"):
            poses[item["time_s"],item["network"]].append((float(item[f"f{side}_x_N"]),float(item[f"f{side}_y_N"])))
    out=[]
    bounds=np.linspace(-180,180,25)
    for (t,network),vectors in poses.items():
        f=np.asarray(vectors)
        mag=np.linalg.norm(f,axis=1)
        angles=np.degrees(np.arctan2(f[:,1],f[:,0]))
        count,_=np.histogram(angles[mag>0],bounds)
        for k,c in enumerate(count):
            out.append({"time_s":t,"network":network,"angle_lower_deg":bounds[k],
                        "angle_upper_deg":bounds[k+1],"count_force_vectors":int(c),
                        "magnitude_mean_N":float(mag.mean()),"magnitude_p95_N":float(np.percentile(mag,95)),
                        "zero_magnitude_vectors":int((mag==0).sum())})
    return out


def export_tracks_and_forces(analysis,out,summaries):
    tracks,forces=[],[]
    for run in summaries:
        ident=run["run_id"]
        aggregate=analysis/ident/"aggregates.csv"
        edges=analysis/ident/"sampled_force_edges.csv"
        if aggregate.is_file():
            sequence=[row["time_s"] for row in read_csv(analysis/ident/"structures.csv")]
            tracks.extend({"run_id":ident,**r} for r in aggregate_tracks(read_csv(aggregate),sequence))
        if edges.is_file():
            forces.extend({"run_id":ident,**r} for r in force_statistics(read_csv(edges)))
    write_csv(out/"aggregate_tracks.csv",tracks,("run_id","time_s","track_id","size"))
    write_csv(out/"force_orientation_distributions.csv",forces,("run_id","time_s","network"))


def event_figure(analysis,out,summaries):
    candidates=[row for row in summaries if int(row["recorded_event_probes"])>0][:3]
    if not candidates:
        return
    fig,ax=plt.subplots(3,len(candidates),figsize=(4.2*len(candidates),7.7),squeeze=False,
                        sharex="col",layout="constrained")
    for column,row in enumerate(candidates):
        ident=row["run_id"]
        run=analysis/ident
        flow=[r for r in read_csv(run/"flow_by_species.csv") if r["species"]=="all"]
        macro=read_csv(run/"macroscopic.csv")
        micro=[r for r in read_csv(run/"regional.csv") if r["species"]=="all" and r["region"]=="neck"]
        periods=[r for r in read_csv(run/"gap_catalog.csv") if r["basis"]=="downward"
                 and float(r["threshold_tg"])==50 and r["is_pause"]=="True"]
        a,b,c=ax[:,column]
        for pause in periods:
            for axis in (a,b,c):
                axis.axvspan(float(pause["start_s"]),float(pause["end_s"]),color=SHADE,alpha=.8,linewidth=0)
        edges=[float(flow[0]["start_s"])]+[float(f["end_s"]) for f in flow]
        a.stairs([float(f["net_grains_per_s"]) for f in flow],edges,baseline=None,color=BLUE,lw=1)
        meta=json.loads((run/"metadata.json").read_text())
        field=meta["magnetic_parameters"]
        detail=(f"{float(field['field_frequency_Hz']):g} Hz" if field.get("field_frequency_Hz") else
                f"Bo = {float(field['magnetic_Bond'] or 0):g}")
        a.set_title(f"{ident.split('_')[0]}, D/d = {meta['opening_over_d']:g}, {detail}",fontsize=10)
        t=[float(r["time_s"]) for r in macro]
        b.plot(t,[float(r["above"]) for r in macro],color=BLUE,lw=1)
        twin=b.twinx()
        twin.plot(t,[float(r["bond"]) for r in macro],color=ORANGE,lw=.9,ls="--")
        twin.set_ylabel("Bond",color=ORANGE,fontsize=9)
        twin.tick_params(axis="y",colors=ORANGE,labelsize=8)
        ts=[float(r["time_s"]) for r in micro]
        if ts:
            c.plot(ts,[float(r["fluctuation_star"]) for r in micro],color=BLUE,lw=.9,marker=".",ms=2)
        c.set(xlabel="Time after opening (s)")
        a.set_ylabel("Net grains/s")
        b.set_ylabel("Grains above")
        c.set_ylabel("Neck fluctuation energy / mgd")
    fig.suptitle("Flow, field, and regional motion during long gaps")
    fig.savefig(out/"event_alignment.png",dpi=175)
    plt.close(fig)


def checks_figure(analysis,out,summaries):
    fig,axes=plt.subplots(1,2,figsize=(9,4.15),layout="constrained")
    ax,b=axes
    for row in summaries:
        ident=row["run_id"]
        filename=analysis/ident/"engine_crosscheck.csv"
        if not filename.is_file():
            continue
        data=[r for r in read_csv(filename) if r["quantity"]=="kt_J" and r["same_particle_count"]=="True"]
        ax.scatter([float(r["logged"]) for r in data],[float(r["reconstructed"]) for r in data],
                   s=6,label=ident.split("_")[0],alpha=.65)
    limit=max(ax.get_xlim()[1],ax.get_ylim()[1])
    ax.plot([0,limit],[0,limit],color="black",lw=.6,ls="--")
    ax.set(xlabel="LAMMPS translational energy (J)",ylabel="Snapshot reconstruction (J)",
           title="Synchronized energy check")
    ax.legend(frameon=False,ncol=2,fontsize=8)
    path=analysis/"crossing_resolution.csv"
    if path.is_file():
        resolution=read_csv(path)
        for ident,group in groupby(resolution,key=lambda r:r["run_id"]):
            data=[r for r in group if float(r["sample_s"])>float(r["native_s"])]
            b.plot([1e6*float(r["sample_s"]) for r in data],[1e6*float(r["max_matched_time_error_s"]) for r in data],
                   marker="o",label=ident.split("_")[0])
        b.set(xscale="log",yscale="log",xlabel=r"Crossing record spacing ($\mu$s)",
              ylabel=r"Largest matched time error ($\mu$s)",title="Same-trajectory subsampling")
        b.legend(frameon=False)
    else:
        b.set_visible(False)
    fig.savefig(out/"measurement_checks.png",dpi=175)
    plt.close(fig)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--analysis",type=Path,required=True)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    apply_paper_style()
    summaries=read_csv(args.analysis/"runs_summary.csv")
    export_tracks_and_forces(args.analysis,args.output,summaries)
    event_figure(args.analysis,args.output,summaries)
    checks_figure(args.analysis,args.output,summaries)


if __name__=="__main__":
    main()
