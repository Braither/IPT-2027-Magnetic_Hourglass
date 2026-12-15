"""Render figures for the archived six-run passive characterization."""

import argparse
from collections import defaultdict
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
import numpy as np

from data import ROOT, TWO_D, read_csv

sys.path.insert(0,str(ROOT/"experimentos/scripts"))
from plots_style import apply_paper_style

PILOT=TWO_D/"resultados/measurement_validation_01"
CASES=("E01","E03","E11","E12","F13","F14")
COLORS=("#21668e","#ad5333","#378268","#895784","#267e9a","#746250")
C={case:color for case,color in zip(CASES,COLORS)}
PAUSE="#dce9f1"
CENSOR="#efdfd5"


def f(rows,key):
    return np.array([float(r[key]) if r.get(key) not in (None,"") else np.nan for r in rows])


def legend(ax):
    handles,labels=ax.get_legend_handles_labels()
    if handles:
        ax.legend(handles,labels,loc="best",fontsize=8,frameon=True)


def series(ax,rows,key,label,color,style="-",y_time="time_s"):
    y=f(rows,key)
    if len(y) and np.any(np.isfinite(y)):
        ax.plot(f(rows,y_time),y,style,color=color,lw=1,label=label)


def timed_run(figures,pilot,regional,cohort,rates,runs,archive=False):
    for run in runs:
        case=run["run"]
        all_r=[r for r in regional if r["run"]==case]
        r={tag:[v for v in all_r if v["region"]==tag and v.get("species","all")=="all"]
           for tag in ("system","above","neck","R1","hopper")}
        old=pilot/run["run_id"]
        flow=[v for v in read_csv(old/"flow_by_species.csv") if v["species"]=="all"]
        macro=read_csv(old/("macro.csv" if archive else "macroscopic.csv"))
        tg=float(run["t_g_s"]) if archive else json.loads((old/"metadata.json").read_text())["scales_SI"]["t_g"]
        t=math.floor(float(run["observed_s"])*1000+1.e-6)/1000
        fig,grid=plt.subplots(4,2,figsize=(12.4,10.4),sharex=True,layout="constrained")
        ax=grid.ravel()
        fig.suptitle(f"{run.get('plot_label',case)}   {run['field']}   /   D/d = {float(run['D_over_d']):g}")
        for plot in ax:
            plot.set_xlim(0,t)
            for p in cohort:
                if p["run_id"]==run["run_id"] and p["basis"]=="downward" and float(p["threshold_tg"])==50:
                    plot.axvspan(float(p["start_s"]),float(p["end_s"]),
                                 color=CENSOR if p["end_state"]=="right_censored" else PAUSE,linewidth=0)
            end=float(run["full_discharge_s"] or run["observed_s"])
            plot.axvline(end,ls=":",color="#6c3b3b",lw=1)
        for plot in grid[0]:
            upper=plot.secondary_xaxis("top",functions=(lambda s: s/tg,lambda x: x*tg))
            upper.set_xlabel("Elapsed time / $t_g$")
        for plot in grid[-1]:
            plot.set_xlabel("Time after opening (s)")
        edges=np.r_[0.,f(flow,"end_s")]
        ax[0].stairs(f(flow,"cumulative_first"),edges,baseline=None,color=COLORS[0],label="First crossings")
        ax[0].stairs(f(flow,"cumulative_net"),edges,baseline=None,color=COLORS[3],ls=":",label="Net crossings")
        series(ax[0],macro,"above","Remaining above",COLORS[1])
        ax[0].set_ylabel("Grains")
        ax[1].stairs(f(flow,"net_grains_per_s"),edges,baseline=None,color=COLORS[0],label="Net rate, 10 ms")
        first=True
        for rate in rates:
            if rate["run"]==case and rate["basis"]=="downward" and float(rate["threshold_tg"])==50.:
                start,end=float(rate["start_s"]),float(rate["end_s"])
                ax[1].hlines(float(rate["active_grains_per_s"]),start,end,color=COLORS[1],lw=1.5,
                             label="Active gross rate" if first else None)
                first=False
        ax[1].set_ylabel("Grains/s")
        series(ax[2],macro,"bond","Applied Bond / at origin",COLORS[1])
        ax[2].set_ylabel("Magnetic Bond")
        series(ax[3],r["system"],"kt_star","Translation, system",COLORS[0])
        series(ax[3],r["system"],"kr_star","Rotation, system",COLORS[2])
        series(ax[3],r["neck"],"kt_star","Translation, neck",COLORS[0],"--")
        series(ax[3],r["neck"],"kr_star","Rotation, neck",COLORS[2],"--")
        ax[3].set_ylabel("Kinetic energy / $mgd$")
        ax[3].set_yscale("symlog",linthresh=1e-4)
        for tag,color in zip(("system","neck","R1"),COLORS):
            series(ax[4],r[tag],"kf_star",tag,color)
        ax[4].set_ylabel("Fluctuation energy / $mgd$")
        ax[4].set_yscale("symlog",linthresh=1e-4)
        series(ax[5],r["system"],"um_star","System",COLORS[1])
        series(ax[5],r["neck"],"um_star","Neck",COLORS[3])
        ax[5].set_ylabel("Magnetic potential / $mgd$")
        for tag,color in zip(("neck","R1"),COLORS):
            series(ax[6],r[tag],"packing_fraction",f"Packing, {tag}",color)
            series(ax[6],r[tag],"magnetic_fraction",f"Magnetic fraction, {tag}",color,"--")
        ax[6].set_ylabel("Regional fraction")
        series(ax[7],r["above"],"largest_magnetic_n","Largest above outlet",COLORS[0])
        series(ax[7],r["neck"],"largest_magnetic_n","Largest in neck",COLORS[3])
        ax[7].set_ylabel("Largest magnetic aggregate (grains)")
        twin=ax[7].twinx()
        series(twin,r["neck"],"largest_S2","Neck orientation $S_2$",COLORS[1])
        series(twin,r["neck"],"largest_membership_jaccard","Neck membership Jaccard",COLORS[2],":")
        twin.set_ylim(-1.05,1.05)
        twin.set_ylabel("Orientation and overlap")
        h1,l1=ax[7].get_legend_handles_labels()
        h2,l2=twin.get_legend_handles_labels()
        ax[7].legend(h1+h2,l1+l2,fontsize=7,loc="best")
        for plot in ax[:7]:
            legend(plot)
        fig.savefig(figures/f"{case}_synchronized.png",dpi=135 if archive else 160)
        plt.close(fig)


def sensitivity(figures,matrix,occupancy):
    baseline=[r for r in matrix if r["run"]=="F13" and r["species"]=="all" and r["policy"]=="inclusive"]
    fig,axes=plt.subplots(2,2,figsize=(9.8,6.6),layout="constrained")
    stacks=[]
    for region in ("neck","R1"):
        for mode in ("cadence","mean_window"):
            rows={(int(r["cell_d"]),int(r["nominal_scale_ms"])):float(r["mean_k_star"]) for r in baseline
                 if r["mode"]==mode and r["region"]==region}
            array=np.array([[100*(rows[(d,t)]/rows[(3,2)]-1) for t in (2,5,10,20)] for d in (2,3,4,5)])
            stacks.append(array)
    limit=max(10,max(np.max(abs(a)) for a in stacks))
    image=None
    for index,(ax,array) in enumerate(zip(axes.ravel(),stacks)):
        image=ax.imshow(array,cmap="RdBu_r",norm=Normalize(-limit,limit),aspect="auto")
        for (i,j),value in np.ndenumerate(array):
            ax.text(j,i,f"{value:+.1f}",ha="center",va="center",color="white" if abs(value)>.56*limit else "#1a2330",
                    fontsize=10)
        ax.set_xticks(range(4),[2,5,10,20]); ax.set_yticks(range(4),["2d","3d","4d","5d"])
        ax.set_xlabel("Nominal cadence (ms)" if index%2==0 else "Centered mean window (ms)")
        ax.set_ylabel(("Neck" if index<2 else "R1")+" cell width")
        ax.set_title("Instantaneous mean, decimated frames" if index%2==0 else "Native frames, pooled mean",fontsize=11)
    fig.colorbar(image,ax=axes.ravel().tolist(),label="Change from 3d and 2 ms (%)")
    fig.suptitle("F13 fluctuation energy: separate spatial and temporal effects")
    fig.savefig(figures/"F13_crossed_sensitivity.png",dpi=175)
    plt.close(fig)

    fig,ax=plt.subplots(1,2,figsize=(10,4.2),layout="constrained")
    dims=[2,3,4,5]
    for region,color in zip(("neck","R1"),COLORS):
        groups=[[row for row in occupancy if row["run"]=="F13" and row["region"]==region
                 and int(row["cell_d"])==d] for d in dims]
        for key,style,tag in (("singleton_particle_fraction",":","one"),("below_five_particle_fraction","-","fewer than five")):
            ax[0].plot(dims,[np.nanmean(f(group,key)) for group in groups],style,marker="o",color=color,
                       label=f"{region}, {tag}")
    for policy,color in zip(("inclusive","n_ge_2","n_ge_5","leave_one_out_ge_2"),COLORS):
        rows=[r for r in matrix if r["run"]=="F13" and r["region"]=="neck" and r["species"]=="all"
              and r["mode"]=="cadence" and r["nominal_scale_ms"]=="2" and r["policy"]==policy]
        rows.sort(key=lambda r:int(r["cell_d"]))
        ax[1].plot(f(rows,"cell_d"),f(rows,"mean_k_per_retained_grain_star"),marker="o",color=color,
                   label={"inclusive":"All occupants","n_ge_2":"At least two","n_ge_5":"At least five",
                          "leave_one_out_ge_2":"Leave one out, at least two"}[policy])
    ax[0].set(xlabel="Cell width / d",ylabel="Mean fraction of regional particles",title="Occupancy of the reference cell")
    ax[1].set(xlabel="Cell width / d",ylabel="Neck fluctuation energy / retained grain / $mgd$",
              title="Same trajectory, different support")
    for panel in ax:
        legend(panel)
    fig.savefig(figures/"F13_small_cell_policies.png",dpi=175)
    plt.close(fig)


def event_atlas(figures,events,micro,paired):
    rows=defaultdict(list)
    for r in micro:
        if r["phase"]!="matched_active":
            rows[r["event_id"]].append(r)
    fig,axes=plt.subplots(6,2,figsize=(10,12.5),layout="constrained",sharex=True)
    grid=np.arange(-.04,.040001,.002)
    cm=plt.get_cmap("viridis").copy(); cm.set_bad("#eef0f2")
    image=None
    for i,case in enumerate(CASES):
        records=[e for e in events if e["run"]==case]
        for j,ref in enumerate(("from_start_s","from_end_s")):
            matrix=np.full((len(records),len(grid)),np.nan)
            for k,e in enumerate(records):
                prior=rows[e["event_id"]]
                t=f(prior,ref)
                y=f(prior,"kf_star")
                for x,target in enumerate(grid):
                    if not len(t):
                        continue
                    ix=int(np.argmin(abs(t-target)))
                    if abs(t[ix]-target)<=.001001 and np.isfinite(y[ix]):
                        matrix[k,x]=math.log10(max(y[ix],1e-11))
            plot=axes[i,j]
            image=plot.imshow(matrix,aspect="auto",cmap=cm,vmin=-11,vmax=2,
                              extent=(grid[0]*1000-1,grid[-1]*1000+1,len(records)+.5,.5))
            plot.axvline(0,color="#21242b",lw=.6,ls="--")
            for k,e in enumerate(records,1):
                if e["end_state"]=="right_censored":
                    plot.axhline(k,color="#b45b39",lw=.65)
            plot.set_ylabel(f"{case} episode")
            if i==0:
                plot.set_title("Aligned to gap start" if j==0 else "Aligned to observed gap end")
    for plot in axes[-1]:
        plot.set_xlabel("Relative time (ms)")
    fig.colorbar(image,ax=axes.ravel().tolist(),label=r"$\log_{10}(K_f/mgd)$ in neck",shrink=.65)
    fig.suptitle("All distinct pauses, with unavailable samples in grey")
    fig.savefig(figures/"event_atlas.png",dpi=165)
    plt.close(fig)

    fig,axes=plt.subplots(2,3,figsize=(11,6.5),layout="constrained")
    for ax,key,title in zip(axes.ravel(),("kt_star","kr_star","kf_star","um_star","mean_speed_m_s","largest_magnetic_n"),
                           ("Translation","Rotation","Fluctuations","Magnetic potential","Mean speed","Magnetic aggregate size")):
        for case in CASES:
            for state,marker in (("resumed","o"),("right_censored","s"),("competing","^")):
                out=[p for p in paired if p["run"]==case and p["quantity"]==key and p["end_state"]==state and p["difference"]!=""]
                ax.scatter(f(out,"matched_active"),f(out,"during_midpoint"),c=C[case],marker=marker,s=16,alpha=.63)
        if key.endswith("_star"):
            threshold=1e-6 if key!="um_star" else 1
            ax.set_xscale("symlog",linthresh=threshold); ax.set_yscale("symlog",linthresh=threshold)
        lo=min(ax.get_xlim()[0],ax.get_ylim()[0]); hi=max(ax.get_xlim()[1],ax.get_ylim()[1])
        ax.plot([lo,hi],[lo,hi],color="#222222",ls="--",lw=.6)
        ax.set(xlabel="Matched active" ,ylabel="During pause",title=title)
    legend_items=[Line2D([0],[0],color=C[k],marker="o",ls="none",label=k) for k in CASES]
    axes[0,0].legend(handles=legend_items,fontsize=7,ncol=2,loc="best")
    fig.suptitle("Native neck samples, paired windows around event midpoint and active control")
    fig.savefig(figures/"matched_events.png",dpi=165)
    plt.close(fig)


def bridge(figures,series_rows,catalogue):
    fig,axes=plt.subplots(4,2,figsize=(11,8),sharex="col",layout="constrained")
    for j,case in enumerate(("E03","F14")):
        rows=[r for r in series_rows if r["run"]==case]
        event=max((r for r in catalogue if r["run"]==case and r["end_state"]=="right_censored"),
                  key=lambda r:float(r["duration_s"]))
        A,B=float(event["start_s"]),float(event["end_s"])
        active=event["matched_active_time_s"]
        for plot in axes[:,j]:
            plot.axvspan(A,B,color=CENSOR,linewidth=0)
            if active:
                t=float(active)
                plot.axvspan(t-.01,t+.01,color=PAUSE,linewidth=0)
        series(axes[0,j],rows,"bridge_n","Spanning component",COLORS[0])
        axes[0,j].set_ylabel("Bridge grains")
        series(axes[1,j],rows,"velocity_rms_m_s","Member speeds",COLORS[2])
        axes[1,j].set_ylabel("Member RMS speed (m/s)")
        axes[1,j].set_yscale("symlog",linthresh=1e-6)
        series(axes[2,j],rows,"members_jaccard_previous","Member overlap",COLORS[3])
        series(axes[2,j],rows,"edges_jaccard_previous","Contact-edge overlap",COLORS[0],":")
        axes[2,j].set_ylabel("Jaccard overlap")
        series(axes[3,j],rows,"bridge_magnetic_fraction","Magnetic fraction",COLORS[1])
        axes[3,j].set(xlabel="Time after opening (s)",ylabel="Fraction of bridge members")
        axes[0,j].set_title(case)
    legend(axes[2,0])
    fig.suptitle("Geometric bridges during terminal pauses and matched active windows")
    fig.savefig(figures/"bridge_comparison.png",dpi=165)
    plt.close(fig)


def empirical(figures,data,risk):
    panels=[("intercrossing_s","downward","","Inter-crossing spacing (s)"),
            ("risk","","","Pause resolution and censoring"),("avalanche_size","downward",1.,"Resolved avalanche size"),
            ("active_grains_per_s","downward",10.,"Active interval flow (grains/s)"),
            ("outlet_vy_m_s","magnetic","","Magnetizable outlet $v_y$ (m/s)"),
            ("kf_star","neck","","Neck fluctuation energy / $mgd$"),
            ("aggregate_size","above","","Attractive aggregate size above outlet"),
            ("magnetic_link_jaccard","neck","","Neck magnetic-link persistence")]
    fig,axes=plt.subplots(2,4,figsize=(13.8,6.3),layout="constrained")
    for ax,(quantity,group,threshold,title) in zip(axes.ravel(),panels):
        for case in CASES:
            if quantity=="risk":
                view=[r for r in risk if r["run"]==case and r["basis"]=="downward" and float(r["threshold_tg"])==2.]
                if view:
                    ax.step(f(view,"duration_s"),f(view,"survival"),where="post",color=C[case],lw=.9,label=case)
                    cut=[r for r in view if int(r["censored"])]
                    ax.scatter(f(cut,"duration_s"),f(cut,"survival"),color=C[case],marker="+",s=29)
                continue
            view=[r for r in data if r["run"]==case and r["quantity"]==quantity and r["group"]==group
                  and (not threshold or float(r["threshold_tg"])==threshold)]
            if view:
                values=f(view,"value")
                ax.step(np.r_[values[0],values],np.r_[0.,f(view,"ecdf")],where="post",
                        color=C[case],lw=1,label=case)
                if len(values)==1:
                    ax.scatter(values,[1.],s=18,color=C[case],zorder=4)
        ax.set(xlabel=title,ylabel="Observed risk-set survival" if quantity=="risk" else "Empirical cumulative fraction",
               ylim=(-.03,1.04))
        if quantity=="risk":
            ax.set_xscale("log")
        if quantity=="intercrossing_s" or quantity=="kf_star":
            ax.set_xscale("symlog",linthresh=1e-5)
    axes[0,0].legend(ncol=2,fontsize=7,loc="lower right")
    fig.suptitle("Empirical distributions by archived run")
    fig.savefig(figures/"empirical_distributions.png",dpi=165)
    plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--review",type=Path,required=True)
    p.add_argument("--pilot",type=Path,default=PILOT)
    args=p.parse_args()
    study=args.review
    figures=study/"figures"
    figures.mkdir(exist_ok=False)
    apply_paper_style()
    regional=read_csv(study/"native_regional.csv")
    catalogue=read_csv(study/"events.csv")
    timed_run(figures,args.pilot,regional,read_csv(args.pilot/"event_catalog.csv"),
              read_csv(study/"active_intervals.csv"),read_csv(study/"simulations.csv"))
    sensitivity(figures,read_csv(study/"sensitivity.csv"),read_csv(study/"cell_occupancy.csv"))
    event_atlas(figures,catalogue,read_csv(study/"event_microscopic.csv"),read_csv(study/"event_paired.csv"))
    bridge(figures,read_csv(study/"bridge_series.csv"),catalogue)
    empirical(figures,read_csv(study/"empirical_distributions.csv"),read_csv(study/"pause_risk.csv"))


if __name__=="__main__":
    main()
