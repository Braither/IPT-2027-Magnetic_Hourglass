"""Plot archived run histories and the matched descriptive comparisons."""

import argparse
from collections import defaultdict
from pathlib import Path

from matplotlib.ticker import NullFormatter

from data import read_csv
from review_archive import ARCHIVE_REVIEW
from review_plots import plt, np, apply_paper_style, legend, timed_run

COLORS = ("#21668e", "#ad5333", "#378268", "#895784", "#52473f", "#3b8caa")
OUTCOME = {"EXHAUSTED": "Full discharge", "HORIZON": "Observation cap", "UPPER_ESCAPE": "Upper escape"}


def field_label(r):
    if r["field_type"]=="none":
        return "No field"
    if r["field_type"]=="spatial":
        return f"Gradient {float(r['gradient_G_T_m']):+g} T/m"
    if r["field_type"]=="uniform":
        direction="vertical" if float(r["field_orientation_deg"])==0 else "horizontal"
        return f"Bo {float(r['magnetic_Bond']):g}, {direction}"
    return f"Peak Bo {float(r['magnetic_Bond_max']):g}, {float(r['field_frequency_Hz']):g} Hz"


def individual(out, targets):
    dest=out/"figures/individual"
    dest.mkdir(parents=True,exist_ok=True)
    count=0
    for trial in sorted((out/"runs").glob("*/manifest.json")):
        source=trial.parent
        if targets and source.name not in targets:
            continue
        if (dest/f"{source.name}_synchronized.png").exists():
            continue
        meta=read_csv(source/"run_inventory.csv")[0]
        events=read_csv(source/"events.csv") if (source/"events.csv").is_file() else []
        spans=[{**r,"basis":"downward","threshold_tg":50} for r in events
               if any(part.startswith("downward=") and "50" in part.split("=")[1].split()
                      for part in r["basis_thresholds"].split("; "))]
        native=[{**r,"run":source.name} for r in read_csv(source/"native_regional.csv") if r["species"]=="all"]
        active=source/"active_intervals.csv"
        rates=[{**r,"run":source.name} for r in read_csv(active)] if active.is_file() else []
        spec={**meta,"run":source.name,"D_over_d":meta["opening_over_d"],
              "plot_label":f"{meta['condition_id']}  |  seed {meta['mechanical_seed']}  |  {float(meta['dt_s'])*1e6:g} µs",
              "full_discharge_s":meta["discharge_time_s"],"observed_s":meta["observation_s"],"field":field_label(meta)}
        timed_run(dest,out/"runs",native,spans,rates,[spec],archive=True)
        count+=1
    print(f"Rendered {count} individual trajectories.",flush=True)


def save(fig,dest,name):
    fig.savefig(dest/f"{name}.png",dpi=155)
    plt.close(fig)


def plot_n1(out,dest):
    rows=read_csv(out/"n1_numerical.csv")
    fig,axs=plt.subplots(1,3,figsize=(13,4.3),layout="constrained")
    for index,(case,seed) in enumerate((("A01","2026"),("A01","2027"),("A03","2026"),("A03","2027"))):
        sample=sorted((r for r in rows if r["condition"]==case and r["seed"]==seed),key=lambda r:float(r["dt_us"]))
        step=[float(r["dt_us"]) for r in sample]
        for ax,key in zip(axs,("wall_time_s","full_discharge_s","relative_net_flow_error_pct")):
            ax.plot(step,[float(r[key]) for r in sample],marker="o",ms=4,linestyle="-" if seed=="2026" else "--",
                    color=COLORS[index],label=f"{case} ({seed})")
    for ax,y in zip(axs,("Elapsed compute (s)","Full discharge (s)","Net flow difference vs 0.2 µs (%)")):
        ax.set(xlabel=r"DEM step ($\mu$s)",ylabel=y,xscale="log")
        ax.set_xticks([.2,1,5],["0.2","1","5"])
        ax.xaxis.set_minor_formatter(NullFormatter())
    axs[0].set_yscale("log")
    axs[2].axhline(0,color="#9ba6a4",lw=.7)
    legend(axs[0])
    fig.suptitle("N1 numerical sensitivity for two prepared seeds")
    save(fig,dest,"n1_timestep")


def plot_screens(out,dest):
    inv=read_csv(out/"run_inventory.csv")
    rows={r["condition_id"]:r for r in inv if r["consolidation_stage"]!="N1"}
    fig,axs=plt.subplots(1,2,figsize=(12.2,4.8),layout="constrained")
    static={"D/d = 4.5":("E01","F01","E04","E06","E03","E05"),
            "D/d = 7":("E02",None,"E08","E10","E07","E09")}
    for ax,(label,cases) in zip(axs,static.items()):
        for i,case in enumerate(cases):
            if case is None:
                continue
            r=rows[case]
            value=int(r["final_above"])
            ax.bar(i,value,width=.65,color=COLORS[i])
            ax.text(i,value+23,f"{case}\n{value}",ha="center",va="bottom",fontsize=8)
        ax.set_xticks(range(6),["0","15 V","20 V","30 V","20 H","30 H"])
        ax.set(xlabel="Bond and field orientation",ylabel="Grains above at endpoint",ylim=(0,1240),title=label)
    fig.suptitle("Static-field screen by aperture and matched preparation")
    save(fig,dest,"static_discharge_screen")
    fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout="constrained")
    matrix=(("F04","F09","F12"),("F02","F07","F10"),("F03","F08","F11"))
    cover=[[1200-int(rows[case]["final_above"]) for case in seq] for seq in matrix]
    im=axs[0].imshow(cover,cmap="Blues",vmin=0,vmax=16)
    for (i,j),val in np.ndenumerate(np.asarray(cover)):
        axs[0].text(j,i,f"{matrix[i][j]}\n{val}",ha="center",va="center",color="white" if val>10 else "#162632")
    axs[0].set_xticks(range(3),["0.01","0.1","1"])
    axs[0].set_yticks(range(3),["25%","50%","100%"])
    axs[0].set(xlabel="Frequency (Hz)",ylabel="Magnetizable fraction",title="D/d = 3, peak Bo 30")
    fig.colorbar(im,ax=axs[0],label="Net decrease in grains above")
    for i,case in enumerate(("F07","F10","F13","F14")):
        r=rows[case]
        departure=1200-int(r["final_above"])
        axs[1].bar(i,departure,color=COLORS[i//2],width=.58)
        axs[1].text(i,departure+13,f"{case} ({departure})",ha="center",fontsize=8)
    axs[1].set_xticks(range(4),["3, 0.1","3, 1","4, 0.1","4, 1"])
    axs[1].set(xlabel="D/d and frequency (Hz)",ylabel="Net decrease in grains above",ylim=(0,780),
               title="50% magnetizable, peak Bo 30")
    fig.suptitle("Periodic screen through the 2 s observation limit")
    save(fig,dest,"periodic_discharge_screen")


def plot_survival(out,dest):
    risks=read_csv(out/"pause_survival.csv")
    events=read_csv(out/"unified_events.csv")
    by=defaultdict(list)
    for r in risks:
        if r["risk_origin"]=="after outlet flow":
            code=r["run_id"].split("_")[0]
            by[code,float(r["threshold_tg"])].append(r)
    fig,axs=plt.subplots(1,2,figsize=(12.3,4.7),layout="constrained")
    for ax,threshold,cases in ((axs[0],1.,("E03","E04","E06","F01","F05","F13")),
                               (axs[1],50.,("E03","E05","F05","F13","F14","F07"))):
        for case,color in zip(cases,COLORS):
            fit=sorted(by[case,threshold],key=lambda r:float(r["duration_s"]))
            if not fit:
                continue
            x=np.array([float(r["duration_s"]) for r in fit])
            y=np.array([float(r["resolution_incidence"]) for r in fit])
            threshold_s=threshold*.007656
            ax.step(np.r_[min(threshold_s,x[0]),x],np.r_[0.,y],where="post",color=color,label=f"{case}, n={fit[0]['n_events']}")
            for mark,key in (("|","censored"),("x","competing")):
                selected=np.array([int(r[key])>0 for r in fit])
                if selected.any():
                    ax.scatter(x[selected],y[selected],color=color,marker=mark,s=46)
        ax.set(xscale="log",ylim=(-.06,1.08),xlabel="Gap duration (s)",ylabel="Observed resolution incidence",
               title=rf"Downward gaps $\geq {threshold:g}\,t_g$")
        legend(ax)
    fig.suptitle("Per-run gap resolution, with right-censor markers")
    save(fig,dest,"pause_resolution")
    groups=defaultdict(list)
    for e in events:
        if e["boundary"]=="interior" and e["end_state"]=="resumed" and any(x.startswith("downward=") for x in e["basis_thresholds"].split("; ")):
            groups[e["run"].split("_")[0]].append(float(e["duration_s"]))
    fig,ax=plt.subplots(figsize=(8.5,4.3),layout="constrained")
    for case,color in zip(("E03","E04","F01","F05","F13"),COLORS):
        values=np.sort(groups[case])
        if len(values):
            y=np.arange(1,len(values)+1)/len(values)
            ax.step(values,y,where="post",label=f"{case}, n={len(values)}",color=color)
            ax.scatter(values[-1],y[-1],color=color,s=12)
    ax.set(xscale="log",xlabel="Resolved downward pause duration (s)",ylabel="Empirical cumulative fraction",
           title="Observed resolved episodes, conditional on a later crossing")
    legend(ax)
    save(fig,dest,"resolved_gap_ecdf")


def plot_bridges(out,dest):
    source=read_csv(out/"bridge_event_comparison.csv")
    values=defaultdict(dict)
    for r in source:
        if float(r["sampling_period_s"]) != .002 or r["phase"] not in ("during_midpoint","matched_active") or not r.get("median"):
            continue
        values[(r["event_id"],r["phase"])][r["quantity"]]=float(r["median"])
    fig,ax=plt.subplots(figsize=(8,5.2),layout="constrained")
    for (ident,phase),vals in values.items():
        if not {"edges_retained_fraction","velocity_rms_m_s"} <= vals.keys():
            continue
        active=phase=="matched_active"
        label=("Matched active" if active else "Pause midpoint")
        ax.scatter(vals["edges_retained_fraction"],max(1e-10,vals["velocity_rms_m_s"]),s=36,
                   c=COLORS[0 if active else 1],marker="o" if active else "s",label=label)
        if ident in ("E03-P030","F14-P003","F13-P030","F05-P015"):
            ax.annotate(ident,(vals["edges_retained_fraction"],max(1e-10,vals["velocity_rms_m_s"])),
                        xytext=(-5,4),textcoords="offset points",ha="right",fontsize=8)
    handles,labels=ax.get_legend_handles_labels()
    if handles:
        dedup=dict(zip(labels,handles))
        ax.legend(dedup.values(),dedup.keys(),loc="lower left")
    ax.set(yscale="log",xlim=(-.02,1.03),xlabel="Retained fraction of preceding geometric contacts",
           ylabel="RMS bridge-member speed (m/s)",title="Wall-spanning candidates at 2 ms native cadence")
    save(fig,dest,"bridge_mobility")


def plot_recovery(out,dest):
    folders=sorted((out/"runs").glob("F13_*"))
    if len(folders)!=1:
        return
    source=folders[0]
    gap=next(r for r in read_csv(source/"events.csv") if r["event_id"]=="F13-P030")
    start,end=map(float,(gap["start_s"],gap["end_s"]))
    native=[r for r in read_csv(source/"native_regional.csv") if r["region"]=="neck" and r["species"]=="all"]
    flow=[r for r in read_csv(source/"flow_by_species.csv") if r["species"]=="all"]
    x=np.array([float(r["time_s"]) for r in native])
    fx=np.r_[0.,[float(r["end_s"]) for r in flow]]
    fig,axs=plt.subplots(4,1,figsize=(10.4,8.1),sharex=True,layout="constrained")
    for ax in axs:
        ax.axvspan(start,end,color="#e2edf3",lw=0)
    axs[0].stairs([float(r["net_grains_per_s"]) for r in flow],fx,lw=1,color=COLORS[0])
    axs[0].set_ylabel("Net grains/s")
    axs[1].plot(x,[float(r["Bond"]) for r in native],color=COLORS[1])
    axs[1].set_ylabel("Applied Bond")
    axs[2].plot(x,[max(1e-11,float(r["kf_star"])) for r in native],color=COLORS[0],label="Fluctuation")
    axs[2].plot(x,[max(1e-11,float(r["kt_star"])) for r in native],color=COLORS[2],label="Translation")
    axs[2].set(yscale="log",ylabel="Energy / $mgd$")
    legend(axs[2])
    axs[3].plot(x,[float(r["largest_magnetic_n"]) for r in native],color=COLORS[2])
    axs[3].set(xlim=(max(0,start-.14),end+.18),xlabel="Time after opening (s)",ylabel="Largest neck aggregate")
    fig.suptitle("F13-P030  |  Flow resumed after a 0.834 s pause")
    save(fig,dest,"f13_recovery")


def plot_observed_distributions(out,dest):
    groups=defaultdict(list)
    for case in ("F13","F14"):
        folder=next((out/"runs").glob(f"{case}_*"))
        for row in read_csv(folder/"empirical_distributions.csv"):
            groups[case,row["quantity"],row["group"],row["threshold_tg"]].append(row)
    fig,axes=plt.subplots(2,3,figsize=(13,7.1),layout="constrained")
    panels=(("intercrossing_s","downward","","Downward inter-crossing time (s)","log"),
            ("active_grains_per_s","downward","50","Gross active flow (grains/s)","linear"),
            ("avalanche_size","downward","1.0","Resolved avalanche size (grains)","linear"),
            ("outlet_vy_m_s","magnetic","","Magnetizable first-outlet $v_y$ (m/s)","linear"),
            ("kf_star","neck","","Neck fluctuation energy / $mgd$","log"),
            ("largest_membership_jaccard","neck","","Neck aggregate membership Jaccard","linear"))
    for plot,(quantity,group,threshold,xlabel,scale) in zip(axes.flat,panels):
        for case,color in zip(("F13","F14"),COLORS):
            data=groups[case,quantity,group,threshold]
            if not data:
                continue
            x=np.array([float(r["value"]) for r in data]); y=np.array([float(r["ecdf"]) for r in data])
            if scale=="log":
                x=np.maximum(x,1e-12)
            plot.step(x,y,where="post",color=color,label=f"{case}, n={data[0]['sample_n']}")
            if len(x)==1:
                plot.scatter(x,y,s=25,color=color)
        plot.set(xscale=scale,xlabel=xlabel,ylabel="Cumulative fraction",ylim=(0,1.06))
        legend(plot)
    fig.suptitle("Matched D/d = 4 simulations at 0.1 and 1 Hz")
    save(fig,dest,"f13_f14_empirical_distributions")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--review",type=Path,default=ARCHIVE_REVIEW)
    parser.add_argument("--individual-only",action="store_true")
    parser.add_argument("--comparative-only",action="store_true")
    parser.add_argument("--run-id",action="append",default=[])
    args=parser.parse_args()
    apply_paper_style()
    out=args.review
    dest=out/"figures"
    dest.mkdir(exist_ok=True)
    if not args.comparative_only:
        individual(out,args.run_id)
    if not args.individual_only:
        for fn in (plot_n1,plot_screens,plot_survival,plot_bridges,plot_recovery,plot_observed_distributions):
            fn(out,dest)


if __name__=="__main__":
    main()
