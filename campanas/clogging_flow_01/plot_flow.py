"""Plot net outlet flow over the entire observation and summarize pauses."""

import csv
import json
import math
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from ejecutar_campana import ROOT, read_csv
from whole_flow import aperture_events, binned_flow

FOLLOWUP = {
    "F01": "D/d 4.5 · vertical Bo 15",
    "F02": "D/d 3 · 0.01 Hz · 50% magnetic",
    "F03": "D/d 3 · 0.01 Hz · 100% magnetic",
    "F04": "D/d 3 · 0.01 Hz · 25% magnetic",
    "F05": "D/d 3 · no field",
    "F06": "D/d 3 · static H30 · 50% magnetic",
}
OUTCOMES = {"EXHAUSTED":"Full discharge", "HORIZON":"2 s limit", "UPPER_ESCAPE":"Upper escape"}
SWEEP_ORDER = ("F07","F08","F09","F13","F10","F11","F12","F14")


def screen_label(row):
    field=row["field_type"]
    if field=="none":
        setting="no field"
    elif field=="uniform":
        direction="H" if row["field_orientation_deg"]=="90" else "V"
        setting=f"{direction}{row['magnetic_Bond']}"
    elif field=="spatial":
        setting=f"G {float(row['gradient_G_T_m']):+g} T/m"
    else:
        setting=f"{row['field_frequency_Hz']} Hz · peak Bo {row['magnetic_Bond_max']}"
    return f"D/d {row['opening_over_d']} · {setting}"


def observation(row):
    if row["status"]!="COMPLETED":
        return None
    folder=ROOT/row["result_path"]
    run=json.loads((folder/"run.json").read_text())
    stop=float(run["observed_time_s"])
    events=aperture_events(folder/"datos/eventos_cruce.csv")
    time_bins=binned_flow(events,stop)
    broad_bins=binned_flow(events,stop,.050)
    destination=HERE/"flow_csv"/f"{row['planned_run_id']}.csv"
    destination.parent.mkdir(exist_ok=True)
    with destination.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(time_bins[0]))
        writer.writeheader()
        writer.writerows(time_bins)
    return run,events,time_bins,broad_bins


def plot(observations, path, ncols, title="Net outlet flow over the entire observation",
         mark_minima=False):
    nrows=(len(observations)+ncols-1)//ncols
    fig,axes=plt.subplots(nrows,ncols,figsize=(ncols*3.95,nrows*2.5+.65),
                           sharex=True,sharey=True,squeeze=False)
    bottom,top={1:(.20,.79),2:(.12,.88)}.get(nrows,(.09,.92))
    fig.subplots_adjust(left=.09,right=.98,bottom=bottom,top=top,hspace=.63,wspace=.16)
    fig.suptitle(title,x=.09,y=.98,ha="left",fontsize=17)
    for ax,(ident,label,result) in zip(axes.flat,observations):
        ax.set_title(f"{ident}   {label}",loc="left",fontsize=9,pad=7,color="#223549")
        ax.axhline(0,color="#a3adb7",lw=.75)
        ax.grid(axis="y",alpha=.17)
        ax.spines[["top","right"]].set_visible(False)
        ax.set_xlim(0,2)
        ax.tick_params(labelsize=8,length=3)
        if result is None:
            ax.text(.5,.47,"Pending",transform=ax.transAxes,ha="center",color="#5f6b75",fontsize=9)
            continue
        run,_,fine,broad=result
        stop=run["observed_time_s"]
        if mark_minima:
            frequency=float(run["field_frequency_Hz"])
            for cycle in range(math.ceil(2*frequency*stop)):
                minimum=(.25+.5*cycle)/frequency
                if minimum<=stop:
                    ax.axvline(minimum,color="#906180",ls=":",lw=.9,zorder=0)
        for bins,color,alpha,width in ((fine,"#5ba9d1",.7,.75),(broad,"#184d71",1,1.45)):
            ax.stairs([b["net_grains_per_s"] for b in bins],
                      [bins[0]["start_s"]]+[b["end_s"] for b in bins],
                      baseline=None,color=color,alpha=alpha,linewidth=width)
        if stop<1.999:
            ax.axvspan(stop,2,color="#eef1f4",zorder=-2)
        state=OUTCOMES.get(run["termination_reason"],run["termination_reason"])
        ax.text(.98,.94,f"{state} · {run['N_above_neck_at_stop']} above",transform=ax.transAxes,
                ha="right",va="top",fontsize=7.5,color="#536373",
                bbox={"facecolor":"white","edgecolor":"none","alpha":.78,"pad":1})
    for ax in list(axes.flat)[len(observations):]:
        ax.set_visible(False)
    fig.supxlabel("Time after opening (s)",fontsize=9,y=.045)
    fig.supylabel("Net crossings per second",fontsize=9,x=.02)
    legend="Light blue 10 ms   ·   Dark blue 50 ms   ·   Shaded outside observation"
    if mark_minima:
        legend="Light blue 10 ms   ·   Dark blue 50 ms   ·   Dotted Bo minima"
    fig.text(.97,.965,legend,
             ha="right",va="top",fontsize=8,color="#4c626e")
    fig.savefig(path,dpi=175,facecolor="white")
    plt.close(fig)


def summarize(observations, sweep):
    lines=[
        "# Whole-discharge flow and clogging screen", "",
        "Net flow counts all downward aperture crossings minus upward crossings. The 10 ms CSV series also gives unique first crossings, cumulative counts, and bin exposure.",
        "The plots show zeros and pauses throughout the observed interval. The shaded area begins when observation ends. All times are measured from plug removal.", "",
        "| Run | Setting | Outcome | Grains above | Full discharge (s) | First crossings | Longest resolved gap (s) | End gap (s) | Resumptions ≥ t_g | Resumptions ≥ 50 t_g |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for ident,setting,result in observations:
        if result is None:
            continue
        run,events,fine,_=result
        first=sorted(float(row["time_s"]) for row in events if row["first_crossing"]=="True")
        gaps=[later-earlier for earlier,later in zip(first,first[1:])]
        end=run["observed_time_s"]-(first[-1] if first else 0)
        tg=run["derived"]["tg_s"]
        duration=run.get("discharge_time_s")
        duration=f"{duration:.4f}" if duration is not None else "—"
        longest=f"{max(gaps):.4f}" if gaps else "—"
        assert len(first)==fine[-1]["cumulative_first"]
        state=OUTCOMES.get(run["termination_reason"],run["termination_reason"])
        lines.append(f"| {ident} | {setting} | {state} | {run['N_above_neck_at_stop']} | {duration} | {len(first)} | "
                     f"{longest} | {end:.4f} | {sum(gap>=tg for gap in gaps)} | "
                     f"{sum(gap>=50*tg for gap in gaps)} |")
    lines += [
        "", "A resolved gap lies between two first crossings. The end gap remains open at the observation limit.",
        "With phase zero and a 0.01 Hz field, the dipolar forcing period is 50 s. Bo drops only from 30 to 29.53 in 2 s.",
        "", "[Follow-up flow curves](followup_flow.png) · [Vertical-field comparison](vertical_field_flow.png) · "
        "[Earlier extreme-field flow curves](extreme_screen_flow.png) · [Flow CSVs](flow_csv/).", "",
    ]
    if sweep:
        lines += [
            "## Frequency sweep at peak Bo = 30", "",
            "The dotted lines in the sweep plot mark zero-Bond times within the observation. "
            "A first outlet crossing after opening is the onset of flow. A resumption below follows a prior first crossing and a resolved gap of at least 10 gravitational times.",
            "", "| Run | First crossing (s) | Resumptions after a gap ≥ 10 t_g |",
            "|---|---:|---|",
        ]
        for ident,_,result in sweep:
            if result is None:
                continue
            run,events,_,_=result
            crossings=sorted(float(r["time_s"]) for r in events if r["first_crossing"]=="True")
            frequency=float(run["field_frequency_Hz"])
            peak=float(run["magnetic_Bond_max"])
            threshold=10*run["derived"]["tg_s"]
            resumes=[f"{b:.3f} s after {b-a:.3f} s (Bo {peak*math.cos(2*math.pi*frequency*b)**2:.2f})"
                     for a,b in zip(crossings,crossings[1:]) if b-a>=threshold]
            first=f"{crossings[0]:.4f}" if crossings else "—"
            lines.append(f"| {ident} | {first} | {', '.join(resumes) or '—'} |")
        lines += ["", "[Frequency-sweep flow curves and zero-Bond times](frequency_sweep_flow.png).", ""]
    (HERE/"RESULTS.md").write_text("\n".join(lines))


def main():
    previous=read_csv(HERE.parent/"extreme_fields_01/plan.csv")
    follow=read_csv(HERE/"plan.csv")
    screen_rows=[(r["condition_id"],screen_label(r),observation(r)) for r in sorted(previous,key=lambda r:r["condition_id"])]
    follow_rows=[]
    for row in sorted(follow,key=lambda r:r["condition_id"]):
        ident=row["condition_id"]
        fraction=float(row["magnetic_fraction"])
        label=FOLLOWUP.get(ident,f"D/d {row['opening_over_d']} · {row['field_frequency_Hz']} Hz · {fraction:.0%} magnetic")
        follow_rows.append((ident,label,observation(row)))
    plot(screen_rows,HERE/"extreme_screen_flow.png",4)
    plot([row for row in follow_rows if row[0] in FOLLOWUP],HERE/"followup_flow.png",3)
    cases={row[0]:row for row in (*screen_rows,*follow_rows)}
    plot([cases[k] for k in ("E01","F01","E04")],HERE/"vertical_field_flow.png",3,
         "Vertical field and intermittency at D/d = 4.5")
    sweep=[cases[k] for k in SWEEP_ORDER if k in cases]
    if sweep:
        plot(sweep,HERE/"frequency_sweep_flow.png",4,"Frequency sweep at peak Bo = 30",mark_minima=True)
    summarize(follow_rows,sweep)


if __name__=="__main__":
    main()
