"""Write the P1.1 comparison, figures, event catalogue, and review handoff."""
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from characterize_p11 import analyze
from data import ROOT, Run, read_csv, write_csv, write_json
from review_plots import plt, timed_run
from plot_archive import field_label
from summarize_archive import database, events_and_risk
from p11_field_diagnostics import diagnostics

REUSE = {"A01","A03","A05","A06","B05","B06","C02","C05",
         "E01","E03","E04","E05","E06","F01","F13","F14"}


def recovery(events, crossing, stop):
    downs=np.asarray([float(e["time_s"]) for e in crossing if e["in_opening"]=="True" and e["direction"]=="descendente"])
    for gap in events:
        end=float(gap["end_s"])
        limit=end+.10
        after=int(np.count_nonzero((downs>end+1e-10)&(downs<=limit)))
        labels=dict(chunk.split("=") for chunk in gap["basis_thresholds"].split("; "))
        internal=gap["boundary"]=="interior" and gap["end_state"]=="resumed"
        gap.update(crossings_next_100ms=after,followup_s=min(.10,max(0.,stop-end)),
                   recovery_class="sustained under the exploratory threshold" if internal and after>=10 and "50" in labels.get("downward","").split()
                   else "isolated at observed resolution" if internal and after==0 and stop>=limit else
                   "limited or censored follow-up" if internal else gap["end_state"])


def summary(work):
    rows=read_csv(work/"manifest.csv")
    assert len(rows)==36 and all(r["status"]=="COMPLETED" for r in rows)
    prior=[r for r in read_csv(work/"archive_inventory.csv") if r["condition_id"] in REUSE
           and r["mechanical_seed"]=="2026" and float(r["dt_s"])==5e-6]
    retained=[]
    for row in prior:
        analyze(row,work)
        retained.append(row)
    write_csv(work/"reused_controls.csv",retained)
    per=work/"derived/runs"
    results, catalogue, comparisons=[], [], []
    audits=[read_csv(trial/"run_inventory.csv")[0] for trial in sorted(per.iterdir()) if (trial/"manifest.json").exists()]
    by_code={r["condition_id"]:r for r in audits}
    figs=work/"figures"
    figs.mkdir(exist_ok=True)
    individuals=figs/"individual"
    individuals.mkdir(exist_ok=True)
    for audit in audits:
        folder=per/audit["run_id"]
        run=Run.load(ROOT/audit["source"])
        diagnostics(run,folder)
        code=audit["condition_id"]
        r=next(r for r in read_csv(folder/"run_flow.csv") if r["species"]=="all" and float(r["threshold_tg"])==50)
        gap=next(r for r in read_csv(folder/"gap_summary.csv") if r["basis"]=="downward" and float(r["threshold_tg"])==50)
        early=next(r for r in read_csv(folder/"gap_summary.csv") if r["basis"]=="downward" and float(r["threshold_tg"])==1)
        velocities={x["species"]:x for x in read_csv(folder/"outlet_kinematics.csv")}
        flow={x["species"]:x for x in read_csv(folder/"run_flow.csv") if float(x["threshold_tg"])==50}
        regional=read_csv(folder/"common_regional.csv")
        frequency=float(audit["dipolar_frequency_Hz"] or 0)
        locked=frequency>0 and np.isclose(frequency*.01%1,0)
        if locked:
            regional=read_csv(folder/"native_regional.csv")
        neck=[x for x in regional if x["region"]=="neck" and x["species"]=="all"]
        med=lambda key: float(np.median([float(v[key]) for v in neck if v.get(key)])) if any(v.get(key) for v in neck) else None
        result={**r,**{k:audit[k] for k in ("run_id","condition_id","opening_over_d","magnetic_fraction","field_type",
                    "field_orientation_deg","magnetic_Bond","magnetic_Bond_max","gradient_G_T_m","field_frequency_Hz",
                    "physical_profile_id","final_above","end_state","wall_time_s","storage_bytes","observed_drive_cycles","observed_bond_cycles")},
                "pause_count_1tg":early["pauses"],"pause_count_50tg":gap["pauses"],
                "effective_gradient_axis_T_m":run.metadata.get("gradient_G_T_m") or run.metadata.get("force_equivalent_G_T_m"),
                "terminal_50tg":gap["terminal_pauses"],"resumed_50tg":gap["resolved_pauses"],
                "whole_first_velocity_m_s":velocities["all"].get("mean_vy_m_s"),
                "magnetic_rate":flow["magnetic"]["total_net_grains_s"],"normal_rate":flow["normal"]["total_net_grains_s"],
                "relative_mean_outlet_vy":float(velocities["magnetic"]["mean_vy_m_s"])-float(velocities["normal"]["mean_vy_m_s"])
                if velocities["magnetic"].get("mean_vy_m_s") and velocities["normal"].get("mean_vy_m_s") else None,
                "neck_kinetic_mgd":med("kt_star"),"neck_fluctuation_mgd":med("kf_star"),
                "neck_magnetic_mgd":med("um_star"),"neck_magnetic_fraction":med("magnetic_fraction"),
                "neck_largest_magnetic":med("largest_magnetic_n"),
                "common_grid_phase_caution":locked,
                "microscopic_summary_period_s":audit["stored_full_period_s"] if locked else .01}
        results.append(result)
        events=read_csv(folder/"events.csv") if (folder/"events.csv").is_file() else []
        recovery(events,read_csv(folder/"crossings.csv"),float(audit["observation_s"]))
        catalogue.extend(events)
        reference=by_code.get(audit.get("matched_control_id"))
        if reference:
            other_folder=per/reference["run_id"]
            common=min(float(audit["discharge_time_s"] or audit["observation_s"]),
                       float(reference["discharge_time_s"] or reference["observation_s"]))
            def net(path):
                return sum(1 if e["direction"]=="descendente" else -1 for e in read_csv(path/"crossings.csv")
                           if e["in_opening"]=="True" and float(e["time_s"])<=common+1e-12)
            treated,control=net(folder),net(other_folder)
            comparisons.append({"run_id":audit["run_id"],"control_id":reference["run_id"],
                "settled_state_matches":audit["settled_sha256"]==reference["settled_sha256"],
                "species_map_matches":audit["species_sha256"]==reference["species_sha256"],
                "physical_profile_matches":audit["physical_profile_id"]==reference["physical_profile_id"],
                "observation_protocol_matches":audit["observation_protocol_id"]==reference["observation_protocol_id"],
                "shared_exposure_s":common,"treated_net":treated,"control_net":control,
                "paired_net_rate_difference_grains_s":(treated-control)/common})
        if code.startswith("P"):
            native=[{**x,"run":code} for x in read_csv(folder/"native_regional.csv")]
            spans=[{**e,"basis":"downward","threshold_tg":50} for e in events if
                   any(part.startswith("downward=") and "50" in part.split("=")[1].split() for part in e["basis_thresholds"].split("; "))]
            active=folder/"active_intervals.csv"
            rates=read_csv(active) if active.is_file() else []
            info={**audit,"run":code,"D_over_d":audit["opening_over_d"],"field":field_label(audit) if audit["field_type"] not in {"force_only","uniform_force"} else audit["field_type"],
                  "full_discharge_s":audit["discharge_time_s"],"observed_s":audit["observation_s"]}
            if not (individuals/f"{code}_synchronized.png").exists():
                timed_run(individuals,per,native,spans,rates,[info],archive=True)
    write_csv(work/"run_summary.csv",results)
    write_csv(work/"unified_events.csv",catalogue)
    write_csv(work/"control_checks.csv",comparisons)
    indexed=defaultdict(list)
    for event in catalogue:
        indexed[event["run_id"]].append(event)
    write_csv(work/"pause_survival.csv",events_and_risk(indexed))
    return rows,results,catalogue


def figures(work, results):
    panels={
      "static":("magnetic_Bond",("total_net_grains_s","active_gross_grains_s","active_fraction","whole_first_velocity_m_s",
               "neck_kinetic_mgd","neck_fluctuation_mgd","neck_magnetic_mgd","neck_largest_magnetic","pause_count_1tg","final_above")),
      "gradient":("effective_gradient_axis_T_m",("total_net_grains_s","active_fraction","magnetic_rate","normal_rate",
                  "relative_mean_outlet_vy","neck_magnetic_fraction","neck_kinetic_mgd","neck_magnetic_mgd")),
      "frequency":("field_frequency_Hz",("total_net_grains_s","active_fraction","pause_count_1tg","final_above")),
    }
    kinds={"static":{"uniform","none"},"gradient":{"spatial","force_only","uniform_force"},"frequency":{"periodic"}}
    labels={"static":"Static magnetic Bond number","gradient":"Gradient or force-equivalent gradient (T/m)","frequency":"Drive frequency (Hz)"}
    for panel,(xkey,metrics) in panels.items():
        grouped=defaultdict(list)
        for r in results:
            if r["field_type"] not in kinds[panel] or not r[xkey]:
                continue
            key=(r["opening_over_d"],r["physical_profile_id"],r["field_orientation_deg"] if panel=="static" else
                 r["magnetic_Bond_max"] if panel=="frequency" else r["field_type"])
            grouped[key].append(r)
        fig,axes=plt.subplots((len(metrics)+1)//2,2,figsize=(11,2.8*((len(metrics)+1)//2)),layout="constrained")
        for ax,key in zip(axes.flat,metrics):
            for (dd,profile,extra),rows in sorted(grouped.items()):
                points=sorted((float(r[xkey]),float(r[key])) for r in rows if r.get(key) is not None and r[key]!="")
                if not points:
                    continue
                profile_tag="prepared" if "prepared" in profile else "screen" if "extended" in profile else "consolidation"
                label=f"D/d {dd}, {profile_tag}"+(f", {extra}" if extra else "")
                ax.plot(*zip(*points),marker="o",ms=3,label=label)
            ax.set(xlabel=labels[panel],ylabel=key.replace("_"," "))
            if panel=="frequency":
                ax.set_xscale("log")
        axes.flat[0].legend(fontsize=6)
        fig.savefig(work/"figures"/f"{panel}_sweep.png",dpi=155)
        plt.close(fig)

    # These are distributions within a single preparation per line.
    per=work/"derived/runs"
    variables=(("avalanche_size","downward","1.0","Avalanche size (grains)"),
               ("outlet_vy_m_s","magnetic","","First outlet velocity (m/s)"),
               ("kf_star","neck","","Neck fluctuation energy / mgd"),
               ("aggregate_size","neck","","Neck aggregate size (grains)"))
    fig,axes=plt.subplots(2,2,figsize=(10,7),layout="constrained")
    for r in results:
        if r["condition_id"] not in {"PA01","PA02","PA03","F13","F14","PC01"}:
            continue
        source=per/r["run_id"]/"empirical_distributions.csv"
        if not source.exists():
            continue
        distributions=read_csv(source)
        for ax,(quantity,group,threshold,label) in zip(axes.flat,variables):
            data=[d for d in distributions if (d["quantity"],d["group"],d["threshold_tg"])==(quantity,group,threshold)]
            if data:
                x=[float(d["value"]) for d in data]
                y=[float(d["ecdf"]) for d in data]
                ax.step(x,y,where="post",label=f"{r['condition_id']} (n={data[0]['sample_n']})",
                        marker="." if len(data)==1 else None)
            ax.set(xlabel=label,ylabel="Empirical cumulative fraction")
    for ax in axes.flat:
        if ax.lines:
            ax.legend(fontsize=7)
    fig.savefig(work/"figures/empirical_distributions.png",dpi=155)
    plt.close(fig)


def finish(work):
    rows,results,catalogue=summary(work)
    figures(work,results)
    from p11_handoff import write_handoff
    write_handoff(work,rows,results,catalogue)
    derived=work/"derived"
    extra={name:work/f"{name}.csv" for name in ("manifest","archive_inventory","reused_controls","unified_events",
           "run_summary","control_checks","pause_survival","proposed_replicates","microscopy_candidates")}
    if not (derived/"observables.sqlite").exists():
        write_json(work/"database_tables.json",database(derived,extra))
