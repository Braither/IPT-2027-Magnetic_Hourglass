"""Align gap episodes with saved microscopy and matched active controls."""

import math
import numpy as np

from magnetic import field_at


def probe_steps(run, intervals, signals, regular_steps, native_steps, threshold_tg, limit, downs=()):
    eligible=[e for e in intervals if e["is_pause"] and e["basis"]=="downward" and e["threshold_tg"]==threshold_tg]
    eligible=sorted(eligible,key=lambda row:(-row["duration_s"],row["start_s"]))[:limit]
    below=math.ceil(run.opening_step/native_steps)*native_steps
    above=math.floor((run.opening_step+run.stop/run.dt+1.e-5)/native_steps)*native_steps
    if above<below:
        return {}
    def step_at(t):
        return max(below,min(above,round((t/run.dt+run.opening_step)/native_steps)*native_steps))
    event_targets={}
    for row in eligible:
        a,b=row["start_s"],row["end_s"]
        mid=(a+b)/2
        targets={"before":None if a==0 else step_at(max(0,a-.02)), "during":step_at(mid),
                 "end":step_at(b),"after":step_at(min(run.stop,b+.02)) if row["end_state"]=="resumed" else None}
        available=[]
        desired=float(np.interp(mid,signals["time_s"],signals["above"]))
        field=field_at(run.metadata,mid)
        crossings=np.asarray(downs)
        for step in regular_steps:
            t=(step-run.opening_step)*run.dt
            if a-.01<=t<=b+.01:
                continue
            active=np.searchsorted(crossings,t+.01)-np.searchsorted(crossings,t-.01)
            if not active:
                continue
            above_t=float(np.interp(t,signals["time_s"],signals["above"]))
            now=field_at(run.metadata,t)
            if (abs(above_t-desired)<=.05*run.initial and field.kind==now.kind
                    and abs(now.bond-field.bond)<=max(.25,.05*field.bond)
                    and abs(now.gradient-field.gradient)<1.e-8
                    and abs(math.remainder(now.theta-field.theta,2*math.pi))<=math.radians(2)):
                available.append((abs(above_t-desired),abs(now.bond-field.bond),abs(t-mid),step))
        targets["matched_active"]=min(available)[-1] if available else None
        event_targets[row["event_id"]]=targets
    return event_targets


def synchronize(intervals, targets, structures, regional, link_d):
    structure_index={s["step"]:s for s in structures}
    regional_index={(r["step"],r["region"]):r for r in regional if r["species"]=="all"}
    labels=[]
    events={row["event_id"]:row for row in intervals}
    for ident,phases in targets.items():
        event=events[ident]
        observed=[]
        for phase,step in phases.items():
            structure=structure_index.get(step)
            if not structure:
                labels.append({"event_id":ident,"phase":phase,"sampling":"unavailable"})
                continue
            neck=regional_index.get((step,"neck"),{})
            above=regional_index.get((step,"above"),{})
            right_fields={key:structure.get(key) for key in ("geometric_wall_bridge",
                          f"magnetic_wall_bridge_{link_d:g}d",f"combined_wall_bridge_{link_d:g}d",
                          "magnetic_largest_component","magnetic_largest_Rg_m","magnetic_largest_axis_deg",
                          "magnetic_largest_S2",f"attractive_{link_d:g}d_jaccard","geometry_jaccard")}
            labels.append({"event_id":ident,"phase":phase,"sampling":"full_snapshot",
                           "step":step,"time_s":structure["time_s"],"grains_above":above.get("N"),
                           "bond":neck.get("bond"),"gradient_T_m":neck.get("gradient_T_m"),
                           "orientation_deg":neck.get("orientation_deg"),"field_kind_phase":neck.get("wave_phase_rad"),
                           "neck_N":neck.get("N"),"neck_kt_J":neck.get("kt_J"),"neck_kr_J":neck.get("kr_J"),
                           "neck_magnetic_energy_J":(neck.get("magnetic_pair_J",0)+neck.get("magnetic_induction_J",0))
                           if neck else None,"neck_packing_fraction":neck.get("nominal_center_packing_fraction"),
                           "neck_magnetic_fraction":neck.get("magnetic_fraction"),**right_fields})
            if phase in ("during","end") and event["start_s"]<=structure["time_s"]<=event["end_s"]+1.e-9:
                observed.append(right_fields)
        if not observed:
            event["structural_evidence"]="missing_sample_inside_event"
            continue
        geom=any(row["geometric_wall_bridge"] for row in observed)
        mag=any(row[f"magnetic_wall_bridge_{link_d:g}d"] for row in observed)
        mixed=any(row[f"combined_wall_bridge_{link_d:g}d"] for row in observed)
        event["structural_evidence"]=(
            "contact_and_magnetic_bridge_candidates" if geom and mag else "geometric_contact_bridge_candidate" if geom
            else "magnetic_bridge_candidate" if mag else "combined_bridge_candidate" if mixed
            else "no_bridge_in_selected_snapshots")
        event["structural_frames_inside_event"]=len(observed)
        event["matched_active_snapshot"]=phases.get("matched_active") in structure_index
    return labels
