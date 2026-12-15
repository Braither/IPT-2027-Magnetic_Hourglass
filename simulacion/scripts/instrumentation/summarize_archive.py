"""Consolidate archive products, with comparisons on documented matched axes."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
import csv
import json
from pathlib import Path
import re
import sqlite3

import numpy as np

from data import CAMPAIGN, ROOT, Run, read_csv, write_csv, write_json
from events import survival
from review_archive import ARCHIVE_REVIEW, audited_run
from review_events import describe

NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z")
POP_BANDS = ((1.,.85),(.85,.75),(.75,.65),(.65,.55),(.55,.45),(.45,.35),(.35,.30),(.30,0.))
OVERVIEW = ("total_net_grains_s", "active_gross_grains_s", "active_fraction", "pause_frequency_s",
            "avalanche_size_median", "resolved_pause_median_s", "outlet_vy_m_s", "neck_kt_star", "neck_kr_star",
            "neck_kf_star", "neck_um_star", "neck_mean_speed_m_s", "neck_largest_magnetic_n",
            "neck_largest_membership_jaccard", "geometric_frame_fraction")


def number(value):
    if value in ("", None):
        return None
    if value in ("True", "False"):
        return int(value == "True")
    if isinstance(value, str) and NUMBER.fullmatch(value):
        if len(value) <= 15 and "." not in value and "e" not in value.lower():
            return int(value)
        if "." in value or "e" in value.lower():
            return float(value)
    return value


def products(folder, name):
    for path in sorted((folder/"runs").glob(f"*/{name}.csv")):
        if (path.parent/"manifest.json").is_file():
            yield path


def load(folder, name):
    return [r for path in products(folder, name) for r in read_csv(path)]


def series_key(row):
    return (row["run_id"], row["species"])


def audit_products(output):
    scope = read_csv(output/"archive_scope.csv")
    by_id = {r["run_id"]: r for r in load(output, "run_inventory")}
    if set(by_id) != {r["run_id"] for r in scope}:
        raise ValueError("Completed outputs do not yet cover the scope")
    projected = []
    for r in scope:
        run = Run.load(ROOT/r["source"])
        row = by_id[run.ident]
        canon = audited_run(r, run)
        row.update(canon)
        row["N_magnetic_initial"] = sum(kind == 1 for kind in run.species.values())
        projected.append(row)
    quality = load(output, "data_quality")
    for row in projected:
        q = next(q for q in quality if q["run_id"] == row["run_id"])
        q["species_absence"] = "normal species absent from preparation" if int(row["N_magnetic_initial"]) == int(row["N_initial"]) else ""
        q["full_dump_timestamp_support"] = "native saved steps; no microscopic interpolation"
    return projected, quality


def population_microscopy(output, audits):
    rows = []
    for audit in audits:
        folder = output/"runs"/audit["run_id"]
        macro = read_csv(folder/"macro.csv")
        t = np.asarray([float(r["time_s"]) for r in macro])
        n = np.asarray([int(round(float(r["above"]))) for r in macro])
        subset = defaultdict(list)
        for row in read_csv(folder/"common_regional.csv"):
            if row["region"] not in ("neck","R1") or float(row["N"]) == 0:
                continue
            i = max(0, int(np.searchsorted(t,float(row["time_s"])+1e-12,side="right"))-1)
            fraction = n[i]/int(audit["N_initial"])
            band = next(((high,low) for high,low in POP_BANDS if low < fraction <= high+1e-10), None)
            if band:
                subset[(*band,row["region"],row["species"])].append(row)
        for (high,low,region,species), values in subset.items():
            for metric in ("kt_star","kr_star","kf_star","um_star","mean_speed_m_s","packing_fraction",
                           "magnetic_fraction","largest_magnetic_n","largest_membership_jaccard"):
                stats = describe([number(r.get(metric)) for r in values])
                if stats["n"]:
                    rows.append({"run_id":audit["run_id"],"condition_id":audit["condition_id"],
                                 "fraction_upper":high,"fraction_lower_exclusive":low,"region":region,
                                 "species":species,"quantity":metric,**stats})
    return rows


def overview(output, audits):
    summaries = {(r["run_id"],r["region"],r["species"],r["quantity"]):number(r.get("median"))
                 for r in load(output,"common_regional_summary")}
    velocities = {series_key(r): r for r in load(output,"outlet_kinematics")}
    exposure = {(r["run_id"],float(r["threshold_tg"])):r for r in load(output,"gap_summary")
                if r["basis"] == "downward"}
    empirical = {(r["run_id"],r["quantity"],r["group"],number(r["threshold_tg"])):number(r.get("median"))
                 for r in load(output,"empirical_summary")}
    pop = {series_key(r):r for r in load(output,"population_windows")
           if float(r["fraction_start"])==.85 and float(r["fraction_end"])==.3}
    meta = {r["run_id"]:r for r in audits}
    geo = {}
    for path in products(output,"common_bridge"):
        rows=read_csv(path)
        geo[rows[0]["run_id"]] = sum(r["geometric_bridge"] == "True" for r in rows)/len(rows)
    catalog = load(output,"events")
    intervals = defaultdict(list)
    for e in catalog:
        if e["boundary"] == "interior" and e["end_state"] == "resumed" and "downward=" in e["basis_thresholds"]:
            intervals[e["run_id"]].append(float(e["duration_s"]))
    result = []
    for row in load(output,"run_flow"):
        if float(row["threshold_tg"]) not in (5.,50.):
            continue
        key = series_key(row)
        ident,species = key
        m = meta[ident]
        threshold=float(row["threshold_tg"])
        gap = exposure[(ident,threshold)]
        cutoff = threshold*float(m["t_g_s"])
        result.append({**{k: number(v) for k,v in row.items()}, "condition_id":m["condition_id"],
                       "study":m["study"], "outcome":m["end_state"], "seed":m["mechanical_seed"],
                       "dt_us":float(m["dt_s"])*1e6, "N_above_at_end":m["final_above"],
                       "full_discharge_s":number(m["discharge_time_s"]), "snapshots_native":m["snapshots"],
                       "N_initial_species":int(m["N_initial"] if species=="all" else m["N_magnetic_initial"]
                                               if species=="magnetic" else int(m["N_initial"])-int(m["N_magnetic_initial"])),
                       "pause_frequency_s":number(gap["pauses_per_s"]) if species=="all" else None,
                       "resolved_pause_median_s":describe([v for v in intervals[ident] if v>=cutoff]).get("median")
                       if species=="all" else None,
                       "avalanche_size_median":empirical.get((ident,"avalanche_size","downward",threshold))
                       if species=="all" else None,
                       "outlet_vy_m_s":number(velocities[key].get("mean_vy_m_s")),
                       "geometric_frame_fraction":geo[ident] if species=="all" else None,
                       **{"pop_85_to_30_"+k:number(v) for k,v in pop[key].items() if k not in
                          {"run","run_id","species","fraction_start","fraction_end"}},
                       **{f"neck_{metric}":summaries.get((ident,"neck",species,metric)) for metric in
                          ("kt_star","kr_star","kf_star","um_star","mean_speed_m_s","largest_magnetic_n","largest_membership_jaccard")}})
    for row in result:
        if row["N_initial_species"] == 0:
            for k in OVERVIEW:
                row[k] = None
    return result


def comparison_panels(audits):
    ident = defaultdict(list)
    for row in audits:
        ident[row["condition_id"]].append(row)
    panels = {}
    def add(name, axes, cases, scope):
        members = [row for case in cases for row in ident[case]]
        if members:
            panels[name] = axes, members, scope
    add("N1 no-field timestep", "DEM step", ("A01",), "two prepared seeds compared within seed")
    add("N1 horizontal Bo 10 timestep", "DEM step", ("A03",), "two prepared seeds compared within seed")
    add("N1 field control", "no field vs horizontal Bo 10", ("A01","A03"),
        "pair on common seed, DEM step and settled state")
    for aperture,cases in (("4.5",("E01","F01","E03","E04","E05","E06")),("7",("E02","E07","E08","E09","E10"))):
        add(f"Static field at D/d {aperture}", "Bond and orientation", cases, "matched settlement within aperture")
    add("Spatial gradient sign at D/d 6", "gradient sign", ("E11","E12"),
        "matched settlement; upper escape competing at 0.05 s")
    add("Periodic Bo 20 at D/d 6", "frequency", ("E13","E14"), "matched settlement")
    add("D/d 3 static controls", "field on/off", ("F05","F06"), "matched settlement")
    for fraction,cases in (("25%",("F04","F09","F12")),("50%",("F02","F07","F10")),("100%",("F03","F08","F11"))):
        add(f"D/d 3 frequency at {fraction}", "frequency", cases, "same settled state within composition")
    for freq,cases in (("0.01",("F04","F02","F03")),("0.1",("F09","F07","F08")),("1",("F12","F10","F11"))):
        add(f"D/d 3 composition at {freq} Hz", "magnetizable fraction", cases,
            "same placement; changed species map and serialized settlement")
    add("D/d 4 frequency at 50%", "frequency", ("F13","F14"), "matched settlement")
    for freq,cases in (("0.1",("F07","F13")),("1",("F10","F14"))):
        add(f"Aperture screen at {freq} Hz", "aperture and prepared geometry", cases,
            "same field schedule and composition; different prepared states; descriptive screen")
    for label,cases in (("No field",("E01","E02")), ("Horizontal Bo 20",("E03","E07")),
                        ("Vertical Bo 20",("E04","E08")), ("Horizontal Bo 30",("E05","E09")),
                        ("Vertical Bo 30",("E06","E10"))):
        add(f"Aperture screen for {label}", "aperture and prepared geometry", cases,
            "filled geometry changes with aperture; descriptive screen")
    return panels


def compare_groups(output, audits, values):
    panels = comparison_panels(audits)
    since = {(r["run_id"],r["species"],r["threshold_tg"]):r for r in values}
    rows,pairs,reference = [],[],[]
    crossings = defaultdict(list)
    for e in load(output,"crossings"):
        if e["in_opening"] == "True":
            crossings[e["run_id"]].append(e)
    for name,(axis,members,scope) in panels.items():
        for a in members:
            for species in ("all","magnetic","normal"):
                for threshold in (5.,50.):
                    v = since[a["run_id"],species,threshold]
                    rows.append({"panel":name,"axis":axis,"scope":scope,**v,
                                 **{k:a[k] for k in ("opening_over_d","field_type","magnetic_Bond","field_orientation_deg",
                                                     "magnetic_Bond_max","field_frequency_Hz","gradient_G_T_m","magnetic_fraction")}})
        for a,b in combinations(members,2):
            if name.startswith("N1"):
                if a["mechanical_seed"] != b["mechanical_seed"]:
                    continue
                if name == "N1 field control" and a["dt_s"] != b["dt_s"]:
                    continue
            a_id,b_id = a["run_id"],b["run_id"]
            common = min(float(since[a_id,"all",50.]["exposure_s"]), float(since[b_id,"all",50.]["exposure_s"]))
            for species in ("all","magnetic","normal"):
                def cross_at(ident):
                    r = [e for e in crossings[ident] if float(e["time_s"]) <= common and
                         (species=="all" or species==e["species"])]
                    return sum(1 if e["direction"]=="descendente" else -1 for e in r)
                x,y = since[a_id,species,50.],since[b_id,species,50.]
                left,right = cross_at(a_id),cross_at(b_id)
                pairs.append({"panel":name,"scope":scope,"left_run":a_id,"right_run":b_id,"species":species,
                              "common_exposure_s":common,"left_net":left,"right_net":right,
                              "net_common_difference_grains_per_s":(right-left)/common,
                              "left_full_time_s":x["full_discharge_s"],"right_full_time_s":y["full_discharge_s"],
                              "settled_hash_matches":bool(a["settled_sha256"] and a["settled_sha256"]==b["settled_sha256"]),
                              "placement_hash_matches":bool(a["placement_sha256"] and a["placement_sha256"]==b["placement_sha256"]),
                              **{f"delta_{key}":y[key]-x[key] if x[key] is not None and y[key] is not None else None
                                 for key in OVERVIEW}})
        if not name.startswith("N1"):
            continue
        for step in (5.,1.,.2):
            sample = [since[r["run_id"],"all",50.] for r in members if np.isclose(float(r["dt_s"])*1e6,step)]
            for cond in sorted({v["condition_id"] for v in sample}):
                sub = [v for v in sample if v["condition_id"]==cond]
                for quantity in (*OVERVIEW,"full_discharge_s"):
                    reference.append({"panel":name,"condition":cond,"dt_us":step,"quantity":quantity,
                                      "n_preparations":len(sub), **describe([v[quantity] for v in sub])})
    return rows,pairs,reference


def numerical_n1(audits, overview_rows):
    a = {(row["condition_id"],int(row["mechanical_seed"]),round(float(row["dt_s"])*1e6,3)):row
         for row in audits if row["consolidation_stage"] == "N1"}
    flow = {row["run_id"]:row for row in overview_rows if row["species"]=="all" and row["threshold_tg"]==50}
    rows = []
    for (condition,seed,us),run in a.items():
        old=a[condition,seed,.2]
        control=a["A01",seed,us]
        control_ref=a["A01",seed,.2]
        ref=flow[old["run_id"]]
        obs=flow[run["run_id"]]
        eta=1-obs["total_net_grains_s"]/flow[control["run_id"]]["total_net_grains_s"]
        eta_ref=1-ref["total_net_grains_s"]/flow[control_ref["run_id"]]["total_net_grains_s"]
        rows.append({"condition":condition,"seed":seed,"dt_us":us,"run_id":run["run_id"],
                     "reference_run_id":old["run_id"],"end_state":run["end_state"],"N_above_end":run["final_above"],
                     "full_discharge_s":obs["full_discharge_s"], "delta_full_discharge_s":obs["full_discharge_s"]-ref["full_discharge_s"],
                     "wall_time_s":float(run["wall_time_s"]),"wall_speedup_vs_dt0p2":float(old["wall_time_s"])/float(run["wall_time_s"]),
                     "net_grains_s":obs["total_net_grains_s"],
                     "relative_net_flow_error_pct":100*(obs["total_net_grains_s"]/ref["total_net_grains_s"]-1),
                     "matched_flow_suppression_pct":100*eta if condition=="A03" else None,
                     "suppression_delta_pp_vs_dt0p2":100*(eta-eta_ref) if condition=="A03" else None})
    return sorted(rows,key=lambda r:(r["condition"],r["seed"],r["dt_us"]))


def events_and_risk(catalogs):
    risks = []
    for ident, group in catalogs.items():
        for boundary,cohort in (("after outlet flow",{"interior","terminal"}),("time to first outlet flow",{"opening","whole"})):
            for threshold in (.5,1.,2.,5.,10.,50.):
                chosen = []
                for row in group:
                    labels = {k: [float(v) for v in text.split()] for k,text in
                              (part.split("=") for part in row["basis_thresholds"].split("; "))}
                    if row["boundary"] in cohort and threshold in labels.get("downward",()):
                        chosen.append((float(row["duration_s"]),row["end_state"]))
                for stats in survival(chosen):
                    risks.append({"run_id":ident,"risk_origin":boundary,"threshold_tg":threshold,
                                  "n_runs":1,"n_events":len(chosen),**stats})
    return risks


def priorities(output, catalogs, audits):
    rows = []
    audit_idx = {a["run_id"]:a for a in audits}
    bridge = [r for r in load(output,"bridge_event_phases") if r["phase"]=="during" and r["quantity"]=="coverage"]
    bridge_idx = {}
    for b in bridge:
        i=b["event_id"]
        if i not in bridge_idx or float(b["sampling_period_s"])<float(bridge_idx[i]["sampling_period_s"]):
            bridge_idx[i]=b
    events = [e for group in catalogs.values() for e in group]
    def select(role,event,reason):
        if event is None:
            return
        b=bridge_idx.get(event["event_id"],{})
        rows.append({"role":role,"run_id":event["run_id"],"event_id":event["event_id"],
                     "start_s":event["start_s"],"end_s":event["end_s"],"duration_s":event["duration_s"],
                     "end_state":event["end_state"],"geom_fraction":b.get("spanning_fraction"),
                     "magnetic_fraction_spanning":b.get("magnetic_spanning_fraction"),
                     "combined_fraction_spanning":b.get("combined_spanning_fraction"),
                     "control_s":event["matched_active_time_s"],"reason":reason})
    longest = sorted((e for e in events if e["boundary"]=="interior" and e["end_state"]=="resumed" and
                      "downward=" in e["basis_thresholds"] and float(e["duration_tg"])>=50),
                     key=lambda r:float(r["duration_s"]),reverse=True)
    for e in longest:
        select("Prolonged resolved pause",e,"A later downward crossing bounds the pause; candidate for synchronized contact and field power measurements")
    ordinary = next(e for e in events if e["run"]=="E01" and e["matched_active"]=="True")
    rows.append({"role":"Ordinary active flow and no-field control","run_id":ordinary["run_id"],
                 "event_id":ordinary["event_id"],"start_s":ordinary["matched_active_time_s"],
                 "control_s":ordinary["matched_active_time_s"],
                 "reason":"Saved active window in a run that emptied; ordinary motion and baseline forces with the field off"})
    short = next(e for e in events if e["run"]=="E01" and e["boundary"]=="interior" and
                 0.004<=float(e["duration_s"])<.04 and int(e["n_during_native"])>=2 and e["matched_active"]=="True")
    select("Short resolved pause",short,"The archive contains native snapshots inside the gap and a same-run active comparator")
    for case in ("E03","F14","F05"):
        example = max((e for e in events if audit_idx[e["run_id"]]["condition_id"]==case
                       and e["end_state"]=="right_censored"),key=lambda r:float(r["duration_s"]),default=None)
        select("Sustained arrest" if case!="F05" else "Mechanical-geometry candidate with field off",
               example,"Persistent outlet gap; membership motion and direct contact/wall reactions can be recorded together")
    for name,key,description in (
            ("Magnetic candidate","magnetic_spanning_fraction","Attractive graph crosses the channel in saved frames"),
            ("Combined candidate","combined_spanning_fraction","Contact-plus-attraction graph spans in saved frames; near-matches for forces are available")):
        candidate = max((e for e in events if e["event_id"] in bridge_idx and e["end_state"]=="right_censored"
                         and number(bridge_idx[e["event_id"]].get(key)) not in (None,0) and
                         (key!="combined_spanning_fraction" or number(bridge_idx[e["event_id"]]["spanning_fraction"]) <
                          number(bridge_idx[e["event_id"]][key]))),
                        key=lambda e:(float(bridge_idx[e["event_id"]][key]),float(e["duration_s"])),default=None)
        if candidate is None and name=="Combined candidate":
            candidate=max((e for e in events if e["event_id"] in bridge_idx and e["matched_active"]=="True"
                           and float(bridge_idx[e["event_id"]]["magnetic_spanning_fraction"] or 0)>0
                           and float(bridge_idx[e["event_id"]]["spanning_fraction"] or 0)>0),
                          key=lambda e:float(e["duration_s"]),default=None)
            description="Both independent graphs span during the event; the checked union can transmit paths through either edge type"
        select(name,candidate,description)
    return rows,longest


def paired_bridges(rows, events):
    quantities=("velocity_rms_m_s","displacement_d","members_retained_fraction","edges_retained_fraction",
                "bridge_n","geometric_coordination","bridge_magnetic_fraction","magnetic_links_internal")
    matched={e["event_id"]:e for group in events.values() for e in group if e["matched_active"]=="True"}
    index=defaultdict(dict)
    for row in rows:
        if row["event_id"] in matched and row["phase"] in ("during_midpoint","matched_active"):
            index[row["event_id"],row["sampling_period_s"],row["quantity"]][row["phase"]]=row
    result=[]
    for (ident,period,quantity),pair in index.items():
        if quantity not in ("coverage",*quantities) or not {"during_midpoint","matched_active"}<=pair.keys():
            continue
        p,c=(pair[key] for key in ("during_midpoint","matched_active"))
        for q in (("spanning_fraction","magnetic_spanning_fraction","combined_spanning_fraction") if quantity=="coverage" else ("median",)):
            v,w=number(p.get(q)),number(c.get(q))
            result.append({"run_id":p["run_id"],"event_id":ident,"sampling_period_s":float(period),
                           "quantity":q if quantity=="coverage" else quantity,
                           "boundary":matched[ident]["boundary"],"end_state":p["end_state"],
                           "pause_snapshots":int(p["snapshots"]),"control_snapshots":int(c["snapshots"]),
                           "pause_bridge_frames":int(p["bridge_frames"]),"control_bridge_frames":int(c["bridge_frames"]),
                           "pause_value":v,"control_value":w,"pause_minus_control":v-w if v is not None and w is not None else None})
    return result


def database(output, extra):
    dest=output/"observables.sqlite"
    partial=output/"observables.sqlite.partial"
    if dest.exists() or partial.exists():
        raise FileExistsError("Consolidate to a fresh database path")
    paths=defaultdict(list)
    for path in sorted((output/"runs").glob("*/*.csv")):
        if (path.parent/"manifest.json").is_file():
            paths[path.stem].append(path)
    for name,path in extra.items():
        if path.is_file():
            paths[name]=[path]
    def quote(key):
        return '"' + key.replace('"','""') + '"'
    with sqlite3.connect(partial) as conn:
        counts={}
        for name,files in sorted(paths.items()):
            cols={}
            for path in files:
                with path.open(newline="") as f:
                    cols.update(dict.fromkeys(next(csv.reader(f))))
            table=quote(name)
            conn.execute(f"CREATE TABLE {table} ({','.join(map(quote,cols))})")
            query=f"INSERT INTO {table} VALUES ({','.join('?' for _ in cols)})"
            for path in files:
                with path.open(newline="") as f:
                    conn.executemany(query,(tuple(number(row.get(c)) for c in cols) for row in csv.DictReader(f)))
            if "run_id" in cols:
                scope = ["run_id"]
                if "time_s" in cols:
                    scope.append("time_s")
                conn.execute(f"CREATE INDEX {quote(name+'_by_run')} ON {table} ({','.join(map(quote,scope))})")
            counts[name]=conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
        assert conn.execute("PRAGMA integrity_check").fetchone()[0] == "ok"
    partial.rename(dest)
    return counts


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ARCHIVE_REVIEW)
    args=parser.parse_args()
    out=args.output
    if (out/"observables.sqlite").exists() or (out/"observables.sqlite.partial").exists():
        parser.error("Consolidation requires an output folder without a previously generated database")
    audits,quality=audit_products(out)
    values=overview(out,audits)
    comparisons,pairs,between=compare_groups(out,audits,values)
    catalogs=defaultdict(list)
    for e in load(out,"events"):
        catalogs[e["run_id"]].append(e)
    shortlist,longest=priorities(out,catalogs,audits)
    bridge=load(out,"bridge_event_phases")
    plan=[row for row in read_csv(CAMPAIGN/"plan_simulaciones.csv")
          if row["consolidation_stage"] in ("N2","N3")]
    out_tables={"run_inventory":audits,"data_quality":quality,"comparison_overview":values,
                "comparison_groups":comparisons,"paired_contrasts":pairs,"between_preparations":between,
                "population_microscopy":population_microscopy(out,audits),"n1_numerical":numerical_n1(audits,values),
                "unified_events":[e for entries in catalogs.values() for e in entries],
                "pause_survival":events_and_risk(catalogs),"instrumentation_candidates":shortlist,
                "prolonged_resolved":longest,"queued_n_runs":plan,
                "bridge_event_comparison":bridge,"paired_bridge_metrics":paired_bridges(bridge,catalogs),
                "sensitivity":load(out,"sensitivity"),"empirical_summary":load(out,"empirical_summary")}
    for name,rows in out_tables.items():
        write_csv(out/f"{name}.csv",rows)
    extra={name:out/f"{name}.csv" for name in (*out_tables,"n1_crossing_resolution")}
    counts=database(out,extra)
    write_json(out/"archive_summary.json",{"runs":len(audits),"events":sum(map(len,catalogs.values())),
               "native_frames":sum(int(a["snapshots"]) for a in audits),"database_rows":counts,
               "products":{name:len(rows) for name,rows in out_tables.items()}})


if __name__ == "__main__":
    main()
