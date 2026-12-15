"""Compute whole-discharge flow histories from aperture crossings."""

from bisect import bisect_right
import csv
import math
from pathlib import Path


def aperture_events(path):
    with Path(path).open(newline="") as stream:
        return [row for row in csv.DictReader(stream) if row["in_opening"] == "True"]


def binned_flow(events, stop, bin_width=0.010):
    if stop <= 0 or bin_width <= 0:
        raise ValueError("The observed duration and bin width must be positive.")
    edges = [i*bin_width for i in range(math.ceil(stop/bin_width)) if i*bin_width < stop-1e-12]
    edges = (edges or [0.0]) + [stop]
    counters = [[0,0,0] for _ in edges[:-1]]
    for event in events:
        time = float(event["time_s"])
        if not -1e-9 <= time <= stop+1e-9:
            raise ValueError(f"Crossing time {time} s is outside the observed interval 0–{stop} s.")
        index = min(len(counters)-1,bisect_right(edges,max(0.0,time))-1)
        counter = counters[index]
        if event["direction"] == "descendente":
            counter[0] += 1
            counter[2] += event["first_crossing"] == "True"
        elif event["direction"] == "ascendente":
            counter[1] += 1
        else:
            raise ValueError(f"Unknown crossing direction {event['direction']!r}.")
    rows=[]
    net_total=first_total=0
    for start,end,(down,up,first) in zip(edges,edges[1:],counters):
        dt=end-start
        net=down-up
        net_total+=net
        first_total+=first
        rows.append({"start_s":start,"end_s":end,"exposure_s":dt,"downward_crossings":down,
                     "upward_crossings":up,"net_crossings":net,"first_crossings":first,
                     "net_grains_per_s":net/dt,"first_grains_per_s":first/dt,
                     "cumulative_net":net_total,"cumulative_first":first_total})
    return rows


def write_whole_flow(folder, stop, bin_width=0.010, destination=None):
    folder=Path(folder)
    rows=binned_flow(aperture_events(folder/"datos/eventos_cruce.csv"),stop,bin_width)
    destination=destination or folder/"analysis/whole_discharge_flow.csv"
    destination.parent.mkdir(parents=True,exist_ok=True)
    with destination.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return rows
