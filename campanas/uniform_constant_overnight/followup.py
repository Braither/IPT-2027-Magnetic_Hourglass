"""Incrementally observe aperture descents between LAMMPS blocks."""
import json
from pathlib import Path
import sys


def check(folder, start_step, dt, opening, now):
    state_file = folder / "analysis/followup_tracker.json"
    state = json.loads(state_file.read_text()) if state_file.exists() else {
        "offset": 0, "step": None, "previous": {}, "last_primary_descent": None,
        "resumption": None, "additional": 0,
    }
    with (folder / "datos/franja_10us.dump").open("rb") as stream:
        stream.seek(state["offset"])
        while stream.readline():
            step = int(stream.readline())
            stream.readline()
            count = int(stream.readline())
            for _ in range(5):
                stream.readline()
            current = {}
            for _ in range(count):
                ident, x, y, *_ = stream.readline().split()
                current[ident.decode()] = (float(x), float(y))
            if state["step"] is not None and step - state["step"] == round(.0001 / dt):
                events = []
                for ident, (x, y) in current.items():
                    prior = state["previous"].get(ident)
                    if prior and prior[1] > 0 >= y:
                        x0, y0 = prior
                        alpha = y0 / (y0 - y)
                        if abs(x0 + alpha * (x - x0)) <= opening / 2:
                            events.append((state["step"] + alpha * (step - state["step"]) - start_step) * dt)
                for time in sorted(events):
                    if time <= 2 + 1e-10:
                        state["last_primary_descent"] = time
                    elif state["resumption"] is None:
                        landmark = (state["last_primary_descent"] or 0) + 1
                        if time <= landmark + 1e-10:
                            state["resumption"] = time
                    elif time <= state["resumption"] + .1 + 1e-10:
                        state["additional"] += 1
            state.update(offset=stream.tell(), step=step, previous=current)
    last = state["last_primary_descent"] or 0
    limit = max(2, last + 1) if state["resumption"] is None else state["resumption"] + .1
    state_file.write_text(json.dumps(state))
    (folder / "analysis/followup.in").write_text(f'variable follow_stop internal {int(now >= limit - 1e-9)}\n')


if __name__ == "__main__":
    check(Path(sys.argv[1]), int(sys.argv[2]), *map(float, sys.argv[3:]))
