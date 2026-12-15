"""Validate a candidate at the branch point inside the active solver session."""
import hashlib
import json
from pathlib import Path
import sys

from followup import check


def main():
    out, archived, baseline = map(Path,sys.argv[1:4])
    step, dt, opening = int(sys.argv[4]),*map(float,sys.argv[5:7])
    above=int(sys.argv[7])
    check(out,step,dt,opening,2.)
    tracker=json.loads((out/"analysis/followup_tracker.json").read_text())
    last=tracker["last_primary_descent"]
    age=2-(last or 0)
    state=out/"estados/pre_intervention.dump"
    digest=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    hexdigest=digest(state)
    actual=age>=50*(.000575/9.81)**.5 and above>0
    archive=hexdigest==digest(archived)
    signature=baseline/(state.parent.parent.name.split("_")[0]+".sha256")
    # The continuation runs first and pins the state for the other branches.
    if actual and not signature.exists():
        signature.write_text(hexdigest+"\n")
    paired=signature.is_file() and signature.read_text().strip()==hexdigest
    (out/"analysis/prestate.json").write_text(json.dumps(dict(above=above,last_descent_s=last,age_s=age,
                                sha256=hexdigest,archive_snapshot_exact=archive,replay_blocked=actual,paired=paired),indent=2))
    (out/"analysis/intervene.in").write_text(f"variable can_intervene internal {int(actual and paired)}\n")


if __name__=="__main__":
    main()
