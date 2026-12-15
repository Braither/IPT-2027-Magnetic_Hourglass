"""Reconstruct regional magnetic energies and power at actual saved particle states."""
import numpy as np

from data import Run, write_csv
from magnetic import field_at, reconstruct
from review_snapshots import read_native
from spatial import add_pair_values, cell_velocity


def diagnostics(run, dest):
    if (dest/"field_phase_coverage.csv").exists():
        return
    meta=run.metadata
    samples=read_native(run)
    cutoff=run.diameter*float(meta["effective_lammps_vars"]["cutoff_ratio"])
    output=[]
    phases=[]
    for snap in samples:
        t=snap["time"]
        field=field_at(meta,t)
        p,v,m,types=(snap[k] for k in ("pos","vel","mass","types"))
        mag=reconstruct(p,(types==1).astype(float),run.diameter,run.mass,run.gravity,cutoff,field)
        pairs,energy=mag["pairs"],mag["energy"]
        reference,*_=cell_velocity(p,v,m,3*run.diameter)
        cols={"collective_kinetic_J":.5*m*np.sum(reference**2,axis=1),
              "gravity_J":m*run.gravity*p[:,1],
              "attractive_pair_J":add_pair_values(len(p),pairs,np.minimum(energy,0)),
              "repulsive_pair_J":add_pair_values(len(p),pairs,np.maximum(energy,0)),
              "magnetic_power_W":np.einsum("ij,ij->i",mag["net"],v),
              "prescribed_force_power_W":np.einsum("ij,ij->i",mag["prescribed"],v),
              "explicit_field_power_W":add_pair_values(len(p),pairs,mag["explicit_power"])}
        common={"run_id":run.ident,"time_s":t,"Bond":field.bond,"dBond_dt_per_s":field.dbond_dt}
        if field.wave_phase is not None:
            common.update(drive_phase_rad=field.wave_phase%(2*np.pi),bond_phase_rad=(2*field.wave_phase)%(2*np.pi))
            phases.append({**common,"native_snapshot_period_s":meta["output"]["global_period_s"]})
        for region in ("system","above","neck","R1"):
            mask=snap["masks"][region]
            for species,chosen in (("all",mask),("magnetic",mask&(types==1)),("normal",mask&(types==2))):
                output.append({**common,"region":region,"species":species,"N":int(chosen.sum()),
                    "mean_vx_m_s":float(v[chosen,0].mean()) if chosen.any() else None,
                    "mean_vy_m_s":float(v[chosen,1].mean()) if chosen.any() else None,
                    **{key:float(a[chosen].sum()) for key,a in cols.items()}})
    write_csv(dest/"field_energy_and_power.csv",output)
    if phases:
        write_csv(dest/"field_phase_coverage.csv",phases)
    else:
        write_csv(dest/"field_phase_coverage.csv",[],columns=("run_id","time_s","Bond","bond_phase_rad"))
