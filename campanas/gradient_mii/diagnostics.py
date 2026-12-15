"""Sample the occupied field and reconstruct magnetic and mechanical energies."""
import math
import numpy as np

from overnight import DT, D, csv_out
from data import frames
from magnetic import field_at, reconstruct


def record(run,row):
    B0,alpha,G=(float(row[k]) for k in ("reference_B0_T","alpha_A_m2_T","equivalent_G_T_m"))
    neck=[]
    ranges=[]
    stride=round(.05/DT)
    for step,p in frames(run.trajectory(),accept=lambda s:s>=run.opening_step and s%stride==0):
        t=(step-run.opening_step)*DT
        pos=np.c_[p["x"],p["y"]]
        ids=p["id"].astype(int)
        marks=np.array([run.species[i]==1 for i in ids],dtype=int)
        mag=marks==1
        if not mag.any():
            continue
        if row["field_type"]=="spatial":
            bx,by=B0+G*pos[mag,1],G*pos[mag,0]
            strength=np.hypot(bx,by)
            fx,fy=alpha*G*by,alpha*G*bx
        else:
            strength=np.full(int(mag.sum()),B0 if row["field_type"]=="uniform_force" else 0.)
            fx=np.zeros_like(strength)
            fy=np.full_like(strength,float(row["equivalent_force_y_N"]))
        vals=dict(time_s=t,sample_period_s=.05,N_magnetic=int(mag.sum()))
        for key,v in (("B_T",strength),("Bo_local",20*(strength/B0)**2),("Fx_N",fx),("Fy_N",fy)):
            assert np.isfinite(v).all()
            vals[f"{key}_min"],vals[f"{key}_max"]=float(v.min()),float(v.max())
        if row["field_type"]=="spatial":
            vals["angle_min_deg"],vals["angle_max_deg"]=map(float,(np.degrees(np.arctan2(by,bx)).min(),np.degrees(np.arctan2(by,bx)).max()))
        else:
            vals.update(angle_min_deg=None,angle_max_deg=None)
        ranges.append(vals)
        if len(ranges)%2!=1:
            continue
        result=reconstruct(pos,marks,D,run.mass,run.gravity,run.metadata["physical"]["cutoff_d"]*D,field_at(run.metadata,t))
        potential=result["energy"]
        pairs=result["pairs"]
        if not np.isfinite(potential).all():
            raise ValueError("Non-finite reconstructed magnetic energy")
        atom_potential=np.zeros(len(pos))
        np.add.at(atom_potential,pairs[:,0],potential/2)
        np.add.at(atom_potential,pairs[:,1],potential/2)
        transl=.5*run.mass*(p["vx"]**2+p["vy"]**2)
        rot=.2*run.mass*(D/2)**2*p["omegaz"]**2
        for region,mask in (("global",np.ones(len(pos),dtype=bool)),("neck",(pos[:,1]>=-D)&(pos[:,1]<=5*D)&(abs(pos[:,0])<=run.opening/2+3*D))):
            for species,chosen in (("magnética",mask&mag),("no magnética",mask&~mag)):
                external=(-.5*alpha*((B0+G*pos[:,1])**2+(G*pos[:,0])**2-B0**2) if row["field_type"]=="spatial"
                          else -float(row["equivalent_force_y_N"])*pos[:,1])
                neck.append(dict(time_s=t,region=region,species=species,N=int(chosen.sum()),
                                 Ktrans_J=float(transl[chosen].sum()),Krot_J=float(rot[chosen].sum()),
                                 dipolar_J=float(atom_potential[chosen].sum()),external_J=float(external[chosen&mag].sum()),
                                 gravity_J=float(run.mass*run.gravity*pos[chosen,1].sum())))
    if not ranges:
        raise ValueError("No field diagnostic frame")
    csv_out(run.folder/"analysis/field_ranges.csv",ranges)
    csv_out(run.folder/"analysis/energy_regions.csv",neck)
