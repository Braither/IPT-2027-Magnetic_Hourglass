"""Native-cadence regional and bridge review using the existing measurements."""

from collections import Counter
import math

import numpy as np

from data import frames
from magnetic import field_at, reconstruct
from spatial import DEFAULT_REGIONS, add_pair_values, cell_velocity, contact_state, indexed_edges, s2
import redes

REGIONS = tuple(r for r in DEFAULT_REGIONS if r.name in {"system","above","hopper","neck","R1","R2","R3"})


def read_native(run):
    geometry=run.metadata["physical"]
    height=geometry["hopper_height_m"]
    slope=math.tan(math.radians(geometry["semiangle_deg"]))
    last=run.opening_step+round(run.stop/run.dt)
    source=run.trajectory()
    if source is None:
        raise FileNotFoundError(f"No full trajectory for {run.ident}")
    snapshots=[]
    for step,raw in frames(source,lambda k: run.opening_step<=k<=last):
        pos=np.column_stack((raw["x"],raw["y"]))
        ids=raw["id"].astype(int)
        types=raw["type"].astype(int)
        if len(ids)!=len(set(ids)) or any(run.species[i]!=kind for i,kind in zip(ids,types)):
            raise ValueError(f"Invalid ID or type at step {step}")
        masks,areas={},{}
        for region in REGIONS:
            masks[region.name],areas[region.name]=region.select(pos,ids,run.diameter,run.opening,height,slope)
        snapshots.append({"step":step,"time":(step-run.opening_step)*run.dt,"pos":pos,
                          "vel":np.column_stack((raw["vx"],raw["vy"])),"mass":raw["mass"],"radius":raw["radius"],
                          "omega":np.column_stack((raw["omegax"],raw["omegay"],raw["omegaz"])),
                          "ids":ids,"types":types,"masks":masks,"areas":areas})
    if len(snapshots)<2:
        raise ValueError(f"Insufficient raw trajectory for {run.ident}")
    return snapshots


def axis_shape(points):
    if len(points)<2:
        return None,None,None
    centered=points-points.mean(axis=0)
    values,vectors=np.linalg.eigh(centered.T@centered/len(points))
    axial=vectors[:,-1] if values[-1]-values[0]>1e-10*values[-1] else None
    angle=math.degrees(math.atan2(axial[1],axial[0]))%180 if axial is not None else None
    return angle,float(np.sqrt(np.sum(values))),axial


def graph_components(ids,pairs):
    return redes.componentes(map(int,ids),[tuple(map(int,edge)) for edge in pairs])


def attraction_state(region,snap,edges,local_field,previous):
    mask=snap["masks"][region]
    active=np.flatnonzero(mask&(snap["types"]==1))
    local=edges[mask[edges].all(axis=1)]
    components=graph_components(active,local)
    sizes=Counter(len(g) for g in components if len(g)>=2)
    big=max(components,key=lambda g:(len(g),-min(g))) if components else set()
    member_idx=sorted(big)
    angle,rg,direction=axis_shape(snap["pos"][member_idx])
    membership={int(snap["ids"][i]) for i in big}
    edge_keys=indexed_edges(snap["ids"],local)
    last_members,last_edges=previous.get(region,(set(),set()))
    prev_j=redes.persistencia(last_edges,edge_keys)["jaccard"] if region in previous else None
    member_j=redes.persistencia(last_members,membership)["jaccard"] if region in previous else None
    reference=local_field[member_idx].mean(axis=0) if member_idx else np.zeros(2)
    previous[region]=(membership,edge_keys)
    return {"aggregate_n_ge_2":sum(sizes.values()),"largest_magnetic_n":len(big),"largest_axis_deg":angle,
            "largest_Rg_m":rg,"largest_S2":s2(direction[None,:],reference) if direction is not None else None,
            "largest_membership_jaccard":member_j,"magnetic_link_jaccard":prev_j,
            "magnetic_links":len(edge_keys),"isolated_magnetic_n":sum(len(g)==1 for g in components)},sizes


def clearance(points,boundary):
    a,b=boundary
    segment=b-a
    fraction=np.clip((points-a)@segment/np.dot(segment,segment),0,1)
    return np.linalg.norm(points-a-fraction[:,None]*segment,axis=1)


def bridge_state(run,snap,contacts,attractive,walls,prior,extended=False):
    pos=snap["pos"]
    mask=((pos[:,1]>=-run.diameter)&(pos[:,1]<5*run.diameter)&
          (abs(pos[:,0])<=run.opening/2+3*run.diameter))
    points=np.flatnonzero(mask)
    local=contacts[mask[contacts].all(axis=1)]
    mag=attractive[mask[attractive].all(axis=1)]
    left,right=(set(points[clearance(pos[points],wall)<=snap["radius"][points]]) for wall in walls)
    components=graph_components(points,local)
    spanning=[g for g in components if g&left and g&right]
    largest=max(spanning,key=lambda g:(len(g),-min(g))) if spanning else set()
    mag_spanning=any(g&left and g&right for g in graph_components(points,mag))
    idx=np.array(sorted(largest),dtype=int)
    ids=snap["ids"]
    chosen=np.zeros(len(ids),bool); chosen[idx]=True
    links=local[chosen[local].all(axis=1)]
    magnetic=mag[chosen[mag].all(axis=1)]
    membership={int(ids[i]) for i in idx}
    before,edge_before,previous_positions=prior if prior else (set(),set(),{})
    edges=indexed_edges(ids,links)
    matching=membership&before
    current_pos={int(ids[i]):pos[i] for i in idx}
    movement=[np.linalg.norm(current_pos[i]-previous_positions[i])/run.diameter for i in matching]
    angle,rg,_=axis_shape(pos[idx])
    n=len(idx)
    row={"time_s":snap["time"],"step":snap["step"],"spanning_components":len(spanning),
         "geometric_bridge":bool(n),"magnetic_bridge":mag_spanning,"bridge_n":n,
         "geometric_coordination":2*len(links)/n if n else None,
         "bridge_magnetic_fraction":float(np.mean(snap["types"][idx]==1)) if n else None,
         "anchor_left_n":len(largest&left),"anchor_right_n":len(largest&right),
         "axis_deg_mod180":angle,"Rg_d":rg/run.diameter if rg is not None else None,
         "span_x_d":np.ptp(pos[idx,0])/run.diameter if n else None,"span_y_d":np.ptp(pos[idx,1])/run.diameter if n else None,
         "velocity_rms_m_s":float(np.sqrt(np.mean(np.sum(snap["vel"][idx]**2,axis=1)))) if n else None,
         "displacement_d":float(np.mean(movement)) if movement else None,
         "shared_particles":len(matching),"magnetic_links_internal":len(magnetic),
         "members_jaccard_previous":redes.persistencia(before,membership)["jaccard"] if prior is not None else None,
         "edges_jaccard_previous":redes.persistencia(edge_before,edges)["jaccard"] if prior is not None else None,
         "member_ids":" ".join(map(str,sorted(membership)))}
    if extended:
        spanning_union=[g for g in graph_components(points,np.concatenate((local,mag))) if g&left and g&right]
        row.update(combined_bridge=bool(spanning_union),
                   combined_bridge_n=max(map(len,spanning_union),default=0),
                   members_retained_fraction=len(matching)/len(before) if before else None,
                   edges_retained_fraction=len(edge_before&edges)/len(edge_before) if edge_before else None)
    return row,(membership,edges,current_pos)


def analyze_native(run,snapshots,extended=False):
    result,aggregate_size,bridges=[],[],[]
    previous={}
    prior=None
    wall=sorted(run.geometry(),key=lambda v: v[:,0].mean())
    if len(wall)!=2:
        raise ValueError("Bridge geometry requires the two hopper wall segments")
    physical=run.metadata["physical"]
    cutoff=run.diameter*float(run.metadata["effective_lammps_vars"]["cutoff_ratio"])
    track=extended or run.ident.split("_")[0] in {"E03","F14"}
    for snap in snapshots:
        time=snap["time"]
        field=field_at(run.metadata,time)
        pos,vel,mass,radius=(snap[key] for key in ("pos","vel","mass","radius"))
        types=snap["types"]
        mu=reconstruct(pos,(types==1).astype(float),run.diameter,run.mass,run.gravity,cutoff,field)
        mag=mu["pairs"]
        attractive=mag[(mu["distance"]<=1.5*run.diameter)&(mu["radial_separation_force"]<0)]
        u_m=add_pair_values(len(types),mag,mu["energy"])+mu["body_energy"]
        local,*_=cell_velocity(pos,vel,mass,3*run.diameter)
        kinetic=.5*mass*np.sum(vel**2,axis=1)
        rotational=.2*mass*radius**2*np.sum(snap["omega"]**2,axis=1)
        fluct=.5*mass*np.sum((vel-local)**2,axis=1)
        for region,mask in snap["masks"].items():
            a=snap["areas"][region]
            counts=int(mask.sum())
            row={"run":run.ident.split("_")[0],"time_s":time,"time_star":time/run.tg,"step":snap["step"],
                 "region":region,"N":counts,"magnetic_fraction":float(np.mean(types[mask]==1)) if counts else None,
                 "packing_fraction":float(np.pi*np.sum(radius[mask]**2)/a) if a else None,
                 "mean_speed_m_s":float(np.mean(np.linalg.norm(vel[mask],axis=1))) if counts else None,
                 "Bond":field.bond,"signed_gradient_T_m":field.gradient,
                 "orientation_deg":math.degrees(field.theta),"frequency_Hz":field.frequency}
            for key,term in (("kt",kinetic),("kr",rotational),("kf",fluct),("um",u_m)):
                value=float(term[mask].sum())
                row[key+"_J"]=value
                row[key+"_star"]=value/run.energy
            if region in {"above","neck"}:
                structure,sizes=attraction_state(region,snap,attractive,mu["local_field"],previous)
                row.update(structure)
                aggregate_size.extend({"run":row["run"],"region":region,"time_s":time,
                                       "size":size,"frequency":count} for size,count in sorted(sizes.items()))
            result.append(row)
            if extended:
                row["species"]="all"
                for kind,species in ((1,"magnetic"),(2,"normal")):
                    selection=mask&(types==kind)
                    n=int(selection.sum())
                    part={key:row[key] for key in ("run","time_s","time_star","step","region","Bond",
                                                  "signed_gradient_T_m","orientation_deg","frequency_Hz")}
                    part.update(species=species,N=n,
                                packing_fraction=float(np.pi*np.sum(radius[selection]**2)/a) if a else None,
                                mean_speed_m_s=float(np.mean(np.linalg.norm(vel[selection],axis=1))) if n else None)
                    for key,term in (("kt",kinetic),("kr",rotational),("kf",fluct),("um",u_m)):
                        value=float(term[selection].sum())
                        part[key+"_J"]=value
                        part[key+"_star"]=value/run.energy
                    result.append(part)
        if track:
            contacts,*_=contact_state(pos,radius,physical["young_Pa"],physical["poisson"])
            row,prior=bridge_state(run,snap,contacts,attractive,wall,prior,extended)
            bridges.append({"run":run.ident.split("_")[0],**row})
    return result,aggregate_size,bridges
