"""Regional particle observables and evidence from sampled geometry."""

from dataclasses import dataclass
import math
import numpy as np

import redes
from magnetic import pairs_within, reconstruct


@dataclass(frozen=True)
class Region:
    name: str
    y_min_d: float | None=None
    y_max_d: float | None=None
    x_min_d: float | None=None
    x_max_d: float | None=None
    hopper: bool=False
    anchor: str="outlet"
    ids: tuple[int,...]=()

    def select(self, pos, ids, d, opening, height, slope):
        x,y=pos.T
        dx=dy=0.
        if self.anchor=="surface":
            dy=max(y,default=0.)
        elif self.anchor=="tracked":
            selected=np.isin(ids,self.ids)
            if not np.any(selected):
                return np.zeros(len(ids),dtype=bool),None
            dx,dy=pos[selected].mean(axis=0)
        elif self.anchor!="outlet":
            raise ValueError(f"Unknown region anchor {self.anchor}")
        lo=(self.y_min_d*d+dy) if self.y_min_d is not None else -np.inf
        hi=(self.y_max_d*d+dy) if self.y_max_d is not None else np.inf
        left=(self.x_min_d*d+dx) if self.x_min_d is not None else -np.inf
        right=(self.x_max_d*d+dx) if self.x_max_d is not None else np.inf
        if hi<=lo or right<=left:
            raise ValueError(f"Invalid region bounds: {self.name}")
        mask=(lo<=y)&(y<hi)&(left<=x)&(x<right)
        area=None
        if self.hopper:
            if self.anchor!="outlet" or self.x_min_d is not None or self.x_max_d is not None:
                raise ValueError("Use a full horizontal band for hopper-area normalization")
            lower,upper=max(0.,lo),min(height,hi)
            mask&=(0<=y)&(y<height)&(np.abs(x)<=opening/2+slope*y)
            if upper>lower:
                area=opening*(upper-lower)+slope*(upper**2-lower**2)
        elif all(math.isfinite(v) for v in (lo,hi,left,right)):
            area=(hi-lo)*(right-left)
        return mask,area


DEFAULT_REGIONS = (
    Region("system"),Region("above",0),Region("R0",-2,2),
    Region("R1",0,3,hopper=True),Region("R2",3,10,hopper=True),
    Region("R3",10,hopper=True),Region("hopper",0,hopper=True),
    Region("neck",-1,5,-4,4),
)


def v2(values):
    return np.einsum("ij,ij->i",values,values)


def s2(vectors,reference):
    norms=np.linalg.norm(vectors,axis=1)
    length=np.linalg.norm(reference)
    if not len(vectors) or length==0 or np.any(norms==0):
        return None
    return float(np.mean(2*((vectors@reference)/(norms*length))**2-1))


def cell_velocity(pos, vel, mass, width):
    """Mass-weighted local mean for each particle, using fixed outlet-origin cells."""
    labels=np.floor(pos/width).astype(np.int64)
    groups,inverse=np.unique(labels,axis=0,return_inverse=True)
    weights=np.bincount(inverse,weights=mass,minlength=len(groups))
    binned=np.column_stack([np.bincount(inverse,weights=mass*vel[:,i],minlength=len(groups)) for i in (0,1)])
    means=binned/weights[:,None]
    counts=np.bincount(inverse,minlength=len(groups))
    return means[inverse],groups,means,counts,weights


def contact_state(pos, radius, young, poisson):
    pairs,delta,dist=pairs_within(pos,2*float(radius.max(initial=0.))) if len(pos)>1 else (
        np.empty((0,2),dtype=int),np.empty((0,2)),np.empty(0))
    a,b=radius[pairs[:,0]],radius[pairs[:,1]]
    overlap=a+b-dist
    keep=overlap>0
    radius_eff=a[keep]*b[keep]/(a[keep]+b[keep])
    k=(4/3)*(young/(2*(1-poisson**2)))*np.sqrt(radius_eff)
    norm=k*overlap[keep]**1.5
    energy=(2/5)*norm*overlap[keep]
    delta=delta[keep]
    force=norm[:,None]*delta/dist[keep,None]
    return pairs[keep],delta,force,energy


def wall_bridge(pos, edges, walls, radius, neck):
    # Only two finite hopper segments are used as the left and right anchors.
    if len(walls)!=2:
        return None
    walls=sorted(walls,key=lambda w:w[:,0].mean())
    allowed=set(np.flatnonzero(neck))
    left,right=({i for i in allowed if redes.distancia_segmento(pos[i],*wall)[0]<=radius[i]} for wall in walls)
    graph=redes.componentes(allowed,[(int(a),int(b)) for a,b in edges if a in allowed and b in allowed])
    return bool(any(left.intersection(group) and right.intersection(group) for group in graph))


def indexed_edges(ids,pairs):
    return {tuple(sorted((int(ids[i]),int(ids[j])))) for i,j in pairs}


def aggregate_rows(pos, ids, links, distances, energy, local_field, t, rule):
    selected=links
    graph=redes.componentes(ids,selected)
    ix={i:k for k,i in enumerate(ids)}
    by_group={node:idx for idx,c in enumerate(graph) for node in c}
    sums={}
    for (i,j),(distance,u) in zip(links,zip(distances,energy)):
        entry=sums.setdefault(by_group[i],[0.,0.,0])
        entry[0]+=distance
        entry[1]+=u
        entry[2]+=1
    result=[]
    for number,component in enumerate(graph):
        if len(component)<2:
            continue
        index=[ix[i] for i in component]
        coords=pos[index]
        center=coords.mean(axis=0)
        displ=coords-center
        eig,basis=np.linalg.eigh(displ.T@displ/len(coords))
        field=local_field[index].mean(axis=0)
        norm=np.linalg.norm(field)
        principal=basis[:,-1] if eig[-1]-eig[0]>1e-10*eig[-1] else None
        along=np.ptp(coords@(field/norm)) if norm else None
        across=np.ptp(coords@np.array([-field[1],field[0]])/norm) if norm else None
        avg,ep,nlinks=sums[number]
        result.append({"time_s":t,"rule":rule,"component":number,"size":len(component),
                       "ids":" ".join(map(str,sorted(component))),"center_x_m":center[0],"center_y_m":center[1],
                       "radius_of_gyration_m":math.sqrt(float(eig.sum())),
                       "length_2rg_m":2*math.sqrt(float(eig.sum())),
                       "extent_x_m":np.ptp(coords[:,0]),"extent_y_m":np.ptp(coords[:,1]),
                       "extent_parallel_m":along,"extent_perpendicular_m":across,
                       "axis_deg_mod_180":math.degrees(math.atan2(principal[1],principal[0]))%180 if principal is not None else None,
                       "S2_axis":s2(principal[None,:],field) if principal is not None else None,
                       "mean_link_distance_m":avg/nlinks,"link_energy_J":ep})
    return result


def add_pair_values(n, pairs, values):
    result=np.zeros(n)
    np.add.at(result,pairs[:,0],.5*values)
    np.add.at(result,pairs[:,1],.5*values)
    return result


def describe(x):
    return (float(np.mean(x)),float(np.percentile(x,95))) if len(x) else (None,None)


class Measurements:
    def __init__(self, run, regions, cell_d, link_ds):
        self.run=run
        self.regions=regions
        self.cell_d=cell_d
        self.link_ds=link_ds
        self.walls=run.geometry()
        self.regional=[]
        self.velocity_cells=[]
        self.aggregates=[]
        self.structures=[]
        self.force_edges=[]
        self.particle_forces=[]
        self.histograms={}
        self.correlations={}
        self.previous={}
        self.frame_times=[]
        self.fluctuation_samples={name:[] for name in ("system","neck")}
        self.indices={ident:index for index,ident in enumerate(sorted(run.species))}

    def frame(self, step, frame, field, labelled, regular=False):
        run=self.run
        p=run.metadata["physical"]
        time=(step-run.opening_step)*run.dt
        ids=frame["id"].astype(int)
        if len(ids)!=len(set(ids)):
            raise ValueError("Duplicate atom ID in frame")
        types=frame["type"].astype(int)
        if any(run.species[i]!=kind for i,kind in zip(ids,types)):
            raise ValueError("Snapshot type differs from species map")
        pos=np.column_stack((frame["x"],frame["y"]))
        velocity=np.column_stack((frame["vx"],frame["vy"]))
        mass,radius=frame["mass"],frame["radius"]
        if not np.allclose(mass,run.mass,rtol=1e-10,atol=0):
            raise ValueError("Snapshot uses unexpected mass")
        omega=np.column_stack([frame[f"omega{axis}"] for axis in "xyz"])
        inertia=.4*mass*radius**2
        magnetic=reconstruct(pos,(types==1).astype(float),run.diameter,run.mass,run.gravity,
                             run.diameter*float(run.metadata["effective_lammps_vars"]["cutoff_ratio"]),field)
        mpairs=magnetic["pairs"]
        ep,dr,elastic,e_elastic=contact_state(pos,radius,p["young_Pa"],p["poisson"])
        neighbor,_,neighbor_dist=pairs_within(pos,5*run.diameter)
        cell,groups,cell_mean,cell_count,cell_mass=cell_velocity(pos,velocity,mass,self.cell_d*run.diameter)
        fluctuations=velocity-cell
        ledger={
            "kt_J":.5*mass*v2(velocity),"kr_J":.5*inertia*v2(omega),
            "collective_J":.5*mass*v2(cell),"fluctuation_J":.5*mass*v2(fluctuations),
            "fluctuation_x_J":.5*mass*fluctuations[:,0]**2,"fluctuation_y_J":.5*mass*fluctuations[:,1]**2,
            "kinetic_cross_J":mass*np.einsum("ij,ij->i",cell,fluctuations),
            "gravity_energy_J":mass*run.gravity*pos[:,1],
            "elastic_normal_J":add_pair_values(len(ids),ep,e_elastic),
            "magnetic_pair_J":add_pair_values(len(ids),mpairs,magnetic["energy"]),
            "magnetic_attractive_pair_J":add_pair_values(len(ids),mpairs,np.minimum(magnetic["energy"],0)),
            "magnetic_repulsive_pair_J":add_pair_values(len(ids),mpairs,np.maximum(magnetic["energy"],0)),
            "magnetic_induction_J":magnetic["body_energy"],
            "magnetic_power_W":np.einsum("ij,ij->i",magnetic["net"],velocity),
            "explicit_magnetic_power_W":add_pair_values(len(ids),mpairs,magnetic["explicit_power"]),
            "gravity_power_W":-mass*run.gravity*velocity[:,1],
            "prescribed_force_power_W":np.einsum("ij,ij->i",magnetic["prescribed"],velocity),
            "prescribed_force_energy_J":magnetic["prescribed_energy"],
        }
        if not np.allclose(ledger["kt_J"],ledger["collective_J"]+ledger["fluctuation_J"]+ledger["kinetic_cross_J"],
                           rtol=1e-10,atol=1e-25):
            raise AssertionError("Kinetic energy decomposition failed")
        resultant=(np.column_stack((frame["fx"],frame["fy"])) if "fx" in frame and "fy" in frame else None)
        degree=np.bincount(ep.ravel(),minlength=len(ids))
        prefix={"step":step,"time_s":time,"bond":field.bond,"gradient_T_m":field.gradient,
                "orientation_deg":math.degrees(field.theta),"frequency_Hz":field.frequency,
                "wave_phase_rad":field.wave_phase}
        self.frame_times.append(time)
        for region in self.regions:
            mask,area=region.select(pos,ids,run.diameter,run.opening,p["hopper_height_m"],
                                    math.tan(math.radians(p["semiangle_deg"])))
            if regular and region.name in self.fluctuation_samples:
                saved=np.full((run.initial,2),np.nan)
                index=[self.indices[ident] for ident in ids[mask]]
                saved[index]=fluctuations[mask]
                self.fluctuation_samples[region.name].append((time,saved))
            self.region(region.name,mask,area,prefix,types,velocity,omega,mass,radius,
                        fluctuations,neighbor,neighbor_dist,ep,dr,elastic,degree,ledger,magnetic,resultant)
        for index,mean,count,total in zip(groups,cell_mean,cell_count,cell_mass):
            self.velocity_cells.append({**prefix,"cell_x":int(index[0]),"cell_y":int(index[1]),
                                        "cell_width_m":self.cell_d*run.diameter,
                                        "vx_m_s":mean[0],"vy_m_s":mean[1],"N":int(count),"mass_kg":total})
        self.network(time,step,pos,ids,types,radius,ep,elastic,e_elastic,magnetic,prefix,labelled)
        if labelled:
            for i,ident in enumerate(ids):
                self.particle_forces.append({**prefix,"particle_id":int(ident),"type":int(types[i]),
                    "x_m":pos[i,0],"y_m":pos[i,1],"gravity_fy_N":-mass[i]*run.gravity,
                    "magnetic_fx_N":magnetic["net"][i,0],"magnetic_fy_N":magnetic["net"][i,1],
                    "induction_fx_N":magnetic["body"][i,0],"induction_fy_N":magnetic["body"][i,1],
                    "prescribed_fx_N":magnetic["prescribed"][i,0],"prescribed_fy_N":magnetic["prescribed"][i,1],
                    "observed_total_fx_N":resultant[i,0] if resultant is not None else None,
                    "observed_total_fy_N":resultant[i,1] if resultant is not None else None})

    def region(self,name,mask,area,prefix,types,velocity,omega,mass,radius,
               fluctuations,neighbor,neighbor_dist,ep,dr,elastic,degree,ledger,magnetic,resultant):
        m=mask[neighbor].all(axis=1)
        pair=neighbor[m]
        n_pairs=len(pair)
        relative=float(np.mean(np.linalg.norm(velocity[pair[:,0]]-velocity[pair[:,1]],axis=1))) if n_pairs else None
        magnetic_mask=mask&(types==1)
        normal_mask=mask&(types==2)
        species_delta=(velocity[magnetic_mask].mean(axis=0)-velocity[normal_mask].mean(axis=0)
                       if np.any(magnetic_mask) and np.any(normal_mask) else (None,None))
        self.spatial_correlation(name,pair,neighbor_dist[m],types,mask,fluctuations)
        for species,selected in (("all",mask),("magnetic",magnetic_mask),("normal",normal_mask)):
            n=int(selected.sum())
            v=velocity[selected]
            mass_total=float(mass[selected].sum())
            row={**prefix,"region":name,"species":species,"N":n,"mass_kg":mass_total,
                 "area_m2":area,"number_areal_density_per_m2":n/area if area else None,
                 "mass_areal_density_kg_m2":mass_total/area if area else None,
                 "nominal_center_packing_fraction":float(np.sum(math.pi*radius[selected]**2))/area if area else None,
                 "vx_m_s":float(v[:,0].mean()) if n else None,"vy_m_s":float(v[:,1].mean()) if n else None,
                 "speed_m_s":float(np.mean(np.linalg.norm(v,axis=1))) if n else None,
                 "rms_m_s":float(np.sqrt(np.mean(v2(v)))) if n else None,
                 "mean_coordination_geometric":float(degree[selected].mean()) if n else None}
            for key,value in ledger.items():
                total=float(value[selected].sum())
                row[key]=total
                if key.endswith("_J"):
                    row[key.removesuffix("_J")+"_star"]=total/self.run.energy
            row["kt_mean_J"]=row["kt_J"]/n if n else None
            row["magnetic_net_force_mean_N"],row["magnetic_net_force_p95_N"]=describe(
                np.linalg.norm(magnetic["net"][selected],axis=1))
            if resultant is not None:
                row["observed_resultant_mean_N"],row["observed_resultant_p95_N"]=describe(
                    np.linalg.norm(resultant[selected],axis=1))
            if n:
                row["mean_speed_star"]=row["speed_m_s"]/self.run.speed
                row["omega_z_rms_rad_s"]=float(np.sqrt(np.mean(omega[selected,2]**2)))
            if species=="all":
                contact_in=mask[ep].all(axis=1)
                row.update(magnetic_fraction=float(magnetic_mask.sum()/n) if n else None,
                           neighbor_relative_speed_m_s=relative,magnetic_minus_normal_vx=species_delta[0],
                           magnetic_minus_normal_vy=species_delta[1],geometric_contacts=int(contact_in.sum()))
                row["S2_geometric_contact_x"]=s2(dr[contact_in],np.array([1.,0.]))
                if np.any(contact_in):
                    directions=dr[contact_in]/np.linalg.norm(dr[contact_in],axis=1)[:,None]
                    tensor=directions.T@directions/len(directions)
                    row.update(contact_fabric_xx=tensor[0,0],contact_fabric_xy=tensor[0,1],
                               contact_fabric_yy=tensor[1,1])
                if area:
                    pair_weight=mask[ep].sum(axis=1)/2
                    stress=np.einsum("p,pi,pj->ij",pair_weight,dr,elastic)/area
                    kinetic=np.einsum("p,pi,pj->ij",mass[selected],fluctuations[selected],fluctuations[selected])/area
                    for a,b,label in ((0,0,"xx"),(0,1,"xy"),(1,1,"yy")):
                        row[f"elastic_stress2d_{label}_N_m"]=stress[a,b]
                        row[f"kinetic_stress2d_{label}_N_m"]=kinetic[a,b]
                self.histogram(name,species,"coordination",degree[selected],np.arange(-.5,13.5,1),1.)
                angle=np.arctan2(dr[contact_in,1],dr[contact_in,0])%math.pi
                self.histogram(name,species,"contact_orientation",angle,np.linspace(0,math.pi,19),1.)
            for name_v,values,factor in (
                ("vx",v[:,0],self.run.speed),("vy",v[:,1],self.run.speed),
                ("speed",np.linalg.norm(v,axis=1),self.run.speed),("omega_z",omega[selected,2],1/self.run.tg)
            ):
                self.histogram(name,species,name_v,values/factor,np.linspace(-8,8,65),factor)
            self.regional.append(row)

    def histogram(self,region,species,variable,values,edges,factor):
        key=(region,species,variable)
        if key not in self.histograms:
            self.histograms[key]=(edges,factor,np.zeros(len(edges)+1,dtype=int))
        counts=self.histograms[key][2]
        counts+=np.bincount(np.searchsorted(edges,values,side="right"),minlength=len(counts))

    def spatial_correlation(self,name,pair,dist,types,mask,fluctuations):
        if not len(pair):
            return
        marks=(types==1).astype(float)
        cent=marks-marks[mask].mean()
        bins=np.minimum((dist/(.5*self.run.diameter)).astype(int),9)
        i,j=pair.T
        products=np.einsum("ij,ij->i",fluctuations[i],fluctuations[j])
        hist=self.correlations.setdefault(name,np.zeros((3,10)))
        for target,values in zip(hist,(None,cent[i]*cent[j],products)):
            target+=np.bincount(bins,weights=values,minlength=10)

    def network(self,time,step,pos,ids,types,radius,ep,elastic,e_elastic,mag,prefix,labelled):
        run=self.run
        mp=mag["pairs"]
        radial=mag["radial_separation_force"]
        attraction,repulsion=radial<0,radial>0
        neck=((pos[:,1]>=-run.diameter)&(pos[:,1]<5*run.diameter)&
              (np.abs(pos[:,0])<=run.opening/2+3*run.diameter))
        ep_edges=indexed_edges(ids,ep)
        base={"time_s":time,"step":step,"N":len(ids),
              "geometric_wall_bridge":wall_bridge(pos,ep,self.walls,radius,neck)}
        elastic_force=np.linalg.norm(elastic,axis=1)
        base["elastic_pair_force_mean_N"],base["elastic_pair_force_p95_N"]=describe(elastic_force)
        current={"geometry":ep_edges}
        for link_d in self.link_ds:
            close=mag["distance"]<=link_d*run.diameter
            attr=mp[close&attraction]
            rep=mp[close&repulsion]
            combined=np.concatenate((ep,attr))
            rule=f"{link_d:g}d"
            current[f"attractive_{rule}"]=indexed_edges(ids,attr)
            current[f"repulsive_{rule}"]=indexed_edges(ids,rep)
            current[f"combined_{rule}"]=ep_edges|current[f"attractive_{rule}"]
            base[f"magnetic_wall_bridge_{rule}"]=wall_bridge(pos,attr,self.walls,radius,neck)
            base[f"combined_wall_bridge_{rule}"]=wall_bridge(pos,combined,self.walls,radius,neck)
        # Individual components are exported for the first connectivity cutoff.
        close=mag["distance"]<=self.link_ds[0]*run.diameter
        component_selection=close&attraction
        links=[tuple(map(int,edge)) for edge in mp[component_selection]]
        components=aggregate_rows(pos,np.flatnonzero(types==1),links,mag["distance"][component_selection],
                                  mag["energy"][component_selection],mag["local_field"],time,f"{self.link_ds[0]:g}d")
        for row in components:
            row["ids"]=" ".join(str(int(ids[int(i)])) for i in row["ids"].split())
        self.aggregates.extend(components)
        base["magnetic_aggregates_size_ge_2"]=len(components)
        base["magnetic_largest_component"]=max((r["size"] for r in components),default=1 if np.any(types==1) else 0)
        base["magnetic_largest_Rg_m"]=max(components,key=lambda r:r["size"])["radius_of_gyration_m"] if components else None
        base["magnetic_largest_axis_deg"]=max(components,key=lambda r:r["size"])["axis_deg_mod_180"] if components else None
        base["magnetic_largest_S2"]=max(components,key=lambda r:r["size"])["S2_axis"] if components else None
        for name,links_now in current.items():
            base[name+"_edges"]=len(links_now)
            if name in self.previous:
                for k,value in redes.persistencia(self.previous[name],links_now).items():
                    base[name+"_"+k]=value
        self.previous=current
        self.structures.append(base)
        if labelled:
            for pair,f,energy in zip(ep,elastic,e_elastic):
                i,j=pair
                self.force_edges.append({**prefix,"network":"geometric_contact_elastic",
                                         "i":int(ids[i]),"j":int(ids[j]),"energy_J":energy,
                                         "fi_x_N":f[0],"fi_y_N":f[1],"fj_x_N":-f[0],"fj_y_N":-f[1]})
            for pair,fi,fj,energy,contract,dist in zip(mp,mag["force_i"],mag["force_j"],mag["energy"],radial,mag["distance"]):
                i,j=pair
                if not (neck[i] or neck[j]):
                    continue
                self.force_edges.append({**prefix,"network":"magnetic_attractive" if contract<0 else
                                         "magnetic_repulsive" if contract>0 else "magnetic_zero_radial",
                                         "i":int(ids[i]),"j":int(ids[j]),"energy_J":energy,"distance_m":dist,
                                         "fi_x_N":fi[0],"fi_y_N":fi[1],"fj_x_N":fj[0],"fj_y_N":fj[1]})

    def distribution_rows(self):
        for (region,species,quantity),(edges,factor,counts) in sorted(self.histograms.items()):
            for count,left,right in zip(counts,[None,*edges],[*edges,None]):
                yield {"region":region,"species":species,"quantity":quantity,
                       "lower_normalized":left,"upper_normalized":right,"si_scale":factor,
                       "count_particle_samples":int(count)}

    def correlation_rows(self):
        for region,(counts,marks,velocity) in sorted(self.correlations.items()):
            for i,n in enumerate(counts):
                yield {"region":region,"r_lo_d":.5*i,"r_hi_d":.5*(i+1),"pair_samples":int(n),
                       "species_mark_covariance":marks[i]/n if n else None,
                       "local_velocity_fluctuation_dot_m2_s2":velocity[i]/n if n else None}
