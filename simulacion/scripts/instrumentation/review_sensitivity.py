"""Crossed spatial-width, snapshot-cadence, and mean-velocity-window checks."""

import numpy as np

WIDTHS = (2, 3, 4, 5)
SCALES_MS = (2, 5, 10, 20)
POLICIES = ("inclusive", "n_ge_2", "n_ge_5", "leave_one_out_ge_2")
SPECIES = ("all", "magnetic", "normal")
REGIONS = ("hopper", "neck", "R1")


def sample_indices(times, target_ms):
    """Nearest native snapshots with the earlier frame winning an exact tie."""
    targets = np.arange(times[0], times[-1]+1e-10, target_ms/1e3)
    after = np.searchsorted(times, targets)
    right = np.minimum(after, len(times)-1)
    left = np.maximum(after-1, 0)
    chosen = np.where(targets-times[left] <= times[right]-targets+1e-12, left, right)
    error = float(np.max(abs(times[chosen]-targets)))
    return np.unique(np.r_[0, chosen, len(times)-1]), error


def exposure_weights(times, lo, hi):
    edges = np.r_[lo, (times[1:]+times[:-1])/2, hi]
    return np.diff(edges)


def integrate_cells(times, moment):
    mid = (times[1:]+times[:-1])/2
    edges = np.r_[times[0]-(mid[0]-times[0]), mid, times[-1]+times[-1]-mid[-1]]
    cumulative = np.concatenate((np.zeros_like(moment[:1]),
        np.cumsum(moment*np.diff(edges)[:,None,None],axis=0)),axis=0)
    return edges, cumulative


def integral_at(t, edges, cumulative, moment):
    index = np.clip(np.searchsorted(edges,t,side="right")-1,0,len(moment)-1)
    return cumulative[index]+(t-edges[index])[:,None,None]*moment[index]


def local_moments(snapshots, width_m):
    coords = [np.floor(s["pos"]/width_m).astype(int) for s in snapshots]
    _, labels = np.unique(np.concatenate(coords), axis=0, return_inverse=True)
    split = np.cumsum([len(s["pos"]) for s in snapshots])[:-1]
    index = np.split(labels,split)
    cells = int(labels.max())+1
    moments=np.zeros((len(snapshots),cells,3))
    for i,(s,k) in enumerate(zip(snapshots,index)):
        moments[i,:,0]=np.bincount(k,weights=s["mass"],minlength=cells)
        for j in range(2):
            moments[i,:,j+1]=np.bincount(k,weights=s["mass"]*s["vel"][:,j],minlength=cells)
    return index,moments


def frame_energies(snapshot, cell_ids, reference):
    n=np.bincount(cell_ids,minlength=len(reference))[cell_ids]
    mean=reference[cell_ids,1:]/reference[cell_ids,:1]
    residual=.5*snapshot["mass"][:,None]*(snapshot["vel"]-mean)**2
    typ=snapshot["types"]
    values=np.zeros((len(REGIONS),len(SPECIES),len(POLICIES),4))
    for ri,region in enumerate(REGIONS):
        geometry=snapshot["masks"][region]
        for si,species_mask in enumerate((np.ones(len(typ),bool),typ==1,typ==2)):
            base=geometry&species_mask
            for pi,min_n in enumerate((1,2,5,2)):
                selected=base&(n>=min_n)
                term=residual[selected]
                if pi==3:
                    term=term*(n[selected]/(n[selected]-1))[:,None]**2
                values[ri,si,pi,:2]=term.sum(axis=0)
                values[ri,si,pi,2]=selected.sum()
                values[ri,si,pi,3]=base.sum()
    return values


def summarize(run, mode, width, scale, times, data, limits, error=0., cadence_ms=None):
    weights=exposure_weights(times,*limits)
    seconds=weights.sum()
    means=np.einsum("t,trspv->rspv",weights,data)/seconds
    block=np.floor((times-limits[0])/.1).astype(int)
    blocks=[]
    for k in np.unique(block):
        mask=block==k
        if weights[mask].sum()<.06:
            continue
        energy=np.sum(data[mask,:,:,:,:2],axis=-1)
        blocks.append(np.einsum("t,trsp->rsp",weights[mask],energy)/weights[mask].sum())
    spacing=np.diff(times)*1e3
    rows=[]
    for ri,region in enumerate(REGIONS):
        for si,species in enumerate(SPECIES):
            for pi,policy in enumerate(POLICIES):
                x,y,n,base=means[ri,si,pi]
                q=[b[ri,si,pi]/run.energy for b in blocks]
                rows.append({"run":run.ident.split("_")[0],"mode":mode,"region":region,
                             "species":species,"cell_d":width,"nominal_scale_ms":scale,
                             "stored_cadence_ms":cadence_ms,"frames":len(times),
                             "actual_interval_min_ms":float(spacing.min()),
                             "actual_interval_max_ms":float(spacing.max()),
                             "max_target_offset_ms":error*1e3,"support_start_s":limits[0],
                             "support_end_s":limits[1],"mean_window_ms":scale if mode=="mean_window" else 0,
                             "policy":policy,"mean_kx_J":x,"mean_ky_J":y,"mean_k_J":x+y,
                             "mean_kx_star":x/run.energy,"mean_ky_star":y/run.energy,
                             "mean_k_star":(x+y)/run.energy,"mean_k_per_retained_grain_star":
                             (x+y)/(n*run.energy) if n else None,"mean_particles":base,
                             "mean_particles_retained":n,"particle_exposure_coverage":n/base if base else None,
                             "block_n":len(q),"block_q25_k_star":np.quantile(q,.25) if q else None,
                             "block_q75_k_star":np.quantile(q,.75) if q else None})
    return rows


def characterize(run, snapshots, cadence_ms, scales_ms=SCALES_MS):
    times=np.array([s["time"] for s in snapshots])
    spacing=np.diff(times)
    if len(times)<12 or not np.allclose(spacing,cadence_ms/1e3,atol=1e-10,rtol=0):
        raise ValueError(f"{run.ident}: sensitivity needs uninterrupted stored snapshots")
    matrix,occupancy=[],[]
    for width in WIDTHS:
        index,moment=local_moments(snapshots,width*run.diameter)
        instantaneous=np.array([frame_energies(s,ids,ref) for s,ids,ref in zip(snapshots,index,moment)])
        for snap,keys in zip(snapshots,index):
            cells=np.bincount(keys)
            for region in REGIONS:
                selected=keys[snap["masks"][region]]
                count=cells[np.unique(selected)]
                occupancy.append({"run":run.ident.split("_")[0],"time_s":snap["time"],"region":region,
                                  "cell_d":width,"occupied_cells_touching_region":len(count),
                                  "occupancy_mean":count.mean() if len(count) else None,
                                  "occupancy_median":np.median(count) if len(count) else None,
                                  "singleton_particle_fraction":np.mean(cells[selected]==1) if len(selected) else None,
                                  "below_five_particle_fraction":np.mean(cells[selected]<5) if len(selected) else None,
                                  "iid_inclusive_retention_proxy":np.mean(1-1/cells[selected]) if len(selected) else None})
        edges,cumulative=integrate_cells(times,moment)
        half_max=max(scales_ms)/2000.
        common=np.flatnonzero((times-half_max>=edges[0]-1e-12)&(times+half_max<=edges[-1]+1e-12))
        for scale in scales_ms:
            sampled,error=sample_indices(times,scale)
            matrix.extend(summarize(run,"cadence",width,scale,times[sampled],instantaneous[sampled],
                                    (times[0],times[-1]),error,cadence_ms))
            half=scale/2000.
            pooled=integral_at(times[common]+half,edges,cumulative,moment)-integral_at(
                times[common]-half,edges,cumulative,moment)
            # The leave-one-out diagnostic belongs to the instantaneous fit only.
            pooled_data=np.array([frame_energies(snapshots[i],index[i],ref) for i,ref in zip(common,pooled)])
            rows=summarize(run,"mean_window",width,scale,times[common],pooled_data,
                           (times[common[0]],times[common[-1]]),cadence_ms=cadence_ms)
            matrix.extend(r for r in rows if r["policy"]!="leave_one_out_ge_2")
    return matrix,occupancy
