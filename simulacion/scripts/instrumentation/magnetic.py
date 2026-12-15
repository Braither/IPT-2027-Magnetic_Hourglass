"""Reconstruct the existing 2D magnetic kernels on saved configurations."""

from dataclasses import dataclass
import math

import numpy as np
from scipy.spatial import cKDTree

from fuerza_dipolar_analitica import field_hat

MU0=4*math.pi*1e-7
C=MU0/(4*math.pi)


@dataclass
class Field:
    kind: str="none"
    bond: float=0.
    gradient: float=0.
    theta: float=0.
    external_bond: float=0.
    dbond_dt: float=0.
    dtheta_dt: float=0.
    frequency: float=0.
    wave_phase: float | None=None


def field_at(meta, t):
    segments=meta.get("field_segments", ())
    source=meta
    origin=0.
    for segment in segments:
        if float(segment["start_s"])<=t:
            source={**meta, **segment}
            origin=float(segment["start_s"])
        else:
            break
    kind=source["field_type"]
    if kind not in {"none","force_only","uniform","uniform_force","spatial","periodic"}:
        raise ValueError(f"Unsupported field kernel {kind}")
    bond=float(source.get("magnetic_Bond") or 0)
    if kind in {"none","force_only"}:
        bond=0.
    dt=t-origin
    rate=math.radians(float(source.get("theta_rate_deg_s") or 0))
    theta=math.radians(float(source.get("field_orientation_deg") or 0))+rate*dt
    frequency=0.
    wave=None
    dbond=0.
    if kind=="periodic":
        peak=float(source["magnetic_Bond_max"])
        frequency=float(source["field_frequency_Hz"])
        wave=2*math.pi*frequency*dt+float(source.get("field_phase_rad") or 0)
        bond=peak*math.cos(wave)**2
        dbond=-peak*2*math.pi*frequency*math.sin(2*wave)
    return Field(kind,bond,float(source.get("gradient_G_T_m") or 0),theta,
                 float(source.get("external_Bond_signed") or 0),dbond,rate,frequency,wave)


def pairs_within(points, cutoff):
    pairs=cKDTree(points).query_pairs(cutoff,output_type="ndarray")
    if not len(pairs):
        return pairs,np.empty((0,2)),np.empty(0)
    delta=points[pairs[:,0]]-points[pairs[:,1]]
    distance=np.linalg.norm(delta,axis=1)
    keep=distance<cutoff
    if np.any(distance[keep]<=0):
        raise ValueError("Coincident particle centers in physical snapshot")
    return pairs[keep],delta[keep],distance[keep]


def reconstruct(pos, marks, d, m, g, cutoff, field):
    """Vectorized adaptation of step 7.5.2, with per-pair and per-grain outputs."""
    n=len(pos)
    active=np.flatnonzero(marks!=0)
    eps=.5*m*g*d**4
    uniform=field.kind!="spatial"
    direction=field_hat(field.theta)[:2]
    alpha=3*(math.pi*d**3/6)/MU0
    body=np.zeros((n,2))
    body_energy=np.zeros(n)
    prescribed=np.zeros_like(body)
    prescribed_energy=np.zeros(n)
    b0=None
    local_direction=np.tile(direction,(n,1))
    if uniform:
        moments=marks[:,None]*math.sqrt(eps*field.bond/(3*C))*direction
        prescribed[:,1]=-m*g*field.external_bond*marks
        prescribed_energy=-prescribed[:,1]*pos[:,1]
    else:
        b0=math.sqrt(eps*field.bond/(3*C*alpha**2))
        b=np.column_stack((b0+field.gradient*pos[:,1],field.gradient*pos[:,0]))
        local_direction=b
        moments=marks[:,None]*alpha*b
        body=marks[:,None]*alpha*field.gradient*b[:,::-1]
        body_energy=-.5*marks*alpha*np.einsum("ij,ij->i",b,b)
    if len(active)>1 and (field.kind=="spatial" or field.bond or field.dbond_dt or field.dtheta_dt):
        indexed,delta,r=pairs_within(pos[active],cutoff)
        pairs=active[indexed]
    else:
        pairs=np.empty((0,2), dtype=int)
        delta=np.empty((0,2))
        r=np.empty(0)
    i,j=pairs.T
    rhat=delta/r[:,None]
    mi,mj=moments[i],moments[j]
    qi=np.einsum("ij,ij->i",mi,rhat)
    qj=np.einsum("ij,ij->i",mj,rhat)
    dot=np.einsum("ij,ij->i",mi,mj)
    energy=C*(dot-3*qi*qj)/r**3
    sep=(3*C/r**4)[:,None]*((dot-5*qi*qj)[:,None]*rhat+qj[:,None]*mi+qi[:,None]*mj)
    fi=sep.copy()
    fj=-sep
    if not uniform and field.gradient:
        common=(C/r**3)[:,None]
        hi=common*(mj-3*qj[:,None]*rhat)
        hj=common*(mi-3*qi[:,None]*rhat)
        fi-=marks[i,None]*alpha*field.gradient*hi[:,::-1]
        fj-=marks[j,None]*alpha*field.gradient*hj[:,::-1]
    explicit=np.zeros(len(pairs))
    if uniform and (field.dbond_dt or field.dtheta_dt):
        q=rhat@direction
        qdot=rhat@(field.dtheta_dt*np.asarray([direction[1]*-1,direction[0]]))
        explicit=(eps/3)*marks[i]*marks[j]*(field.dbond_dt*(1-3*q*q)-6*field.bond*q*qdot)/r**3
    net=body.copy()
    np.add.at(net,i,fi)
    np.add.at(net,j,fj)
    return {"pairs":pairs,"distance":r,"energy":energy,"force_i":fi,"force_j":fj,
            "radial_separation_force":np.einsum("ij,ij->i",sep,rhat),
            "body":body,"body_energy":body_energy,"net":net,"explicit_power":explicit,
            "prescribed":prescribed,"prescribed_energy":prescribed_energy,
            "local_field":local_direction,"B0_T":b0}
