"""Temporal estimators with explicit time grids and exposure."""

import math

import numpy as np
from scipy import signal

import flujo


def regular_interval(time):
    if len(time)<2:
        return None
    steps=np.diff(time)
    if np.min(steps)<=0 or not np.allclose(steps,steps[0],rtol=1e-6,atol=1e-12):
        return None
    return float(steps[0])


def filters(time, flux, crossing_times, width):
    if width<=0:
        raise ValueError("Window width must be positive")
    time=np.asarray(time)
    if len(time)<2:
        return []
    interval=regular_interval(time)
    if interval is None:
        raise ValueError("Temporal windows require an uninterrupted uniform grid")
    start,stop=time[0]-interval/2,time[-1]+interval/2
    output=[]
    for t in time:
        centered=start+width/2<=t<=stop-width/2
        causal=start+width<=t<=stop
        selected=(time>=t-width/2)&(time<t+width/2)
        prior=(time>t-width)&(time<=t)
        # A Gaussian has infinite support. Tag boundaries rather than implying
        # all out-of-record crossings are known.
        output.append({"time_s":t,"window_s":width,
                       "mean_net_centered_grains_s":float(np.mean(flux[selected])) if centered and np.any(selected) else None,
                       "mean_net_causal_grains_s":float(np.mean(flux[prior])) if causal and np.any(prior) else None,
                       "downward_count_centered_grains_s":flujo.caudal(crossing_times,t,width) if centered else None,
                       "downward_count_causal_grains_s":flujo.caudal(crossing_times,t,width,causal=True) if causal else None,
                       "downward_gaussian_grains_s":flujo.caudal(crossing_times,t,width,kernel=True)
                                                     if start+3*width<=t<=stop-3*width else None})
    return output


def correlations(time, x, y, x_name, y_name, max_lag_s):
    t=np.asarray(time)
    if len(t)<=2 or regular_interval(t) is None:
        return []
    x=np.asarray(x); y=np.asarray(y)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        return []
    a=x-x.mean(); b=y-y.mean()
    scale=np.sqrt(np.dot(a,a)*np.dot(b,b))
    if scale<=0:
        return []
    dt=t[1]-t[0]
    limit=min(len(t)-2,int(max_lag_s/dt))
    corr=signal.correlate(b,a,mode="full",method="fft")/scale
    return [{"x":x_name,"y":y_name,"lag_s":i*dt,"coefficient":float(corr[len(t)-1+i]),
             "overlapping_bins":len(t)-abs(i)} for i in range(-limit,limit+1)]


def spectra(time, values, name):
    dt=regular_interval(time)
    if dt is None or len(time)<4 or not np.isfinite(values).all():
        return []
    freq,psd=signal.periodogram(values,fs=1/dt,window="hann",detrend="constant",scaling="density")
    return [{"quantity":name,"frequency_Hz":f,"power_density":p,
             "nominal_fourier_spacing_Hz":1/(len(time)*dt),"N":len(time),
             "nyquist_Hz":.5/dt} for f,p in zip(freq,psd)]


def local_velocity_acf(samples, region, max_lag_s):
    """ID-matched local velocity fluctuation dot product at both endpoints."""
    if len(samples)<2:
        return []
    times=np.array([t for t,_ in samples])
    dt=regular_interval(times)
    if dt is None:
        return []
    max_lag=min(len(samples)-1,math.floor(max_lag_s/dt+1e-9))
    out=[]
    for lag in range(0,max_lag+1):
        us=0.
        squares_a=squares_b=0.
        overlap=0
        for (_,a),(_,b) in zip(samples,samples[lag:]):
            keep=np.isfinite(a[:,0])&np.isfinite(b[:,0])
            av,bv=a[keep],b[keep]
            us+=float(np.sum(av*bv))
            squares_a+=float(np.sum(av*av))
            squares_b+=float(np.sum(bv*bv))
            overlap+=int(keep.sum())
        den=math.sqrt(squares_a*squares_b)
        out.append({"region":region,"lag_s":dt*lag,"particle_pairs":overlap,
                    "mean_fluctuation_dot_m2_s2":us/overlap if overlap else None,
                    "normalized_fluctuation_acf":us/den if den else None})
    return out
