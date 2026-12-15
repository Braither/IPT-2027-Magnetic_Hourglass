#!/usr/bin/env python3
"""Read-only reuse of vetted IPT input renderer; output stays in this workspace."""
import csv, json, math, os, re, sys, time, hashlib, shutil, argparse, subprocess, threading, statistics
from datetime import datetime, timezone
from pathlib import Path
from random import Random
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
BASE=ROOT/'campanas'
sys.dont_write_bytecode=True
sys.path.insert(0,str(BASE/'inputs'))
from parametrizar import render_input
REF=json.loads((HERE/'referencia_B01_H10.json').read_text())
LMP=ROOT/'motor/lmp'
PLUG=ROOT/'simulacion/plugins'
SRC=(ROOT/'simulacion/inputs/campana_mezcla_paso7_3.in').read_text()
GEOM=ROOT/'simulacion/scripts/generar_geometria.py'
DETECT=ROOT/'simulacion/scripts/detectar_cruces.py'
D0=.000575; G=9.81; DT=5e-6; TG=math.sqrt(D0/G); RHO=7870.
M0=RHO*math.pi*D0**3/6
RUNS=HERE/'runs'
LOCK=threading.Lock()
STOP=threading.Event()
def now(): return datetime.now(timezone.utc).isoformat()
def sha(p): return hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
def write_json(p,obj):
    t=p.with_suffix('.tmp');t.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n');t.replace(p)
def csv_out(p,rows,keys=None):
    if not rows and not keys: return
    tmp=p.with_suffix('.tmp')
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys or list(rows[0]));w.writeheader();w.writerows(rows)
    tmp.replace(p)
def csv_in(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def log(s):
    with LOCK:
        print(now(),s,flush=True)
def plan():
    def cases(stage,seed,N,ds,conditions,profiles=('mono',)):
        for dd in ds:
            for dist in profiles:
                for name,bo,theta,f in conditions:
                    yield dict(stage=stage,run_id=f'{stage}_{seed}_N{N}_D{str(dd).replace(".","p")}_{dist}_{name}',seed=seed,N=N,dd=dd,dist=dist,condition=name,bo=bo,theta=theta,f=f,horizon=2 if N==1200 else 6 if N==3600 else 10)
    C=('C0',0,0,0); H25=('H25',25,90,0); H30=('H30',30,90,0);V25=('V25',25,0,0);V30=('V30',30,0,0);H15=('H15',15,90,0)
    # First paired branch tests, then interleave the core priorities in complete blocks.
    allr=list(cases('poly',3201,1200,[6],[C,H30],('mono','poly')))
    for seed in range(3301,3305):
        allr+=list(cases('long',seed,3600,[6],[C,H30,V30]))
        allr+=list(cases('long',seed,3600,[4,4.5],[C]))
    for seed in range(3201,3204):
        allr+=list(cases('poly',seed,1200,[6],[C,H25,H30],('mono','poly')))
        allr+=list(cases('poly',seed,1200,[4],[C],('mono','poly')))
    for seed in range(3101,3113):
        allr+=list(cases('stat',seed,1200,[6],[C,H25,V25,H30,V30]))
    for seed in range(3401,3404):
        allr+=list(cases('time',seed,3600,[6],[H15,('P30f1',30,90,1),('P30f5',30,90,5),('P30f25',30,90,25)]))
    for seed in range(3501,3504):
        allr+=list(cases('large',seed,6000,[6],[C,H30,V30]))
        allr+=list(cases('large',seed,6000,[4.5],[C]))
    return list({r['run_id']:r for r in allr}.values())
def packing(N,dd,seed,stage):
    # Size-aware lattice shared by mono/poly tests; jitter maintains separation.
    dmax=D0*1.05 if stage=='poly' else D0
    H=.03*math.sqrt(N/1200) if N>1200 else .03
    spacing=1.04*dmax; jitter=.012*dmax; D=dd*D0
    rng=Random(seed);points=[];level=0
    while (y:=.5*dmax+2*jitter+level*spacing*math.sqrt(3)/2)<=H-dmax/2-jitter:
        for col in range(-math.ceil(H/spacing)-4,math.ceil(H/spacing)+5):
            x=(col+(level%2)/2)*spacing
            if abs(x)<=D/2+y*math.tan(math.pi/6)-dmax/(2*math.cos(math.pi/6))-3*jitter:
                points.append((x+rng.uniform(-jitter,jitter),y+rng.uniform(-jitter,jitter)))
        level+=1
    if len(points)<N: raise ValueError(f'packing capacity {len(points)} < {N}')
    assert spacing-2*math.sqrt(2)*jitter>dmax
    return H,rng.sample(points,N)
def dump_rows(p):
    z=p.read_text().splitlines();n=int(z[3]); fields=z[8].split()[2:]
    a=[dict(zip(fields,l.split())) for l in z[9:9+n]]
    assert len(a)==n
    return a
def prepare(r,folder):
    N=r['N'];dd=r['dd'];D=D0*dd;seed=r['seed'];poly=r['dist']=='poly'
    H,xy=packing(N,dd,seed,r['stage'])
    physical={**REF['physical'],'N_initial':N,'N_magnetic_initial':N//2,'assignment_seed':seed+100000,'hopper_height_m':H,
              'fill_y_m':[D0,H-D0/2],'box_x_m':[-max(.041,H*.7+.005),max(.041,H*.7+.005)],
              'box_y_m':[-.1,max(.06,H+.03)]}
    obs={**REF['observation'],'horizon_s':r['horizon'],'settle_windows_max':max(25,round(25*math.sqrt(N/1200))),
         'upper_escape_y_m':H+.01}
    inst=REF['instrument'].copy()
    # Preserve local snapshots and coarse full snapshots, not full high-rate trajectories.
    out={**REF['output'],'global_dump':r['stage']=='poly','global_period_s':.02}
    if r['f']:inst['field_period_s']=.0001
    species=set(Random(seed+100000).sample(range(1,N+1),N//2))
    srng=Random(seed+200000)
    ds=[D0*(.95+.025*i) for i in range(5)] if poly else [D0]
    m=len(ds);types=2*m; assigned=[]
    for i in range(1,N+1):
        j=srng.randrange(m);typ=j+1+(0 if i in species else m)
        assigned.append(dict(id=i,type=typ,magnetizable=str(i in species).lower(),diameter_m=ds[j],mass_kg=RHO*math.pi*ds[j]**3/6))
    csv_out(folder/'estados/especies.csv',assigned)
    (folder/'estados/placement.in').write_text(''.join(f'create_atoms 1 single {x:.17g} {y:.17g} 0 units box\n' for x,y in xy))
    (folder/'estados/asignacion.in').write_text(''.join(f'set atom {a["id"]} type {a["type"]}\n' for a in assigned if a['type']!=1))
    spec={'field_type':'periodic' if r['f'] else 'uniform' if r['bo'] else 'none'}
    plugin=PLUG/('magnetic_dipole_mix_time/build-release/magnetic_dipole_mix_time.dylib' if r['f'] else 'magnetic_dipole_mix/build-release/magnetic_dipole_mix.dylib')
    src=render_input(SRC,spec,physical,inst,out,obs)
    st='magnetic/dipole/mix/time' if r['f'] else 'magnetic/dipole/mix'
    src=src.replace('plugin load ${plugin}',f'plugin load "{plugin}"')
    if not r['bo']:src=src.replace(f'pair_coeff * * {st} activate','# no field')
    if poly:
        dmax=max(ds);mmax=RHO*math.pi*dmax**3/6
        # cm=0.5 Bo*m*g*d^4; choosing Bo_ref=Bo_nom*d0/dmax yields
        # cm_ref/cm_nom=(dmax/d0)^6. Product of factors gives (di*dj/d0^2)^3 exactly.
        bo_ref=r['bo']*D0/dmax
        src=src.replace('create_box 2 box',f'create_box {types} box')
        src=src.replace(f'{st} ${{Bo_m}} ${{theta_rad}} ${{r_cut}} ${{d}} ${{m}} ${{grav}}',
                        f'{st} {bo_ref:.17g} ${{theta_rad}} ${{r_cut}} {dmax:.17g} {mmax:.17g} ${{grav}}')
        src=src.replace(f'pair_coeff * * {st} 1.0 0.0',f'pair_coeff * * {st} '+ ' '.join(f'{(d/dmax)**3:.17g}' for d in ds)+' '+' '.join('0.0' for _ in ds))
        src=src.replace('group grains type 1 2','group grains type '+' '.join(map(str,range(1,types+1))))
        src=src.replace('set group grains diameter ${d}','\n'.join(f'set type {i} diameter {ds[(i-1)%m]:.17g}' for i in range(1,types+1)))
        src=src.replace('model 1 1 granular ${gran} model 2 1 granular ${gran}',' '.join(f'model {i} 1 granular ${{gran}}' for i in range(1,types+1)))
        for d in ds:
            if r['bo']: assert math.isclose(bo_ref*mmax*dmax**4*(d/dmax)**6,r['bo']*M0*D0**4*(d/D0)**6,rel_tol=1e-12)
    # Record actual species/diameter with snapshots; crossing detector schema unaltered.
    src=src.replace('id x y vx vy omegaz','id type x y radius mass vx vy omegaz')
    (folder/'input.in').write_text(src)
    params=dict(out='.',dt=DT,E=physical['young_Pa'],D=D,d=D0,m=M0,cutoff_ratio=physical['cutoff_d'],semilla=seed,semilla_extra=physical['extra_fill_seed'],N=N,full=0,type_map='estados/asignacion.in',fill_ymin=physical['fill_y_m'][0],fill_ymax=physical['fill_y_m'][1],Bo_m=r['bo'],theta_deg=r['theta'],G=0,b_grad=0,frequency=r['f'],phase=0,registro_dt=inst['crossing_period_s'],visual_dt=out['global_period_s'],near_step=round(inst['local_period_s']/DT),global_period=inst['global_period_s'],field_period=inst['field_period_s'],flow_block=obs['flow_block_s'],settle_window=obs['settle_window_s'],settle_samples=round(obs['settle_window_s']/inst['global_period_s'])+1,settle_windows=obs['settle_windows_max'],settle_max_Kstar=obs['settle_max_Kstar'],maxblocks=round(r['horizon']/obs['flow_block_s']),exhaustion=1,collector_y=obs['collector_y_m'],upper_escape_y=obs['upper_escape_y_m'])
    cmd=[str(LMP),'-screen','none','-log','logs/lammps.log','-in','input.in']
    for key,val in params.items():cmd.extend(['-var',key,str(val)])
    metadata={**r,'status':'RUNNING','started_at':now(),'physical':physical,'integration':REF['integration'],'observation':obs,'instrument':inst,'output':out,
               'N_initial':N,'N_magnetic_initial':N//2,'D_m':D,'dt_s':DT,'crossing_interval_s':.0001,'field_type':spec['field_type'],
               'magnetic_Bond':r['bo'],'field_orientation_deg':r['theta'],'effective_lammps_vars':params,'command':cmd,'plugin_sha256':sha(plugin),'engine_sha256':sha(LMP),
               'placement_sha256':sha(folder/'estados/placement.in'),'species_sha256':sha(folder/'estados/especies.csv')}
    write_json(folder/'run.json',metadata)
    subprocess.run([sys.executable,str(GEOM),'--D',str(D),'--H',str(H),'--angulo','30','--salida',str(folder)],stdout=subprocess.DEVNULL,check=True)
    return metadata,cmd,assigned
def run_case(r,deadline):
    folder=RUNS/r['run_id'];t=time.monotonic()
    if folder.exists():
        if (folder/'run.json').exists():
            old=json.loads((folder/'run.json').read_text())
            if old.get('status')=='VALID':return old
            if old.get('status') not in ('RUNNING','STARTED','BUDGET','INTERRUPTED'):
                return old
        else:
            old={**r}
        # The caller holds the campaign lock. Preserve an interrupted attempt, never overwrite.
        attempts=HERE/'interrupted';attempts.mkdir(exist_ok=True)
        prev=attempts/(folder.name+'_'+str(time.time_ns()))
        folder.rename(prev)
        old.update(status='INTERRUPTED',error='previous executor disappeared; preserved before replay')
        write_json(prev/'run.json',old)
    folder.mkdir()
    for k in ['estados','datos','dumps','analysis','logs']:(folder/k).mkdir()
    record={**r,'status':'STARTED'}
    try:
        record,cmd,assigned=prepare(r,folder)
        log(f"START {r['run_id']}")
        with (folder/'logs/console.log').open('w') as stream:
            subprocess.run(cmd,cwd=folder,stdout=stream,stderr=subprocess.STDOUT,
                           env={**os.environ,'OMP_NUM_THREADS':'1'},timeout=max(1,deadline-time.time()),check=True)
        raw=(folder/'logs/lammps.log').read_text()
        finish=re.search(r'^FIN_DESCARGA t=(\S+) N=(\d+) N_sobre=(\d+) eliminados=(\d+) motivo=(\d+)',raw,re.M)
        opened=re.search(r'^FIELD_ACTIVATED step=(\d+) time=(\S+)',raw,re.M)
        assert finish and opened, 'missing physical completion/opening marker'
        t_end,present,above,removed,code=finish.groups();N=r['N'];p=int(present);a=int(above);rem=int(removed);t_end=float(t_end)
        assert p+rem==N and 0<=a<=p
        if code=='0':assert a>0 and abs(t_end-r['horizon'])<1e-7
        elif code=='1':assert a==0
        elif code!='3':raise ValueError('unknown termination code '+code)
        settled=dump_rows(folder/'estados/asentado.dump')
        final=dump_rows(folder/'dumps/final.dump')
        mapping={int(x['id']):x for x in assigned}
        assert len(settled)==N and len({x['id'] for x in settled})==N
        finalids={int(x['id']) for x in final};assert len(finalids)==p and finalids<=mapping.keys()
        for x in settled+final:
            ref=mapping[int(x['id'])]
            assert int(x['type'])==ref['type'] and math.isclose(float(x['radius'])*2,ref['diameter_m'],rel_tol=8e-6)
            assert math.isclose(float(x['mass']),ref['mass_kg'],rel_tol=8e-6)
        ids=set();data=folder/'datos'
        for ff in data.glob('eliminados_*.dump'):
            for x in dump_rows(ff):
                ident=int(x['id']);assert ident not in ids and ident not in finalids
                ids.add(ident)
        assert ids|finalids==mapping.keys()
        record.update(observed_time_s=t_end,settling_time_s=float(opened[2]),activation_step=int(opened[1]),N_above_neck_at_stop=a,N_present_at_stop=p,N_removed=rem,particle_balance_error=0,settled_sha256=sha(folder/'estados/asentado.dump'),termination_reason={'0':'HORIZON','1':'EXHAUSTED','3':'UPPER_ESCAPE'}[code])
        write_json(folder/'run.json',record)
        with (folder/'analysis/detector.log').open('w') as stream:
            subprocess.run([sys.executable,str(DETECT),'--carpeta',str(folder),'--dt',str(DT),'--D',str(r['dd']*D0),'--pasos-registro','20'],cwd=folder,stdout=stream,stderr=subprocess.STDOUT,check=True,timeout=max(20,deadline-time.time()+60))
        det=json.loads((data/'detector.json').read_text())
        assert det['saltos_de_frames']==0 and det['primeros']<=N
        assert abs((det['descendentes']-det['ascendentes'])-(N-a))<=0, f'crossing/population not closed: net={det["descendentes"]-det["ascendentes"]}, N-a={N-a}'
        field=np.loadtxt(data/'campo.dat',ndmin=2)
        assert np.isfinite(field).all() and np.allclose(field[:,1],r['bo']*np.cos(2*np.pi*r['f']*field[:,0])**2 if r['f'] else r['bo'],rtol=0,atol=1e-8)
        flow=np.loadtxt(data/'descarga.dat',ndmin=2);assert np.isfinite(flow).all()
        ev=[x for x in csv_in(data/'eventos_cruce.csv') if x['in_opening']=='True' and x['direction']=='descendente' and float(x['time_s'])>=-1e-8]
        times=[float(x['time_s']) for x in ev];assert times==sorted(times)
        gaps=[(u,v,v-u,False) for u,v in zip(times,times[1:])]
        if a>0 and times:gaps.append((times[-1],t_end,t_end-times[-1],True))
        elif a>0:gaps.append((0,t_end,t_end,True))
        first=[float(x['time_s']) for x in ev if x['first_crossing']=='True']
        for k in [1,10,50]:
            long=[g for g in gaps if g[2]>=k*TG]
            record[f'pauses_{k}tg']=len(long)
            record[f'censored_{k}tg']=sum(g[3] for g in long)
            record[f'first_pause_{k}tg_after_grains']=sum(x<=long[0][0]+1e-10 for x in first) if long else None
        pause10=[g for g in gaps if g[2]>=10*TG]
        first50=next((g for g in gaps if g[2]>=50*TG),None)
        cutoff=first50[0] if first50 else t_end
        keep=(flow[:,0]>=times[0] if times else np.zeros(len(flow),bool))&(flow[:,0]<=cutoff)&(flow[:,8]>0)
        for l,h,_,_ in pause10:keep&=~((flow[:,0]>l)&(flow[:,0]<h))
        active=t_end-sum(g[2] for g in pause10)
        record.update(first_descents=len(first),net_crossings=det['descendentes']-det['ascendentes'],gross_descents=det['descendentes'],gross_ascents=det['ascendentes'],active_time_s=active,
                      total_flux=(N-a)/t_end,active_flux=(N-a)/active if active>0 else None,
                      energy_samples=int(keep.sum()),mean_neck_Kstar=float(flow[keep,9].mean()) if keep.any() else None,
                      avalanche_first_size=record['first_pause_50tg_after_grains'] if first50 else len(first),
                      avalanche_first_event=bool(first50),blocked_at_cut=bool(a>0 and gaps and gaps[-1][3] and gaps[-1][2]>=50*TG),
                      status='ESCAPE' if code=='3' else 'VALID')
        csv_out(folder/'analysis/gaps.csv',[dict(start_s=l,end_s=h,duration_s=x,right_censored=c) for l,h,x,c in gaps],['start_s','end_s','duration_s','right_censored'])
    except Exception as e:
        record.update(status='BUDGET' if time.time()>=deadline else 'FAILED',error=f'{type(e).__name__}: {e}')
        if (folder/'logs/lammps.log').exists():
            record['log_tail']='\n'.join((folder/'logs/lammps.log').read_text(errors='replace').splitlines()[-10:])
    record.update(finished_at=now(),wall_s=round(time.monotonic()-t,2))
    write_json(folder/'run.json',record)
    with LOCK:
        with (HERE/'progress.jsonl').open('a') as f:f.write(json.dumps({k:v for k,v in record.items() if k not in ['physical','command','effective_lammps_vars','observation','instrument','output']})+'\n')
    log(f"END {r['run_id']} {record['status']} {record.get('wall_s')}s {record.get('error','')}")
    return record
def snapshot(rows):
    collected={}
    for row in rows:
        p=RUNS/row['run_id']/'run.json'
        if p.exists():
            try:collected[row['run_id']]=json.loads(p.read_text())
            except Exception:pass
    keys=['stage','run_id','seed','N','dd','dist','condition','bo','theta','f','horizon','status','wall_s','termination_reason','observed_time_s','N_above_neck_at_stop','first_descents','net_crossings','active_flux','total_flux','blocked_at_cut','pauses_1tg','pauses_10tg','pauses_50tg','censored_50tg','avalanche_first_size','avalanche_first_event','mean_neck_Kstar','energy_samples','settled_sha256','error']
    rr=[{k:collected.get(row['run_id'],{**row,'status':'QUEUED'}).get(k,'') for k in keys} for row in rows]
    csv_out(HERE/'manifest.csv',rr,keys)
    from collections import Counter
    write_json(HERE/'status.json',{'updated_utc':now(),'planned':len(rows),'counts':dict(Counter(r['status'] for r in rr)),'stages':{s:dict(Counter(r['status'] for r in rr if r['stage']==s)) for s in sorted({r['stage'] for r in rr})}})
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--hours',type=float,default=7);ap.add_argument('--smoke',action='store_true');ap.add_argument('--prepare',action='store_true');args=ap.parse_args()
    rows=plan()
    RUNS.mkdir(exist_ok=True)
    if args.prepare:
        snapshot(rows)
        for r in rows:
            H,xy=packing(r['N'],r['dd'],r['seed'],r['stage'])
        log(f'Plan: {len(rows)}; all packing capacities verified');return
    import fcntl
    with (HERE/'runner.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        budget=HERE/'budget.json'
        if budget.exists() and not args.smoke:deadline=float(json.loads(budget.read_text())['deadline_epoch'])
        else:
            deadline=time.time()+args.hours*3600
            if not args.smoke:write_json(budget,{'start_utc':now(),'deadline_epoch':deadline,'hours':args.hours})
        if deadline<=time.time():
            log('Budget expired. No new simulations.');snapshot(rows);return
        snapshot(rows)
        # Smoke test first two distributions with both field-off and H30, ordered in paired blocks.
        smoke=rows[:4]
        for r in smoke:
            rec=run_case(r,deadline);snapshot(rows)
            if rec['status']!='VALID':
                log('SMOKE FAILED; no further physics runs until inspected.');return
        if args.smoke:return
        # Two concurrent single-rank cases, no more than two total. Stop after repeated errors.
        errors=0
        with ThreadPoolExecutor(max_workers=2) as pool:
            for i in range(4,len(rows),2):
                if time.time()>deadline-300 or shutil.disk_usage(HERE).free<12*1024**3:break
                batch=rows[i:i+2]
                results=list(pool.map(lambda r:run_case(r,deadline-120),batch))
                snapshot(rows)
                errors+=sum(x['status']=='FAILED' for x in results)
                if errors>=2: log('Stopped after two failed runs; preserve everything.');break
        snapshot(rows);log('CAMPAIGN STOPPED (completion, budget or gate); see status.json')
if __name__=='__main__':main()
