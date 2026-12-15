from pathlib import Path
from collections import defaultdict, Counter
import csv, math, argparse
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.optimize import curve_fit
from scipy.stats import beta

parser=argparse.ArgumentParser()
parser.add_argument('--base',type=Path,default=Path(__file__).resolve().parents[1]/Path('campanas'))
parser.add_argument('--temporal',type=Path,default=Path(__file__).resolve().parents[1]/Path('campanas/temporal_miii/report'))
parser.add_argument('--out',type=Path,required=True)
args=parser.parse_args()
base=args.base; out=args.out; out.mkdir(parents=True,exist_ok=True)
u=base/'uniform_constant_overnight/report'; g=base/'gradient_mii/report'; c=base/'control_estadistico_C01/derived'; cb=base/'control_estadistico_C01b/derived'; p=args.temporal
TG=math.sqrt(.000575/9.81)
def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
def group(rows,key):
    result=defaultdict(list)
    for row in rows:result[key(row)].append(row)
    return result
def num(row,k,default=np.nan):
    try:return float(row[k]) if row[k]!='' else default
    except (KeyError,TypeError,ValueError):return default
def yes(v):return str(v).lower()=='true' or str(v)=='1'
def vals(rows,key):return np.array([num(r,key) for r in rows],float)
def write(name, rows):
    if not rows:return
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def median(x):
    x=np.array(x,float); return float(np.nanmedian(x)) if np.isfinite(x).any() else np.nan
def iqr(x):
    x=np.array(x,float);x=x[np.isfinite(x)]
    return np.quantile(x,[.25,.5,.75]) if len(x) else np.array([np.nan]*3)

U=read(u/'realizations.csv');G=read(g/'realizaciones.csv');P=read(p/'formacion_por_realizacion.csv');C=read(c/'run_summary.csv')
R=read(p/'intervenciones.csv')
R=[r for r in R if yes(r['valid_intervention']) and yes(r['case_matched']) and r['outcome']!='UPPER_ESCAPE']
UC=group(U,lambda r:r['condition']);GC=group(G,lambda r:r['condition']);PC=group(P,lambda r:r['condition'])
UC['H15']=PC.get('H15',[])
# Ensure that the candidate branches have a common pre-intervention fingerprint.
assert all(len({r['prestate_sha256'] for r in a})==1 for a in group(R,lambda r:r['block']).values())
SC=group(C,lambda r:float(r['D_over_d']))
up=read(u/'matched_pairs.csv');gp=read(g/'contrastes.csv');pp=read(p/'contrastes_capacidad.csv')
# Common interval representation: (observed primary age, terminal censoring, run ID, start, first descents before).
def gaps(path):
    result=defaultdict(list)
    with path.open(newline='') as f:
        for r in csv.DictReader(f):
            age=num(r,'primary_age_s',0)
            if age<=0 or r['kind']=='arrest_from_opening':continue
            result[r['condition']].append((age,yes(r['primary_censored']),r['run_id'],num(r,'start_s'),num(r,'first_descents_before',0)))
    return result
UG=gaps(u/'intervals.csv');GG=gaps(g/'intervalos.csv');PG=gaps(p/'intervalos_formacion.csv')
CG=defaultdict(list)
with (c/'intervals.csv').open() as f:
    for r in csv.DictReader(f):
        if r['basis']!='downward' or r['boundary']=='opening' or r['end_state']=='competing':continue
        CG[float(r['D_over_d'])].append((num(r,'duration_s'),r['end_state']=='right_censored',r['run_id'],num(r,'start_s'),0))
def km_compact(times,censored,grid=None):
    times=np.array(times,float);censored=np.array(censored,bool)
    good=np.isfinite(times)&(times>0);times,censored=times[good],censored[good]
    if not len(times):return np.array([]),np.array([])
    unique,inv=np.unique(times,return_inverse=True)
    count=np.bincount(inv);events=np.bincount(inv,weights=(~censored).astype(float))
    risk=len(times)-np.r_[0,np.cumsum(count[:-1])]
    survival=np.cumprod(1-events/risk)
    if grid is None:return unique,survival
    grid=grid[(grid>=unique[0])&(grid<=unique[-1])]
    x=np.unique(np.r_[unique[0],grid,unique[-1]])
    return x,survival[np.searchsorted(unique,x,side='right')-1]
def plot_intervals(ax,items,normal=False,conditional=False):
    for label, data,color in items:
        if conditional:data=[a for a in data if a[0]>=TG]
        if not data:continue
        resolved=defaultdict(list)
        for age,cens,rid,*_ in data:
            if not cens:resolved[rid].append(age)
        mean={rid:np.mean(v) for rid,v in resolved.items()}
        d=[(age/(mean[rid] if normal else TG),cens) for age,cens,rid,*_ in data if not normal or rid in mean]
        if not d:continue
        t,z=zip(*d)
        x,y=km_compact(t,z,None if conditional else np.geomspace(.0001,1e5,550))
        if len(x):
            ax.step(x,np.where(y>0,y,np.nan),where='post',label=label,color=color,lw=1.9)
            cx=np.array(t)[np.array(z,bool)]
            if len(cx):
                ux,uy=km_compact(t,z)
                cy=uy[np.searchsorted(ux,cx,side='right')-1]
                ax.scatter(cx[cy>0],cy[cy>0],marker='+',s=24,color=color,alpha=.7)
    ax.set_xscale('log');ax.set_xlim(left=1 if conditional else .003);ax.set_yscale('log');ax.set_ylim(5e-6 if not conditional else .008,1.25)
    ax.set_xlabel(r'$\Delta t/\langle\Delta t\rangle_{corrida}$' if normal else r'Duración / $t_g$')
    ax.set_ylabel('Supervivencia')
    if not normal:
        for thr in [1,10,50]:ax.axvline(thr,color='#7b8794',lw=.7,ls=':',zorder=0)
    ax.legend(fontsize=8,loc='best')
def interval_ci(k,n):
    return (beta.ppf(.025,k,n-k+1) if k else 0, beta.ppf(.975,k+1,n-k) if k<n else 1)
def pointprob(ax,x,k,n,color,marker='o',label=None):
    if n==0:return
    lo,hi=interval_ci(k,n); q=k/n
    ax.errorbar(x,q,yerr=[[q-lo],[hi-q]],color=color,marker=marker,lw=1.2,capsize=2,label=label,ms=5)
def paired(ax,x,rows,key,color,marker='o',label=None,scale=1,offset=0,jitter=.18):
    a=vals(rows,key)*scale+offset;a=a[np.isfinite(a)]
    if not len(a):return np.nan
    q1,m,q3=iqr(a); xx=x+np.linspace(-jitter,jitter,len(a))
    ax.scatter(xx,a,s=12,alpha=.35,color=color,zorder=2)
    ax.errorbar(x,m,yerr=[[m-q1],[q3-m]],color=color,marker=marker,lw=2,capsize=3,ms=6,label=label,zorder=3)
    return m

H='#c45b22';V='#087e91';DARK='#34465d';BLUE='#3566a1';PURP='#8164a2';GRAY='#8592a0';GREEN='#2e8066'
palette=['#87939d','#8267a6','#3566a1','#168e85','#e1a032','#c45b22']
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,'axes.titlesize':12,'axes.titleweight':'normal','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b9c4ce','axes.grid':True,'grid.alpha':.18,'figure.facecolor':'white','text.color':'#203349','axes.labelcolor':'#203349','xtick.color':'#445366','ytick.color':'#445366','legend.frameon':False,'pdf.fonttype':42})
pdf=PdfPages(out/'Analisis_granular.pdf');page_no=0
def page(title,subtitle,shape=(2,2)):
    global page_no
    page_no+=1
    fig,axs=plt.subplots(*shape,figsize=(12.7,8.8),squeeze=False)
    fig.subplots_adjust(left=.085,right=.965,bottom=.211,top=.83,hspace=.59,wspace=.33)
    fig.text(.055,.949,f'{page_no:02d}  |  '+title.split('  |  ')[-1],weight='bold',fontsize=22)
    fig.text(.055,.900,subtitle,fontsize=11, color='#526276')
    return fig,axs.ravel()
def save(fig,foot):
    fig.text(.055,.061,foot,fontsize=8.6,color='#465970',linespacing=1.45)
    fig.text(.055,.025,'IPT 2027  /  DEM 2D  /  d = 0,575 mm  /  Δt = 5 µs  /  t_g = 7,656 ms',fontsize=8,color='#7b8794')
    fig.text(.91,.025,'M.III final: 10 dic. 2026, 11:53 (Bogotá)',ha='right',fontsize=8,color='#7b8794')
    fig.text(.964,.025,f'{page_no:02d}',ha='right',fontsize=9,color='#526276')
    pdf.savefig(fig);fig.savefig(out/f'F{page_no:02d}.png',dpi=160);plt.close(fig)

# 1. Baseline and geometry
fig,ax=page('01  |  Referencia sin campo','C0.1 · 50 realizaciones · cinco preparaciones por abertura')
fd=[r for r in read(cb/'flow_decomposition.csv') if r['basis']=='net' and num(r,'threshold_tg')==10 and r['rule']=='full']
fg=group(fd,lambda r:num(r,'D_over_d'))
dvals=sorted(SC)
for key,color,lab in [('total',GRAY,'Total'),('active',BLUE,'Activo')]:
    med=[]
    for d in dvals:med.append(paired(ax[0],d,fg[d],key,color,label=lab if d==dvals[0] else None,jitter=.018))
    ax[0].plot(dvals,med,color=color,lw=1)
valid=[r for r in fd if num(r,'N')>=100 and num(r,'active')>0]
def beverloo(x,C,k):return C/TG*np.maximum(x-k,0)**1.5
param,_=curve_fit(beverloo,vals(valid,'D_over_d'),vals(valid,'active'),p0=(1.1,1.),bounds=([0,-5],[10,3.49]))
xx=np.linspace(3.5,6,200);ax[0].plot(xx,beverloo(xx,*param),'--',color=DARK,label='Beverloo activo (≥100 cruces)',lw=1.2)
ax[0].set(xlabel='D/d',ylabel='Granos/s',title='Caudal por abertura');ax[0].legend(fontsize=8)
for d in dvals:
    a=SC[d]; k=sum(r['outcome']!='EXHAUSTED' for r in a)
    pointprob(ax[1],d,k,len(a),DARK)
ax[1].set(xlabel='D/d',ylabel='Fracción por preparación',title='Descarga incompleta al corte de 2 s',ylim=(-.04,1.06))
for idx,d in enumerate([3.5,3.75,4.,4.5,4.75,6.]):
    col=palette[idx];plot=[]
    # Use same pooled intervals and censoring treatment as the magnetic campaigns.
    plot=[(f'{d:g}',CG[d],col)]
    # draw directly to avoid repeated legends before all curves
    a=CG[d];t=np.array([v[0]/TG for v in a]);z=np.array([v[1] for v in a])
    x,y=km_compact(t,z,np.geomspace(.0001,1e5,550));ax[2].step(x,np.where(y>0,y,np.nan),where='post',label=f'{d:g}',color=col,lw=1.6)
ax[2].set(xscale='log',yscale='log',xlim=(.003,400),ylim=(5e-5,1.2),xlabel=r'Intervalo / $t_g$',ylabel='Supervivencia',title='Intervalos entre descensos')
ax[2].axvline(1,ls=':',color=GRAY);ax[2].legend(title='D/d',ncol=2,fontsize=8,title_fontsize=8)
for d in dvals:
    paired(ax[3],d,fg[d],'active_fraction',BLUE,jitter=.018)
ax[3].set(xlabel='D/d',ylabel='Fracción activa',title=r'Tiempo activo (umbral $10t_g$)',ylim=(-.03,1.06))
save(fig,f'El ajuste activo usa {len(valid)} corridas (C = {param[0]:.3f}, k = {param[1]:.3f}). Puntos = realizaciones; barras = IQR o IC binomial exacto del 95 % para probabilidades.\nLas cinco preparaciones de D/d = 6 también aparecen en el control de las campañas magnéticas; no se cuentan dos veces como réplicas independientes.')

# 2. Uniform magnetic field, flows
fig,ax=page('02  |  Campo uniforme constante','D/d = 6 · 50 % ferromagnético · 20 preparaciones emparejadas por condición')
for ori,color in [('H',H),('V',V)]:
    for idx,b in enumerate([10,20,30]):
        rows=[r for r in up if r['condition']==f'{ori}{b}']
        paired(ax[0],b+(-.6 if ori=='H' else .6),rows,'relative_active',color,label=('Horizontal' if ori=='H' else 'Vertical') if idx==0 else None,jitter=.35)
        paired(ax[1],b+(-.6 if ori=='H' else .6),rows,'relative_mean',color,jitter=.35)
        z=UC[f'{ori}{b}']
        complete=vals([r for r in z if yes(r['complete'])],'discharge_s')
        if len(complete):
            ax[2].scatter(b+(-.6 if ori=='H' else .6)+np.linspace(-.35,.35,len(complete)),complete,alpha=.45,s=13,color=color)
            ax[2].scatter(b+(-.6 if ori=='H' else .6),median(complete),s=48,color=color,marker='D',zorder=3)
        n=len(z)-len(complete)
        if n:
            ax[2].scatter(b+(-.6 if ori=='H' else .6),2,marker='^',facecolors='none',edgecolors=color,s=60)
            ax[2].annotate(f'{n}',(b+(-.6 if ori=='H' else .6),2),xytext=(0,8),textcoords='offset points',ha='center',color=color)
for a,title in [(ax[0],'Caudal activo / control'),(ax[1],'Caudal total / control')]:
    a.axhline(1,ls='--',color=DARK,lw=1);a.set(xlabel='Bond magnético',ylabel='Razón emparejada',title=title,xticks=[10,20,30],ylim=(0,1.13))
ax[0].legend(loc='lower left',fontsize=9)
ax[2].axhline(2,ls=':',color=GRAY);ax[2].axhline(median(vals(UC['C0'],'discharge_s')),ls='--',color=DARK)
ax[2].set(xlabel='Bond magnético',ylabel='Tiempo (s)',title='Vaciados completos y censura',xticks=[10,20,30],ylim=(.50,2.17))
# mean trajectories, preserving cumulative count after validated exhaustion, not extending unobserved incomplete runs.
times=np.linspace(0,2,401)
for cond,color in [('C0',DARK),('H20','#ea9b6b'),('H30',H),('V30',V)]:
    traces=[]
    for r in UC[cond]:
        events=read(u/'events'/f"{r['run_id']}.csv")
        tup=sorted((num(e,'time_s'),1 if e['direction']=='descendente' else -1) for e in events if yes(e['in_opening']) and num(e,'time_s')<=num(r,'primary_stop_s')+1e-8)
        ts=np.array([v[0] for v in tup]);signed=np.r_[0,np.cumsum([v[1] for v in tup])]
        assert signed[-1]==num(r,'net')
        counts=signed[np.searchsorted(ts,times,side='right')].astype(float)
        if not yes(r['complete']):counts[times>num(r,'primary_stop_s')+1e-8]=np.nan
        traces.append(counts)
    low,mid,high=np.nanquantile(traces,[.25,.5,.75],axis=0)
    ax[3].plot(times,mid,label=cond,color=color,lw=2);ax[3].fill_between(times,low,high,color=color,alpha=.10)
ax[3].set(xlabel='Tiempo desde apertura (s)',ylabel='Cruces netos acumulados',title='Evolución (mediana e IQR)',ylim=(0,1250));ax[3].legend(fontsize=8,loc='lower right')
save(fig,'Activo: se excluyen intervalos ≥ 10 t_g según instrumentación de la campaña. Los triángulos indican observación censurada a 2 s y el número de casos;\nlos rombos son medianas únicamente de vaciados completos. El caudal relativo usa el control de la misma preparación; no es un ajuste teórico.')

# Time-dependent rates with a common window and no post-exhaustion values.
fig,ax=page('Evolución temporal del caudal','Ventanas centradas de 100 y 200 ms · medición por cruces netos · mediana de preparaciones')
def flow_traces(ref,rows,condition,width,timegrid):
    results=[]
    for r in rows:
        events=read(ref/'events'/f"{r['run_id']}.csv")
        d=sorted((num(e,'time_s'),1 if e['direction']=='descendente' else -1) for e in events if yes(e['in_opening']) and num(e,'time_s')<=num(r,'primary_stop_s')+1e-8)
        t=np.array([v[0] for v in d]); cumulative=np.r_[0,np.cumsum([v[1] for v in d])]
        right=np.searchsorted(t,timegrid+width/2,side='right')
        left=np.searchsorted(t,timegrid-width/2,side='right')
        q=(cumulative[right]-cumulative[left])/width
        q[(timegrid-width/2<0)|(timegrid+width/2>num(r,'primary_stop_s')+1e-8)]=np.nan
        results.append(q)
    return np.array(results)
def flow_lines(ax,ref,groups,spec,width,tmax):
    timegrid=np.arange(width/2,tmax+.0001,.01)
    for cond,col,lab in spec:
        q=flow_traces(ref,groups[cond],cond,width,timegrid)
        n=np.sum(np.isfinite(q),axis=0)
        keep=n==len(q) # all preparations have an observed window
        if not np.any(keep):continue
        lo,md,hi=np.quantile(q[:,keep],[.25,.5,.75],axis=0)
        ax.plot(timegrid[keep],md,lw=2,color=col,label=lab)
        ax.fill_between(timegrid[keep],lo,hi,color=col,alpha=.07)
    ax.set(xlabel='Tiempo desde apertura (s)',ylabel='Caudal neto (granos/s)',ylim=(0,2400));ax.legend(fontsize=8)
spec=[('C0',DARK,'C0'),('H20',BLUE,'H20'),('H30',H,'H30'),('V30',V,'V30')]
flow_lines(ax[0],u,UC,spec,.1,1.8);ax[0].set_title('Campo uniforme · ventana 100 ms')
flow_lines(ax[1],u,UC,spec,.2,1.8);ax[1].set_title('Campo uniforme · ventana 200 ms')
flow_lines(ax[2],g,GC,[('H20',DARK,'H20'),('S_m30',BLUE,'Espacial −0,30'),('S_p30',H,'Espacial +0,30')],.1,1.8);ax[2].set_title('Gradiente · ventana 100 ms')
flow_lines(ax[3],p,PC,[('H15',DARK,'H15'),('P30_f5',BLUE,'P30 · 5 Hz'),('P30_f25',V,'P30 · 25 Hz')],.1,1.8);ax[3].set_title('Campo periódico · ventana 100 ms')
save(fig,'Cada curva se limita a ventanas completas observadas en todas las preparaciones de su condición. Se conservan caudales nulos durante las pausas.\nLas bandas muestran el IQR entre corridas. Las ventanas largas suavizan las fluctuaciones rápidas; la respuesta de fase se estudia aparte.')

# 3. Interval distributions uniform
fig,ax=page('03  |  Distribución temporal del flujo','Campo constante · curvas de Kaplan–Meier por intervalo, con finales censurados (+)')
for i,ori in enumerate(['H','V']):
    items=[('Sin campo',UG['C0'],DARK)]+[(f'{ori}{b}',UG[f'{ori}{b}'],col) for b,col in zip([10,20,30],[BLUE,'#e1a032',H if ori=='H' else V])]
    for j,normal in enumerate([False,True]):
        plot_intervals(ax[2*i+j],items,normal)
        ax[2*i+j].set_title(('Horizontal' if ori=='H' else 'Vertical')+' · '+('normalizados' if normal else 'duración original'))
save(fig,'Las curvas ponderan por evento. La normalización usa la media de los intervalos resueltos de cada corrida y conserva los finales censurados.\nLa dispersión de miles de intervalos de una misma corrida no equivale a miles de preparaciones. El cambio de forma en las colas es descriptivo.')

# 4. Blockage and avalanche/pause statistics
fig,ax=page('04  |  Probabilidad de interrupción','Campo constante · formación, tamaño de avalancha y duración de las pausas')
for ori,col in [('H',H),('V',V)]:
    for b in [10,20,30]:
        a=UC[f'{ori}{b}'];k=sum(yes(r['blocked_at_cut']) for r in a)
        pointprob(ax[0],b+(-.5 if ori=='H' else .5),k,len(a),col,label=('Horizontal' if ori=='H' else 'Vertical') if b==10 else None)
        ax[0].annotate(f'{k}/{len(a)}',(b+(-.5 if ori=='H' else .5),k/len(a)),xytext=(-8 if ori=='H' else 8,9 if ori=='H' else 15),textcoords='offset points',fontsize=8,color=col,ha='center')
ax[0].set(title='Bloqueo terminal al corte de 2 s',xlabel='Bond',ylabel='Probabilidad empírica',xticks=[10,20,30],ylim=(-.05,1.10));ax[0].legend(fontsize=8)
for cond,col in [('H30',H),('V30',V),('V20',BLUE),('C0',DARK)]:
    rr=UC[cond];d=group(UG[cond],lambda a:a[2])
    sizes=[]
    for r in rr:
        a=[v[4] for v in d.get(r['run_id'],[]) if v[0]>=50*TG]
        sizes.append(min(a) if a else 1200)
    # For uniform completed campaign, all J1200 are classified and no open short gaps at the cutoff.
    assert all(r['J1200'] in ['0','1'] for r in rr)
    n=np.arange(0,1201)
    surv=1-np.array([np.mean(np.array(sizes)<x) for x in n])
    ax[1].step(n,surv,where='post',label=cond,color=col,lw=1.8)
ax[1].set(xlabel='Granos que se desea descargar (N)',ylabel=r'$1-J_N$',title=r'Supervivencia del flujo sin pausa de $50t_g$',ylim=(-.03,1.05));ax[1].legend(fontsize=8)
for cond,col in [('C0',DARK),('H20',BLUE),('H30',H),('V30',V)]:
    counts=vals(UC[cond],'pauses_1tg');ks=np.arange(0,int(max(counts))+2)
    ax[2].step(ks,[np.mean(counts>=k) for k in ks],where='post',color=col,label=cond,lw=1.8)
ax[2].set(xlabel='Número de pausas K (≥ 1 t_g)',ylabel=r'$P(K\geq k)$',title='Supervivencia del número de pausas',ylim=(-.04,1.05));ax[2].legend(fontsize=8)
plot_intervals(ax[3],[(s,UG[s],cl) for s,cl in [('H20',BLUE),('V20',GRAY),('H30',H),('V30',V)]],conditional=True)
ax[3].set_title(r'Duración condicionada a pausa $\geq t_g$')
save(fig,'Las pausas de ≥50 t_g constituyen eventos operativos; todas las 24 observadas sobrevivieron al menos 1 s en la campaña uniforme.\nIC exactos por preparación en el primer panel. En la última gráfica se incorpora la censura al corte primario. No se estima permanencia infinita.')

# 5. Gradient
fig,ax=page('05  |  Gradiente magnético','Bo = 20 en el origen para H20 + fuerza y campo espacial · 20 pares por condición')
types=[('A','F',BLUE,'Fuerza sola / C0'),('B','HF',H,'H20 + fuerza / H20'),('C','S',V,'Espacial / H20')]
grads=[-.3,-.1,.1,.3]
for ctr,kind,col,lab in types:
    ys=[]
    for idx,Gval in enumerate(grads):
        a=[r for r in gp if r['contrast']==ctr and abs(num(r,'G_T_m')-Gval)<1e-9]
        y=paired(ax[0],Gval,a,'active_ratio',col,label=lab if idx==0 else None,scale=100,offset=-100,jitter=.006)
        ys.append(y)
        cond=f"{kind}_{'m' if Gval<0 else 'p'}{int(round(abs(Gval)*100)):02d}"
        z=GC[cond];pointprob(ax[1],Gval+({'F':-.009,'HF':0,'S':.009}[kind]),sum(yes(r['blocked_at_cut']) for r in z),len(z),col,label=lab.split(' / ')[0] if idx==0 else None)
    ax[0].plot(grads,ys,color=col,lw=1.2)
ax[0].axhline(0,ls='--',color=GRAY);ax[0].set(xlabel='G real o equivalente (T/m)',ylabel='Variación respecto al control (%)',title='Cambio del caudal activo');ax[0].legend(fontsize=8)
ax[1].set(xlabel='G real o equivalente (T/m)',ylabel='Fracción bloqueada',title='Bloqueo al corte de 2 s',ylim=(-.03,.67));ax[1].legend(fontsize=8,loc='upper left')
ge=read(g/'contrastes_especies.csv')
for species,col,lab,marker in [('1',H,'Ferromagnéticos','o'),('2',V,'No magnéticos','s')]:
    # type 1 is magnetic per campaign map; contrast C = spatial/H20
    y=[]
    for idx,Gval in enumerate(grads):
        a=[r for r in ge if r['contrast']=='C' and r['species']==species and abs(num(r,'G_T_m')-Gval)<1e-9]
        y.append(paired(ax[2],Gval+(-.005 if species=='1' else .005),a,'mean_85_30_ratio',col,marker=marker,label=lab if idx==0 else None,scale=100,offset=-100,jitter=.003))
    ax[2].plot(grads,y,color=col,lw=1.2)
ax[2].axhline(0,ls='--',color=GRAY);ax[2].set(xlabel='G espacial (T/m)',ylabel='Variación respecto a H20 (%)',title='Caudal por especie · población 85–30 %');ax[2].legend(fontsize=8)
ys=[]
for i,Gval in enumerate(grads):
    a=[r for r in gp if r['contrast']=='D' and abs(num(r,'G_T_m')-Gval)<1e-9]
    ys.append(paired(ax[3],Gval,a,'active_ratio',PURP,label='Espacial / (H20 + fuerza)' if i==0 else None,scale=100,offset=-100,jitter=.006))
ax[3].plot(grads,ys,color=PURP,lw=1.3);ax[3].axhline(0,ls='--',color=GRAY);ax[3].set(xlabel='G (T/m)',ylabel='Variación (%)',title='Residuo espacial a igual fuerza en el origen');ax[3].legend(fontsize=8)
save(fig,'G negativo añade fuerza descendente; G positivo ejerce fuerza ascendente (solo sobre granos magnetizables). Los otros granos responden por contactos.\nEl campo espacial también modifica la orientación y magnitud de los dipolos fuera del origen. Puntos por preparación; IQR e IC binomiales del 95 %.')

# Cross-campaign comparison of similar active flow but different first-pause probabilities.
fig,ax=page('Un mismo caudal, distinta probabilidad de bloqueo','Contrastes emparejados respecto a C0 · D/d = 6 · 20 preparaciones por condición',(1,2))
reference={int(r['block']):r for r in UC['C0']}
comp=[('C0',UC,UG,DARK,'C0'),('H20',UC,UG,BLUE,'H20'),('H30',UC,UG,H,'H30'),('V30',UC,UG,V,'V30'),('HF_p30',GC,GG,PURP,'H20 + fuerza ↑'),('S_p30',GC,GG,GREEN,'Espacial +0,30')]
summary=[]
for cond,groups,ig,col,lab in comp:
    rr=groups[cond]
    rates=[num(r,'active')/num(reference[int(r['block'])],'active') for r in rr]
    q1,q,q3=iqr(rates);n=len(rr);k=sum(yes(r['blocked_at_cut']) for r in rr)
    lo,hi=interval_ci(k,n);pobs=k/n
    ax[0].errorbar(q,pobs,xerr=[[q-q1],[q3-q]],yerr=[[pobs-lo],[hi-pobs]],fmt='o',color=col,capsize=3,ms=6,lw=1.3)
    offset=(8,7) if cond!='HF_p30' else (8,-16)
    ax[0].annotate(f'{lab} ({k}/{n})',(q,pobs),xytext=offset,textcoords='offset points',color=col,fontsize=9)
    byrun=group(ig[cond],lambda a:a[2]);sizes=[]
    for r in rr:
        a=[v[4] for v in byrun.get(r['run_id'],[]) if v[0]>=50*TG]
        sizes.append(min(a) if a else 1200)
    assert all(r['J1200'] in ['0','1'] for r in rr)
    n_arr=np.arange(0,1201)
    ax[1].step(n_arr,[np.mean(np.array(sizes)<x) for x in n_arr],where='post',label=lab,color=col,lw=1.9)
    summary.append(dict(condition=cond,n=n,active_ratio_median=q,active_ratio_q25=q1,active_ratio_q75=q3,blocked_at_cut=k,J200=sum(x<200 for x in sizes),J600=sum(x<600 for x in sizes),J1200=sum(x<1200 for x in sizes)))
ax[0].set(xlabel='Caudal activo / C0',ylabel='Fracción bloqueada a 2 s',title='Respuesta macroscópica y bloqueos',xlim=(.53,1.15),ylim=(-.05,1.02))
ax[1].set(xlabel='Granos que se desea descargar (N)',ylabel=r'$J_N$',title=r'Primera pausa de al menos $50t_g$',ylim=(-.03,.83));ax[1].legend(fontsize=9,loc='upper left')
write('comparacion_campos.csv',summary)
save(fig,'H30 y el gradiente espacial +0,30 T/m tienen medianas relativas 0,610 y 0,614, pero 14/20 y 7/20 bloqueos al corte, respectivamente.\nEn nueve pares se bloqueó solo H30 y en dos solo el caso espacial. Barras horizontales = IQR; verticales = IC binomial exacto del 95 %.\nJ_N incluye la primera interrupción larga aun si después se recupera; el bloqueo terminal exige que permanezca abierta al corte.')

# 6. Periodic from opening
fig,ax=page('06  |  Campo oscilatorio desde la apertura','M.III · 20 preparaciones por condición · referencia de igual media e igual pico')
for peak,col in [(20,BLUE),(30,H)]:
    for i,f in enumerate([1,5,10,25]):
        cond=f'P{peak}_f{f}'
        for a,ref in [(ax[0],'media'),(ax[1],'pico')]:
            rows=[r for r in pp if r['condition']==cond and (r['basis']==ref or ref in r['basis'])]
            paired(a,f*(.96 if peak==20 else 1.04),rows,'active_ratio',col,label=f'Pico {peak}' if i==0 else None,jitter=.018*f)
        a=PC[cond]; k=sum(yes(r['blocked_at_cut']) for r in a)
        pointprob(ax[2],f*(.96 if peak==20 else 1.04),k,len(a),col)
        ax[2].annotate(f'{k}/{len(a)}',(f*(.96 if peak==20 else 1.04),k/len(a)),xytext=(0,10 if peak==20 else 22),textcoords='offset points',ha='center',fontsize=8,color=col)
        paired(ax[3],f*(.96 if peak==20 else 1.04),a,'effective_Bo',col,jitter=.012*f)
for a,title in [(ax[0],'Caudal activo / control de igual media'),(ax[1],'Caudal activo / control de igual pico'),(ax[2],'Bloqueo al corte de 2 s'),(ax[3],'Bond medio efectivo durante la descarga')]:
    a.set(xscale='log',xticks=[1,5,10,25],xlabel='Frecuencia del campo (Hz)',title=title);a.set_xticklabels(['1','5','10','25'])
for a in ax[:2]:a.axhline(1,ls='--',color=GRAY);a.set_ylabel('Razón emparejada');a.legend(fontsize=8)
ax[2].set(ylabel='Fracción bloqueada',ylim=(-.04,1.05));ax[2].axhline(.7,color=H,ls='--',lw=1,label='H30 (14/20)');ax[2].legend(fontsize=8)
ax[3].axhline(10,color=BLUE,ls='--',lw=1);ax[3].axhline(15,color=H,ls='--',lw=1);ax[3].set_ylabel('Bond')
nperiod=sum(len(PC[f'P{peak}_f{f}']) for peak in [20,30] for f in [1,5,10,25])
save(fig,f'{nperiod} realizaciones periódicas válidas. El promedio por ciclo es Bo_max/2; descargas con pocos ciclos tienen un promedio efectivo distinto.\nLas comparaciones con igual pico y media son emparejadas; el denominador de bloqueo es el número disponible por condición. IC exactos del 95 %.')

# 7. Comparative intervals
fig,ax=page('07  |  Firmas temporales bajo otros campos','Comparación con las referencias estáticas · misma abertura y composición')
sels=[('S −0,30',GG['S_m30'],BLUE),('H20',GG['H20'],DARK),('S +0,30',GG['S_p30'],H)]
per=[('H15',PG['H15'],DARK),('H30',PG['H30'],H),('P30 · 5 Hz',PG['P30_f5'],BLUE),('P30 · 25 Hz',PG['P30_f25'],V)]
for a,items,normal,title in [(ax[0],sels,False,'Gradiente espacial · original'),(ax[1],sels,True,'Gradiente espacial · normalizado'),(ax[2],per,False,'Campo oscilatorio · original'),(ax[3],per,True,'Campo oscilatorio · normalizado')]:
    plot_intervals(a,items,normal);a.set_title(title)
save(fig,'Se muestran contrastes representativos para facilitar la lectura. P30 designa un campo con Bond máximo 30 y medio 15. H15 y H30 son referencias estáticas.\nLas pausas terminales censuradas se incluyen en la supervivencia. Los cambios visuales de las colas pueden depender de pocas preparaciones.')

# 8. Recovery
fig,ax=page('08  |  Recuperación de bloqueos establecidos','Intervención a los 2 s · estados emparejados mediante hash previo al cambio')
order=['keep','half','off','P01','P1','P10'];labels=['H30','H15','Apagar','0,1 Hz','1 Hz','10 Hz'];cols=[DARK,GRAY,GREEN,PURP,BLUE,V]
RC=group(R,lambda r:r['condition'])
for i,(k,label,col) in enumerate(zip(order,labels,cols)):
    rr=RC[k];n=len(rr); rec=sum(r['first_recovery_s']!='' for r in rr)
    if n==0:continue
    pointprob(ax[0],i,rec,n,col)
    ax[0].annotate(f'{rec}/{n}',(i,rec/n),xytext=(0,-16 if rec/n>.8 else 9),textcoords='offset points',ha='center',fontsize=9,color=col)
    actual=[num(r,'first_recovery_s') if r['first_recovery_s'] else num(r,'followup_s') for r in rr]
    cens=[yes(r['first_censored']) for r in rr]
    x,y=km_compact(actual,cens)
    ax[1].step(np.r_[.001,x],np.r_[1,y],where='post',label=label,color=col,lw=1.6)
    for r in rr:
        if r['first_recovery_s']:
            delay=num(r,'first_recovery_s')
            ax[2].scatter(i,delay,color=col,s=19,alpha=.62)
            if num(r,'frequency_Hz')>0:
                ax[3].scatter(num(r,'frequency_Hz'),num(r,'first_field_Bo'),color=col,s=20,alpha=.66)
        else:ax[2].scatter(i,num(r,'followup_s'),marker='^',facecolors='none',edgecolors=col)
ax[0].set(xticks=range(6),xticklabels=labels,ylabel='Probabilidad observada',title='Al menos un nuevo descenso',ylim=(-.06,1.08))
ax[1].set(xscale='log',xlim=(.001,5.6),ylim=(-.02,1.03),xlabel='Tiempo desde la intervención (s)',ylabel='Probabilidad de seguir sin descensos',title='Supervivencia del estado detenido');ax[1].legend(fontsize=8,ncol=2)
ax[2].set(yscale='log',xticks=range(6),xticklabels=labels,ylabel='Tiempo hasta primer descenso (s)',title='Latencia por preparación');ax[2].axhline(5,ls=':',color=GRAY)
ax[3].set(xscale='log',xticks=[.1,1,10],xlabel='Frecuencia del campo (Hz)',ylabel='Bond al primer descenso',title='Interacción en el instante de recuperación',ylim=(-1,31));ax[3].set_xticklabels(['0,1','1','10']);ax[3].axhline(15,ls='--',color=GRAY)
save(fig,f'{len(R)} ramas válidas y emparejables; denominadores por intervención indicados. Triángulos: censura al terminar seguimiento.\nEl primer descenso y la recuperación sostenida son desenlaces distintos. Un descenso puede ocurrir antes del mínimo del campo; se registra el Bond real.')

# 9. Temporal signature
fig,ax=page('09  |  Respuesta en fase y frecuencia','La interacción dipolar oscila a 2f · los controles estáticos también tienen fluctuaciones')
phase=read(p/'fase_resumen.csv');est=read(p/'estimador_frecuencia.csv')
spectra=group(read(p/'espectros_representativos.csv'),lambda r:r['condition'])
for cond,col,lab in [('C0',GRAY,'C0'),('H15',DARK,'H15'),('P20_f5',BLUE,'P20 · 5 Hz'),('P30_f25',H,'P30 · 25 Hz')]:
    rr=[r for r in spectra[cond] if 1.5<=num(r,'frequency_Hz')<=125]
    x=vals(rr,'frequency_Hz');y=vals(rr,'power_density')
    ax[0].plot(x,y/np.median(y),color=col,lw=1.25,alpha=.8,label=lab)
ax[0].set(xlabel='Frecuencia espectral (Hz)',ylabel='Potencia / fondo mediano',title='Espectros de corridas individuales',yscale='log',xlim=(0,125))
for f,col in [(10,BLUE),(50,H)]:ax[0].axvline(f,color=col,ls=':',lw=1.3)
ax[0].legend(fontsize=8,ncol=2)
for f,ls in [(5,'-'),(10,'--'),(25,':')]:
    rr=sorted([r for r in phase if r['experiment']=='A' and r['condition']==f'P30_f{f}'],key=lambda r:num(r,'phase_rad'))
    x=vals(rr,'phase_rad')/np.pi;y=vals(rr,'flux')
    ax[1].plot(x,y/np.average(y,weights=vals(rr,'exposure_s')),color=H,ls=ls,lw=1.9,label=f'{f} Hz')
ax[1].axvline(1,color=GRAY,ls=':');ax[1].axhline(1,color=GRAY,ls='--',lw=.8)
ax[1].set(xlabel=r'Fase de la interacción / $\pi$',ylabel='Caudal / media de ciclo',title='Pico 30 · caudal condicionado a fase',xticks=[0,.5,1,1.5,2]);ax[1].legend(fontsize=8)
pred_summary=[]
for i,f in enumerate([1,5,10,25]):
    rr=[r for r in est if num(r,'actual_f')==f and yes(r['eligible']) and num(r,'cycles')>=3]
    k=sum(yes(r['hit']) for r in rr)
    if rr:
        pointprob(ax[2],i,k,len(rr),BLUE)
        ax[2].annotate(f'{k}/{len(rr)}',(i,k/len(rr)),xytext=(0,-17 if k/len(rr)>.8 else 8),textcoords='offset points',ha='center',color=BLUE,fontsize=9)
    else:ax[2].annotate('Sin ≥3 ciclos',(i,.08),ha='center',fontsize=8,color=GRAY)
    pred_summary.append(dict(frequency_Hz=f,eligible=len(rr),hits=k))
static=[r for r in est if num(r,'actual_f')==0 and yes(r['eligible'])]
fp=sum(r['estimated_f']!='' for r in static)
ax[2].axhline(fp/len(static),ls='--',color=H,label=f'Falsos positivos estáticos {fp}/{len(static)}')
ax[2].set(xticks=range(4),xticklabels=['1','5','10','25'],ylim=(-.04,1.06),xlabel='Frecuencia verdadera (Hz)',ylabel='Fracción de identificaciones correctas',title='Estimador ciego existente');ax[2].legend(fontsize=8,loc='lower right')
# First renewed descent only. The prior blockage is already at risk at t=0.
phase_risk=[]
for f,col in [(.1,PURP),(1,BLUE),(10,V)]:
    cond={.1:'P01',1:'P1',10:'P10'}[f]
    rr=RC[cond]; period=1/(2*f); ticks=np.linspace(0,period,5)
    exposure=np.zeros(4); events=np.zeros(4,int)
    for r in rr:
        t=num(r,'first_recovery_s') if r['first_recovery_s'] else num(r,'followup_s')
        cycles=math.floor(t/period)
        exposure+=cycles*np.diff(ticks)+np.clip(t-cycles*period-ticks[:-1],0,np.diff(ticks))
        if r['first_recovery_s']:events[min(3,int((t%period)/period*4))]+=1
    for j,(n,t) in enumerate(zip(events,exposure)):
        phase_risk.append(dict(frequency_Hz=f,phase_quarter=j,first_recoveries=n,exposure_s=t,rate=n/t if t>0 else ''))
    ax[3].plot(np.arange(.25,2,.5),np.divide(events,exposure,out=np.full(4,np.nan),where=exposure>0),marker='o',ms=4,color=col,label=f'{f:g} Hz')
ax[3].set(xlabel=r'Fase de la interacción / $\pi$',ylabel='Primeras recuperaciones / tiempo en riesgo (1/s)',title='Tasa de primera recuperación por fase',xticks=[0,.5,1,1.5,2]);ax[3].axvline(1,color=GRAY,ls=':');ax[3].legend(fontsize=8)
ax[3].set_yscale('symlog',linthresh=1);ax[3].set_ylim(bottom=0)
write('recuperacion_fase.csv',phase_risk)
save(fig,'Espectros de la preparación 1; líneas verticales en 2f. El mínimo de interacción corresponde a fase π. La tasa de recuperación usa tiempo en riesgo hasta el primer descenso.\nLa estimación usa el algoritmo archivado; falsos positivos estáticos y pocos ciclos limitan la inferencia. Las tasas por fase pueden estar dominadas por pocos eventos.')

# 10. Energy diagnostics, based on exact source files and a common region.
fig,ax=page('10  |  Energía y tamaño de avalancha','Contraste descriptivo con el modelo de trampas · energía cinética regional / mgd')
# Control data: use previously published compatible restricted means/energy, matching region and metric.
eout=[]
for d in dvals:
    for r in SC[d]:
        if num(r,'first')<30:continue
        # All 18 incomplete controls reached ≥50 tg and no interior pause reached it.
        s=num(r,'first')
        folder=Path(__file__).resolve().parents[1]/r['source'].replace('lammps/reloj/2d/resultados/campana_estadistica_01','campanas')
        file=folder/'datos/descarga.dat'
        if not file.exists():continue
        arr=np.loadtxt(file,ndmin=2)
        first_delay=min((x[3] for x in CG[d] if x[2]==r['run_id']),default=0)
        stop=min([x[3] for x in CG[d] if x[2]==r['run_id'] and x[0]>=50*TG] or [num(r,'flow_exposure_s')])
        keep=(arr[:,0]>=first_delay)&(arr[:,0]<=stop)&(arr[:,8]>0)
        for age,cens,ident,start,_ in CG[d]:
            if ident==r['run_id'] and age>=10*TG:keep&=~((arr[:,0]>start)&(arr[:,0]<start+age))
        if keep.sum()<10:continue
        eout.append(dict(family='geometría',condition=f'{d:g}',run_id=r['run_id'],size=s,energy=float(arr[keep,9].mean()),blocked=r['outcome']!='EXHAUSTED',n_samples=int(keep.sum())))
source=read(base/'uniform_constant_overnight/manifest.csv')
smap={r['planned_run_id']:Path(r['result_path']) for r in source}
for cond in ['C0','H10','V10','H20','V20','H30','V30']:
    z=group(UG[cond],lambda v:v[2])
    for r in UC[cond]:
        events=z[r['run_id']]
        first_block=[v for v in events if v[0]>=50*TG]
        found=min(first_block,key=lambda v:v[3]) if first_block else None
        s=found[4] if found else num(r,'first_descents')
        if s<30 or (not found and not yes(r['complete'])):continue
        arr=np.loadtxt(smap[r['run_id']]/'datos/descarga.dat',ndmin=2)
        stop=found[3] if found else num(r,'primary_stop_s')
        keep=(arr[:,0]>=num(r,'first_delay_s'))&(arr[:,0]<=stop)&(arr[:,8]>0)
        for age,cens,ident,start,_ in events:
            if age>=10*TG:keep&=~((arr[:,0]>start)&(arr[:,0]<start+age))
        if keep.sum()<10:continue
        eout.append(dict(family='magnético',condition=cond,run_id=r['run_id'],size=s,energy=float(arr[keep,9].mean()),blocked=found is not None,n_samples=int(keep.sum())))
eg=group(eout,lambda r:(r['family'],r['condition']))
summary_energy=[]
for (fam,cond),rows in eg.items():
    x=np.mean([r['energy'] for r in rows]);y=np.mean([r['size'] for r in rows]);n=len(rows);k=sum(r['blocked'] for r in rows)
    summary_energy.append(dict(family=fam,condition=cond,n=n,mean_energy_mgd=x,mean_size_restricted1200=y,ln_restricted=math.log(y),observed_blocks=k,exposed_grains=sum(r['size'] for r in rows)))
    a=ax[0 if fam=='geometría' else 1];col=BLUE if fam=='geometría' else (H if cond.startswith('H') else V if cond.startswith('V') else DARK)
    a.scatter(math.sqrt(x),math.log(y),color=col,s=45,marker='o' if k else '^')
    offsets={'4':(-25,-14),'4.125':(-4,-17),'4.25':(-15,14),'4.375':(-24,19),'4.75':(5,13),'4.5':(8,-12),'5':(5,5),'V20':(-14,-14),'H10':(-11,9),'V10':(-9,-14),'C0':(5,8)}
    a.annotate(f'{cond} ({n})',(math.sqrt(x),math.log(y)),xytext=offsets.get(cond,(5,4)),textcoords='offset points',fontsize=8,color=col)
    a=ax[2 if fam=='geometría' else 3]
    if k:
        phat=k/sum(r['size'] for r in rows)
        a.scatter(math.sqrt(x),-math.log(phat),color=col,s=45)
        a.annotate(f'{cond} ({k})',(math.sqrt(x),-math.log(phat)),xytext=(-7,12) if cond=='4.125' else (-24,-11) if cond=='4' else (-18,12) if cond=='4.25' else (5,4),textcoords='offset points',fontsize=8,color=col)
    else:
        # Binomial bound under independent per-grain model only.
        upper=1-.05**(1/sum(r['size'] for r in rows))
        a.scatter(math.sqrt(x),-math.log(upper),marker='^',facecolors='none',edgecolors=col,s=50)
        a.annotate(cond,(math.sqrt(x),-math.log(upper)),xytext=(-8,-14) if cond=='4.375' else (5,4),textcoords='offset points',fontsize=8,color=col)
for i,a in enumerate(ax):
    a.set_xlabel(r'$\sqrt{\langle E_{K,\mathrm{cuello}}\rangle/(mgd)}$')
    a.set_ylabel(r'$\ln\langle s\rangle_{1200}$' if i<2 else r'$-\ln\widehat p_c$')
    a.set_title(('Sin campo · variación de D/d' if i%2==0 else 'Campo uniforme · D/d = 6')+('' if i<2 else ' · riesgo por grano'))
    a.margins(x=.20,y=.15)
    if i<2:a.axhline(math.log(1200),color=GRAY,ls=':',lw=1)
    if i==0:a.set_ylim(top=7.75)
save(fig,'Energía cinética traslacional + rotacional por grano en −d ≤ y ≤ 5d, promediada sobre muestras activas antes de la primera pausa de 50 t_g.\nSe exigen ≥30 primeros descensos y ≥10 muestras (n entre paréntesis arriba; bloqueos abajo). Media restringida a 1200 en el mismo subconjunto energético; triángulos arriba: sin bloqueos.\nAbajo, triángulo hueco: cota inferior de −ln p bajo ensayos independientes por grano (95 % unilateral). mgd es referencia, no energía de barrera.')
write('energia_avalancha_por_corrida.csv',eout);write('energia_avalancha_resumen.csv',summary_energy)

# Small tables for reproduction and numerical record.
write('temporal_fase_resumen.csv',phase);write('temporal_espectros.csv',read(p/'espectros_representativos.csv'));write('temporal_muestra.csv',read(p/'condiciones.csv'));write('temporal_intervenciones.csv',R);write('frecuencia_resumen.csv',pred_summary)
write('uniforme_condiciones.csv',read(u/'condition_summary.csv'));write('gradiente_condiciones.csv',read(g/'condiciones.csv'))
pdf.close()
print('PAGES',page_no,'periodic',nperiod,'branches',len(R),'false positives',fp,len(static),'fits',param,'energy groups',summary_energy,flush=True)
