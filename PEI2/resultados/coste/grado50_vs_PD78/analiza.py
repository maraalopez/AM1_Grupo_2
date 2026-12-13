import json, numpy as np, csv
from datetime import datetime
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

ORBS=['i40','i27','i76']
gbs=[json.loads(l) for l in open('/tmp/v50/data.jsonl')]
ref={d['orb']:d for d in gbs if d['var']=='ref_bulirsch'}
rows=[]
def err(orb,r): return float(np.linalg.norm(np.array(r)-np.array(ref[orb]['r']))*1000)
for d in gbs:
    if d['var'] in ('armonica','bulirsch'):
        rows.append(dict(orb=d['orb'],integ='GBS '+('armónica' if d['var']=='armonica' else 'Bulirsch'),
            tol=d['tol'],nfev=d['nfev'],pasos=d['acc'],t=d['t'],tin=d['tin'],err=err(d['orb'],d['r'])))
def ts(s):
    s=s if ':' in s else '14:47:'+s   # primeros registros: solo segundos (mismo minuto)
    return datetime.strptime(s,'%H:%M:%S.%f')
for l in open('/tmp/pdv/pd.jsonl'):
    d=json.loads(l); assert d['size']%25==0
    p=d['size']//25-1
    rows.append(dict(orb=d['orb'],integ='PD78',tol=d['tol'],nfev=13*p,pasos=p,
        t=(ts(d['t1'])-ts(d['t0'])).total_seconds(),tin=None,err=err(d['orb'],d['r'])))
order={'GBS armónica':0,'GBS Bulirsch':1,'PD78':2}
rows.sort(key=lambda r:(ORBS.index(r['orb']),order[r['integ']],-r['tol']))

# ajuste lineal t = a + b*nfev para PD78 (arranque de GMAT)
fit={}
for o in ORBS+['todas']:
    R=[r for r in rows if r['integ']=='PD78' and (o=='todas' or r['orb']==o)]
    b,a=np.polyfit([r['nfev'] for r in R],[r['t'] for r in R],1); fit[o]=(a,b)
print('ajuste PD78 t=a+b*nfev:',{k:(round(v[0],3),round(v[1]*1e6,2)) for k,v in fit.items()})

with open('/tmp/g50pd/tabla_GBS_vs_PD78_grado50.csv','w',newline='',encoding='utf-8') as f:
    w=csv.writer(f)
    w.writerow(['orbita','integrador','tolerancia','pasos_aceptados','n_fev','tiempo_total_s','tiempo_dentro_gmat_s','us_por_evaluacion_total','us_por_evaluacion_dentro_gmat','error_10dias_m','notas'])
    for r in rows:
        note='n_fev = pasos aceptados x 13 (cota inferior: no cuenta rechazos); tiempo = run completo de GMAT (incluye arranque)' if r['integ']=='PD78' else 'propagate_custom; referencia = GBS Bulirsch 1e-13'
        w.writerow([r['orb'],r['integ'],f"{r['tol']:.0e}",r['pasos'],r['nfev'],f"{r['t']:.3f}",
            '' if r['tin'] is None else f"{r['tin']:.3f}",f"{r['t']/r['nfev']*1e6:.2f}",
            '' if r['tin'] is None else f"{r['tin']/r['nfev']*1e6:.2f}",f"{r['err']:.4g}",note])
for r in rows:
    print(f"{r['orb']} {r['integ']:13s} {r['tol']:.0e} pasos={r['pasos']:6d} nfev={r['nfev']:7d} t={r['t']:7.3f} us/ev={r['t']/r['nfev']*1e6:6.2f} "
          +('' if r['tin'] is None else f"usin={r['tin']/r['nfev']*1e6:6.2f} ")+f"err={r['err']:.4g}")

# cruces 1 cm / 1 mm (interpolacion log-log; extrapolacion marcada)
def cruce(R,key,target):
    R=sorted(R,key=lambda r:r[key]); x=np.log10([r[key] for r in R]); y=np.log10([r['err'] for r in R])
    for i in range(len(R)-1):
        if (y[i]-np.log10(target))*(y[i+1]-np.log10(target))<=0:
            return 10**(x[i]+(np.log10(target)-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i])),''
    # extrapolar con los dos ultimos puntos
    i=len(R)-2
    return 10**(x[i]+(np.log10(target)-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i])),'*'
cr=[]
for o in ORBS:
    for target,lab in ((1e-2,'1 cm'),(1e-3,'1 mm')):
        res={}
        for I in order:
            R=[r for r in rows if r['orb']==o and r['integ']==I]
            n,fn=cruce(R,'nfev',target); t,ft=cruce(R,'t',target)
            res[I]=(n,fn,t,ft)
        for I in ('GBS armónica','GBS Bulirsch'):
            n,fn,t,ft=res[I]; pn,_,pt,_=res['PD78']
            cr.append([o,lab,I,round(n),fn,round(t,2),ft,round(pn),round(pt,2),round(n/pn,2),round(t/pt,2)])
with open('/tmp/g50pd/cruces_1cm_1mm.csv','w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['orbita','objetivo','GBS','n_fev_GBS','extrapolado_nfev','tiempo_GBS_s','extrapolado_t','n_fev_PD78','tiempo_PD78_s','cociente_nfev_GBS/PD78','cociente_tiempo_GBS/PD78'])
    w.writerows(cr)
for c in cr: print(c)

# PD78 1e-13 vs referencia
print('PD78 1e-13 vs ref (mm):',{r['orb']:round(r['err']*1000,3) for r in rows if r['integ']=='PD78' and r['tol']==1e-13})

sty={'GBS armónica':dict(color='#2a6fdb',marker='o'),'GBS Bulirsch':dict(color='#e07b00',marker='s'),'PD78':dict(color='#3a3a3a',marker='^')}
for key,xl,fn in (('nfev','Evaluaciones de fuerza (n_fev)','trabajo_precision_nfev.png'),('t','Tiempo de cálculo total (s)','error_vs_tiempo.png')):
    fig,ax=plt.subplots(1,3,figsize=(15,4.8),sharey=True)
    for k,o in enumerate(ORBS):
        a=ax[k]
        for I in order:
            R=sorted([r for r in rows if r['orb']==o and r['integ']==I],key=lambda r:r[key])
            a.loglog([r[key] for r in R],[r['err'] for r in R],label=I,lw=1.6,ms=6,**sty[I])
            for r in R: a.annotate(f"{r['tol']:.0e}",(r[key],r['err']),textcoords='offset points',xytext=(4,4),fontsize=7,color=sty[I]['color'])
        for yv,l in ((1e-2,'1 cm'),(1e-3,'1 mm')):
            a.axhline(yv,color='grey',ls=':',lw=0.8); a.text(a.get_xlim()[0] if False else 0.01,yv,' '+l,transform=a.get_yaxis_transform(),fontsize=8,color='grey',va='bottom')
        a.set_title(f'Luna {o} — grado 50 + Tierra + Sol, 10 días'); a.set_xlabel(xl); a.grid(True,which='both',alpha=0.25)
    ax[0].set_ylabel('Error de posición a 10 días (m)\nref.: GBS Bulirsch 1e-13'); ax[0].legend()
    if key=='t': fig.text(0.5,-0.02,'PD78: tiempo del run completo de GMAT (incluye arranque; ajuste lineal t = 0.60 s + 26 µs·n_fev). GBS: tiempo total de propagate_custom.',ha='center',fontsize=8)
    fig.tight_layout(); fig.savefig('/tmp/g50pd/'+fn,dpi=150,bbox_inches='tight')
