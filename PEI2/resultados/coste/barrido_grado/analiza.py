import json, csv, numpy as np
from datetime import datetime
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT='/tmp/bg/out/'; import os; os.makedirs(OUT,exist_ok=True)
ORBS=['i40','i27']; GR=[10,20,30,50]
G=[json.loads(l) for l in open('/tmp/bg/gbs.jsonl')]
for l in open('/tmp/v50/data.jsonl'):          # grado 50 (grado50_variantes)
    d=json.loads(l)
    if d['orb'] in ORBS and d['var'] in ('armonica','bulirsch','ref_bulirsch'): d['g']=50; G.append(d)
P=[json.loads(l) for l in open('/tmp/bg/pd.jsonl')]
for l in open('/tmp/pdv/pd.jsonl'):            # grado 50 (grado50_vs_PD78)
    d=json.loads(l)
    if d['orb'] in ORBS: d['g']=50; P.append(d)
def dt(a,b):
    if ':' not in a: return float(b)-float(a)
    f=lambda s: datetime.strptime(s,'%H:%M:%S.%f'); return (f(b)-f(a)).total_seconds()
ref={(d['orb'],d['g']):d for d in G if d['var']=='ref_bulirsch'}
E=lambda o,g,r: float(np.linalg.norm(np.array(r)-np.array(ref[(o,g)]['r']))*1000)
NAME={'armonica':'GBS armónica','bulirsch':'GBS Bulirsch','PD78':'PD78'}
rows=[]
for d in G:
    if d['var']=='ref_bulirsch': continue
    rows.append(dict(orb=d['orb'],g=d['g'],integ=NAME[d['var']],tol=d['tol'],pasos=d['acc'],nfev=d['nfev'],t=d['t'],tin=d['tin'],err=E(d['orb'],d['g'],d['r'])))
lim={}
for d in P:
    p=d['size']//25-1; e=E(d['orb'],d['g'],d['r'])
    if d['tol']==1e-13: lim[(d['orb'],d['g'])]=dict(err=e,nfev=13*p,t=dt(d['t0'],d['t1']))
    rows.append(dict(orb=d['orb'],g=d['g'],integ='PD78',tol=d['tol'],pasos=p,nfev=13*p,t=dt(d['t0'],d['t1']),tin=None,err=e))
# PD78: coste marginal por evaluacion = pendiente t = a + b*nfev (5 runs por orbita y grado)
fit={}
for o in ORBS:
    for g in GR:
        R=[r for r in rows if r['integ']=='PD78' and r['orb']==o and r['g']==g]+[dict(nfev=lim[(o,g)]['nfev'],t=lim[(o,g)]['t'])]
        R={(r['nfev'],r['t']) for r in R}; x,y=zip(*R); b,a=np.polyfit(x,y,1); fit[(o,g)]=(a,b)
ORD={'GBS armónica':0,'GBS Bulirsch':1,'PD78':2}
rows.sort(key=lambda r:(ORBS.index(r['orb']),r['g'],ORD[r['integ']],-r['tol']))
with open(OUT+'tabla_barrido_grado.csv','w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['orbita','grado','integrador','tolerancia','pasos_aceptados','n_fev','tiempo_total_s','tiempo_dentro_gmat_s','us_por_eval_total','us_por_eval_dentro_gmat','error_10dias_m','notas'])
    for r in rows:
        if r['integ']=='PD78':
            a,b=fit[(r['orb'],r['g'])]
            w.writerow([r['orb'],r['g'],r['integ'],f"{r['tol']:.0e}",r['pasos'],r['nfev'],f"{r['t']:.3f}",'',f"{r['t']/r['nfev']*1e6:.2f}",f"{b*1e6:.2f}",f"{r['err']:.4g}",
              'n_fev = pasos x 13 (cota inferior); tiempo = run completo de GMAT; us dentro de GMAT = pendiente del ajuste t = a + b*n_fev de las 5 ejecuciones PD78 de esa orbita y grado'])
        else:
            w.writerow([r['orb'],r['g'],r['integ'],f"{r['tol']:.0e}",r['pasos'],r['nfev'],f"{r['t']:.3f}",f"{r['tin']:.3f}",f"{r['t']/r['nfev']*1e6:.2f}",f"{r['tin']/r['nfev']*1e6:.2f}",f"{r['err']:.4g}",'propagate_custom (n_fev exacto); rtol = atol = tolerancia'])
with open(OUT+'referencias_limite_medida.csv','w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['orbita','grado','ref_GBS_Bulirsch_1e13_nfev','ref_tiempo_total_s','PD78_1e13_nfev','PD78_1e13_tiempo_s','diferencia_PD78_1e13_vs_ref_mm'])
    for o in ORBS:
        for g in GR:
            R=ref[(o,g)]; L=lim[(o,g)]
            w.writerow([o,g,R['nfev'],f"{R['t']:.3f}",L['nfev'],f"{L['t']:.3f}",f"{L['err']*1000:.3f}"])
            print('lim',o,g,f"{L['err']*1000:.3f} mm")
def cruce(R,key,target=1e-2):
    R=sorted(R,key=lambda r:r[key]); x=np.log10([r[key] for r in R]); y=np.log10([r['err'] for r in R]); T=np.log10(target)
    for i in range(len(R)-1):
        if (y[i]-T)*(y[i+1]-T)<=0: return 10**(x[i]+(T-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i])),''
    i=len(R)-2; return 10**(x[i]+(T-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i])),'*'
cr={}
with open(OUT+'cruces_1cm.csv','w',newline='',encoding='utf-8') as f:
    w=csv.writer(f); w.writerow(['orbita','grado','integrador','n_fev_1cm','tiempo_1cm_s','extrapolado','cociente_nfev_GBS/PD78','cociente_tiempo_GBS/PD78'])
    for o in ORBS:
        for g in GR:
            res={I:cruce([r for r in rows if r['orb']==o and r['g']==g and r['integ']==I],'nfev')+cruce([r for r in rows if r['orb']==o and r['g']==g and r['integ']==I],'t') for I in ORD}
            for I in ORD:
                n,fn,t,ft=res[I]; pn,pt=res['PD78'][0],res['PD78'][2]
                cr[(o,g,I)]=(n,t,n/pn,t/pt)
                w.writerow([o,g,I,round(n),f"{t:.2f}",(fn or ft),'' if I=='PD78' else f"{n/pn:.2f}",'' if I=='PD78' else f"{t/pt:.2f}"])
                print('cruce',o,g,f"{I:13s}",round(n),f"{t:.2f}",(fn or ft),f"{n/pn:.2f} {t/pt:.2f}")
for r in rows: print(r['orb'],r['g'],f"{r['integ']:13s}",f"{r['tol']:.0e}",r['pasos'],r['nfev'],f"{r['t']:.3f}",f"{r['err']:.3g}")
# fig 1: trabajo-precision 2x4
C={'GBS armónica':('#1f5fd6','o'),'GBS Bulirsch':('#e07b00','s'),'PD78':('black','^')}
fig,ax=plt.subplots(2,4,figsize=(18,8),sharey=True)
for i,o in enumerate(ORBS):
    for j,g in enumerate(GR):
        a=ax[i,j]
        for I,(c,m) in C.items():
            R=sorted([r for r in rows if r['orb']==o and r['g']==g and r['integ']==I],key=lambda r:r['nfev'])
            a.loglog([r['nfev'] for r in R],[r['err'] for r in R],marker=m,color=c,lw=1.6,ms=5,label=I)
        for yv,l in ((1e-2,'1 cm'),(1e-3,'1 mm')):
            a.axhline(yv,color='grey',ls=':',lw=0.9); a.text(0.01,yv,l,transform=a.get_yaxis_transform(),fontsize=8,color='grey',va='bottom')
        a.axhspan(1e-6,lim[(o,g)]['err'],color='grey',alpha=0.12)
        a.set_ylim(1e-5,5e3); a.set_title(f'{o} — grado {g}'); a.grid(True,which='both',alpha=0.25)
        if i==1: a.set_xlabel('n_fev')
    ax[i,0].set_ylabel(f'{o}: error a 10 días (m)')
ax[0,0].legend(fontsize=8)
fig.text(0.5,-0.01,'Referencia de cada panel: GBS Bulirsch 1e-13 del mismo grado. Banda gris: diferencia PD78 1e-13 vs referencia (límite de medida).',ha='center',fontsize=9)
fig.tight_layout(); fig.savefig(OUT+'trabajo_precision_barrido_grado.png',dpi=140,bbox_inches='tight')
# fig 2: cociente
fig,ax=plt.subplots(1,2,figsize=(11,4.2),sharey=True)
for k,I in enumerate(['GBS armónica','GBS Bulirsch']):
    for o,c in zip(ORBS,['#2a9d8f','#b5179e']):
        ax[k].plot(GR,[cr[(o,g,I)][2] for g in GR],'o-',color=c,label=o)
    ax[k].axhline(1,color='k',lw=1); ax[k].set_title(f'{I} / PD78 — n_fev para 1 cm'); ax[k].set_xlabel('grado y orden'); ax[k].set_xticks(GR); ax[k].grid(alpha=0.3)
ax[0].set_ylabel('cociente n_fev GBS / PD78'); ax[0].legend()
fig.tight_layout(); fig.savefig(OUT+'cociente_1cm_vs_grado.png',dpi=140)
# fig 3: us/eval dentro de GMAT
fig,ax=plt.subplots(figsize=(7,4.5))
for I,(c,m) in C.items():
    for o,ls in zip(ORBS,['-','--']):
        if I=='PD78': ys=[fit[(o,g)][1]*1e6 for g in GR]
        else: ys=[np.mean([r['tin']/r['nfev']*1e6 for r in rows if r['orb']==o and r['g']==g and r['integ']==I]) for g in GR]
        ax.plot(GR,ys,marker=m,ls=ls,color=c,label=f'{I} {o}')
ax.set_xlabel('grado y orden'); ax.set_ylabel('µs por evaluación dentro de GMAT'); ax.set_xticks(GR); ax.grid(alpha=0.3); ax.legend(fontsize=8)
ax.set_title('Coste de una evaluación de fuerza frente al grado')
fig.text(0.5,-0.03,'GBS: tiempo inside_gmat / n_fev (media de 1e-8, 1e-10, 1e-12). PD78: pendiente del ajuste tiempo–n_fev.',ha='center',fontsize=8)
fig.tight_layout(); fig.savefig(OUT+'us_por_evaluacion_vs_grado.png',dpi=140,bbox_inches='tight')
for o in ORBS:
    for g in GR:
        print('us',o,g,' '.join(f"{I}:{np.mean([r['tin']/r['nfev']*1e6 for r in rows if r['orb']==o and r['g']==g and r['integ']==I]):.2f}" for I in ['GBS armónica','GBS Bulirsch']),f"PD78 pendiente {fit[(o,g)][1]*1e6:.2f} a={fit[(o,g)][0]:.3f}")
