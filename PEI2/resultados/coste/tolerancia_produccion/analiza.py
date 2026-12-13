import json, csv, numpy as np, os
from datetime import datetime
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT='/tmp/tp/out/'; os.makedirs(OUT,exist_ok=True)
G=[json.loads(l) for l in open('/tmp/tp/gbs.jsonl')]; P=[json.loads(l) for l in open('/tmp/tp/pd.jsonl')]
f=lambda s: datetime.strptime(s,'%H:%M:%S.%f')
rows=[]
for d in P:
    p=d['size']//25-1
    rows.append(dict(orb=d['orb'],integ='PD78',tol=d['tol'],dias=d['dias'],pasos=p,nfev=13*p,t=(f(d['t1'])-f(d['t0'])).total_seconds(),tin=None))
NAME={'armonica':'GBS armónica','bulirsch':'GBS Bulirsch'}
for d in G: rows.append(dict(orb=d['orb'],integ=NAME[d['var']],tol=d['tol'],dias=d['dias'],pasos=d['acc'],nfev=d['nfev'],t=d['t'],tin=d['tin'],rej=d['rej']))
ref={r['orb']:r['dias'] for r in rows if r['integ']=='PD78' and r['tol']==1e-12}
ORD={'GBS armónica':0,'GBS Bulirsch':1,'PD78':2}
rows.sort(key=lambda r:(r['orb'],ORD[r['integ']],-r['tol']))
for r in rows: r['dd']=r['dias']-ref[r['orb']]; r['dm']=r['dd']*1440
with open(OUT+'tabla_tolerancia_produccion.csv','w',newline='',encoding='utf-8') as fo:
    w=csv.writer(fo); w.writerow(['orbita','integrador','tolerancia','vida_util_dias','dif_vs_PD78_1e12_dias','dif_vs_PD78_1e12_min','pasos_aceptados','n_fev','tiempo_total_s','tiempo_dentro_gmat_s','us_por_eval_total','us_por_eval_dentro_gmat','notas'])
    for r in rows:
        w.writerow([r['orb'],r['integ'],f"{r['tol']:.0e}",f"{r['dias']:.4f}",f"{r['dd']:+.6f}",f"{r['dm']:+.3f}",r['pasos'],r['nfev'],f"{r['t']:.3f}",'' if r['tin'] is None else f"{r['tin']:.3f}",
            f"{r['t']/r['nfev']*1e6:.2f}",'' if r['tin'] is None else f"{r['tin']/r['nfev']*1e6:.2f}",
            'run_mission; n_fev = pasos x 13 (cota inferior); tiempo del run completo' if r['integ']=='PD78' else f"propagate_custom con stop_radius_km=1738.2 (eventos.py); rechazados={r['rej']}"])
for r in rows: print(r['orb'],f"{r['integ']:13s}",f"{r['tol']:.0e}",f"{r['dias']:.4f}",f"{r['dd']:+.6f}",f"{r['dm']:+9.3f}",r['nfev'],f"{r['t']:.2f}",f"{r['t']/r['nfev']*1e6:.1f}",'' if r['tin'] is None else f"{r['tin']/r['nfev']*1e6:.1f}")
# tolerancia mas laxa (todas las mas estrictas tambien deben cumplir)
res=[]
for umbral,lab in ((0.1,'0.1 d'),(1/1440,'1 min')):
  for o in ['i11','i40']:
    sel={}
    for I in ORD:
        R=sorted([r for r in rows if r['orb']==o and r['integ']==I],key=lambda r:r['tol'])  # de estricta a laxa
        ok=None
        for r in R:
            if abs(r['dd'])<umbral: ok=r
            else: break
        sel[I]=ok
    for I in ORD:
        r=sel[I]; p=sel['PD78']
        res.append([lab,o,I,f"{r['tol']:.0e}",f"{r['dd']*1440:+.3f}",r['nfev'],f"{r['t']:.2f}",'' if I=='PD78' else f"{r['nfev']/p['nfev']:.2f}",'' if I=='PD78' else f"{r['t']/p['t']:.2f}"])
with open(OUT+'tolerancia_mas_laxa.csv','w',newline='',encoding='utf-8') as fo:
    w=csv.writer(fo); w.writerow(['criterio','orbita','integrador','tolerancia_mas_laxa','dif_min','n_fev','tiempo_s','cociente_nfev_GBS/PD78','cociente_tiempo_GBS/PD78']); w.writerows(res)
for x in res: print(x)
C={'GBS armónica':('#1f5fd6','o'),'GBS Bulirsch':('#e07b00','s'),'PD78':('black','^')}
fig,ax=plt.subplots(1,2,figsize=(13,4.8),sharey=True)
for a,o in zip(ax,['i11','i40']):
    for I,(c,m) in C.items():
        R=sorted([r for r in rows if r['orb']==o and r['integ']==I and not (I=='PD78' and r['tol']==1e-12)],key=lambda r:r['nfev'])
        a.loglog([r['nfev'] for r in R],[max(abs(r['dm']),1e-4) for r in R],marker=m,color=c,label=I,lw=1.6)
        for r in R: a.annotate(f"{r['tol']:.0e}",(r['nfev'],max(abs(r['dm']),1e-4)),textcoords='offset points',xytext=(4,4),fontsize=7,color=c)
    a.axhline(144,color='red',ls='--',lw=1); a.text(0.01,150,'0,1 días (144 min)',transform=a.get_yaxis_transform(),color='red',fontsize=8)
    a.axhline(8.64/60*1,color='grey',ls=':',lw=0.8); a.text(0.01,0.155,'resolución de 4 decimales (8,6 s)',transform=a.get_yaxis_transform(),color='grey',fontsize=7)
    a.set_title(f'Luna {o} — vida útil PD78 1e-12 = {ref[o]:.4f} d'); a.set_xlabel('n_fev'); a.grid(True,which='both',alpha=0.25)
ax[0].set_ylabel('|vida útil − vida útil PD78 1e-12| (min)'); ax[0].legend(fontsize=8); ax[0].set_ylim(5e-5,1e3)
fig.text(0.5,-0.02,'Valores < 1e-4 min se dibujan en 1e-4. Grado 50 + Tierra + Sol; choque = radio 1738,2 km.',ha='center',fontsize=8)
fig.tight_layout(); fig.savefig(OUT+'vida_util_vs_nfev.png',dpi=140,bbox_inches='tight')
