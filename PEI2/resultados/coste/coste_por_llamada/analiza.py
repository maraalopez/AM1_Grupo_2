import json,csv,numpy as np,os
from datetime import datetime
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT='/tmp/cl/out/'; os.makedirs(OUT,exist_ok=True)
CASOS=[('a_puntual','a) Luna puntual',0),('b_g2','b) Luna 2x2',2),('c_g2_tierra_sol','c) Luna 2x2 + Tierra + Sol',2)]
G=[json.loads(l) for l in open('/tmp/cl/gbs.jsonl')]; P=[json.loads(l) for l in open('/tmp/cl/pd.jsonl')]
f=lambda s: datetime.strptime(s,'%H:%M:%S.%f')
rows=[]; res={}
for c,lab,g in CASOS:
    R=[d for d in G if d['caso']==c]
    for d in R:
        rows.append([lab,'GBS armonica','1e-10',f"rep {d['rep']}",d['acc'],d['nfev'],f"{d['t']:.4f}",f"{d['tin']:.4f}",f"{d['tpy']:.4f}",
                     f"{d['t']/d['nfev']*1e6:.2f}",f"{d['tin']/d['nfev']*1e6:.2f}",f"{d['tpy']/d['nfev']*1e6:.2f}",'',''])
    med=lambda k: float(np.median([d[k]/d['nfev']*1e6 for d in R]))
    gb=dict(tot=med('t'),gin=med('tin'),py=med('tpy'))
    Q=[d for d in P if d['caso']==c]; x=[];y=[]
    for d in Q:
        p=d['size']//25-1; n=13*p; t=(f(d['t1'])-f(d['t0'])).total_seconds(); x.append(n); y.append(t)
        rows.append([lab,'PD78',f"{d['tol']:.0e}",'',p,n,f"{t:.4f}",'','',f"{t/n*1e6:.2f}",'','','',''])
    b,a=np.polyfit(x,y,1); r2=np.corrcoef(x,y)[0,1]**2
    rows.append([lab,'PD78 ajuste','','t = a + b*n_fev','','','','','','',f"{b*1e6:.2f}",'',f"{a*1000:.1f}",f"{r2:.4f}"])
    res[c]=dict(lab=lab,g=g,gbs=gb,pd_b=b*1e6,pd_a=a*1000,r2=r2)
    print(lab,'GBS med total/gmat/py',{k:round(v,2) for k,v in gb.items()},'PD78 b=',round(b*1e6,2),'us a=',round(a*1000,1),'ms R2=',round(r2,4),'cruce=',round(gb['gin']-b*1e6,2))
with open(OUT+'tabla_coste_por_llamada.csv','w',newline='',encoding='utf-8') as fo:
    w=csv.writer(fo); w.writerow(['caso','integrador','tolerancia','nota','pasos_aceptados','n_fev','tiempo_total_s','tiempo_dentro_gmat_s','tiempo_python_s','us_eval_total','us_eval_dentro_gmat','us_eval_python','ordenada_a_ms','R2'])
    w.writerows(rows)
with open(OUT+'resumen_coste_por_llamada.csv','w',newline='',encoding='utf-8') as fo:
    w=csv.writer(fo); w.writerow(['caso','grado','GBS_us_total','GBS_us_dentro_gmat','GBS_us_python','PD78_us_pendiente','PD78_a_ms','R2','cruce_Python_C++_us (GBS dentro - PD78)'])
    for c in res.values(): w.writerow([c['lab'],c['g'],f"{c['gbs']['tot']:.2f}",f"{c['gbs']['gin']:.2f}",f"{c['gbs']['py']:.2f}",f"{c['pd_b']:.2f}",f"{c['pd_a']:.1f}",f"{c['r2']:.4f}",f"{c['gbs']['gin']-c['pd_b']:.2f}"])
# barrido de grado (i40)
B=list(csv.DictReader(open('/tmp/bg/out/tabla_barrido_grado.csv',encoding='utf-8')))
GR=[10,20,30,50]
bg_g=[np.mean([float(r['us_por_eval_dentro_gmat']) for r in B if r['orbita']=='i40' and r['grado']==str(g) and r['integrador']=='GBS armónica']) for g in GR]
bg_p=[float([r for r in B if r['orbita']=='i40' and r['grado']==str(g) and r['integrador']=='PD78'][0]['us_por_eval_dentro_gmat']) for g in GR]
print('barrido i40 GBS arm',[round(v,2) for v in bg_g],'PD78',bg_p)
fig,ax=plt.subplots(figsize=(8,5))
x0=[0,2]; 
ax.plot([0,2]+GR,[res['a_puntual']['gbs']['gin'],res['b_g2']['gbs']['gin']]+bg_g,'o-',color='#1f5fd6',label='GBS armónica (dentro de GMAT)')
ax.plot([0,2]+GR,[res['a_puntual']['pd_b'],res['b_g2']['pd_b']]+bg_p,'^-',color='black',label='PD78 (pendiente del ajuste)')
ax.plot([2],[res['c_g2_tierra_sol']['gbs']['gin']],'o',mfc='white',color='#1f5fd6',label='GBS, 2x2 + Tierra + Sol')
ax.plot([2],[res['c_g2_tierra_sol']['pd_b']],'^',mfc='white',color='black',label='PD78, 2x2 + Tierra + Sol')
ax.plot([0,2],[res['a_puntual']['gbs']['py'],res['b_g2']['gbs']['py']],'s--',color='#e07b00',label='GBS: parte en Python (por evaluación)')
ax.set_xlabel('grado y orden lunar (0 = Luna puntual)'); ax.set_ylabel('µs por evaluación'); ax.set_xticks([0,2,10,20,30,50]); ax.grid(alpha=0.3); ax.legend(fontsize=8)
ax.set_title('Coste por evaluación de fuerza, Luna i40')
fig.text(0.5,-0.04,'Grados 0 y 2: hoy, 1 día (sin Tierra ni Sol). Grados 10–50: barrido_grado (10 días, con Tierra y Sol), otra sesión.',ha='center',fontsize=8)
fig.tight_layout(); fig.savefig(OUT+'us_por_evaluacion_vs_grado_0_50.png',dpi=140,bbox_inches='tight')
for r in rows: print(r)
