import sys; sys.path.insert(0,sys.argv[1]); from scan import *; import re
D=sys.argv[2]; P=periods(D,'blg_')
for i in ('05506','04308','08624'):
    p=f'{D}/x/blg_rrlyr/phot/I/OGLE-BLG-RRLYR-{i}.dat'
    if os.path.exists(p): r=one((p,P['OGLE-BLG-RRLYR-'+i],None)); print('OGLE-IV',i,{k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()})
# neighbours of 08624 in the same OGLE-III chip at the same epochs
ids=[l.split()[0] for l in open(D+'/cat/blg_rrlyr_ident.dat') if 'BLG205.3.' in l]; out=[]
for i in ids:
    p=f'{D}/x/o3rr/phot/I/{i}.dat'
    if not os.path.exists(p) or i.endswith('08624'): continue
    t,m,e=load(p); f=10**(-.4*(m-np.median(m))); M,_,s=model(t,f,f*e*.921,P[i]); k=(t>3912.4)&(t<3912.95); out.append(np.pad(f[k]/M[k],(0,3),constant_values=np.nan)[:3])
o=np.array(out); print('same chip RRL',len(o),'flux ratio at 3 epochs median',np.nanmedian(o,0).round(3),'max',np.nanmax(o,0).round(2))
t,m,e=load(f'{D}/x/o3rr/phot/I/OGLE-BLG-RRLYR-08624.dat'); f=10**(-.4*(m-np.median(m))); M,_,s=model(t,f,f*e*.921,P['OGLE-BLG-RRLYR-08624']); k=(t>3905)&(t<3920); print(*[f'{a:.2f}:{b:.2f}' for a,b in zip(t[k],f[k]/M[k])])
