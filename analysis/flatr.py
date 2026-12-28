import sys; sys.path.insert(0,'py'); from mira import *
R=json.load(open('work/md/flat.json')); q=[r for r in R if r['rng']>.3 and r['p90']<.12*r['rng']+.03 and r['nin']>=5 and r['nout']>=10 and r['yr']>=2]; print(len(R),len(q))
for r in q:
    x=nightly(load(r['st'],r['id'])); t,y=x[:,0],x[:,1].copy(); m=-C*np.log(A(np.maximum(np.hypot(r['u0'],(t-r['t0'])/r['te']),1e-4)))
    for k in np.unique(x[:,3]): s=x[:,3]==k; y[s]-=np.median((y-m)[s])
    e=np.hypot(x[:,2],.01); z=np.abs(y-m)/e; r['z']=float(np.median(z)); r['z90']=float(np.percentile(z,90)); o=np.abs(t-r['t0'])>2*r['te']; yr=np.floor((t-.5)/365.25); mo=[np.ptp(y[o&(yr==k)]) for k in np.unique(yr[o])]; r['base']=float(max(mo)); r['mag']=float(np.median(x[:,1]))
for r in sorted(q,key=lambda r:r['z90'])[:14]: print(r['id'],*(f'{k}={r[k]:.3g}' for k in('mag','z','z90','base','rng','te','u0','n','nout','yr')),'t0=%.0f'%r['t0'])
json.dump(q,open('work/md/flat_top.json','w'))
