import tarfile,re,sys,numpy as np
src=open('py/xm.py').read().split("for lim in (0.5")[0]; sys.argv=['x','dl']; exec(src)
P={}
for l in open('dl/cat/o3lpv_ident.dat'):
    m=re.search(r'(\d\d:\d\d:\d\d\.\d+)\s+(-?\d\d:\d\d:\d\d\.\d+)',l)
    if m: P[l.split()[0]]=(ra(m[1]),dec(m[2]))
for s in('104545','005897','057214','060766','106003','129987','140709','158792','165822','211236'):
    r0,d0=P['OGLE-BLG-LPV-'+s]; d=np.hypot((ea[:,0]-r0)*np.cos(np.radians(d0)),ea[:,1]-d0)*3600; k=d.argsort()[:2]; print(s,[(round(d[i],2),i) for i in k],[E[i][:2] if 'E' in globals() else i for i in k])
ids=np.array(list(P)); v=np.array([P[i] for i in ids]); T=cKDTree(xyz(v[:,0],v[:,1]))
for lim in(.5,1.):
    c=lambda R,a:np.isfinite(T.query(xyz(ea[:,0]+R/3600*np.cos(a)/np.cos(np.radians(ea[:,1])),ea[:,1]+R/3600*np.sin(a)),distance_upper_bound=lim*as2)[0]).sum(); print('EWS/all vs OIII LPV <',lim,c(0,0),'chance',np.mean([c(R,a) for R in(20,30,45,60) for a in np.arange(6)]))
with tarfile.open('dl/phot/o3lpv.tgz','r|gz') as t:
    for x in t:
        if x.isfile() and '/I/' in x.name and x.name[-10:-4]=='104545': open('dl/x/lpv8/OGLE-BLG-LPV-104545.dat','wb').write(t.extractfile(x).read()); break
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as p
d=np.loadtxt('dl/x/lpv8/OGLE-BLG-LPV-104545.dat'); f,a=p.subplots(1,2,figsize=(13,4)); a[0].plot(d[:,0],d[:,1],'.',ms=2); k=abs(d[:,0]-1705)<150; a[1].plot(d[k,0],d[k,1],'.'); [x.invert_yaxis() for x in a]; p.savefig('work/l104545.png',dpi=60)
