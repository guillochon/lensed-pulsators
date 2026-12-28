import sys,re; src=open('py/xm.py').read().split("for lim in (0.5")[0]; sys.argv=['x','dl']; exec(src)
E=[]
for fn in ('w15_catalogA_basic.table','w15_catalogB.table'):
    for l in open('dl/ev/'+fn):
        m=re.search(r'(\d\d:\d\d:\d\d\.\d+) +([+-]\d\d:\d\d:\d\d\.\d)',l)
        if m: p=l[m.end():].split(); E.append((fn[4:12]+l.split()[0],ra(m[1]),dec(m[2]),p[0]+'.'+p[1]))
ea=np.array([(e[1],e[2]) for e in E]); k=typ!='blg_lpv'; k=np.array([t in('blg_rrlyr','blg_dsct','blg_t2cep','blg_cep','blg_lpv') for t in typ]); I=np.where(k)[0]; T=cKDTree(xyz(va[I,0],va[I,1]))
print('W15 events',len(E)); d,j=T.query(xyz(ea[:,0],ea[:,1]),distance_upper_bound=2*as2)
for n in np.where(np.isfinite(d))[0]: v=V[I[j[n]]]; print(E[n][0],E[n][3],v[0],v[2],round(d[n]/as2,2),'IDMATCH' if E[n][3] in v[5] else '')
c=[np.isfinite(T.query(xyz(ea[:,0]+R/3600*np.cos(a)/np.cos(np.radians(ea[:,1])),ea[:,1]+R/3600*np.sin(a)),distance_upper_bound=1*as2)[0]).sum() for R in (15,20,30,40,60) for a in np.arange(12)*np.pi/6]; print('real<1"',(d<as2).sum(),'chance',np.mean(c))
for nm,r0,d0 in (('05506','17:52:29.85','-29:55:34.7'),('04308','17:50:45.35','-33:58:01.4'),('08624','17:57:24.03','-28:44:38.7')):
    s=np.hypot((ea[:,0]-ra(r0))*np.cos(np.radians(dec(d0))),ea[:,1]-dec(d0))*3600; q=s.argmin(); print(nm,'nearest W15',E[q][0],round(s[q],1),'arcsec')
