# chance matches of MOA classified candidates (tags c,cp,cb,cw,cf,cs = microlensing classes) with pulsators
import sys,pickle; src=open('py/xm.py').read().split("for lim in (0.5")[0]; sys.argv=['x','dl']; exec(src)
rows=pickle.load(open('work/moa.pkl','rb')); a=np.array([r[:2] for r in rows if r[2].startswith('c')]); n=[r for r in rows if r[2].startswith('c')]
print('candidates',len(n)); rng=np.random.default_rng(1); sys.path.insert(0,'py')
import astropy.table
sets={}
for tt in ('blg_rrlyr','blg_dsct','blg_t2cep','blg_cep'): sets[tt]=va[typ==tt]
for f,nm in (('dl/cat/o3lpv_ident.dat','o3lpv'),('dl/cat/blg_Miras.dat',None)):
    if nm is None: continue
    q=[l.split() for l in open(f)]; import re
    P=[]; 
    for l in open(f):
        m=re.search(r'(\d\d:\d\d:\d\d\.\d+)\s+(-?\d\d:\d\d:\d\d\.\d+)',l)
        if m: P.append((ra(m[1]),dec(m[2])))
    sets[nm]=np.array(P)
for k,v in sets.items():
    T=cKDTree(xyz(v[:,0],v[:,1])); o=[]
    d,j=T.query(xyz(a[:,0],a[:,1]),distance_upper_bound=2*as2); real=[(d<x*as2).sum() for x in(.5,1,1.5,2)]
    ch=np.zeros(4)
    for _ in range(100):
        th=rng.uniform(0,2*np.pi); s=rng.uniform(15,60)/3600; d2,_j=T.query(xyz(a[:,0]+s*np.cos(th)/np.cos(np.radians(a[:,1])),a[:,1]+s*np.sin(th)),distance_upper_bound=2*as2); ch+=[(d2<x*as2).sum() for x in(.5,1,1.5,2)]
    print(k,len(v),'real <0.5,1,1.5,2":',real,'chance',(ch/100).round(2))
    if k!='o3lpv': print('   ',[(n[i][3],n[i][2],n[i][7],round(d[i]/as2,2)) for i in np.where(d<2*as2)[0]])
    else: print('   ',[(n[i][3],n[i][2],n[i][7],round(d[i]/as2,2)) for i in np.where(d<.6*as2)[0]][:40])
