import sys,json,numpy as np; sys.argv=['x','py','dl','work']; src=open('py/expect.py').read().split("for t,f in (('RRL'")[0]; exec(src)
from scipy.stats import poisson,chi2
def lim(n): return (chi2.ppf(.1587,2*n)/2 if n else 0, chi2.ppf(.8413,2*(n+1))/2)
for nm,sc,k,found in (('III','scan_o3rr','o3',1),('IV','scan_rr','o4',2)):
    S=J(sc); r,*_=rate([x['id'] for x in S]); sp={x['id']:x['span'] for x in S}; N=(r*np.array([x['span'] for x in S])/365.25).sum()
    R=json.load(open(f'work/ip_{k}_src.json')); R=[x for x in R if x['id'] in pos and x['id'] in sp]; rr,*_=rate([x['id'] for x in R]); w=rr*np.array([sp[x['id']] for x in R]); 
    T={'stage 1':[x['s1'] for x in R],'+DETECT':[x.get('det',0)>=100 for x in R],'+SOURCE':[x.get('det',0)>=100 and x['source']>=25 for x in R],'+DATA+FLAT':[x.get('det',0)>=100 and x['source']>=25 and x['shape']>=10 and x.get('nin',3)>=3 and x.get('flat',0)<=.1*x['det'] for x in R],'+SHAPE':[x.get('det',0)>=100 and x['source']>=25 and x['shape']>=10 for x in R]}
    rng=np.random.default_rng(0)
    for t,v in T.items():
        v=np.array(v,float); e=(w*v).sum()/w.sum(); bs=[]; 
        for _ in range(1000): i=rng.integers(0,len(v),len(v)); bs.append((w[i]*v[i]).sum()/w[i].sum())
        print(nm,'raw %.2f'%N,t,'eff unweighted %.3f weighted %.3f +- %.3f expected %.2f+-%.2f'%(v.mean(),e,np.std(bs),N*e,N*np.std(bs)))
for n in (0,1,2,3,5): print(n,'68%% Poisson %.2f-%.2f'%lim(n))
