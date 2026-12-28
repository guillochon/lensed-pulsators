import sys; sys.path.insert(0,'py'); from mira import *; import pandas as pd
EV=dict(l.split() for l in '''025078 2536.3,46.4
254315 7502.7,60
241546 7824.9,56
254311 7288.4,42
254387 7316.5,42
252369 7302.4,42
251856 7262.3,42
253065 7134.1,42
252189 7274.4,42
252168 7103.6,56
252027 7197.2,56
251985 7120.0,42
239547 7547.9,83
243197 7662.2,200
246406 7665.3,200
240301 7673.8,50
246609 7665.8,65
248879 7673.5,35
237895 7807.6,87
241491 8363.5,27
250409 8634.8,200
248663 10047,100
138399 10560,133'''.split('\n'))
P={l.split()[0]:float(l.split()[3]) for l in open(CAT['blg']) if l.split()[3]!='-'}
def f(k):
    n='OGLE-BLG-LPV-'+k; T,te=map(float,EV[k].split(',')); x=load('blg',n)
    if x is None: return n,'no data'
    x=nightly(x); t,s=x[:,0],np.maximum(x[:,2],.004); y=x[:,1].copy()
    for q in np.unique(x[:,3]): y[x[:,3]==q]-=np.median(y[x[:,3]==q])
    c=int((np.abs(t-T)<te).sum())
    if c<4: return n,'no coverage',len(t),t[0],t[-1]
    try: r=tests(t,y,s,P[n],off(x),T,min(te,100),hyper(t,y,s,P[n]))
    except Exception as e: return n,repr(e)[:80]
    r.pop('hp'); return n,'P%.0f'%P[n],'n%d in %d'%(len(t),c),*(f'{a}={b:.4g}' for a,b in r.items())
if __name__=='__main__':
    with Pool(3,init) as p:
        for r in p.imap(f,EV): print(*r,flush=True)
