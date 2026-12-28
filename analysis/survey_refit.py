# refit the two first-stage survivors on which survey.py stopped with a singular matrix; run with py/ on the path
import json
from gp import *; from scan import periods
import scipy.linalg as sl
_o=np.linalg.lstsq
def safe(a,b,rcond=None):
    try: return _o(a,b,rcond=rcond)
    except np.linalg.LinAlgError: return sl.lstsq(np.nan_to_num(a,posinf=1e12,neginf=-1e12),b,lapack_driver='gelsy')
np.linalg.lstsq=safe
OUT='analysis/results/sv_o4.json'; A=json.load(open(OUT)); P=periods('dl','blg')
for r in A:
    if r['id'][-5:] not in('36921','44285'): continue
    t,m,e=load(f'dl/x/blg_rrlyr/phot/I/{r["id"]}.dat'); T=r['s']['t0']; te=r['s']['te']; f=mag(m-np.median(m)); er=np.maximum(f*e*.921,.002*f)
    z=Set('OGLE_I',t,f,er,P[r['id']][:1],8 if len(t)>200 else 5); F=Fit([z],'18:00:00','-29:00:00',T,te); n=F.go('null',None,None)['chi']
    st=[[T+a*te,np.log(te)+d,u] for a in(0,.5,1) for d in(-.5,0,.7) for u in(.1,.4,.8)]
    S=F.go('src0',st,[1,.1,.1]); N=F.go('nbr',st,[1,.1,.1]); D=F.go('dust',[[T+a*te,q,np.log(te)+w,np.log(te)+w] for a in(0,.5,1) for q in(.3,.6,.9) for w in(-.5,.2)],[1,.1,.1,.1])
    x=S['x']; xx=(t-x[0])/np.exp(x[1]); r.pop('err',None)
    r.update(det=n-S['chi'],source=N['chi']-S['chi'],shape=D['chi']-S['chi'],t0=float(x[0]),te=float(np.exp(x[1])),u0=float(abs(x[2])),chi=S['chi'],n=len(t),nl=int(((xx>-1)&(xx<0)).sum()),nr=int(((xx<1)&(xx>0)).sum()))
    print(r['id'],*(f"{k}={r[k]:.4g}" for k in('det','source','shape','te','u0','chi','n','nl','nr')))
json.dump(A,open(OUT,'w'))
g=[r['id'] for r in A if r['det']>=100 and r['source']>=25 and r['shape']>=10]; print(len(A),'pass',g)
