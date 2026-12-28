# identical GP tests (DETECT, SOURCE, SHAPE) applied to every real first-stage survivor
import sys; sys.path.insert(0,'py'); from gp import *; from scan import init,periods
from injfin import ok
def job(a):
    fn,ps,r=a; o=dict(id=r['id'],s=r)
    try:
        t,m,e=load(fn); f=mag(m-np.median(m)); er=np.maximum(f*e*.921,.002*f); T0,TE=r['t0'],r['te']; z=Set('OGLE_I',t,f,er,ps[:1],8 if len(t)>200 else 5); F=Fit([z],'18:00:00','-29:00:00',T0,min(TE,120)); lt=np.log(TE); n=F.go('null',None,None)['chi']
        st=[[T0,lt+d,u] for d,u in((0,.2),(0,.7),(-.5,.4))]; S=F.go('src0',st,[1,.1,.1]); N=F.go('nbr',st,[1,.1,.1]); D=F.go('dust',[[T0,q,lt+w,lt+w] for q,w in((.4,-.5),(.9,-.5),(.4,.2))],[1,.1,.1,.1]); x=S['x']; xx=(z.t-x[0])/np.exp(x[1])
        o.update(det=n-S['chi'],source=N['chi']-S['chi'],shape=D['chi']-S['chi'],t0=float(x[0]),te=float(np.exp(x[1])),u0=float(abs(x[2])),chi=S['chi'],n=len(t),nl=int(((xx>-1)&(xx<0)).sum()),nr=int(((xx<1)&(xx>0)).sum())); return o
    except Exception as x: o['err']=repr(x)[:90]; return o
if __name__=='__main__':
    sc,d,out=sys.argv[1:4]; P=periods('dl','blg'); S=[r for r in json.load(open(sc)) if 'd' in r and r['d']>0 and ok(r)]
    with Pool(4,init) as p: R=list(p.imap_unordered(job,[(f'dl/x/{d}/{r["id"]}.dat',P[r['id']],r) for r in S if P.get(r['id'])],3))
    json.dump(R,open(out,'w')); print(out,len(S),len(R),'err',sum('err' in r for r in R))
    g=[r for r in R if r.get('det',0)>=100 and r['source']>=25 and r['shape']>=10]; print('pass',len(g))
    for r in sorted(g,key=lambda r:-r['shape']): print(r['id'],*(f"{k}={r[k]:.4g}" for k in('det','source','shape','t0','te','u0','chi','n','nl','nr')),'sec/d %.2f neg/d %.2f'%(r['s']['sec']/r['s']['d'],r['s']['neg']/r['s']['d']))
