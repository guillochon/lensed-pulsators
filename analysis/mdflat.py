# lensing events catalogued as Miras: constant star plus one point-lens brightening explains the whole curve
import sys; sys.path.insert(0,'py'); from mira import *
TT=np.array([8,14,25,45,80,140,220.]); UU=(.03,.2,.6)
def f(a):
    st,n=a
    try:
        x=load(st,n)
        if x is None: return None
        x=nightly(x)
        if len(x)<30: return None
        if len(x)>300: x=x[np.sort(np.random.default_rng(1).choice(len(x),300,replace=False))]
        t,y=x[:,0],x[:,1].copy(); 
        for k in np.unique(x[:,3]): y[x[:,3]==k]-=np.percentile(y[x[:,3]==k],90)
        y0=y-y.mean(); v=(y0**2).sum(); b=(9e9,)
        for te in TT:
            c=np.arange(t[0]-te,t[-1]+te,te/3); d=(t[:,None]-c)/te
            for u in UU:
                B=-C*np.log(A(np.hypot(u,d))); B=B-B.mean(0); q=(B*B).sum(0)+1e-9; am=y0@B/q; r=np.where((am>.3)&(am<1.7),v-am**2*q,v); i=r.argmin()
                if r[i]<b[0]: b=(r[i],te,u,c[i])
        if b[1:]==(): return None
        sol=least_squares(lambda p:np.arctan((y-p[3]+C*np.log(A(np.maximum(np.hypot(p[2],(t-p[0])/np.exp(np.clip(p[1],0,7))),1e-4))))/.05),[b[3],np.log(b[1]),b[2],np.median(y)],x_scale=[2,.2,.2,.05],max_nfev=60)
        p=sol.x; te=np.exp(p[1]); mo=-C*np.log(A(np.maximum(np.hypot(p[2],(t-p[0])/te),1e-4))); r=y-p[3]-mo; out=np.abs(t-p[0])>2*te
        return dict(id=n,st=st,n=len(t),t0=float(p[0]),te=float(te),u0=float(abs(p[2])),rng=float(np.ptp(mo)),rms=float(1.4826*np.median(np.abs(r))),p90=float(np.percentile(np.abs(r),90)),nin=int((~out).sum()),nout=int(out.sum()),tot=float(np.subtract(*np.percentile(y,[95,5]))),yr=len(np.unique(np.floor(t[out]/365.25))))
    except Exception: return None
if __name__=='__main__':
    t0=time.time(); J=[(s,l.split()[0]) for s in('gd','blg') for l in open(CAT[s])]; R=[]
    with Pool(4,init) as p:
        for i in range(0,len(J),6000):
            R+=[r for r in p.imap_unordered(f,J[i:i+6000],40) if r]; json.dump(R,open('work/md/flat.json','w')); print(i,len(R),round(time.time()-t0),flush=True)
    json.dump(R,open('work/md/flat.json','w')); q=[r for r in R if r['rng']>.3 and r['p90']<.12*r['rng']+.03 and r['nin']>=5 and r['nout']>=10 and r['yr']>=2]; print(len(R),len(q),round(time.time()-t0))
    for r in sorted(q,key=lambda r:r['p90']/r['rng'])[:60]: print(*(f'{k}={v:.4g}' if isinstance(v,float) else v for k,v in r.items()))
