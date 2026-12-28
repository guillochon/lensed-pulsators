# FULL selection (adds rule 5 FLAT and the data-in-event cut).  end-to-end injections: first-stage cuts, then GP tests DETECT/SOURCE/SHAPE. kinds: src (lensed pulsator), nbr (lensed neighbour), dust (asymmetric magnitude bump)
import sys; sys.path.insert(0,'py'); from gp import *; from scan import init,scan,periods
def ok(r): return r['d']>80 and r['amp']>.12 and r['amp']>3*r['rms'] and r['neg']<.35*r['d'] and r['sec']<.5*r['d']
def flat(z,x):
    t0,te,u0=x[0],float(np.exp(x[1])),abs(x[2]); a=A(np.maximum(np.hypot(u0,(z.t-t0)/te),1e-6)); B=np.c_[z.X*a[:,None],np.ones(len(z.t))]; W=z.wh(B); Q,_=np.linalg.qr(W); r=z.wf-Q@(Q.T@z.wf); base=np.maximum(z.X@np.linalg.lstsq(W,z.wf,rcond=None)[0][:-1],.2); best=0.
    for tE in (8,15,30,60,100):
        G=np.arange(z.t.min(),z.t.max(),tE/3); G=G[np.abs(G-t0)>2.5*max(te,tE)]
        for i in range(0,len(G),200):
            g=G[i:i+200]; T=(A(np.hypot(.6,(z.t[:,None]-g)/tE))-1); nn=(np.abs(z.t[:,None]-g)<tE).sum(0); Tw=z.wh(T*base[:,None]); Tw=Tw-Q@(Q.T@Tw); s=(Tw**2).sum(0); am=np.divide(Tw.T@r,s,out=np.zeros(len(g)),where=(s>1e-9)&(nn>=5)); dc=np.where(am>0,am*am*s,0); best=max(best,float(dc.max()) if len(dc) else 0)
    return best
def job(a):
    fn,ps,sd,kind=a; rng=np.random.default_rng(sd); o=dict(id=os.path.basename(fn)[:-4],kind=kind)
    try:
        t,m,e=load(fn); f=mag(m-np.median(m)); er=np.maximum(f*e*.921,.002*f); te=float(np.exp(rng.normal(np.log(22),.75))); u0=float(rng.uniform(.01,1)); t0=float(rng.uniform(t.min(),t.max())); o.update(te=te,u0=u0,t0=t0,n=len(t))
        if kind=='src': g=A(np.hypot(u0,(t-t0)/te)); f=f*g; er=er*np.sqrt(g)
        elif kind=='nbr': g=(A(np.hypot(u0,(t-t0)/te))-1)*float(10**rng.uniform(-1,.5)); f2=f+g; er=er*np.sqrt(f2/f); f=f2
        else:
            am=float(rng.uniform(.1,1.)); w1=float(np.exp(rng.uniform(np.log(8),np.log(120)))); w2=w1*float(np.exp(rng.normal(0,.4))); x=t-t0; g=10**(.4*am*np.exp(-.5*(x/np.where(x<0,w1,w2))**2)); f=f*g; er=er*np.sqrt(g); o.update(am=am,w1=w1,w2=w2,te=w1)
        r=scan(t,f,er,ps); o['s1']=bool(ok(r) and abs(r['t0']-t0)<max(5,1.*max(te,o.get('w2',0)))); 
        if not o['s1']: return o
        T0,TE=r['t0'],r['te']; z=Set('OGLE_I',t,f,er,ps[:1],8 if len(t)>200 else 5); F=Fit([z],'18:00:00','-29:00:00',T0,min(TE,120)); lt=np.log(TE); n=F.go('null',None,None)['chi']
        S=F.go('src0',[[T0,lt+d,u] for d,u in((0,.2),(0,.7),(-.5,.4))],[1,.1,.1]); N=F.go('nbr',[[T0,lt+d,u] for d,u in((0,.2),(0,.7),(-.5,.4))],[1,.1,.1]); D=F.go('dust',[[T0,q,lt+w,lt+w] for q,w in((.4,-.5),(.9,-.5),(.4,.2))],[1,.1,.1,.1])
        o.update(det=n-S['chi'],source=N['chi']-S['chi'],shape=D['chi']-S['chi']); xx=(z.t-S['x'][0])/np.exp(S['x'][1]); o.update(ft=float(np.exp(S['x'][1])),fu=float(abs(S['x'][2])),nin=int((abs(xx)<1).sum()),flat=flat(z,S['x'])); return o
    except Exception as x: o['err']=repr(x)[:80]; return o
if __name__=='__main__':
    dir_,pre,out,N,kind=sys.argv[1:6]; SEED=100003+len(pre); P=periods('dl',pre); fs=sorted(glob.glob(f'dl/x/{dir_}/phot/I/*.dat')); rng=np.random.default_rng(int(sum(map(ord,out)))); fs=[f for f in rng.choice(fs,int(int(N)*1.3),replace=False) if P.get(os.path.basename(f)[:-4])][:int(N)]
    with Pool(2,init) as p: R=list(p.imap_unordered(job,[(f,P[os.path.basename(f)[:-4]],k*7+SEED,kind) for k,f in enumerate(fs)],2))
    json.dump(R,open(out,'w')); print(out,len(R),'err',[r['err'] for r in R if 'err' in r][:3])
