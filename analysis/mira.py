# microlensing search in Miras: magnitudes = quasi-periodic Gaussian process (period P and harmonics, finite coherence) + slow trend + event
# usage: mira.py scan|src|nbr|bump  SET  out  maxsec  [N]
import sys,os,glob,json,time,re,numpy as np,warnings; warnings.filterwarnings('ignore'); from multiprocessing import Pool
import celerite2,celerite2.driver as dr; from celerite2 import terms; from scipy.optimize import minimize,least_squares
A=lambda u:(u*u+2)/(u*np.sqrt(u*u+4)); C=2.5/np.log(10)
SETS={'blg':['dl/x/blg_mira/phot_ogle4/I','dl/x/blg_mira3/phot_ogle3/I'],'gd':['dl/x/gd_mira/phot/I']}
CAT={'blg':'dl/cat/blg_Miras.dat','gd':'dl/cat/gd_Miras.dat'}
TE=np.array([4,7,12,20,33,55,90,140.])
def load(st,name):
    T=[]
    for k,d in enumerate(SETS[st]):
        f=f'{d}/{name}.dat'
        if not os.path.exists(f): continue
        x=np.loadtxt(f,ndmin=2); x=x[(x[:,2]<.3)&(x[:,1]<30)]; 
        if len(x)>=15: T.append(np.c_[x[:,:3],np.full(len(x),k)])
    if not T: return None
    x=np.concatenate(T); return x[np.argsort(x[:,0])]
def nightly(x):   # one point per night and survey phase
    k=np.floor(x[:,0]-.5)*10+x[:,3]; o=np.argsort(k,kind='stable'); x=x[o]; k=k[o]; ed=np.r_[0,np.where(np.diff(k))[0]+1]; n=np.diff(np.r_[ed,len(k)]); w=1/(x[:,2]**2+.003**2); s=np.add.reduceat(w,ed)
    y=np.c_[np.add.reduceat(w*x[:,0],ed)/s,np.add.reduceat(w*x[:,1],ed)/s,np.sqrt(1/s),x[ed,3]]; return y[np.argsort(y[:,0])]
def kern(p,P):
    e=np.exp(p); t=e[3]*P; k=terms.SHOTerm(sigma=e[0],rho=P,tau=t)+terms.SHOTerm(sigma=e[1],rho=P/2,tau=t)+terms.SHOTerm(sigma=e[2],rho=P/3,tau=t)+terms.Matern32Term(sigma=e[4],rho=e[5]); return k
LO=np.log([.02,.003,.003,.7,.003,150,.003]); HI=np.log([3,1.5,1.,40,2,4000,.4])
def gpof(p,P,t,s): g=celerite2.GaussianProcess(kern(p,P),mean=0.); g.compute(t,diag=s**2+np.exp(2*p[6])); return g
def hyper(t,y,s,P,keep=None):
    if keep is not None: t,y,s=t[keep],y[keep],s[keep]
    sd=max(np.std(y),.05)
    def nll(p):
        q=np.clip(p,LO,HI)
        try: v=-gpof(q,P,t,s).log_likelihood(y)
        except Exception: return 1e10
        return (v if np.isfinite(v) else 1e10)+50*((p-q)**2).sum()+.5*((q[3]-np.log(5))/1.)**2
    x0=np.log([sd*.9,sd*.3,sd*.15,5,sd*.3,800,.02]); r=minimize(nll,x0,method='L-BFGS-B',bounds=list(zip(LO,HI)),options=dict(maxiter=35,maxfun=400)); return np.clip(r.x,LO,HI)
def white(g,Y):
    o=np.array(Y,order='C',copy=True,dtype=float); one=o.ndim==1; o=o[:,None] if one else o; o=np.ascontiguousarray(o); dr.solve_lower(g._t,g._c,g._U,g._W,o,o); o/=np.sqrt(g._d)[:,None]; return o[:,0] if one else o
def off(x): # one free magnitude zero point per survey phase
    return np.array([(x[:,3]==k).astype(float) for k in np.unique(x[:,3])]).T
def scan(t,g,y,O):
    W=white(g,np.c_[y,O]); Q,_=np.linalg.qr(W[:,1:]); r=W[:,0]-Q@(Q.T@W[:,0]); T0=[];TT=[];S=[];AM=[]; night=np.floor(t-.5)
    for te in TE:
        c=np.arange(t[0]-.3*te,t[-1]+.3*te,te/3); i0,i1=np.searchsorted(t,c-te),np.searchsorted(t,c+te); c=c[(i1-i0)>=4]
        for i in range(0,len(c),256):
            q=c[i:i+256]; u=np.hypot(.4,(t[:,None]-q)/te); B=-C*np.log(A(u)); w=white(g,B); w-=Q@(Q.T@w); d=(w*w).sum(0); a=w.T@r/np.maximum(d,1e-9); good=d>1e-3*len(t)**0; S.append(np.where(good,a*np.abs(a)*d,0)); AM.append(a*C*np.log(A(.4))); T0.append(q); TT.append(np.full(len(q),te))
    if not S: return None
    S,AM,T0,TT=map(np.concatenate,(S,AM,T0,TT)); i=S.argmax(); far=np.abs(T0-T0[i])>3*np.maximum(TT,TT[i])+30
    return dict(d=float(S[i]),t0=float(T0[i]),te=float(TT[i]),amp=float(AM[i]),neg=float(-S.min()),sec=float(S[far].max()) if far.any() else 0.,n=len(t),span=float(np.ptp(t)))
def ok1(r): return r['d']>60 and r['amp']>.12 and r['sec']<.6*r['d'] and r['neg']<.6*r['d']
def tests(t,y,s,P,O,T0,TE_,p0):
    """noise re-fitted outside the event, then -2lnL for: none, lensed Mira, lensed neighbor, smooth bump (two-sided Gaussian in mag)"""
    keep=np.abs(t-T0)>1.5*TE_; p=hyper(t,y,s,P,keep) if keep.sum()>40 else p0; g=gpof(p,P,t,s); gdet=np.log(g._d).sum()
    def chi(y2,s2=None,jac=0.):
        gg=g if s2 is None else gpof(p,P,t,s2); W=white(gg,np.c_[y2,O]); Q,_=np.linalg.qr(W[:,1:]); r=W[:,0]-Q@(Q.T@W[:,0]); return r,(np.log(gg._d).sum()-gdet)-2*jac
    def srcm(x): return y+C*np.log(A(np.maximum(np.hypot(x[2],(t-x[0])/np.exp(np.clip(x[1],0,6.5))),1e-4)))
    def bump(x): d=t-x[0]; w=np.where(d<0,np.exp(np.clip(x[2],0,6)),np.exp(np.clip(x[3],0,6))); return y+x[1]*np.exp(-.5*(d/w)**2)
    f=10**(-.4*y)
    def nbr(x):
        a=np.exp(np.clip(x[3],-9,4))*(A(np.maximum(np.hypot(x[2],(t-x[0])/np.exp(np.clip(x[1],0,6.5))),1e-4))-1); 
        if (a>.95*f).any(): return np.array([1e4*(1+(a/f).max())]),0.
        fm=f-a; k=f/fm; r,l=chi(-C*np.log(fm),np.minimum(s*k,2.),np.log(k).sum()); return r,l
    lt=np.log(TE_); best={}
    def run(fn,sts,sc):
        b=None
        for x0 in sts:
            try: q=least_squares(fn,x0,x_scale=sc,max_nfev=40)
            except Exception: continue
            if b is None or q.cost<b.cost: b=q
        return b
    n=float((chi(y)[0]**2).sum()); st=[[T0,lt+d,u] for d,u in((0,.2),(.2,.7),(-.4,.4))]
    S=run(lambda x:chi(srcm(x))[0],st,[2,.2,.2]); B=run(lambda x:chi(bump(x))[0],[[T0,.4,lt-.4,lt-.4],[T0,.9,lt-.7,lt-.7],[T0,.4,lt+.2,lt+.2]],[2,.2,.2,.2])
    from scipy.optimize import minimize as mn
    def vn(x):
        try: r,l=nbr(x); return float(r@r+l)
        except Exception: return 1e12
    c0=[np.array([S.x[0],S.x[1]+dt,min(max(abs(S.x[2]),.02),.9)*q,lb]) for q in(1.,.4,.12) for lb in(-2.5,-1.3,-.3,.7) for dt in(0.,.3)]; c0=sorted(c0,key=vn)[:4]; dx=np.array([max(.15*np.exp(min(max(S.x[1],0),5)),.3),.25,.15,.5])
    N=min((mn(vn,c,method='Nelder-Mead',options=dict(maxiter=400,xatol=.01,fatol=.1,initial_simplex=np.vstack([c,c+np.diag(dx)]))) for c in c0),key=lambda q:q.fun)
    x=S.x; te=float(np.exp(x[1])); v=(t-x[0])/te; r=chi(srcm(x))[0]; near=np.abs(v)<1.5
    return dict(det=n-2*S.cost,source=float(N.fun-2*S.cost),shape=float(2*B.cost-2*S.cost),gt0=float(x[0]),gte=te,gu0=float(abs(x[2])),nl=int(((v>-1)&(v<=0)).sum()),nr=int(((v>0)&(v<1)).sum()),nin=int(near.sum()),chin=float((r[near]**2).mean()) if near.any() else -1,chi=float((r**2).mean()),fb=float(np.exp(N.x[3])),hp=[float(q) for q in p])
def job(a):
    st,name,P,kind,seed,med=a; o=dict(id=name)
    try:
        x=load(st,name)
        if x is None: return dict(id=name,few=0)
        for k in np.unique(x[:,3]): x[x[:,3]==k,1]-=0
        sat=np.percentile(x[:,1],0)-0.; 
        if kind!='scan':
            rng=np.random.default_rng(seed); t=x[:,0]; te=float(np.exp(rng.normal(np.log(med),.75))); u0=float(rng.uniform(.01,1)); t0=float(rng.uniform(t.min(),t.max())); o.update(ite=te,iu=u0,it0=t0); m=x[:,1].copy(); L=min(sat,11.5)
            if kind=='src': x[:,1]-=C*np.log(A(np.hypot(u0,(t-t0)/te)))
            elif kind=='nbr': x[:,1]=-C*np.log(10**(-.4*m)+10**(-.4*np.median(m))*float(10**rng.uniform(-1,.5))*(A(np.hypot(u0,(t-t0)/te))-1))
            else: am=float(rng.uniform(.1,1.)); w1=float(np.exp(rng.uniform(np.log(8),np.log(120)))); w2=w1*float(np.exp(rng.normal(0,.4))); d=t-t0; x[:,1]-=am*np.exp(-.5*(d/np.where(d<0,w1,w2))**2); o['ite']=max(w1,w2)
            g=10**(.2*(x[:,1]-m)); x[:,2]*=g; x=x[x[:,1]>L]   # brightened points above saturation are lost
        x=nightly(x)
        if len(x)<50: return dict(id=name,few=len(x))
        t,s=x[:,0],np.maximum(x[:,2],.004); y=x[:,1].copy()
        for k in np.unique(x[:,3]): y[x[:,3]==k]-=np.median(y[x[:,3]==k])
        O=off(x); p=hyper(t,y,s,P); g=gpof(p,P,t,s); r=scan(t,g,y,O)
        if r is None: return dict(id=name,few=len(x))
        o['d1']=r['d']
        if r['d']>25 and r['d']>1.25*r['sec']:   # an event inflates the noise fitted to the whole curve: refit without its window and search again
            keep=np.abs(t-r['t0'])>1.5*max(r['te'],6)
            if keep.sum()>40:
                p2=hyper(t,y,s,P,keep); r2=scan(t,gpof(p2,P,t,s),y,O)
                if r2 and abs(r2['t0']-r['t0'])<2*max(r['te'],r2['te'])+5: r,p=r2,p2
        o.update(r); o['ok']=bool(ok1(r)); o['mag']=float(np.median(x[:,1])); o['P']=P
        if kind!='scan': o['ok']=bool(o['ok'] and abs(r['t0']-o['it0'])<max(5,o['ite']))
        if o['ok']: o.update(tests(t,y,s,P,O,r['t0'],r['te'],p))
        return o
    except Exception as e: o['err']=repr(e)[:90]; return o
G=lambda r:'det' in r and r['det']>=100 and r['source']>=25 and r['shape']>=10 and r['nl']+r['nr']>=5
def init():
    import ctypes; k=ctypes.windll.kernel32; k.GetCurrentProcess.restype=ctypes.c_void_p; k.SetPriorityClass.argtypes=[ctypes.c_void_p,ctypes.c_uint32]; assert k.SetPriorityClass(k.GetCurrentProcess(),0x4000)
if __name__=='__main__':
    kind,st,out,mx=sys.argv[1:5]; mx=float(mx); N=int(sys.argv[5]) if len(sys.argv)>5 else 0; nw=int(os.environ.get('NW','5')); t0=time.time(); Pd={}
    for l in open(CAT[st]):
        q=l.split(); 
        if q[3]!='-': Pd[q[0]]=float(q[3])
    R=json.load(open(out)) if os.path.exists(out) and kind=='scan' else []; done={r['id'] for r in R}; ids=[i for i in Pd if i not in done]; rng=np.random.default_rng(3+len(kind))
    if kind!='scan':
        import pandas as pd; z=pd.read_pickle('work/md/rate.pkl').drop_duplicates('id').set_index('id').rate; w=z[ids].values; ids=list(rng.choice(ids,N,replace=False,p=w/w.sum()))
    else:
        ids=list(rng.permutation(ids)); ids=ids[:N] if N else ids
    J=[(st,i,Pd[i],kind,k*11+1,22 if st=='blg' else 45) for k,i in enumerate(ids)]
    with Pool(nw,init) as p:
        for r in p.imap_unordered(job,J,4):
            R.append(r)
            if len(R)%2000==0: json.dump(R,open(out+'.tmp','w')); os.replace(out+'.tmp',out); print(len(R),round(time.time()-t0),'s',flush=True)
            if time.time()-t0>mx: p.terminate(); break
    json.dump(R,open(out,'w')); q=[r for r in R if 'd' in r]; e=[r for r in R if 'err' in r]
    print(kind,st,'N',len(R),'usable',len(q),'err',len(e),[x['err'] for x in e[:2]],'stage1',sum(r['ok'] for r in q),'det',sum(r.get('det',0)>=100 for r in q),'pass',sum(map(G,q)),round(time.time()-t0),'s')
