# first-stage search of ZTF / ASAS-SN curves: same templates and cuts as scan.py/sel.py, with band and camera terms
import sys; sys.path.insert(0,'py')
from scan import *; from sel import ok; import pickle,time,pandas as pd,warnings; warnings.filterwarnings('ignore')
def tail(t,r,sg):
    day=np.floor(t-t.min()).astype(int); L=day.max()+1
    w=1/sg**2; W=np.bincount(day,w,L); R=np.bincount(day,w*r,L); N=(W>0).astype(float)
    R=np.divide(R,W,out=np.zeros(L),where=W>0); dm=R[W>0]; fl=1.4826*np.median(np.abs(dm-np.median(dm)))
    W=np.where(W>0,1/(1/np.maximum(W,1e-9)+(0.7*fl)**2),0); R=np.clip(R,-1,60)
    S=np.zeros((len(TE),L));AM=np.zeros_like(S)
    for i,te in enumerate(TE):
        h=int(np.ceil(3*te)); x=np.arange(-h,h+1)/te; T=A(np.hypot(0.5,x))-1; T-=T[0]; T/=T.max()
        cv=(lambda a,b: fftconvolve(a,b,'same')) if L>=len(T) else (lambda a,b: np.convolve(a,b,'full')[h:h+L])
        a=cv(W*R,T[::-1]); b=cv(W,(T**2)[::-1]); c=cv(N,(np.abs(x)<1).astype(float))
        g=(c>=2.5)&(b>1e-6*W.max()); am=np.where(g,a/np.maximum(b,1e-12),0); S[i]=np.where(g,am*a*np.sign(am),0); AM[i]=am
    i,j=np.unravel_index(S.argmax(),S.shape); mask=np.abs(np.arange(L)-j)>4*TE[i]+20; sec=S[:,mask].max() if mask.any() else 0
    return dict(d=float(S[i,j]),te=float(TE[i]),t0=float(j+t.min()+.5),amp=float(AM[i,j]),sec=float(sec),neg=float(-S.min()),rms=float(1.4826*np.median(np.abs(r))),n=len(t),span=float(L))
def prep(a):
    """flux per camera on a common relative scale; drops cameras with <15 points; returns t,f,e,band,cam"""
    t,m,e,c,b=a['t'],a['m'],a['e'],a['cam'],a['b']; k=(e<.3)&(b!='zi'); t,m,e,c,b=t[k],m[k],e[k],c[k],b[k]; f=np.zeros_like(m); g=np.zeros(len(m),bool)
    for q in np.unique(c):
        s=c==q
        if s.sum()>=15: f[s]=10**(-.4*(m[s]-np.median(m[s]))); g|=s
    if (b=='g').any() or (b=='V').any():   # ASAS-SN: median of the dithered exposures of one visit
        t,f,e,c,b=t[g],f[g],m[g]*0+e[g]*.921*f[g],c[g],b[g]; _,ci=np.unique(c,return_inverse=True); key=ci*10**7+np.floor(t/.02).astype(np.int64); o=np.argsort(key,kind='stable'); key=key[o]; ed=np.r_[0,np.where(np.diff(key))[0]+1,len(key)]
        q=[(np.median(t[o[i:j]]),np.median(f[o[i:j]]),np.sqrt(np.mean(e[o[i:j]]**2)/(j-i))*(1.25 if j-i>1 else 1),b[o[i]],c[o[i]]) for i,j in zip(ed[:-1],ed[1:])]
        q=[np.array(x) for x in zip(*q)] if q else [t,f,e,b,c]; o=np.argsort(q[0]); return [x[o] for x in q]
    o=np.argsort(t[g]); return [x[g][o] for x in (t,f,f*e*.921,b,c)]
def refine(t,f,e,b,P):
    T=np.ptp(t); q=max(np.unique(b),key=lambda x:(b==x).sum()); s=b==q; t,f=t[s],f[s]; w=1/np.hypot(e[s],.03); best=(1e99,P)
    k=np.abs(f-np.median(f))<6*1.4826*np.median(np.abs(f-np.median(f)))+.05
    for x in np.linspace(-1.2,1.2,49):
        p=1/(1/P+x/T/2); X=fourier(t[k],[p],3)*w[k,None]; y=f[k]*w[k]; c=np.linalg.solve(X.T@X+1e-9*np.eye(X.shape[1]),X.T@y); r=((y-X@c)**2).sum()
        if r<best[0]: best=(r,p)
    return best[1]
def resid(t,f,e,b,c,P):
    r=np.zeros_like(f); sg=np.ones_like(f); g=np.zeros(len(f),bool)
    for q in np.unique(b):
        s=b==q
        if s.sum()<40: continue
        nh=min(8,max(2,int(s.sum())//25)); cs=np.unique(c[s]); X=fourier(t[s],[P],nh); 
        if len(cs)>1: X=np.c_[X,np.array([(c[s]==x).astype(float) for x in cs[1:]]).T]
        y,ee=f[s],e[s]; k=np.ones(len(y),bool)
        for _ in range(4):
            w=1/np.hypot(ee,.005*y); co=np.linalg.lstsq(X[k]*w[k,None],y[k]*w[k],rcond=None)[0]; rr=y-X@co; z=1.4826*np.median(np.abs(rr[k]))+1e-9; k=np.abs(rr)<4*z
            if k.sum()<X.shape[1]+20: k[:]=True;break
        M=X@co; M=np.maximum(M,.2*np.median(M)); u=y/M-1
        for x in cs: h=c[s]==x; u[h]-=np.median(u[h])
        v=np.hypot(ee/M,.004); z=1.4826*np.median(np.abs(u)/v); r[s]=u; sg[s]=v*max(z,1); g|=s
    return r,sg,g
def inject(t,f,e,seed,med,kind='src',fr=1.,span=None):
    rng=np.random.default_rng(seed); te=float(np.exp(rng.normal(np.log(med),.75))); u=float(rng.uniform(.01,1)); t0=float(rng.uniform(t.min(),t.max())); return te,u,t0,A(np.hypot(u,(t-t0)/te))
def one2(x):
    tg,a,P,seed,med=x
    try:
        t,f,e,b,c=prep(a)
        if len(t)<60 or not np.isfinite(P): return dict(id=tg,few=len(t))
        o=dict(id=tg)
        if seed is not None: te,u,t0,m=inject(t,f,e,seed,med); f=f*m; e=e*np.sqrt(m); o.update(ite=te,iu=u,it0=t0)
        P=refine(t,f,e,b,P); r,sg,g=resid(t,f,e,b,c,P)
        if g.sum()<60: return dict(id=tg,few=int(g.sum()))
        o.update(tail(t[g],r[g],sg[g])); o['P']=P; o['ok']=bool(ok(o)); return o
    except Exception as x_: return dict(id=tg,err=str(x_)[:80])
if __name__=='__main__':
    sv,mode=sys.argv[1],sys.argv[2]; z=pd.read_pickle('work/ext/rate.pkl'); z=z[z.survey==sv].drop_duplicates('target').set_index('target'); t0=time.time(); R=[]
    OUT=f'work/ext/{sv}_{mode}.json'; R=json.load(open(OUT)) if mode=='scan' and os.path.exists(OUT) else []; done={r['id'] for r in R}
    with Pool(5,init) as p:
        for fn in sorted(glob.glob(f'work/ext/{sv}/lc_*.pkl')):
            if time.time()-t0>float(sys.argv[3]): break
            try: B=pickle.load(open(fn,'rb'))
            except Exception: continue
            J=[(k,v,z.period_days[k],None if mode=='scan' else 1000*i+len(R),22 if min(z.l[k],360-z.l[k])<10 else 45) for i,(k,v) in enumerate(B.items()) if mode!='scan' or k not in done]
            if mode!='scan': J=J[::max(1,int(sys.argv[4]))]
            R+=[r for r in p.imap_unordered(one2,J,4)]
    json.dump(R,open(OUT,'w')); G=[r for r in R if 'd' in r]; S=[r for r in G if r['ok']]
    print(sv,mode,len(R),'usable',len(G),'few',sum('few' in r for r in R),'err',sum('err' in r for r in R),[r['err'] for r in R if 'err' in r][:2],'pass',len(S),round(time.time()-t0),'s')
    if mode!='scan': print('recovered',np.mean([r['ok'] and abs(r['t0']-r['it0'])<max(5,r['ite']) for r in G]))
    else:
        for r in sorted(S,key=lambda r:-r['d'])[:40]: print('  ',r['id'],*(f"{k}={r[k]:.4g}" for k in ('d','te','t0','amp','sec','neg','rms','n')),z.star_class[r['id']],round(float(z.b[r['id']]),1))
