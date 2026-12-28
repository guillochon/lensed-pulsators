import numpy as np,sys,os,glob,json
from scipy.signal import fftconvolve
from multiprocessing import Pool
def periods(D,pre):
    P={}
    for f in glob.glob(D+'/cat/*.dat'):
        b=os.path.basename(f)
        if 'ident' in f or not b.startswith(pre) : continue
        for l in open(f):
            q=l.split()
            if len(q)>3:
                ps=[]
                try: ps=[float(q[3])]
                except: pass
                # multi-mode: later numbers of same format handled by columns
                if 'RRd' in b or 'dsct' in b:
                    for k in range(4,len(q)-1):
                        try:
                            v=float(q[k])
                            if q[k].count('.')==1 and len(q[k].split('.')[1])==8 and 0.01<v<30 and k!=4: ps.append(v)
                        except: pass
                P[q[0]]=ps[:3]
    return P
def A(u): return (u*u+2)/(u*np.sqrt(u*u+4))
TE=np.array([2,3.5,6,10,17,30,50,85,140])
def load(f):
    d=np.loadtxt(f,ndmin=2); d=d[(d[:,2]<0.3)&(d[:,1]<30)]; return d[:,0],d[:,1],d[:,2]
def fourier(t,ps,nh):
    c=[np.ones_like(t)]
    for j,p in enumerate(ps):
        for k in range(1,(nh if j==0 else 3)+1): x=2*np.pi*k*t/p; c+= [np.cos(x),np.sin(x)]
    if len(ps)>1: 
        for s in (1,-1): x=2*np.pi*t*(1/ps[0]+s/ps[1]); c+=[np.cos(x),np.sin(x)]
    return np.array(c).T
def model(t,f,e,ps):
    n=len(t); nh=min(8,max(2,n//25)); X=fourier(t,ps,nh); ok=np.ones(n,bool)
    for _ in range(4):
        w=1/np.hypot(e,0.005*f); c,*_=np.linalg.lstsq(X[ok]*w[ok,None],f[ok]*w[ok],rcond=None)
        r=(f-X@c); s=1.4826*np.median(np.abs(r[ok]))+1e-9; ok=np.abs(r)<4*s
        if ok.sum()<len(c)+20: ok[:]=True;break
    return X@c,X,s
def scan(t,f,e,ps):
    M,_,s=model(t,f,e,ps); M=np.maximum(M,0.2*np.median(M))
    r=f/M-1; sg=np.hypot(e/M,0.004); z=1.4826*np.median(np.abs(r-np.median(r))/sg); r=r-np.median(r); sg=sg*max(z,1)
    day=np.floor(t-t.min()).astype(int); L=day.max()+1
    w=1/sg**2; W=np.bincount(day,w,L); R=np.bincount(day,w*r,L); N=(W>0).astype(float)
    # floor on daily error (correlated)
    R=np.divide(R,W,out=np.zeros(L),where=W>0); dm=R[W>0]; fl=1.4826*np.median(np.abs(dm-np.median(dm)))
    W=np.where(W>0,1/(1/np.maximum(W,1e-9)+(0.7*fl)**2),0)
    R=np.clip(R,-1,60)
    best=(0,);S=np.zeros((len(TE),L));AM=np.zeros_like(S)
    for i,te in enumerate(TE):
        h=int(np.ceil(3*te)); x=np.arange(-h,h+1)/te; T=A(np.hypot(0.5,x))-1; T-=T[0]; T/=T.max()
        a=fftconvolve(W*R,T[::-1],'same') if L>=len(T) else np.convolve(W*R,T[::-1],'full')[h:h+L]
        b=fftconvolve(W,(T**2)[::-1],'same') if L>=len(T) else np.convolve(W,(T**2)[::-1],'full')[h:h+L]
        c=fftconvolve(N,(np.abs(x)<1).astype(float),'same') if L>=len(T) else np.convolve(N,(np.abs(x)<1).astype(float),'full')[h:h+L]
        g=(c>=2.5)&(b>1e-6*W.max()); am=np.where(g,a/np.maximum(b,1e-12),0); S[i]=np.where(g,am*a*np.sign(am),0); AM[i]=am
    i,j=np.unravel_index(S.argmax(),S.shape); mask=np.abs(np.arange(L)-j)>4*TE[i]+20
    sec=S[:,mask].max() if mask.any() else 0
    return dict(d=float(S[i,j]),te=float(TE[i]),t0=float(j+t.min()+.5),amp=float(AM[i,j]),sec=float(sec),neg=float(-S.min()),rms=float(1.4826*np.median(np.abs(r))),n=len(t),span=float(L))
def one(a):
    f,ps,inj=a
    os.environ
    try:
        t,m,e=load(f)
        if len(t)<40 or not ps: return None
        fl=10**(-.4*(m-np.median(m))); er=fl*e*.921; out={}
        if inj is not None:
            rng=np.random.default_rng(inj); te=float(np.exp(rng.normal(np.log(22),.75))); u=float(rng.uniform(.01,1)); t0=float(rng.uniform(t.min(),t.max()))
            mag=A(np.hypot(u,(t-t0)/te)); fl=fl*mag; er=er*np.sqrt(mag); out=dict(ite=te,iu=u,it0=t0)
        out.update(scan(t,fl,er,ps)); out['id']=os.path.basename(f)[:-4]; return out
    except Exception as x: return dict(id=os.path.basename(f)[:-4],err=str(x)[:80])
def init():
    import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x4000)
if __name__=='__main__':
    D,pre,dir_,out,every,inj=sys.argv[1:7]; every=int(every); inj=int(inj)
    P=periods(D,pre); fs=sorted(glob.glob(D+'/x/'+dir_+'/*.dat'))[::every]
    job=[(f,P.get(os.path.basename(f)[:-4]),(k if inj else None)) for k,f in enumerate(fs)]
    with Pool(4,init) as p: R=[r for r in p.imap_unordered(one,job,50) if r]
    json.dump(R,open(out,'w')); er=[r for r in R if 'err' in r]; print(len(fs),len(R),'err',len(er),er[:2])
