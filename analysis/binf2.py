# two-source and two-lens fits. usage: binf.py {time|src|lens} event [job njob]
import sys; ARG=sys.argv[1:]; mode,ev=ARG[0],ARG[1]; J,NJ=(int(ARG[2]),int(ARG[3])) if len(ARG)>3 else (0,1)
import ctypes; k32=ctypes.windll.kernel32; k32.GetCurrentProcess.restype=ctypes.c_void_p; k32.SetPriorityClass.argtypes=[ctypes.c_void_p,ctypes.c_uint32]; k32.SetPriorityClass(k32.GetCurrentProcess(),0x4000)
sys.path.insert(0,'py'); import gp; gp.FWMAX=5.5
import time,io,contextlib; src=open('py/events.py').read().split("lt=np.log(v['te'])")[0]; sys.argv=['x',ev]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
import VBMicrolensing; vb=VBMicrolensing.VBMicrolensing(); bm=vb.BinaryMag0
def pre(z):
    z.Xw=None; return z
def amp1(z,p): return A(np.maximum(np.hypot((z.t-p[0])/np.exp(p[1]),p[2]),1e-6))
def model(z,p,ex):
    if mode=='lens':
        s,q,al,ox=ex; tau=(z.t-p[0])/np.exp(p[1]); a=A(np.maximum(np.hypot(tau,p[2]),1e-6)); k=np.where(np.abs(tau)<max(4,2*s))[0]; ca,sa=np.cos(al),np.sin(al); x=tau[k]*ca-p[2]*sa+ox; y=tau[k]*sa+p[2]*ca
        # origin at centre of mass for s<1, at primary's shifted centre (total-mass PSPL equivalent) otherwise
        a=a.copy(); a[k]=[min(bm(s,q,float(i),float(j)),60.) for i,j in zip(x,y)]; return z.X*a[:,None]
    a=amp1(z,p); Y=z.X*a[:,None]
    if ex is not None:
        s,pa,q=ex; u=np.hypot((z.t-p[0])/np.exp(p[1])-s*np.cos(pa),p[2]-s*np.sin(pa)); Y[:,0]+=q*A(np.maximum(u,1e-6))
    return Y
def res(p,ex):
    R=[]
    for z in F.S:
        Y=z.wh(np.c_[model(z,p,ex),np.ones(len(z.t))]); G=Y.T@Y; G[np.diag_indices_from(G)]*=1+1e-10; b=Y.T@z.wf
        try: c=np.linalg.solve(G,b)
        except np.linalg.LinAlgError: c=np.linalg.lstsq(Y,z.wf,rcond=None)[0]
        R.append(z.wf-Y@c)
    return np.concatenate(R)
def lm(p,ex,n=3):
    p=np.array(p,float); r=res(p,ex); c=r@r; lam=1e-3; h=np.array([1e-3*np.exp(p[1]),1e-3,1e-3])
    for _ in range(n):
        Jm=np.array([(res(p+np.eye(3)[i]*h[i],ex)-r)/h[i] for i in range(3)]).T; H=Jm.T@Jm; g=Jm.T@r; ok=False
        for _ in range(4):
            d=-np.linalg.solve(H+lam*np.diag(np.diag(H)),g); d=np.clip(d,[-.3*np.exp(p[1]),-.3,-.3],[.3*np.exp(p[1]),.3,.3]); r2=res(p+d,ex); c2=r2@r2
            if c2<c: ok=True; break
            lam*=10
        if not ok: break
        dc=c-c2; p=p+d; r=r2; c=c2; lam/=10
        if dc<.3: break
    return c,p
W=json.load(open(f'work/ev_{ev}_.json')); x0=W['src']['x'][:3]
SG=1. if bm(2.,.1,.2/1.1+.001,.001)>bm(2.,.1,-.2/1.1+.001,.001) else -1.
if __name__=='__main__':
    mm=mode; mode='src'; c0,p0=lm(x0,None,8); mode=mm
    if mode=='lens': # check planetary limit reproduces single lens
        c1,_=lm(p0,(1.0,1e-7,.3,0.),1); 
    print(ev,'n',[len(z.t) for z in F.S],'chi0 %.1f'%c0,p0,'lens check %.1f'%c1 if mode=='lens' else '',flush=True)
    if len(ARG)<=2 or ARG[2]=='t':
        t=time.time(); ex=(1.,.5,.1); print(lm(p0,ex),time.time()-t); sys.exit()
    out=[]
    S_=np.geomspace(.1,5,12) if mode=='src' else np.geomspace(.3,3.3,11)
    grid=[(s,pa,q) for s in S_ for pa in np.arange(16)*np.pi/8 for q in (.01,.03,.1,.3,1.)] if mode=='src' else [(s,q,al) for s in S_ for q in (1e-3,1e-2,.1,.3,1.) for al in np.arange(16)*np.pi/8]
    for g in grid[J::NJ]:
        if mode=='src': c,p=lm(p0,g,8); ox=0.
        else:
            b=None; s,q,al=g; sgn=SG; st=[(0.,p0)]
            if s>.8: st.append((sgn*(q*s/(1+q)-q/(1+q)/s),[p0[0],p0[1]+.5*np.log(1+q),p0[2]/np.sqrt(1+q)]))
            if s>.8 and q>=.1: st.append((-sgn*(s/(1+q)-1/(1+q)/s),[p0[0],p0[1]+.5*np.log((1+q)/q),p0[2]*np.sqrt(q/(1+q))]))
            for o,x in st:
                cc,pp=lm(x,(*g,o),8)
                if b is None or cc<b[0]: b=(cc,pp,o)
            c,p,ox=b
        out.append([*map(float,g),float(c-c0),*map(float,p),float(ox)])
    json.dump(dict(c0=float(c0),p0=list(map(float,p0)),r=out),open(f'work/bin/f_{mode}_{ev}_{J}.json','w')); print('done',len(out),'min dchi %.1f'%min(o[3] for o in out))
