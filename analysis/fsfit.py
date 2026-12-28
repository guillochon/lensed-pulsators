# finite-source (linear limb darkening) fits for the OGLE-III remarked LPV events
import sys; sys.path.insert(0,'py'); from gp import *; from scan import init; init()
TH=(np.arange(48)+.5)/48*np.pi
def Au(u,r): # uniform disc, Lee et al. 2009 style integral about the lens
    u=np.atleast_1d(u)[:,None]; c=np.cos(TH); s=np.sin(TH); d=r*r-(u*s)**2; q=np.sqrt(np.maximum(d,0)); hi=u*c+q; lo=np.where(u>r,u*c-q,0.); ok=(d>0)&(hi>0); lo=np.maximum(lo,0); F=lambda x:x*np.sqrt(x*x+4)
    return np.where(ok,F(np.maximum(hi,0))-F(lo),0).mean(1)/(r*r)*1.0 if True else 0
def Afs(u,rho,G):
    u=np.asarray(u,float); out=A(np.maximum(u,1e-6)); k=u<6*rho
    if rho<1e-4 or not k.any(): return out
    uk=u[k]
    # more theta resolution near limb for u>rho: use substitution over chord angle
    def disc(r):
        res=np.empty(len(uk)); i=uk<=r
        if i.any(): res[i]=Au(uk[i],r)
        j=~i
        if j.any():
            w=uk[j][:,None]; ph=(np.arange(48)+.5)/48*np.pi/2; sth=(r/w)*np.sin(ph); c=np.sqrt(1-sth**2); q=r*np.cos(ph); hi=w*c+q; lo=np.maximum(w*c-q,0); F=lambda x:x*np.sqrt(x*x+4); jac=(r/w)*np.cos(ph)/c
            res[j]=((F(hi)-F(lo))*jac).mean(1)*(np.pi/2)/np.pi/(r*r)
        return res
    n=12; rr=np.sqrt((np.arange(n)+1)/n)*1.0; mid=np.sqrt((np.arange(n)+.5)/n); I=1-G*(1-1.5*np.sqrt(1-mid**2)); fl=[disc(rho*x)*x*x for x in rr]; tot=fl[0]*I[0]
    for a in range(1,n): tot=tot+(fl[a]-fl[a-1])*I[a]
    out=out.copy(); out[k]=tot/(I.mean()); return out
class FF(Fit):
    G=.45
    def A(f,z,p):
        t0,te,u0=p[0],np.exp(p[1]),p[2]; u=np.hypot((z.t-t0)/te,u0); return Afs(u,np.exp(p[3]),f.G) if len(p)>3 else A(np.maximum(u,1e-6))
def main(i,t0,te,u0):
    s='OGLE-BLG-LPV-'+i; d=np.loadtxt(f'dl/x/lpv8/{s}.dat'); t,m,e=d.T; f=mag(m-np.median(m)); 
    ps=[]
    for c in('OSARGs','SRVs','Miras'):
        for l in open(f'dl/cat/o3lpv_{c}.dat'):
            q=l.split()
            if q[0]==s: ps=[float(x) for x in (q[3::2] if len(q)>5 else q[3:4]) if x!='-']
    z=Set('OGLE_I',t,f,np.maximum(f*e*.921,.002*f),[p for p in ps if p<te*1e9][:3],1); F=FF([z],'18:00:00','-29:00:00',t0,te); lt=np.log(te)
    n=F.go('null',None,None)['chi']; st=[[t0,lt+a,u0*b] for a in(0,-.4) for b in(1,.4,2)]
    P=F.go('src',st,[1,.1,.1]); D=F.go('dust',[[t0,q,lt+w,lt+w] for q in(.5,1.5) for w in(-1,0)],[1,.1,.1,.1]); N=F.go('nbr',st,[1,.1,.1]); x=P['x']
    best=None
    for r in(.01,.03,.1,.3):
        q=F.go('src',[[x[0],x[1],max(abs(x[2])*k,.01),np.log(r)] for k in(1,.5)],[1,.1,.1,.3])
        if q and (best is None or q['chi']<best['chi']): best=q
    y=best['x']; sd=best['sd']; c=P['C'][0][0]; fs,fe=F.fs(best) if False else (c[0]/(c[0]+c[-1]),0)
    c2=best['C'][0][0]
    print(s,'I=%.2f n=%d GP %.4f/%.0fd'%(np.median(m),len(t),z.p[0],z.p[1]),'gain PSPL %.0f nbr %.0f dust %.0f FSPL %.0f | PSPL t0 %.2f tE %.2f u0 %.4f fs %.2f | FSPL t0 %.2f tE %.2f+-%.2f u0 %.4f+-%.4f rho %.4f+-%.4f fs %.3f chi2 %.0f'%(n-P['chi'],n-N['chi'],n-D['chi'],n-best['chi'],x[0],np.exp(x[1]),abs(x[2]),fs,y[0],np.exp(y[1]),np.exp(y[1])*sd[1],abs(y[2]),sd[2],np.exp(y[3]),np.exp(y[3])*sd[3],c2[0]/(c2[0]+c2[-1]),best['chi']),flush=True)
if __name__=='__main__':
    # self-test: uniform disc centred: A=sqrt(1+4/rho^2)
    if sys.argv[1]=='test':
        for r in(.05,.3): print(r,Afs(np.array([1e-9,.5*r,.999*r,1.001*r,3*r,5.9*r]),r,0.),'exact centre',np.sqrt(1+4/r**2),'pt',A(np.array([3*r,5.9*r])))
        rng=np.random.default_rng(0); r=.05; q=np.sqrt(rng.random(2000000))*r; th=rng.random(2000000)*2*np.pi; print('MC',[A(np.hypot(u+q*np.cos(th),q*np.sin(th))).mean() for u in(.5*r,.999*r,1.001*r)])
    else: main(sys.argv[1],*map(float,sys.argv[2:]))
