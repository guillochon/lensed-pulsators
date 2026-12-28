# ATLAS difference flux against the KMTNet lens model (t0, tE, u0 fixed): F = fs (A-1) + const per chip-season; scatter-based errors
import numpy as np
from scipy.special import erf
def A(u): return (u*u+2)/(u*np.sqrt(u*u+4))
for n,t0,te,u0 in(('DSCT-04646',60441.7-.5+0,16.72,.117),('RRLYR-29501',57601.7-.5,33.24,.564),('RRLYR-23912',58249.05-.5,35.98,.322)):
    L=[l.split() for l in open(f'dl/ext/known/atlas_{n}.txt')]; H=[h.strip('#') for h in L[0]]; R=[r for r in L[1:] if len(r)==len(H)]; g=lambda k:np.array([float(r[H.index(k)]) for r in R]); t,u,d,c=g('MJD'),g('uJy'),g('duJy'),g('chi/N'); F=np.array([r[H.index('F')] for r in R])
    for b in 'co':
        k=(F==b)&(d<120)&(c<5)&(abs(t-t0)<250); T=np.floor(t[k]); N=[]
        for q in np.unique(T): s=T==q; N.append((t[k][s].mean(),np.median(u[k][s]),1.25*np.sqrt((d[k][s]**2).mean()/s.sum()),s.sum()))
        N=np.array(N); m=A(np.hypot(u0,(N[:,0]-t0)/te))-1; out=abs(N[:,0]-t0)>3*te; sc=1.48*np.median(abs(N[out,1]-np.median(N[out,1]))/N[out,2]); w=1/(N[:,2]*max(sc,1)); X=np.c_[m,np.ones(len(m))]; y=N[:,1]; ok=np.ones(len(y),bool)
        for _ in range(3): co=np.linalg.lstsq(X[ok]*w[ok,None],y[ok]*w[ok],rcond=None)[0]; r=(y-X@co)*w; ok=abs(r)<5
        V=np.linalg.inv((X[ok]*w[ok,None]).T@(X[ok]*w[ok,None])); ch=(r[ok]**2).sum(); y0=y[ok]*w[ok]; c0=np.average(y[ok],weights=w[ok]**2); print(n,b,'nights',len(N),'in event',int((abs(N[:,0]-t0)<te).sum()),'scale %.2f'%sc,'fs=%.1f+-%.1f uJy'%(co[0],V[0,0]**.5),'mag %.2f'%(23.9-2.5*np.log10(max(co[0],1e-3))),'chi2 %.0f/%d'%(ch,ok.sum()),'dchi2 lens %.0f'%((((y[ok]-c0)*w[ok])**2).sum()-ch),'max model A %.1f'%(m.max()+1), 'dropped',(~ok).sum())
