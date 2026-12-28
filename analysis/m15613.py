import sys; sys.path.insert(0,'py'); from scan import *
def moa(f):
    H=None; R=[]
    for l in open(f):
        if l[0]=='\\': continue
        if l[0]=='|':
            if H is None: H=[x.strip() for x in l.strip().strip('|').split('|')]
            continue
        R.append(l.split())
    g=lambda n:np.array([float(r[H.index(n)]) if r[H.index(n)]!='null' else np.nan for r in R]); return g('HJD'),g('flux'),g('cor_flux'),g('flux_err'),g('fwhm'),None,H
if __name__=='__main__':
    for f,P,t0,te,u0 in (('gb17-R-9-2-14778',.71021890,4950.17,40.18,.0798),('gb14-R-10-0-1',.28249177,6425.4,31.7,.42)):
        t,fl,cf,e,s,inc,H=moa(f'dl/moa/lc/{f}.ipac'); t=np.where(t>2.4e6,t-2450000,t); y=fl; k=np.isfinite(y)&(e>0)&(e<4*np.nanmedian(e)); t,y,e=t[k],y[k],e[k]; print(f,len(t),'med err',np.median(e))
        a=A(np.hypot(u0,(t-t0)/te)); b=np.abs(t-t0)>4*te
        best=(1e99,)
        for dP in np.linspace(-8e-5,8e-5,641):
            X=fourier(t[b]-5000,[P+dP],4); r=y[b]-X@np.linalg.lstsq(X/e[b,None],y[b]/e[b],rcond=None)[0]; q=np.median(np.abs(r)/e[b])
            if q<best[0]: best=(q,P+dP)
        P=best[1]; print('period',P,'resid MAD/err %.2f'%(1.48*best[0]))
        X=fourier(t-5000,[P],6); c=np.linalg.lstsq(X[b]/e[b,None],y[b]/e[b],rcond=None)[0]; r=y-X@c; sc=1.48*np.median(np.abs(r[b]/e[b])); amp=np.ptp(X@c); print('baseline pulsation p2p',amp,'err scale',sc)
        for z in (1,2):
            for lo,hi in ((-3,-1),(-1,-.5),(-.5,-.2),(-.2,.2),(.2,.5),(.5,1),(1,3)):
                k=((t-t0)/te>lo)&((t-t0)/te<hi)
                if z==1: print('  n in phase window',lo,hi,k.sum(),'A med %.2f'%np.median(a[k]) if k.sum() else '')
        g=np.abs(t-t0)<6*te; g|=b; w=1/np.hypot(e*sc,.01*np.abs(y-np.median(y[b]))+.1*0)
        for kd,Y in (('null',X),('src',np.c_[X*a[:,None],a*0+1]),('nbr',np.c_[X,a])):
            q=np.linalg.lstsq(Y*w[:,None],y*w,rcond=None)[0]; print(kd,'chi2 %.0f'%(((y-Y@q)*w)**2).sum(),'n',len(t))
