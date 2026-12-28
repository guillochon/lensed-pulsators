# Correlated-noise point-lens fits. Models share a frozen noise model fitted outside the event.
import sys; sys.path.insert(0,'py'); from scan import *; import celerite2; from celerite2 import terms; from scipy.optimize import least_squares,minimize
import warnings; warnings.filterwarnings('ignore')
from astropy.coordinates import get_body_barycentric,SkyCoord; from astropy.time import Time; import astropy.units as u
FWMAX=7.5
def mag(x): return 10**(-.4*x)
def earth(ra,de,t,t0):
    sc=SkyCoord(ra,de,unit=('hourangle','deg')); n=np.array(sc.cartesian.xyz); e=np.array([-np.sin(sc.ra.rad),np.cos(sc.ra.rad),0]); no=np.cross(n,e)
    s=lambda tt: -(get_body_barycentric('earth',Time(np.atleast_1d(tt)+2450000,format='jd')).xyz.to(u.au).value-get_body_barycentric('sun',Time(np.atleast_1d(tt)+2450000,format='jd')).xyz.to(u.au).value)
    d=s(t)-s(t0)-(s(t0+.5)-s(t0-.5))*(t-t0); return no@d,e@d
class Set:
    """one band/site: basis matrix X (pulsation), flux f, err s"""
    def __init__(z,name,t,f,s,P,nh,offset=False,extra=None):
        o=np.argsort(t); z.name,z.t,z.f,z.s=name,t[o],f[o],s[o]; X=fourier(z.t-7000,P,nh); z.offset=offset
        if extra is not None: X=np.c_[X,extra(z.t-7000,X)]
        z.X=X
    def noise(z,t0,te,borrow=None):
        for m in (3,2,1.5):
            k=np.abs(z.t-t0)>m*te; z.nk='baseline>%gtE'%m
            if k.sum()>=max(30,z.X.shape[1]+12): break
        else: z.nk='borrowed'
        if z.nk=='borrowed' or borrow is not None:
            z.nk='borrowed'; z.p=np.array(borrow if borrow is not None else [1e-4,20,1.4,1e-4]); z.bad=np.zeros(len(z.t),bool)
            z.gp=celerite2.GaussianProcess(terms.Matern32Term(sigma=z.p[0],rho=z.p[1]),mean=0.); z.gp.compute(z.t,diag=(z.p[2]*z.s)**2+z.p[3]**2); z.wf=z.wh(z.f); return
        t,f,s,X=z.t[k],z.f[k],z.s[k],z.X[k]; w=1/s; g=np.ones(len(t),bool)
        for _ in range(4):
            c=np.linalg.lstsq(X[g]*w[g,None],f[g]*w[g],rcond=None)[0]; r=f-X@c; q=1.4826*np.median(np.abs(r*w)); g=np.abs(r*w)<4.5*q
        t,r,s=t[g],r[g],s[g]
        def nll(p):
            sg,rho,a,j=np.exp(p)
            try: gp=celerite2.GaussianProcess(terms.Matern32Term(sigma=sg,rho=rho),mean=0.); gp.compute(t,diag=(a*s)**2+j**2); v=-gp.log_likelihood(r)
            except Exception: return 1e15
            return v+.5*((np.log(rho)-np.log(20))/1.5)**2 if np.isfinite(v) else 1e15
        sd=np.std(r); b=min((minimize(nll,[np.log(sd*x),np.log(rh),0.2,np.log(sd*.3)],method='Nelder-Mead',options=dict(maxiter=500,xatol=.02,fatol=.05)) for x,rh in ((.4,30),(.4,2))),key=lambda q:q.fun)
        z.p=np.exp(b.x); z.gp=celerite2.GaussianProcess(terms.Matern32Term(sigma=z.p[0],rho=z.p[1]),mean=0.); 
        z.bad=np.zeros(len(z.t),bool); ii=np.where(k)[0]; z.bad[ii[~g]]=True
        d=(z.p[2]*z.s)**2+z.p[3]**2; d[z.bad]=1e6; z.gp.compute(z.t,diag=d); z.wf=z.wh(z.f)
    def wh(z,y):  # whitening  L^-1 y / sqrt(D)
        y=np.asarray(y,float); one=y.ndim==1; Y=y[:,None] if one else y
        W=z.gp._do_solve if False else None
        import celerite2.driver as dr
        o=np.array(Y,order='C',copy=True); o=dr.solve_lower(z.gp._t,z.gp._c,z.gp._U,z.gp._W,o,o); o=o/np.sqrt(z.gp._d)[:,None]; return o[:,0] if one else o
class Fit:
    def __init__(f,sets,ra,de,t0,te):
        f.S=sets; f.t0,f.te=t0,te
        for z in sets: z.noise(t0,te); z.dn,z.de=earth(ra,de,z.t,t0)
        good=[z for z in sets if z.nk!='borrowed']
        for z in sets:
            if z.nk=='borrowed' and good:
                g=max(good,key=lambda q:len(q.t)); r=np.median(z.s)/np.median(g.s); z.noise(t0,te,borrow=[g.p[0]*r,g.p[1],g.p[2],g.p[3]*r])
    def A(f,z,p):
        t0,te,u0=p[0],np.exp(p[1]),p[2]; pn,pe=(p[3],p[4]) if len(p)>3 else (0,0); return A(np.maximum(np.hypot((z.t-t0)/te+pn*z.dn+pe*z.de,u0-pn*z.de+pe*z.dn),1e-6))
    def Y(f,z,p,kind):
        if kind=='null': Y=z.X
        elif kind=='dust': # two-sided gaussian in magnitude, same in all bands up to factor k (p[4]) for V
            x=z.t-p[0]; w=np.where(x<0,np.exp(p[2]),np.exp(p[3])); a=mag(-p[1]*(1.8 if 'V' in z.name.split('_')[-1] else 1)*np.exp(-.5*(x/w)**2)); Y=z.X*a[:,None]
        else:
            a=f.A(z,p)
            if kind=='src0': Y=z.X*a[:,None]
            elif kind=='src': Y=np.c_[z.X*a[:,None],a*0+1]
            elif kind=='nbr': Y=np.c_[z.X,a-1]
        if z.offset and kind!='src': Y=np.c_[Y,np.ones(len(z.t))]
        if z.offset and kind=='nbr': pass
        return Y
    def res(f,p,kind,full=False):
        R=[];C=[]
        for z in f.S:
            Y=z.wh(f.Y(z,p,kind)); c,*_=np.linalg.lstsq(Y,z.wf,rcond=None); R.append(z.wf-Y@c); C.append((c,Y))
        return (np.concatenate(R),C) if full else np.concatenate(R)
    def go(f,kind,starts,scale):
        if kind=='null': r,C=f.res([],kind,True); return dict(chi=float(r@r),x=[],C=C,sd=[])
        b=None
        for x0 in starts:
            try: q=least_squares(f.res,x0,args=(kind,),x_scale=scale,max_nfev=80)
            except Exception: continue
            if b is None or q.cost<b.cost: b=q
        if b is None: return None
        r,C=f.res(b.x,kind,True); return dict(chi=float(r@r),x=b.x,C=C,sd=np.sqrt(np.abs(np.diag(np.linalg.pinv(b.jac.T@b.jac)))))
    def fs(f,b,i=0):  # source share with full covariance for set i (OGLE flux scale)
        z=f.S[i]; k=len(b['x']); c=b['C'][i][0]
        J=np.zeros((len(z.t),k+len(c))); J[:,k:]=b['C'][i][1]
        for j in range(k):
            h=np.zeros(k); h[j]=1e-4*max(1,abs(b['x'][j])); J[:,j]=(z.wh(f.Y(z,b['x']+h,'src')@c)-z.wh(f.Y(z,b['x']-h,'src')@c))/(2*h[j])
        V=np.linalg.pinv(J.T@J); F=c[0]+c[-1]; g=np.zeros(k+len(c)); g[k]=c[-1]/F**2; g[-1]=-c[0]/F**2; return c[0]/F,float(np.sqrt(g@V@g))
def ogle(star,d,b,P,nh,extra=None,cut=None):
    t,m,e=load(f'dl/x/{d}/phot/{b}/{star}.dat'); f=mag(m-np.median(m)); return Set('OGLE_'+b,t,f,np.maximum(f*e*.921,.002*f),P,nh,extra=extra)
def kmt(k,P,nh,band='I',year2=False):
    out=[]
    for fn in sorted(glob.glob(f'dl/kmt/{k}/*_{band}.pysis')):
        d=np.genfromtxt(fn,comments='#',usecols=(0,1,2,5)); t=d[:,0]; t=np.where(t>2400000,t-2450000,t); g=(d[:,3]>0)&(d[:,3]<FWMAX)&(d[:,2]>0)&(d[:,2]<4*np.nanmedian(d[:,2]))&np.isfinite(d[:,1]); 
        if g.sum()>nh*2+12: q=np.nanmedian(d[g,2])*50; out.append(Set(os.path.basename(fn)[:6]+'_'+band,t[g],-d[g,1]/q,d[g,2]/q,P,nh,offset=True))
    return out
def moa(f,P,nh,extra=None):
    H=None; R=[]
    for l in open(f'dl/moa/lc/{f}.ipac'):
        if l[0]=='\\': continue
        if l[0]=='|':
            if H is None: H=[x.strip() for x in l.strip().strip('|').split('|')]
            continue
        R.append(l.split())
    c=lambda n:np.array([float(r[H.index(n)]) for r in R]); t,y,e,ch,npx=c('HJD'),c('flux'),c('flux_err'),c('chisq'),c('npix'); k=np.isfinite(y)&(e>0)&(e<3*np.nanmedian(e)); q=np.nanmedian(e[k])*30
    return Set('MOA_R',t[k],y[k]/q,e[k]/q,P,nh,offset=True,extra=extra)
