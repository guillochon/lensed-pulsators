import sys; sys.path.insert(0,sys.argv[1]); from fit import *; import warnings; warnings.filterwarnings('ignore')
from astropy.coordinates import get_body_barycentric,SkyCoord; from astropy.time import Time; import astropy.units as u
D=sys.argv[2]; i,d,te0,t00,ra,de=sys.argv[3:9]; te0=float(te0);t00=float(t00); P=periods(D,'blg_')[i][0]
t,m,e=load(f'{D}/x/{d}/{i}.dat'); f=10**(-.4*(m-np.median(m))); er=np.hypot(f*e*.921,.003*f); X=fourier(t-7000,[P],8)
sc=SkyCoord(ra,de,unit=('hourangle','deg')); n=np.array(sc.cartesian.xyz); east=np.array([-np.sin(sc.ra.rad),np.cos(sc.ra.rad),0]); north=np.cross(n,east)
def sun(tt): p=get_body_barycentric('sun',Time(tt+2450000,format='jd')).xyz.to(u.au).value-get_body_barycentric('earth',Time(tt+2450000,format='jd')).xyz.to(u.au).value; return p
s0=sun(np.array([t00]))[:,0]; v0=(sun(np.array([t00+.5]))-sun(np.array([t00-.5])))[:,0]; ds=sun(t)-s0[:,None]-v0[:,None]*(t-t00); dn,de_=north@ds,east@ds
Xp=lambda per: fourier(t-7000,[per],8)
def lin(p,kind,w,ret=False):
    t0,te,u0,per=p[0],np.exp(p[1]),p[2],P+p[3]*1e-6; pn,pe=(p[4],p[5]) if len(p)>4 else (0,0)
    tau=(t-t0)/te+pn*dn+pe*de_; b=u0-pn*de_+pe*dn; a=A(np.hypot(tau,b)); X=Xp(per)
    Y={'src':np.c_[X*a[:,None],np.ones_like(t)],'src0':X*a[:,None],'nbr':np.c_[X,a-1],'puls0':np.c_[X*a[:,None]]}[kind]
    c=np.linalg.lstsq(Y*w[:,None],f*w,rcond=None)[0]; r=(f-Y@c)*w; return (r,c,a) if ret else r
q=least_squares(lin,[t00,np.log(te0),.5,0],args=('src',1/er),loss='soft_l1'); r=lin(q.x,'src',1/er); s=1.4826*np.median(np.abs(r)); 
nr=np.abs(t-q.x[0])<3*te0; base=np.abs(r/s)<4.5; w=1/(er*s)*np.where(base|nr,1,1e-6); print(i,'n',len(t),'scale %.2f'%s,'near pts',nr.sum())
best=None
for kind,pars in (('nbr',0),('src',0),('src0',0),('src0',1),('src',1)):
    B=None
    for us in ((.5,) if not pars else (.5,-.5)):
      for g in ((0,0),) if not pars else ((.1,.1),(-.1,-.1)):
        x0=[q.x[0],q.x[1],us*abs(q.x[2])/.5,q.x[3]]+(list(g) if pars else [])
        try: z=least_squares(lin,x0,args=(kind,w),x_scale=[1,.1,.1,1]+([.1,.1] if pars else []))
        except Exception as x: continue
        if B is None or z.cost<B.cost: B=z
    r,c,a=lin(B.x,kind,w,True); C=np.linalg.pinv(B.jac.T@B.jac); sd=np.sqrt(np.diag(C)); fs=''
    if kind=='src':
        # profile fs
        Fs,Fb=c[0],c[-1]; fs='fs %.3f'%(Fs/(Fs+Fb)); Y=np.c_[Xp(P+B.x[3]*1e-6)*a[:,None],np.ones_like(t)]*w[:,None]
        # full joint jacobian incl. linear params
        jj=np.c_[np.array([(lin(B.x+dx,'src0',w)*0) for dx in np.eye(len(B.x))*0]).T*0 ] if 0 else None
        def full(p): 
            k=len(B.x); t0,te,u0,per=p[0],np.exp(p[1]),p[2],P+p[3]*1e-6; pn,pe=(p[4],p[5]) if k>4 else (0,0); aa=A(np.hypot((t-t0)/te+pn*dn+pe*de_,u0-pn*de_+pe*dn)); return (f-np.c_[Xp(per)*aa[:,None],np.ones_like(t)]@p[k:])*w
        z=least_squares(full,np.r_[B.x,c],max_nfev=8,x_scale=np.r_[[1,.1,.1,1],[.1,.1] if pars else [],np.full(len(c),.05)]); CC=np.linalg.pinv(z.jac.T@z.jac); fs+=' +- %.3f (blend err)'%np.sqrt(CC[-1,-1]); sd=np.sqrt(np.diag(CC))[:len(B.x)]
    print(kind,'par' if pars else '   ','chi2 %.1f (near %.1f)'%((r**2).sum(),(r[nr]**2).sum()),'t0 %.2f tE %.1f+-%.1f u0 %.3f+-%.3f'%(B.x[0],np.exp(B.x[1]),np.exp(B.x[1])*sd[1],B.x[2],sd[2]),('piN %.3f+-%.3f piE %.3f+-%.3f'%(B.x[4],sd[4],B.x[5],sd[5]) if pars else ''),fs,flush=True)
