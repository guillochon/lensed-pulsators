# event rate against source distance with full relative transverse velocities (observer, lens, source), against the constant-speed rate
src=open('py/dstat2.py').read().split("def dist(")[0]; exec(src); exec("def dist("+open('py/dstat2.py').read().split("def dist(")[1].split("ch=lambda")[0])
exec("def rho_d"+open('py/bayes.py').read().split("def rho_d")[1].split("\ndef masses")[0]) if 'def rho_d' in open('py/bayes.py').read() else None
ch=lambda a,m:np.concatenate([rate(l_[i:i+4000],b_[i:i+4000],a[i:i+4000],m) for i in range(0,len(a),4000)])
rng=np.random.default_rng(4); k4=4.74047
def vel(x,y,R,disk,halo,sc=1.):
    n=np.broadcast(x,y).shape; ph=np.arctan2(y,x); N=lambda a:rng.normal(0,1,n)*a*sc
    vr=N(np.where(halo,110,np.where(disk,38,110))); vt=np.where(halo,0,np.where(disk,np.minimum(230.,230*R)-8,60*np.minimum(R,2.)))+N(np.where(halo,110,np.where(disk,27,105))); vz=N(np.where(halo,110,np.where(disk,20,95)))
    return vr*np.cos(ph)-vt*np.sin(ph),vr*np.sin(ph)+vt*np.cos(ph),vz
def proj(v,l,b): vx,vy,vz=v; vx=vx+11.1; vy=vy-245.; vz=vz-7.25; return vx*np.sin(l)+vy*np.cos(l),vx*np.cos(l)*np.sin(b)-vy*np.sin(l)*np.sin(b)+vz*np.cos(b)
def F(l,b,D,N=30000,sgr=None,sc=1.):
    s=rng.random(N)*D; x=8.2-s*np.cos(b)*np.cos(l); y=s*np.cos(b)*np.sin(l); z=s*np.sin(b)+.02; R=np.hypot(x,y); r=rho(R,z,x,y); disk=rng.random(N)<rho_d(R,z)/r; vl=proj(vel(x,y,R,disk,False,sc),l,b)
    X=8.2-D*np.cos(b)*np.cos(l); Y=D*np.cos(b)*np.sin(l); RR=np.hypot(X,Y); far=RR>4; q=np.ones(N); vs=proj(vel(X*q,Y*q,RR*q,False,far,sc),l,b)
    if sgr is not None: vs=(k4*D*sgr[0]*q,k4*D*sgr[1]*q)
    u=np.hypot(vl[0]-s/D*vs[0],vl[1]-s/D*vs[1]); w=r*np.sqrt(s*(D-s)/D); return (w*u).mean()*D,w.mean()*D,(w*u*(s>8.2)).sum()/(w*u).sum(),(w*(s>8.2)).sum()/w.sum()
for n,D0 in(('15613',26.7),('23912',26.8)):
    i=ids.index('OGLE-BLG-RRLYR-'+n); l,b=l_[i],b_[i]; c=SkyCoord(ra=(273.2278 if n=='15613' else 264.613)*u.deg,dec=(-27.0193 if n=='15613' else -24.5063)*u.deg,pm_ra_cosdec=(-2.65 if n=='15613' else -1.7)*u.mas/u.yr,pm_dec=(-1.14 if n=='15613' else -2.1)*u.mas/u.yr).galactic; pm=(c.pm_l_cosb.value,c.pm_b.value)
    for tag,g in(('halo source',None),('measured/assumed motion',pm)):
        A_=F(l,b,D0,150000,g); B_=F(l,b,8.2,150000); print(n,tag,'rate ratio to 8.2 kpc: full velocities %.2f, constant speed %.2f'%(A_[0]/B_[0],A_[1]/B_[1]),'mean speed %.0f vs %.0f km/s'%(A_[0]/A_[1],B_[0]/B_[1]),'lenses beyond 8.2 kpc %.2f vs %.2f'%(A_[2],A_[3]))
# catalogue: velocity factor on a grid of D and sight lines, applied to each star
Dg=np.array([3,5,6.5,8.2,10,12,15,20,27,40.]); L=np.radians([-6,-2,2,6]); B=np.radians([-6,-3.5,-2,2,3.5])
G=np.array([[[(lambda t:t[0]/t[1])(F(l,b,d)) for d in Dg] for b in B] for l in L]); print('mean speed by source distance',dict(zip(Dg,G.mean((0,1)).round(0))))
from scipy.interpolate import RegularGridInterpolator as RI_; f=RI_((L,B,Dg),G,bounds_error=False,fill_value=None); cl=lambda D:np.c_[np.clip(l_,L[0],L[-1]),np.clip(b_,B[0],B[-1]),np.clip(D,3,40)]
z=np.load('work/dstat.npz'); ok=(D>2)&(D<60); v=f(cl(D)); r0=z['r']; r1=r0*v/v[ok].mean()
for t,w in(('constant',r0),('full',r1),('constant x eff',z['re']),('full x eff',z['re']*v)): p=w[ok&(D>20)].sum()/w[ok].sum(); print('%-15s far share %.4f P(>=2 of 4) %.4f'%(t,p,binom.sf(1,4,p)))
T8=f(cl(np.full(len(D),8.2))); base=ch(np.full(len(D),8.2),'rate'); a=ch(D,'rate')/base; es=z['re']/np.maximum(z['r'],1e-30); s2=ok*es
print('expected-count factor from distance: constant %.3f full %.3f (weights equal per star x span x eff)'%((s2*a).sum()/s2.sum(),(s2*a*v/T8).sum()/s2.sum()))
k=lambda p,q:(p/(1-p))/(q/(1-q))
for q in(.0416,.0326):
    o=q/(1-q)*(v*z['r'])[ok&(D>20)].sum()/(v*z['r'])[ok&(D<=20)].sum()/(z['r'][ok&(D>20)].sum()/z['r'][ok&(D<=20)].sum()); p=o/(1+o); print('anchored share %.4f -> %.4f P %.4f -> %.4f'%(q,p,binom.sf(1,4,q),binom.sf(1,4,p)))
