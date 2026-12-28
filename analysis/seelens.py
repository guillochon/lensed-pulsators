# Bayesian lens mass, distance, proper motion for a source of known distance and Gaia DR4 proper motion, given tE (and an I-band limit on lens light)
import numpy as np; src=open('py/exprate.py').read(); exec("def rho"+src.split("def rho")[1].split("def tau")[0])
from astropy.coordinates import SkyCoord; import astropy.units as u
rng=np.random.default_rng(3); N=3000000; k4=4.74047
def rho_d(R,z): return (.060*np.exp(-(R-8.2)/2.6)*np.exp(-np.abs(z)/.3)+.005*np.exp(-(R-8.2)/3.)*np.exp(-np.abs(z)/.9))*np.where(R<2.5,(R/2.5),1)
def masses(n): # present-day: MS (broken power law) + WD, NS, BH (by number; old population, turnoff 1.0 Msun)
    g=np.geomspace(.03,1.,4000); f=np.where(g<.08,(.08/.08)*(g/.08)**-.3,np.where(g<.5,(g/.08)**-1.3,(.5/.08)**-1.3*(g/.5)**-2.3)); c=np.cumsum(f*np.gradient(g)); m=np.interp(rng.random(n)*c[-1],c,g)
    hi=lambda a,b:(.5/.08)**-1.3*.5**2.3/1.3*(a**-1.3-b**-1.3); w=np.array([c[-1],hi(1,8),hi(8,20),hi(20,100)]); t=rng.choice(4,n,p=w/w.sum())
    m=np.where(t==1,rng.normal(.6,.12,n).clip(.4,1.3),np.where(t==2,rng.normal(1.4,.1,n),np.where(t==3,rng.normal(8,2,n).clip(4),m))); return m,t
S={'14277':(272.111875,-26.681667,8.1,.6,31.71,.14,(-3.1068,.0633,-5.5729,.0534),2013.46),'29501':(266.982583,-23.807944,9.6,.9,33.24,.6,(-4.7945,.1602,-6.0086,.1315),2016.55),'15613':(273.227792,-27.01925,26.7,1.5,36.48,.35,(-2.5578,.1557,-1.3117,.1271),2009.35),'23912':(264.613042,-24.506306,26.8,2.5,35.98,.7,(-1.7,1.,-2.1,1.),2018.36)}
MI=lambda m:np.interp(m,[.08,.1,.2,.4,.5,.6,.7,.8,.9,1.],[14.,12.,9.6,8.3,7.7,6.95,6.1,5.35,4.75,4.15]) # approx solar-metallicity main sequence (Pecaut & Mamajek 2013)

_T=[];_H=None
for _l in open('work/mam.txt',errors='replace'):
    if _l.startswith('#SpT') and _H is None: _H=_l[1:].split()
    elif _H and not _l.startswith('#') and len(_l.split())==len(_H): _T.append(_l.split())
def _f(x):
    try: return float(x.strip('.:*'))
    except ValueError: return np.nan
_m=np.array([_f(r[_H.index('Msun')]) for r in _T]); _k=np.array([_f(r[_H.index('M_Ks')]) for r in _T]); _ok=np.isfinite(_m)&np.isfinite(_k)&(_m<1.05); _o=np.argsort(_m[_ok]); MKs=lambda m:np.where(m<.075,99,np.interp(m,_m[_ok][_o],_k[_ok][_o])); print('M_K at .1 .2 .5 .8:',MKs(np.array([.1,.2,.5,.8])))
def run(n,verbose=1):
    ra,de,D0,eD,te,ete,pm,ep=S[n]; c=SkyCoord(ra*u.deg,de*u.deg).galactic; l,b=c.l.wrap_at('180d').rad,c.b.rad
    Ds=rng.normal(D0,eD,N); s=rng.random(N)*Ds; x=8.2-s*np.cos(b)*np.cos(l); y=s*np.cos(b)*np.sin(l); z=s*np.sin(b)+.02; R=np.hypot(x,y); rd=rho_d(R,z); rt=rho(R,z,x,y); disk=rng.random(N)<rd/rt
    # velocities: x toward Sun... use U toward GC, V rotation, W up; Sun (11,12+233,7)
    ph=np.arctan2(y,x) # Galactocentric azimuth from Sun direction
    vr=rng.normal(0,np.where(disk,38,110)); vt=np.where(disk,np.minimum(230.,230*R/1.0)-8,60*np.minimum(R,2.)/1.)+rng.normal(0,np.where(disk,27,105)); vz=rng.normal(0,np.where(disk,20,95))
    # unit vectors in frame X from GC toward Sun, Y toward l=90, Z up; rotation carries Sun toward +Y
    vx=vr*np.cos(ph)-vt*np.sin(ph); vy=vr*np.sin(ph)+vt*np.cos(ph); vx-= -11.1; vy-=245.; vz=vz-7.25
    vl=vx*np.sin(l)+vy*np.cos(l); vb=vx*np.cos(l)*np.sin(b)-vy*np.sin(l)*np.sin(b)+vz*np.cos(b) # line of sight = (-cos b cos l, cos b sin l, sin b)
    ml,mb=vl/k4/s,vb/k4/s
    g=SkyCoord(ra=ra*u.deg,dec=de*u.deg,pm_ra_cosdec=pm[0]*u.mas/u.yr,pm_dec=pm[2]*u.mas/u.yr).galactic; e=np.hypot(np.mean([pm[1],pm[3]]),0); sl,sb=g.pm_l_cosb.value+rng.normal(0,1.3*e,N),g.pm_b.value+rng.normal(0,1.3*e,N)
    mu=np.hypot(ml-sl,mb-sb); M,t=masses(N); pr=1/s-1/Ds; th=np.sqrt(8.144*M*pr); T=th/mu*365.25
    # number density of lenses ~ rho/<M>; rate ~ n s^2 theta_E mu ds ; condition on tE: narrow kernel in ln tE
    w=rt*s*s*th*mu*np.exp(-.5*(np.log(T/te)/.04)**2); w*=Ds # uniform s in (0,Ds)
    if n=='14277': w=w*~((t==0)&(MI(M)+5*np.log10(s*100)+1.55*np.clip(s/3.,0,1)<20.2))
    Ks={'14277':14.6,'29501':14.7,'15613':16.8,'23912':17.0}[n]; AK={'14277':.2,'29501':.3,'15613':.07,'23912':.3}[n]
    K=MKs(M)+5*np.log10(s*100)+AK; K=np.where(t>0,99,K); dK=K-Ks; f=lambda m:(w*m).sum()/w.sum(); ms=t==0; o=np.argsort(np.where(ms,dK,99)); cw=np.cumsum((w*ms)[o]); q=np.interp([.16,.5,.84],cw/cw[-1],dK[o])
    print(n,'source K',Ks,'lens K (stars) %s'%(q+Ks).round(1),'dK',q.round(1),end=' | ')
    for yr in(2027,2030,2035): 
        sep=mu*(yr-ep); print(yr,'P(sep>55mas & dK<3)=%.2f P(sep>80 & dK<5)=%.2f P(sep>25 & dK<6)=%.2f'%(f((sep>55)&(dK<3)),f((sep>80)&(dK<5)),f((sep>25)&(dK<6))),end='; ')
    print()
for n in S: run(n)
