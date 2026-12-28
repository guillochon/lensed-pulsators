# lens-model consequences of a known source distance: optical depth vs D_S, lens distances, implied mass scale, source angular radius
import numpy as np; src=open('py/exprate.py').read(); exec("def rho"+src.split("def rho")[1].split("def tau")[0]); exec("def tau"+src.split("def tau")[2].split("print('checks")[0])
from astropy.coordinates import SkyCoord
S={'14277':('18:08:26.85 -26:40:54.0',7.7,31.71),'29501':('17:47:55.82 -23:48:28.6',10.2,33.24),'15613':('18:12:54.67 -27:01:09.3',29.0,36.48),'23912':('17:38:27.13 -24:30:22.7',25.4,35.98),'04646':('17:56:06.36 -28:15:59.6',np.nan,16.72),'04308':('17:50:45.35 -33:58:01.4',13.2,107.)}
rng=np.random.default_rng(1)
for n,(p,D,te) in S.items():
    c=SkyCoord(p,unit=('hourangle','deg')).galactic; l,b=c.l.wrap_at('180d').deg,c.b.deg
    if not np.isfinite(D): print(n,'l,b',l,b); continue
    s=(np.arange(4000)+.5)/4000*D; lr,br=np.radians(l),np.radians(b); x=8.2-s*np.cos(br)*np.cos(lr); y=s*np.cos(br)*np.sin(lr); z=s*np.sin(br)+.02; R=np.hypot(x,y); w=rho(R,z,x,y)*s*(D-s)/D; w/=w.sum(); q=np.interp([.16,.5,.84],np.cumsum(w),s)
    t8,tD=tau([l],[b],[8.2])[0],tau([l],[b],[D])[0]
    print(n,'l %.1f b %.1f D %.1f'%(l,b,D),'tau(D)=%.2e tau(8.2)=%.2e ratio %.1f'%(tD,t8,tD/t8),'lens dist 16/50/84',q.round(1),'P(lens beyond 8.2)=%.2f'%w[s>8.2].sum(),'P(lens |x|<... within 3 kpc of GC)=%.2f'%w[R<3].sum())
    pr=1/q[1]-1/D; k=8.144
    for vt in(150,250): # transverse velocity at the lens plane, km/s
        rE=vt*te*86400/1.496e8; print('   v=%d: rE %.1f AU, thetaE %.2f mas, M=%.2f Msun'%(vt,rE,rE/q[1],(rE/q[1])**2/(k*pr)))
    print('   theta* = %.2f uas for 5 Rsun'%(5*4.6524e-3/D*1e3), ' z at source %.2f kpc'%(D*np.sin(br)))
for D in(4,6,8,10,15,20,30): print(D,['%.2e'%tau([l],[b],[D])[0] for l,b in((4.7,-4.3),(1,-2),(2,-3))])
