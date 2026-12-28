# star-by-star probability that >=2 of 4 lensed RR Lyrae stars lie beyond 20 kpc; each star weighted by Galactic-model event rate x time span x efficiency(I, epochs)
import numpy as np,re,json
from scipy.optimize import minimize
from scipy.stats import binom
src=open('py/exprate.py').read(); exec("def rho"+src.split("def rho")[1].split("def tau")[0])
from astropy.coordinates import SkyCoord; import astropy.units as u
pos={}
for l in open('dl/cat/blg_rrlyr_ident.dat'):
    m=re.search(r'(\d\d:\d\d:\d\d\.\d+) +(-?\d\d:\d\d:\d\d\.\d)',l); pos[l.split()[0]]=(m[1],m[2]) if m else None
R=[]
for f,c in(('RRab',0),('RRc',1)):
    for l in open(f'dl/cat/blg_{f}.dat'):
        q=l.split()
        if '-' in q[1:3]: continue
        I,V,P=map(float,q[1:4]); R.append((q[0],I,V,np.log10(P)+.127*c))
ids=[r[0] for r in R]; I,V,lp=np.array([r[1:] for r in R]).T
g=SkyCoord([pos[i][0] for i in ids],[pos[i][1] for i in ids],unit=('hourangle','deg')).galactic; l_=g.l.wrap_at('180d').rad; b_=g.b.rad
def dist(I,V,lp,z=-2.6,RI=1.3): MI=.4711-1.1318*lp+.2053*z; MV=2.288+.8824*z+.1079*z*z; return 10**((I-MI-RI*(V-I-(MV-MI)))/5-2)
D=dist(I,V,lp)
def rate(l,b,D,mode,n=100):
    s=(np.arange(n)+.5)/n*D[:,None]; l,b=l[:,None],b[:,None]; x=8.2-s*np.cos(b)*np.cos(l); y=s*np.cos(b)*np.sin(l); z=s*np.sin(b)+.02; r=rho(np.hypot(x,y),z,x,y); f=s*(D[:,None]-s)/D[:,None]
    if mode=='tau': k=f
    elif mode=='rate': k=np.sqrt(f)                      # constant transverse speed in lens plane
    else: k=np.sqrt(f)*np.where(np.hypot(x,y)<3,1,.6)   # slower disk lenses
    return (r*k).sum(1)*D/n
ch=lambda a,m:np.concatenate([rate(l_[i:i+4000],b_[i:i+4000],a[i:i+4000],m) for i in range(0,len(a),4000)])
# efficiency vs I and number of epochs, logistic fit to injected events (rules 1-3)
S={k:{r['id']:(r['span'],r['n']) for r in json.load(open(f'work/{f}.json')) if 'span' in r} for k,f in(('o3','scan_o3rr'),('o4','scan_rr'))}
Id=dict(zip(ids,I)); eff={}
for k in('o3','o4'):
    J=[r for r in json.load(open(f'work/ip_{k}_src.json')) if r['id'] in Id]; y=np.array([r.get('det',0)>=100 and r['source']>=25 and r['shape']>=10 for r in J],float); X=np.c_[np.ones(len(J)),[Id[r['id']]-17 for r in J],[np.log(r['n']/200) for r in J]]
    q=minimize(lambda w:np.logaddexp(0,-(2*y-1)*(X@w)).sum()+.05*w@w,np.zeros(3)); eff[k]=q.x; print(k,'efficiency logit coefficients (const, I-17, ln n/200)',q.x.round(2),'+-',np.sqrt(np.diag(q.hess_inv)).round(2),'N',len(J),'at I=16,18,19.3, n=300:',[round(float(1/(1+np.exp(-(q.x@[1,i-17,np.log(1.5)])))),2) for i in(16,18,19.3)])
span=np.zeros(len(ids)); es=np.zeros(len(ids))
for k in S:
    sp=np.array([S[k].get(i,(0,1)) for i in ids],float); e=1/(1+np.exp(-(np.c_[np.ones(len(ids)),I-17,np.log(np.maximum(sp[:,1],1)/200)]@eff[k]))); span+=sp[:,0]; es+=sp[:,0]*e
print('stars with distances',len(ids),'with light curves',(span>0).sum()); far=lambda w,D,c:w[D>c].sum()/w.sum(); p2=lambda f:binom.sf(1,4,f); pd=lambda f:binom.sf(1,3,f)
def line(t,w,D,c=20): f=far(w,D,c); print('%-58s far share %.4f  P(>=2 of 4) %.4f  P(>=1 of 4) %.3f  E[n far of 4] %.2f'%(t,f,p2(f),1-(1-f)**4,4*f)); return f
r1=ch(D,'rate'); r2=ch(D,'tau'); r3=ch(D,'x'); ok=(D>2)&(D<60)
line('equal rate per star',ok*1.,D); line('equal rate x span x efficiency',ok*es,D)
for nm,r in(('optical depth',r2),('event rate',r1),('event rate, slower disk',r3)): line(nm,ok*r,D); line(nm+' x span',ok*r*span,D); line(nm+' x span x efficiency',ok*r*es,D)
for c in(18,22,24): line(f'event rate x span x eff, limit {c} kpc',ok*r1*es,D,c); line(f'event rate x span, limit {c} kpc',ok*r1*span,D,c)
for z,RI in((-2.3,1.1),(-2.3,1.5),(-2.9,1.1),(-2.9,1.5)): d=dist(I,V,lp,z,RI); r=ch(d,'rate'); k=(d>2)&(d<60); line(f'distances logZ={z}, R_I={RI}: rate x span x eff',k*r*es,d); line(f'   rate x span',k*r*span,d)
# remove spurious far stars: keep far stars also behind reddening/colour cut |residual|? use density: subtract nothing, but test stars with good colours only
for s in('14277','15613','29501','23912'): i=ids.index('OGLE-BLG-RRLYR-'+s); i0=np.array([i]); d0=np.array([8.2]); print(s,'D %.1f'%D[i],'rate/tau relative to 8.2 kpc same direction: %.2f %.2f'%(r1[i]/rate(l_[i0],b_[i0],d0,'rate')[0],r2[i]/rate(l_[i0],b_[i0],d0,'tau')[0]),'eff-weighted span/span %.2f'%(es[i]/max(span[i],1)))
# anchor: measured field rate (Mroz 2019) for a star at 8.2 kpc, times model ratio rate(D)/rate(8.2)
T=[q.split() for q in open('dl/ev/maps_table7.dat') if not q.startswith('#')]; T=[q for q in T if len(q)>=8]; L=np.array([float(q[1]) for q in T]);B=np.array([float(q[2]) for q in T]);G=np.array([float(q[5]) for q in T])*1e-6
gd=G>0; cf=np.linalg.lstsq(np.c_[np.ones(gd.sum()),np.abs(B[gd]),np.abs(L[gd]-.5)],np.log(G[gd]),rcond=None)[0]
ld,bd=np.degrees(l_),np.degrees(b_); jm=np.array([np.hypot(ld[i:i+4000,None]-L,bd[i:i+4000,None]-B).argmin(1) for i in range(0,1)][0]) if 0 else None
dm=[];jj=[]
for i in range(0,len(ld),4000): q=np.hypot(ld[i:i+4000,None]-L,bd[i:i+4000,None]-B); dm.append(q.min(1)); jj.append(q.argmin(1))
dm=np.concatenate(dm);jj=np.concatenate(jj); g0=np.where(dm<1,G[jj],np.exp(cf[0]+cf[1]*abs(bd)+cf[2]*abs(ld-.5)))
e8=np.full(len(D),8.2); print('--- anchored to measured field rates'); line('field rate, no distance term (old), x span',ok*g0*span,D)
for nm,m in(('optical depth','tau'),('event rate','rate')):
    a=g0*ch(D,m)/ch(e8,m); line(nm+' x span',ok*a*span,D); line(nm+' x span x efficiency',ok*a*es,D)
    if m=='rate':
        N=(ok*a*es/365.25).sum(); print('  expected accepted events: distance-dependent %.2f, no distance term %.2f, beyond 20 kpc %.3f'%(N,(ok*g0*es/365.25).sum(),(a*es/365.25)[ok&(D>20)].sum()),'raw per yr %.2f'%(a[ok].sum()))
        for c in(18,22,24): line(f'  limit {c}',ok*a*span,D,c)
        w=ok*a*span; far=ok&(D>20); south=(bd<0)&far; print('  share of far weight at 22-32 kpc %.2f'%(w[(D>22)&(D<32)&ok].sum()/w[far].sum()),'south %.2f'%(w[south].sum()/w[far].sum()))
np.savez('work/dstat.npz',D=D,r=r1*span*ok,re=r1*es*ok)
