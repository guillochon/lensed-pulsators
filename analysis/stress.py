# RRLYR-15613: subsets of the light curve, noise models, distance assumptions
import sys,io,contextlib; sys.argv=['x','15613']; src=open('py/events.py').read().split("lt=np.log(v['te'])")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
z0=F.S[0]; t0,te=4950.08,36.48; import copy
def run(tag,keep,nh=8,noise=None):
    z=Set('MOA_R',z0.t[keep],z0.f[keep],z0.s[keep],[P],nh,offset=True,extra=dX); G=Fit([z],v['ra'],v['de'],t0,te)
    if noise: 
        p=z.p.copy(); p[0]*=noise; p[3]*=noise; z.noise(t0,te,borrow=list(p*np.array([1,1,noise,1])))
    st=[[t0,np.log(te),.0955]]; R={k:G.go(k,st+([[t0,np.log(te)-.2,.3]] if k=='nbr' else []),[1,.1,.1]) for k in('src','nbr')}
    R['dust']=G.go('dust',[[t0,2.,np.log(te*f),np.log(te*f)] for f in(.25,.5,1)],[1,.1,.1,.1]); x=R['src']['x']; ti=np.abs(z.t-t0)<te
    # free amplitude: pulsation scales as A^g ; g=1 lensed star, 0 neighbour
    a=G.A(z,x); c=[]; gs=np.linspace(-.2,1.6,37)
    for g in gs: Y=z.wh(np.c_[a,z.X[:,1:]*(a**g)[:,None],np.ones(len(z.t))]); r=z.wf-Y@np.linalg.lstsq(Y,z.wf,rcond=None)[0]; c.append(r@r)
    c=np.array(c); i=int(np.clip(c.argmin(),3,33)); q=np.polyfit(gs[i-3:i+4],c[i-3:i+4],2)
    print('%-34s n %5d in tE %4d  tE %.1f u0 %.3f  lnL over nbr %6.0f  over smooth %6.0f  exponent %.3f+-%.3f'%(tag,len(z.t),ti.sum(),np.exp(x[1]),abs(x[2]),R['nbr']['chi']-R['src']['chi'],R['dust']['chi']-R['src']['chi'],-q[1]/2/q[0],1/np.sqrt(q[0])),flush=True)
t=z0.t; al=np.ones(len(t),bool); ev=np.abs(t-t0)<3*te; rg=np.random.default_rng(0)
import warnings; warnings.filterwarnings('ignore')
run('all',al); run('rising side only',~ev|(t<t0)); run('falling side only',~ev|(t>t0)); run('without |t-t0|<0.2 tE',np.abs(t-t0)>.2*te); run('without |t-t0|<0.5 tE',np.abs(t-t0)>.5*te)
h=rg.random(len(t))<.5; run('random half 1',h); run('random half 2',~h); run('4 harmonics',al,4); run('noise doubled',al,8,2.); q=z0.s<np.median(z0.s); run('best half of the errors',q)
I_,P0=17.87,.7102429
for l in open('dl/cat/blg_RRab.dat'):
    if '-15613' in l: q=l.split(); I0,V0=float(q[1]),float(q[2]); print(q[:6])
def dist(I,V,lp,z,RI): MI=.4711-1.1318*lp+.2053*z; MV=2.288+.8824*z+.1079*z*z; return 10**((I-MI-RI*(V-I-(MV-MI)))/5-2)
for f in(1.,.88,.78): print('source share of light %.2f:'%f,{f'logZ={z} R={r}':round(float(dist(I0-2.5*np.log10(f),V0-2.5*np.log10(f),np.log10(P0),z,r)),1) for z in(-2.0,-2.6,-3.0) for r in(1.0,1.3,1.6)})
# membership with wider proper-motion errors, removing each assumption
import pickle; from scipy.optimize import minimize
X=np.load('work/spec/far.npy'); d=X[:,[0,2]]; cv=lambda a,b,r:np.array([[a*a,r*a*b],[r*a*b,b*b]]); E=np.array([cv(x[1],x[3],x[4]) for x in X]); I2=np.eye(2); o=np.array([-2.5578,-1.3117]); e0=cv(.1557,.1271,.4332)
def G2(d,V): return np.exp(-.5*np.einsum('ni,nij,nj->n',d,np.linalg.inv(V),d))/(2*np.pi*np.sqrt(np.linalg.det(V)))
def fit(d,E):
    def nll(p): f=1/(1+np.exp(-p[6])); return -np.log(f*G2(d-p[:2],E+np.exp(2*p[2])*I2)+(1-f)*G2(d-p[3:5],E+np.exp(2*p[5])*I2)+1e-300).sum()
    return minimize(nll,[-2.7,-1.2,-1.4,-3,-4,.9,.7],method='Nelder-Mead',options=dict(maxiter=4000,maxfev=4000,xatol=1e-3,fatol=1e-3)).x
def pm(p,k=1): f=1/(1+np.exp(-p[6])); a=f*G2((o-p[:2])[None],(k*k*e0+np.exp(2*p[2])*I2)[None])[0]; b=(1-f)*G2((o-p[3:5])[None],(k*k*e0+np.exp(2*p[5])*I2)[None])[0]; return a/(a+b),a/f/(b/(1-f))
p=fit(d,E); print('membership',pm(p),'errors x2',pm(p,2),'x3',pm(p,3)); bs=[pm(fit(d[i],E[i])) for i in (rg.integers(0,len(d),len(d)) for _ in range(40))]; print('bootstrap membership min/5%%/median %.4f %.4f %.4f'%tuple(np.percentile([b[0] for b in bs],[0,5,50])),'likelihood ratio median %.0f'%np.median([b[1] for b in bs]))
f=1/(1+np.exp(-p[6])); print('compact fraction %.2f'%f,'membership if only 20%% / 5%% of far stars are Sgr: %.3f %.3f'%tuple(q*pm(p)[1]/(q*pm(p)[1]+1-q) for q in(.2,.05)))
# lenses inside Sagittarius: surface density from RR Lyrae count
nR=f*len(d); area=np.pi*(2*np.pi/180*26700)**2
for m in(1.5e4,1e5): S=nR*m/area; print('stellar mass per RRL %.0e -> Sigma %.2f Msun/pc2, tau for depth 1/3 kpc: %.1e %.1e'%(m,S,*(4*np.pi*4.785e-14*S*h/6*1e0 for h in(1000,3000))))
