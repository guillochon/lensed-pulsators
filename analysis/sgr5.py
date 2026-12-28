import pickle,numpy as np
from scipy.optimize import minimize
L,D=pickle.load(open('work/spec/sgr4.pkl','rb'))
S={'15613':([-2.5578,.1557,-1.3117,.1271,.4332,1.0034,.2569],26.2),'23912':(None,28.2),'14277':([-3.1068,.0633,-5.5729,.0534,.1666,0,.086],8.5),'29501':([-4.7945,.1602,-6.0086,.1315,.1521,.403,.248],9.1),'04308':([-3.2187,.0915,-6.1766,.0776,-.121,.599,.140],13.6)}
def pop(n,c,lo=0,hi=99):
    q=[(t[2],D[t[2][1].strip()]) for t in L if t[0]==n and t[1]==c and t[2][1].strip() in D and lo<float(t[2][5])<hi]; q=[x for x in q if np.isfinite(x[1][0]) and x[1][8]<1.4 and x[1][1]<.4]; return np.array([x[1] for x in q]),np.array([float(x[0][5]) for x in q])
def cov(e1,e2,r): return np.array([[e1*e1,r*e1*e2],[r*e1*e2,e2*e2]])
# two-component mixture for 'far' stars: compact (Sgr) + broad; error-deconvolved
def G(d,V): return np.exp(-.5*np.einsum('ni,nij,nj->n',d,np.linalg.inv(V),d))/(2*np.pi*np.sqrt(np.linalg.det(V)))
for n in('15613','23912'):
    X,ds=pop(n,'far'); E=np.array([cov(x[1],x[3],x[4]) for x in X]) if len(X) else []; print(n,'far N',len(X))
    N,_=pop(n,'near'); mn=np.median(N[:,[0,2]],0); sn=np.std(N[:,[0,2]],0); print('  near-bulge RRL: mean pm',mn.round(2),'sd',sn.round(2),'N',len(N)); w=N[:,5]/N[:,6]; print('  parallax/err near: median %.2f, robust sd %.2f, frac>3.9 %.3f'%(np.median(w),1.48*np.median(abs(w-np.median(w))),(w>3.9).mean()))
    w=X[:,5]/X[:,6]; print('  parallax/err far: median %.2f, robust sd %.2f, >3 %d >3.9 %d of %d'%(np.median(w),1.48*np.median(abs(w-np.median(w))),(w>3).sum(),(w>3.9).sum(),len(w)))
    if n=='23912': print(X[:,[0,2]].round(1).tolist()); continue
    d=X[:,[0,2]]
    def nll(p):
        m,s1,m2,s2,f=p[:2],np.exp(p[2]),p[3:5],np.exp(p[5]),1/(1+np.exp(-p[6])); I=np.eye(2); return -np.log(f*G(d-m,E+s1**2*I)+(1-f)*G(d-m2,E+s2**2*I)+1e-300).sum()
    r=min((minimize(nll,[a,b,-1.5,-3,-4,.7,.5],method='Nelder-Mead',options=dict(maxiter=8000,maxfev=8000,xatol=1e-4,fatol=1e-4)) for a,b in((-2.7,-1.4),(-3,-2),(-2.5,-1))),key=lambda r:r.fun); p=r.x
    bs=[]; rng=np.random.default_rng(1); print('  compact mean',p[:2].round(3),'sd %.3f'%np.exp(p[2]),'broad mean',p[3:5].round(2),'sd %.2f'%np.exp(p[5]),'fraction compact %.2f'%(1/(1+np.exp(-p[6]))))
    v=S['15613'][0]; e=cov(v[1],v[3],v[4]); o=np.array([v[0],v[2]]); I=np.eye(2); f=1/(1+np.exp(-p[6])); s1,s2=np.exp(p[2]),np.exp(p[5])
    a=f*G((o-p[:2])[None],(e+s1**2*I)[None])[0]; b=(1-f)*G((o-p[3:5])[None],(e+s2**2*I)[None])[0]; dd=o-p[:2]; print('  15613: offset',dd.round(2),'chi2 vs Sgr %.2f (2 dof)'%(dd@np.linalg.inv(e+s1**2*I)@dd),'P(Sgr)=%.4f'%(a/(a+b)))
    np.save('work/spec/far.npy',X)
    # velocities if at distance: tangential offset
for n,(v,D0) in S.items():
    if v: print(n,'vt=%.0f km/s'%(4.74*D0*np.hypot(v[0],v[2])))
