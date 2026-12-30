# RRLYR-04308 in ATLAS: season medians and a lens search (tE=107, u0=0.71 and free tE grid) after removing the pulsation
import numpy as np
def A(u): return (u*u+2)/(u*np.sqrt(u*u+4))
P=0.51199999
L=[l.split() for l in open('dl/ext/known/atlas_RRLYR-04308.txt')];H=[h.strip('#') for h in L[0]];R=[r for r in L[1:] if len(r)==len(H)]
g=lambda k:np.array([float(r[H.index(k)]) for r in R]);t,u,d,c=g('MJD'),g('uJy'),g('duJy'),g('chi/N');F=np.array([r[H.index('F')] for r in R])
D={}
for b in 'co':
    k=(F==b)&(d<120)&(c<5);T,U,E=t[k],u[k],d[k];se=np.floor((T-57023)/365.25).astype(int);S=np.unique(se)
    ph=2*np.pi*T/P;h=[f(n*ph) for n in range(1,5) for f in(np.sin,np.cos)]
    def fit(cols,sc=1,ok=None):
        X=np.array(cols).T;w=1/(E*sc);co=np.linalg.lstsq(X[ok]*w[ok,None],U[ok]*w[ok],rcond=None)[0];return co,(U-X@co)*w,np.linalg.inv((X[ok]*w[ok,None]).T@(X[ok]*w[ok,None]))
    ok=np.ones(len(T),bool);B=h+[(se==s)*1. for s in S]
    for _ in range(4): co,r,V=fit(B,1,ok);sc=1.48*np.median(abs(r[ok]));ok=abs(r)<4*sc
    co,r,V=fit(B,sc,ok);print(b,'n',ok.sum(),'scale %.2f'%sc,'pulsation 1st harmonic %.0f+-%.0f uJy'%(np.hypot(*co[:2]),V[0,0]**.5))
    for i,s in enumerate(S): print('  ',2015+s,'n',(ok&(se==s)).sum(),'%.0f+-%.0f'%(co[8+i],V[8+i,8+i]**.5))
    B1=h+[np.ones(len(T))]; _,r0,_=fit(B1,sc,ok);D[b]=(T,ok,sc,B1,(r0[ok]**2).sum(),fit)
    res=[]
    for te in(20,50,107):
        for t0 in np.arange(T.min(),T.max(),te/4):
            m=A(np.hypot(.71,(T-t0)/te))-1
            if (ok&(abs(T-t0)<te/2)).sum()<10: continue
            co,r,V=fit(B1+[m],sc,ok);res.append((D[b][4]-(r[ok]**2).sum(),te,t0,co[-1],V[-1,-1]**.5))
    for x in sorted(res,reverse=True)[:4]: print('   best dchi2 %.0f tE %d t0 %.0f fs %.0f+-%.0f uJy'%x)
    q=np.array([x for x in res if x[1]==107]);print('   tE=107: fs sigma median %.0f, range of fs %.0f..%.0f'%(np.median(q[:,4]),q[:,3].min(),q[:,3].max()))
