import sys; sys.path.insert(0,sys.argv[1]); from scan import *
from scipy.optimize import least_squares, minimize
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
# models: F = A*Fs(phase)+Fb   (source pulsates) ; F = Fs(phase) + (A-1)*Fc  (constant neighbour lensed); 
def fit(t,f,e,P,te0,t00,nh=8,pos_only=False):
    e=np.hypot(e,0.003*f); 
    base=np.abs(t-t00)>3*te0
    def lin(p,kind,ret=False,w=1/e):
        t0,te,u=p[0],np.exp(p[1]),np.exp(p[2]); a=A(np.hypot(u,(t-t0)/te)); per=p[3] if len(p)>3 else P
        X=fourier(t-7000,[per],nh)
        if kind=='src': Y=np.c_[X*a[:,None],np.ones_like(t)]     # last=Fb
        elif kind=='src0': Y=X*a[:,None]
        elif kind=='nbr': Y=np.c_[X,a-1]
        elif kind=='none': Y=X
        c,*_=np.linalg.lstsq(Y*w[:,None],f*w,rcond=None); r=(f-Y@c)*w
        return (r,c,Y@c,a) if ret else r
    out={}
    r,c,m,_=lin([t00,np.log(te0),0.],'none',True); out['none']=(float(r@r),None)
    s=1.
    for it in range(2):
        for kind in ('src','src0','nbr'):
            best=None
            for u in (.1,.4,.9):
                try: q=least_squares(lin,[t00,np.log(te0),np.log(u),P],args=(kind,False,1/(e*s)),x_scale=[1,.1,.1,1e-6],loss='soft_l1',max_nfev=60)
                except Exception: continue
                if best is None or q.cost<best.cost: best=q
            r,c,m,a=lin(best.x,kind,True,1/(e*s)); ok=np.abs(r)<6
            out[kind]=dict(chi2=float((np.minimum(np.abs(r),6)**2).sum()),t0=best.x[0],te=float(np.exp(best.x[1])),u0=float(np.exp(best.x[2])),c=c,m=m,a=a,P=best.x[3],r=r)
        if it==0: k=min(('src','src0','nbr'),key=lambda k:out[k]['chi2']); s=1.4826*np.median(np.abs(out[k]['r']))
    out['s']=float(s); out['n']=len(t); return out
def show(i,t,f,e,o,png):
    b=o['src']; fig,ax=plt.subplots(2,1,figsize=(9,6)); 
    w=np.abs(t-b['t0'])<5*b['te']; ax[0].plot(t[w],f[w],'k.',ms=3); ax[0].plot(t[w],b['m'][w],'r.',ms=2); ax[0].plot(t[w],o['nbr']['m'][w],'b.',ms=2)
    ax[0].set_title(i+' data black, src-lensed red, neighbour-lensed blue'); 
    ax[1].plot(t[w],b['r'][w],'r.',ms=3); ax[1].plot(t[w],o['nbr']['r'][w],'b.',ms=3); plt.tight_layout(); plt.savefig(png,dpi=70); plt.close()
def report(i,path,ps,te0,t00,png=None):
    t,m,e=load(path); fl=10**(-.4*(m-np.median(m))); er=fl*e*.921; o=fit(t,fl,er,ps[0],te0,t00)
    b=o['src']; Fs=b['c'][0]; fs=Fs/(Fs+b['c'][-1]); print(i,'n',len(t),'errscale %.2f'%o['s'],'| src t0 %.2f tE %.2f u0 %.3f fs %.3f chi2 %.0f | src,noblend tE %.2f u0 %.3f chi2 %.0f | nbr chi2 %.0f Fc %.2f'%(b['t0'],b['te'],b['u0'],fs,b['chi2'],o['src0']['te'],o['src0']['u0'],o['src0']['chi2'],o['nbr']['chi2'],o['nbr']['c'][-1]),flush=True)
    if png: show(i,t,fl,er,o,png)
    return o
if __name__=='__main__':
    D=sys.argv[2]; P=periods(D,'blg_')
    for a in sys.argv[3:]:
        i,te,t0=a.split(','); d='blg_rrlyr/phot' if 'RRLYR' in i else ('blg_dsct/phot_ogle4' if 'DSCT' in i else 'blg_t2cep/phot')
        try: report(i,D+'/x/'+d+'/I/'+i+'.dat',P[i],float(te),float(t0),D+'/../work/'+i+'.png')
        except Exception as x: print(i,'fail',repr(x)[:200])
