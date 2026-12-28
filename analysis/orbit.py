# companion limits with circular orbital motion of both sources about their barycentre (0.6+0.6 Msun); also moves the pulsator itself
import sys,numpy as np,json; e=sys.argv[1]; K=e in('29501','23912'); rE={'14277':3.5,'29501':4.9,'15613':15.7,'23912':14.9}[e]
sys.argv=['x','src',e,'t']; exec(open('py/binf2.py' if K else 'py/binf.py').read().split("if __name__=='__main__':")[0])
c0,p0=lm(x0,None,8); _m=model
def model(z,p,ex):
    if ex is None: return _m(z,p,None)
    s,q,Per,ph,ci,om=ex; w=2*np.pi*(z.t-p0[0])/Per+ph; X=s*np.cos(w); Yy=s*np.sin(w)*ci; dx=X*np.cos(om)-Yy*np.sin(om); dy=X*np.sin(om)+Yy*np.cos(om); w0=ph; X0=s*np.cos(w0); Y0=s*np.sin(w0)*ci; x0_=X0*np.cos(om)-Y0*np.sin(om); y0_=X0*np.sin(om)+Y0*np.cos(om)
    tau=(z.t-p[0])/np.exp(p[1]); u=p[2]; ax,ay=tau-.5*(dx-x0_),u-.5*(dy-y0_); bx,by=ax+dx,ay+dy; Y=z.X*A(np.maximum(np.hypot(ax,ay),1e-6))[:,None]; Y[:,0]+=q*A(np.maximum(np.hypot(bx,by),1e-6)); return Y
rg=np.random.default_rng(5); print(e,'chi0 %.1f'%c0)
for s in np.geomspace(.1,5,12):
    Per=365.25*np.sqrt((s*rE)**3/1.2); o=[]
    for q in(.3,1.): d=[lm(p0,(s,q,Per,rg.uniform(0,6.283),rg.uniform(-1,1),rg.uniform(0,6.283)),6)[0]-c0 for _ in range(16)]; o.append((q,'excl %.2f'%np.mean(np.array(d)>25),'min %.0f'%min(d)))
    print('  a=%.2f rE = %.1f au, P=%.0f d'%(s,s*rE,Per),o,flush=True)
