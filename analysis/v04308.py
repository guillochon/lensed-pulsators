# V-band colour test for 04308 and 05506: OGLE-IV V template, OGLE-III zero point from baseline OGLE-III V points
import sys; sys.path.insert(0,'py'); from gp import *
for i,P,t0,te,u0 in (('04308',.51199999,3344.08,107.3,.71),('05506',.64551560,2511.5,31.5,.906)):
    s='OGLE-BLG-RRLYR-'+i; o={}
    for d in('blg_rrlyr','o3rr'):
        for b in 'IV': o[d,b]=load(f'dl/x/{d}/phot/{b}/{s}.dat')
    # template phase alignment: period from joint I data
    best=(1e9,)
    I3,I4=o['o3rr','I'],o['blg_rrlyr','I']; k=np.abs(I3[0]-t0)>2.5*te
    T=np.r_[I3[0][k],I4[0]]; F=np.r_[I3[1][k]-np.median(I3[1][k]),I4[1]-np.median(I4[1])]; J=np.r_[np.zeros(k.sum()),np.ones(len(I4[0]))]
    for dP in np.linspace(-6e-6,6e-6,241):
        X=np.c_[fourier(T-7000,[P+dP],6),J]; r=F-X@np.linalg.lstsq(X,F,rcond=None)[0]; q=np.median(np.abs(r)); 
        if q<best[0]: best=(q,P+dP)
    P=best[1]; tv,mv,ev=o['blg_rrlyr','V']; X=fourier(tv-7000,[P],5); c=np.linalg.lstsq(X,mv,rcond=None)[0]; sc=1.48*np.median(np.abs(mv-X@c)); t3,m3,e3=o['o3rr','V']; pr=fourier(t3-7000,[P],5)@c; A3=A(np.hypot(u0,(t3-t0)/te)); dI=-2.5*np.log10(A3)
    print(i,'P %.8f'%P,'V template scatter %.3f'%sc); res=m3-pr
    off=np.abs(t3-t0)>2.6*te; zp=np.median(res[off]) if off.sum() else np.nan; szp=(sc if off.sum()<3 else 1.48*np.median(np.abs(res[off]-zp)))/np.sqrt(max(off.sum(),1))
    for a,b,q,x in zip(t3,res,A3,dI):
        if q>1.01: print('  HJD %.2f V residual-zp %.3f  expected lens %.3f dust %.3f'%(a,b-zp,x,1.8*x))
    print('  n off',off.sum(),'zp %.3f +- %.3f'%(zp,szp),'res',res.round(3)[:12])
