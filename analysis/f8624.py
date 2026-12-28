import sys; sys.path.insert(0,sys.argv[1]); from fit import *; import warnings; warnings.filterwarnings('ignore')
D=sys.argv[2]; P=periods(D,'blg_')['OGLE-BLG-RRLYR-08624'][0]
t,m,e=load(D+'/x/o3rr/phot/I/OGLE-BLG-RRLYR-08624.dat'); f=10**(-.4*(m-np.median(m))); er=np.hypot(f*e*.921,.012*f); X=fourier(t-7000,[P],8)
def lin(p,k,ret=False):
    a=A(np.hypot(np.exp(p[2]),(t-p[0])/np.exp(p[1]))); Y={'src':X*a[:,None],'srcB':np.c_[X*a[:,None],np.ones_like(t)],'nbr':np.c_[X,a-1]}[k]; c=np.linalg.lstsq(Y/er[:,None],f/er,rcond=None)[0]; r=(f-Y@c)/er; return (r,c) if ret else r
near=np.abs(t-3912.7)<8
for k in ('src','srcB','nbr'):
    b=None
    for te in (.3,2,10,30):
        for u in (.003,.03,.15):
            q=least_squares(lin,[3912.72,np.log(te),np.log(u)],args=(k,),x_scale=[.02,.2,.2],bounds=([3912,-3,-9],[3913.4,5,.4]),loss='soft_l1',max_nfev=60)
            if b is None or q.cost<b.cost: b=q
    r,c=lin(b.x,k,True); print(k,'chi2 near %.0f / %d pts'%((np.minimum(np.abs(r[near]),30)**2).sum(),near.sum()),'all %.0f/%d'%((np.minimum(np.abs(r),30)**2).sum(),len(t)),'t0 %.3f tE %.2f u0 %.4f'%(b.x[0],*np.exp(b.x[1:])),'last coef %.4f mean %.3f'%(c[-1],c[0]))
