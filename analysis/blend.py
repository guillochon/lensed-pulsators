# blending from pulsation: true fractional amplitude (lens fit of KMT/MOA data) against OGLE fractional amplitude
import sys; sys.path.insert(0,'py'); from gp import *; from scan import init; init()
C=[('29501','blg_rrlyr','KB161194',None,.28348449,7601.8,33.24,.564,4),('23912','blg_rrlyr','KB182535',None,.50362202,8249.2,35.98,.322,5),('15613','o3rr',None,'gb17-R-9-2-14778',.7102429,4950.08,36.48,.095,5),('14277','blg_rrlyr',None,'gb14-R-10-0-1',.28249177,6425.31,31.7,.4223,5),('04646','blg_dsct','KB240789',None,.06552789,10441.74,16.72,.1165,4)]
ph=np.linspace(0,1,200)
for n,d,k,m,P,t0,te,u0,nh in C:
    ds=d=='blg_dsct'; star=('OGLE-BLG-DSCT-' if ds else 'OGLE-BLG-RRLYR-')+n; t,mm,e=load(f'dl/x/{d}/phot{"_ogle4" if ds else ""}/I/{star}.dat'); f=mag(mm-np.median(mm)); g=np.abs(t-t0)>4*te; P0=P
    if n=='15613':
        X=lambda q:fourier(t-7000,[q],3); P0=min(np.arange(.71020,.71028,1e-6),key=lambda q:((f-X(q)@np.linalg.lstsq(X(q),f,rcond=None)[0])**2).sum()); print('OGLE-III period',P0)
    h=nh if len(t)>150 else 3; X=fourier(t[g]-7000,[P0],h); c=np.linalg.lstsq(X,f[g],rcond=None)[0]; r=f[g]-X@c; q=np.abs(r)<4*1.48*np.median(np.abs(r)); c=np.linalg.lstsq(X[q],f[g][q],rcond=None)[0]; V=np.linalg.inv(X[q].T@X[q])*np.var(r[q]); a1=np.hypot(c[1],c[2])/c[0]; s1=np.sqrt(V[1,1])/c[0]
    for z in (kmt(k,[P],nh) if k else [moa(m,[P],nh)]):
        F=Fit([z],'18:00:00','-29:00:00',t0,te); q=F.go('src',[[t0,np.log(te),u0]],[1,.1,.1]); co,Y=q['C'][0]; J=np.linalg.pinv(Y.T@Y); am=np.hypot(co[1],co[2])/co[0]; sm=np.hypot(np.sqrt(J[1,1])/co[0],am*np.sqrt(J[0,0])/co[0])
        print(n,z.name,'OGLE a1 %.4f+-%.4f  lens-frame a1 %.4f+-%.4f  -> OGLE source fraction %.3f+-%.3f'%(a1,s1,am,sm,a1/am,a1/am*np.hypot(s1/a1,sm/am)),flush=True)
