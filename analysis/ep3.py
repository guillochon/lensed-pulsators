import sys; sys.path.insert(0,'py'); from ep2 import *
from scipy.optimize import least_squares
# 29501: Fourier fit of G outside the event, compare the one in-event epoch
t0,te,u0,P=E['29501']; a=tab('29501','EPOCH_PHOTOMETRY'); g=lambda k:np.ma.filled(a[k].astype(float),np.nan); t=g('g_obs_time')+5197.5; f,e=g('g_flux'),np.hypot(g('g_flux_error'),6); ok=np.isfinite(f); m=A(np.hypot(u0,(t-t0)/te))
X=lambda t:np.c_[[np.ones_like(t)]+[h(2*np.pi*k*t/P) for k in(1,2) for h in(np.sin,np.cos)]].T
b=ok&(m<1.02)
for _ in range(4): c=np.linalg.lstsq(X(t[b])/e[b,None],f[b]/e[b],rcond=None)[0]; r=(f-X(t)@c)/e; b=ok&(m<1.02)&(abs(r)<4)
s=1.48*np.median(abs(f-X(t)@c)[b]); i=np.nanargmax(np.where(ok,m,0)); q=f[i]/(X(t[i:i+1])@c)[0]; print('29501 in-event flux ratio %.3f +- %.3f, lens model %.3f'%(q,s/(X(t[i:i+1])@c)[0],m[i]),'scatter',s)
for n in('14277','29501','15613','04308','04646'):
    x=tab(n,'MEAN_SPECTRUM_XP')[0]; h=lambda k:np.ma.filled(np.ma.asarray(x[k]).astype(float),np.nan)
    try: print(n,'BP coef S/N>5:',int((abs(h('bp_coefficients')/h('bp_coefficient_errors'))>5).sum()),'RP:',int((abs(h('rp_coefficients')/h('rp_coefficient_errors'))>5).sum()))
    except Exception as ex: print(n,ex, 'RP',int(np.nansum(abs(h('rp_coefficients')/h('rp_coefficient_errors'))>5)))
import pickle
