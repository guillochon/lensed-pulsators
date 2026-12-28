import warnings,numpy as np; warnings.filterwarnings('ignore')
from astropy.io.votable import parse
def tab(n,t):
    x=next(parse(f'work/spec/dl/{n}__{t}.raw',verify='ignore').iter_tables()); return x.array
E={'29501':(7601.7,33.24,.564,.28348449),'23912a':(8294.,35.98,.3,.503622),'23912b':(8294.,35.98,.3,.503622)}
import re
for l in open("paper/main.tex",encoding='utf8'):
    if l.startswith('RRLYR-23912') or l.startswith('RRLYR-29501'):
        c=[re.sub(r'[$\\]','',z) for z in l.split('&')]; n=l[6:11]; v=[float(re.split('pm',z)[0]) for z in c[5:8]]
        for k in E:
            if k.startswith(n): E[k]=(*v,E[k][3])
A=lambda u:(u*u+2)/(u*np.sqrt(u*u+4))
if __name__=='__main__':
    print(E)
    for n,(t0,te,u0,P) in E.items():
        a=tab(n,'EPOCH_PHOTOMETRY'); t=np.ma.filled(a['g_obs_time'].astype(float),np.nan)+2455197.5-2450000; m=A(np.hypot(u0,(t-t0)/te)); print('##',n,'epochs',len(t),'in A>1.05:',(m>1.05).sum(),'span',np.nanmin(t),np.nanmax(t))
        o=np.argsort(t); g=lambda k:np.ma.filled(a[k].astype(float),np.nan)
        for i in o:
            if n!='29501' or abs(t[i]-t0)<4*te: print('  %.2f (%.2f tE) A=%.2f'%(t[i],(t[i]-t0)/te,m[i]),'ph %.2f'%((t[i]/P)%1),'G %.1f+-%.1f BP %.0f+-%.0f RP %.0f+-%.0f'%tuple(g(k)[i] for k in('g_flux','g_flux_error','bp_flux','bp_flux_error','rp_flux','rp_flux_error')))
