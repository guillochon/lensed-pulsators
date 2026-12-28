# limits on unmagnified light in 14277, implied lens mass; lens-source separation today
import numpy as np
from scipy.stats import norm
s,e=1.005,.020; F=lambda x:(norm.cdf(1,s,e)-norm.cdf(1-x,s,e))/norm.cdf(1,s,e); g=np.linspace(0,.2,20001); b=g[np.searchsorted(F(g),.95)]; print('14277 95%% blend fraction < %.3f'%b)
T=[]; H=None
for l in open('work/mam.txt',errors='replace'):
    if l.startswith('#SpT') and H is None: H=l[1:].split()
    elif H and not l.startswith('#') and len(l.split())==len(H): T.append(l.split())
    elif H and T and l.startswith('#SpT'): break
f=lambda x: float(x.strip('.:*')) if x.strip('.:*').replace('.','').replace('-','').isdigit() else np.nan
c=lambda k:np.array([f(r[H.index(k)]) for r in T]); print(H); Mv,vi,m=c('Mv'),c('V-Ic'),c('Msun'); MI=Mv-vi; ok=np.isfinite(MI)&np.isfinite(m)&(m<1.1)&(m>.1); o=np.argsort(MI[ok]); mass=lambda x:np.interp(x,MI[ok][o],m[ok][o])
import subprocess,glob
cat={}
for fn in glob.glob('dl/cat/blg_RR[ac]*.dat'):
    for l in open(fn):
        if l.split()[0][-5:] in('14277','23912') and l.split()[1][0].isdigit(): cat[l.split()[0][-5:]]=(float(l.split()[1]),float(l.split()[2]))
for n,D,fr in(('14277',7.7,b),('23912',28,.2)):
    I,V=cat[n]; 
    for k in(1.1,1.3,1.5):
        AI=k*(V-I-.48); Ib=I-2.5*np.log10(fr)
        print(n,'I',I,'V-I %.2f'%(V-I),'AI %.2f'%AI,'blend I %.2f'%Ib,[(d,'MI %.2f'%(Ib-AI-5*np.log10(d*100)),'M %.2f'%mass(Ib-AI-5*np.log10(d*100))) for d in(3.2,5.5,6.7,D)])
for n,dl,te,y0 in(('14277',5.5,31.71,2013.5),('15613',7.3,36.48,2009.3),('23912',7.6,35.98,2018.7),('29501',6.8,33.24,2016.55)):
    for v in(150,250): mu=v/4.74/dl; print(n,'v',v,'mu %.1f mas/yr'%mu,'sep 2027.0 %.0f mas'%(mu*(2027-y0)),'rE source plane %.1f AU'%(v*te*86400/1.496e8*{'14277':7.7,'15613':29,'23912':25.4,'29501':10.2}[n]/dl))
