# expected event rate for every star in the Mira / delta Scuti list (model of exprate.py; inner fields: nearest OGLE-IV field of Mroz 2019)
import sys,numpy as np,pandas as pd; src=open('py/exprate.py').read(); exec("def rho"+src.split("def rho")[1].split("def tau")[0]); exec("def tau"+src.split("def tau")[2].split("print('checks")[0])
z=pd.read_pickle('work/md/list.pkl'); D=np.full(len(z),np.nan); m=(z.cls=='mira').values; lp=np.log10(z.per.clip(.01,1000).values)
K=pd.Series(z.K.values,index=z.star).groupby(level=0).min(); k=z.star.map(K).values
D=np.where(m,10**((k-.15+7.25+3.51*(lp-2.38))/5-2),np.nan); known=np.isfinite(D)&m; D=np.where(m&~known,8.2,D)
og=z.survey.str.startswith('ogle').values; MV=-2.94*lp-1.34   # Ziaali 2019 (assumed for all delta Scuti)
c=(z.m2-z.m1).values; AI=np.clip(1.2*(np.nan_to_num(c,nan=1.2)-.35),0,6); Dd=np.where(og,10**((z.m1-(MV-.35)-AI)/5-2),np.where(z.survey=='ztf',10**((z.m1-MV+.05-np.clip(2.3*(np.nan_to_num(c,nan=.6)-.2),0,8))/5-2),10**((z.m1-MV-.3)/5-2)))
D=np.where(m,D,Dd); D=np.clip(D,.1,40); z['D']=D; T=np.zeros(len(z)); 
for i in range(0,len(z),4000): q=slice(i,i+4000); T[q]=tau(z.l.values[q],z.b.values[q],D[q])
inner=(z.l<12)|(z.l>348); te=np.where(inner,26,45); r=2/np.pi*T/te*365.25
L=[l.split() for l in open('dl/ev/maps_table7.dat') if not l.startswith('#')]; L=np.array([(float(q[1]),float(q[2]),float(q[5])*1e-6) for q in L if len(q)>=8]); l=((z.l+180)%360-180).values; b=z.b.values
if True:
    s=np.where(m&(np.abs(l)<12)&(np.abs(b)<12))[0]; 
    for i in range(0,len(s),4000): q=s[i:i+4000]; d=np.hypot(l[q,None]-L[:,0],b[q,None]-L[:,1]); j=d.argmin(1); h=(d.min(1)<1)&(L[j,2]>0); r[q[h]]=L[j[h],2]
r=np.where(z.survey=='ogle_lmc',.74e-7,np.where(z.survey=='ogle_smc',1.18e-7,r)); z['rate']=r; z['known_D']=known
yr={'ztf':7.3,'asassn':10.,'ogle_blg':7.9,'ogle_gd':6.,'ogle_lmc':10.,'ogle_smc':10.}; z['ex']=z.rate*z.survey.map(yr)
print(z.groupby(['cls','survey']).agg(n=('ex','size'),D=('D','median'),expected=('ex','sum')).round(4)); 
for s in('ztf','asassn'):
    for q in('mira','dsct'): v=np.sort(z.ex[(z.survey==s)&(z.cls==q)].values)[::-1].cumsum(); print(s,q,{n:round(v[min(n,len(v))-1],3) for n in(500,1000,2000,4000,8000)})
z.to_pickle('work/md/rate.pkl')
