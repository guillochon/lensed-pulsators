# expected microlensing rate for every ZTF / ASAS-SN / OGLE target: simple disk+bar lens model, scaled to published optical depths
import pandas as pd,numpy as np
d=pd.read_csv('work/ext/targets.csv',dtype={'source_id':'Int64','ztf_oid':'Int64','asassn_star_id':'Int64','ztf_oids_all':str},low_memory=False)
print(d.groupby(['survey','star_class']).size()); print(d[['g_mag','bp_rp','l','b','period_days','ra']].isna().mean())
print(d[d.survey=='ztf'][['type_best_classification','type2_best_sub_classification']].value_counts(dropna=False).head(12))
o=d[d.survey=='ogle'].target.str.extract(r'OGLE-(\w+)-(\w+)-'); print(pd.crosstab(o[0],o[1]))
def rho(R,z,x,y): # Msun/pc^3 (kpc coordinates)
    disk=.060*np.exp(-(R-8.2)/2.6)*np.exp(-np.abs(z)/.3)+.005*np.exp(-(R-8.2)/3.)*np.exp(-np.abs(z)/.9)
    a=np.radians(27); X=x*np.cos(a)+y*np.sin(a); Y=-x*np.sin(a)+y*np.cos(a); r=((( X/1.58)**2+(Y/.62)**2)**2+(z/.43)**4)**.25
    return disk*np.where(R<2.5,(R/2.5)**1,1)+1.3*np.exp(-.5*r*r)*(R<4)
def tau(l,b,D,n=80):
    l,b=np.radians(l)[:,None],np.radians(b)[:,None]; D=np.asarray(D)[:,None]; s=(np.arange(n)+.5)/n*D
    x=8.2-s*np.cos(b)*np.cos(l); y=s*np.cos(b)*np.sin(l); z=s*np.sin(b)+.02; r=rho(np.hypot(x,y),z,x,y)
    return 4*np.pi*4.7879e-20*1e3*1e3*1e3*(r*s*(D-s)/D).sum(1)*D[:,0]/n*1e0 if False else 4*np.pi*4.785e-20*1e3*(r*1e3*s*(D-s)/D).sum(1)*(D[:,0]/n)*1.0
# G/c^2=4.785e-20 kpc/Msun... use pc: 4.785e-14 pc/Msun ; rho Msun/pc^3 ; lengths pc
def tau(l,b,D,n=80):
    l,b=np.radians(np.asarray(l))[:,None],np.radians(np.asarray(b))[:,None]; D=np.asarray(D,float)[:,None]; s=(np.arange(n)+.5)/n*D
    x=8.2-s*np.cos(b)*np.cos(l); y=s*np.cos(b)*np.sin(l); z=s*np.sin(b)+.02; r=rho(np.hypot(x,y),z,x,y)
    return 4*np.pi*4.785e-14*(r*(s*1e3)*((D-s)*1e3)/(D*1e3)).sum(1)*(D[:,0]*1e3/n)
print('checks tau(1,-2,8.5)=%.2e (Mroz 2019 ~2e-6); tau(30,2,7)=%.2e; tau(60,2,7)=%.2e; tau(1,-4,8.5)=%.2e'%tuple(tau([1,30,60,1],[-2,2,2,-4],[8.5,7,7,8.5])))
if __name__=='__main__':
    z=d[d.survey.isin(['ztf','asassn'])&d.star_class.isin(['rrlyrae','cepheid'])].copy()
    c=z.bp_rp.fillna(z.bp_rp.median()); P=z.period_days.clip(.2,100)
    MG=np.where(z.star_class=='rrlyrae',.6,-1.7-2.7*(np.log10(P)-.5)*1.1); int_=np.where(z.star_class=='rrlyrae',.55,.75); AG=np.clip(1.9*(c-int_),0,8)
    z['D']=np.clip(10**((z.g_mag-MG-AG)/5-2),.2,60); 
    T=np.concatenate([tau(q.l,q.b,q.D) for q in [z.iloc[i:i+4000] for i in range(0,len(z),4000)]]); z['tau']=T
    te=np.where((np.abs(z.l)<12)|(z.l>348),26,45); z['rate']=2/np.pi*T/te*365.25
    yr={'ztf':7.3,'asassn':10.}
    for s,q in z.groupby('survey'):
        r=q.rate.sort_values(ascending=False)*yr[s]; cs=r.cumsum(); print(s,len(q),'expected u0<1 events before efficiency: %.3f'%cs.iloc[-1],{k:round(float(cs.iloc[k-1]),3) for k in (500,1000,2000,4000,8000,16000) if k<len(q)})
        print(q.assign(r=q.rate*yr[s]).groupby(['star_class',pd.cut(q.b.abs(),[0,5,10,20,90])],observed=True).r.agg(['size','sum']).round(4))
    z.to_pickle('work/ext/rate.pkl')
