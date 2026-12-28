import sys,json,numpy as np,pandas as pd; sys.argv=['x','dl','work/md/xm.json']; exec(open('py/xm.py').read().split("print('vars'")[0])
sys.path.insert(0,'py')
G=[l.split('\t') for l in open('work/md/gaia_ml.tsv')] if False else []
moa=json.load(open('dl/moa/events.json')) if False else []
try: 
    import pickle; M=pd.read_pickle('work/moa.pkl'); print('moa',type(M),(list(M)[:1] if not hasattr(M,'columns') else M.columns.tolist()))
except Exception as e: print(repr(e)[:100])
z=pd.read_pickle('work/md/list.pkl'); xyz=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]; ea=np.array([(e[1],e[2]) for e in E]); a2=np.pi/648000
for cl in('mira','dsct'):
    q=z[(z.cls==cl)&z.ra.notna()].reset_index(drop=True); T=cKDTree(xyz(q.ra.values,q.de.values))
    for lim in(.5,1,2):
        n=np.isfinite(T.query(xyz(ea[:,0],ea[:,1]),distance_upper_bound=lim*a2)[0]).sum(); c=[np.isfinite(T.query(xyz(ea[:,0]+R/3600*np.cos(a)/np.cos(np.radians(ea[:,1])),ea[:,1]+R/3600*np.sin(a)),distance_upper_bound=lim*a2)[0]).sum() for R in(20,30,40,60) for a in np.arange(12)*np.pi/6]; print(cl,'<',lim,'real',n,'chance %.2f'%np.mean(c))
    d,i=T.query(xyz(ea[:,0],ea[:,1]),distance_upper_bound=1.*a2)
    for j in np.where(np.isfinite(d))[0]: r=q.iloc[i[j]]; print('  ',cl,r.id,'P%.4g m%.1f'%(r.per,r.m1),E[j][0],'sep %.2f'%(d[j]/a2),E[j][4][:9])
