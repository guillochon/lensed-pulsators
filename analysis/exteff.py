# pilot summary: vetting rule for sparse data, efficiency, expected number, upper limit
import json,numpy as np,pandas as pd,sys
z=pd.read_pickle('work/ext/rate.pkl'); G=lambda r:'det' in r and r['det']>=100 and r['source']>=25 and r['shape']>=10
V=lambda r:G(r) and r['dcov']>=3 and r['gte']>1 and r['chi']/r['nn']<2
yr={'ztf':7.3,'asassn':10.}
for s in ('ztf','asassn'):
    try: S=[r for r in json.load(open(f'work/ext/{s}_scan.json')) if 'd' in r]
    except OSError: continue
    q=z[z.survey==s].drop_duplicates('target').set_index('target'); ids=[r['id'] for r in S]; sp=np.array([r['span'] for r in S])/365.25; g=q.rate[ids].values; N=(g*sp).sum()
    print(s,'searched',len(S),'star-years %.0f'%sp.sum(),'N(u0<1) %.3f'%N,'first stage',sum(r['ok'] for r in S),q.star_class[ids].value_counts().to_dict(),'median n',np.median([r['n'] for r in S]))
    for k in ('real','src','nbr','dust'):
        try: R=json.load(open(f'work/ext/{s}_gp_{k}.json'))
        except OSError: continue
        n=len(R); a=sum(r.get('s1',False) for r in R); d=sum(r.get('det',0)>=100 for r in R); p=sum(map(G,R)); v=sum(map(V,R)); e=v/n; print('  ',k,'N',n,'stage1',a,'det',d,'rules1-3',p,'+vetting',v,'eff %.3f+-%.3f'%(e,np.sqrt(max(e*(1-e),1e-3)/n)),'expected %.3f'%(N*e) if k=='src' else '',[r['id'] for r in R if V(r)] if k=='real' else '')
        if k=='src': print('     limit: rate < %.1f x model (95%%)'%(3/(N*e)) if e else '')
