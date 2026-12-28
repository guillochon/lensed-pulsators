import json,numpy as np; from scipy.stats import beta
up=lambda k,n:beta.ppf(.95,k+1,n-k); ok=lambda r:r.get('det',0)>=100 and r['source']>=25 and r['shape']>=10; full=lambda r:ok(r) and r.get('nin',3)>=3 and r.get('flat',0)<=.1*r['det']
R=[r for s in('o3','o4') for r in json.load(open(f'work/ip_{s}_dust.json')) if 'err' not in r]
for lo,hi in((.1,.4),(.4,1.),(.1,1.)):
    q=[r for r in R if lo<=r['am']<hi]; d=[r for r in q if r['s1']]; k=sum(map(ok,q)); kf=sum(map(full,q)); print(f'am {lo}-{hi}: injected {len(q)} detected {len(d)} pass1-3 {k} full {kf} | per injected {kf/len(q):.4f} (95% < {up(kf,len(q)):.4f}) per detected {kf/max(len(d),1):.4f} (95% < {up(kf,len(d)):.4f})')
    if lo==.4: n=66758+16766; f=up(0,72); print('  stars',n,'x0.009 x frac>0.4 <%.3f'%f,'-> plug-in %.2f, with 95%% pass %.2f'%(n*.009*f*kf/len(q),n*.009*f*up(kf,len(q))))
for s in('o3','o4'): R=[r for r in json.load(open(f'work/ip_{s}_src.json')) if 'err' not in r]; a=sum(map(ok,R)); print(s,len(R),'s1',sum(r['s1'] for r in R),'pass1-3',a,'fail nin',sum(ok(r) and r.get('nin',3)<3 for r in R),'fail flat',sum(ok(r) and r.get('flat',0)>.1*r['det'] for r in R),'full',sum(map(full,R)))
