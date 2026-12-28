import json,numpy as np
from scipy.stats import fisher_exact
ok=lambda r:r.get('det',0)>=100 and r['source']>=25 and r['shape']>=10
for s in('o3','o4'):
  for k in('src','dust'):
    a,b=[json.load(open(f'work/{p}_{s}_{k}.json')) for p in('if','ig')]; f=lambda R:(len(R),sum(bool(r.get('s1')) for r in R),sum(map(ok,R)),sum('err' in r for r in R))
    A,B=f(a),f(b); print(s,k,'old',A,'%.3f'%(A[2]/A[0]),'new',B,'%.3f'%(B[2]/B[0]),'p stage1 %.2f'%fisher_exact([[A[1],A[0]-A[1]],[B[1],B[0]-B[1]]])[1],'p pass %.2f'%fisher_exact([[A[2],A[0]-A[2]],[B[2],B[0]-B[2]]])[1],'shared stars',len({r['id'] for r in a}&{r['id'] for r in b}),'median n',np.median([r['n'] for r in a if 'n' in r]),np.median([r['n'] for r in b if 'n' in r]), 'te',np.median([r['te'] for r in a if 'te' in r]).round(1),np.median([r['te'] for r in b if 'te' in r]).round(1))
    if k=='dust': print('   passes am',[(round(r['am'],2),round(r['w1']),round(r['w2']),round(r['shape'],1)) for r in a+b if ok(r)])
    json.dump(a+b,open(f'work/ip_{s}_{k}.json','w'))
