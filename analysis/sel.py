import json,sys,numpy as np,os
W=sys.argv[1] if len(sys.argv)<3 else None
def g(n): return [r for r in json.load(open(f'{W}/{n}.json')) if 'd' in r and r['d']>0]
def ok(r,dt=80,am=.12): 
    side=r['d']>.01 and True
    return r['d']>dt and r['amp']>am and r['amp']>5*r['rms']*0.6 and r['neg']<.35*r['d'] and r['sec']<.5*r['d']
for s,i in () if W is None else (('scan_rr','inj_rr'),('scan_o3rr','inj_o3rr'),('scan_ds','inj_ds')):
    if not os.path.exists(f'{W}/{s}.json'): continue
    S=g(s); C=[r for r in S if ok(r)]; print(s,len(S),'pass',len(C),'median span',np.median([r['span'] for r in S]),'npts',np.percentile([r['n'] for r in S],[10,50,90]))
    if os.path.exists(f'{W}/{i}.json'):
        J=g(i); 
        rec=lambda r: ok(r) and abs(r['t0']-r['it0'])<max(5,r['ite'])
        print('  efficiency (u0<1, tE lognormal med 22d):',round(np.mean([rec(r) for r in J]),3),len(J),{f'{a}-{b}':round(float(np.mean([rec(r) for r in J if a<=r['ite']<b])),2) for a,b in ((0,10),(10,20),(20,40),(40,80),(80,300))})
    for r in sorted(C,key=lambda r:-r['d'])[:45]: print('   ',r['id'],*(f"{k}={r[k]:.4g}" for k in ('d','te','amp','sec','neg','rms','n')),'t0=%.0f'%r['t0'])
