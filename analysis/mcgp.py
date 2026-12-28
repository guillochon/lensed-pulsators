# the OGLE tests of survey.py applied to Magellanic and disk-Cepheid first-stage survivors
import sys; sys.path.insert(0,'py'); from survey import *
if __name__=='__main__':
    for n in sys.argv[1:]:
        P=periods('dl',n.split('_')[0]+'_'); S=[r for r in json.load(open(f'work/ext/mc_{n}.json')) if r.get('d',0)>0 and ok(r)]
        with Pool(4,init) as p: R=list(p.imap_unordered(job,[(f'dl/x/{n}/phot/I/{r["id"]}.dat',P[r['id']],r) for r in S if P.get(r['id'])],2))
        json.dump(R,open(f'work/ext/mcgp_{n}.json','w')); print(n,'survivors',len(S),'err',[r['id']+r['err'] for r in R if 'err' in r]); 
        for r in sorted([r for r in R if r.get('det',0)>=100],key=lambda r:-r['shape'])[:14]: print('  ','PASS' if r['source']>=25 and r['shape']>=10 else '    ',r['id'],*(f"{k}={r[k]:.4g}" for k in('det','source','shape','t0','te','u0','chi','n','nl','nr')),'sec/d %.2f'%(r['s']['sec']/r['s']['d']))
