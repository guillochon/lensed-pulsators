import sys; sys.path.insert(0,'py'); from mira import *
def f(a):
    st,r=a; n=r['id']
    try:
        x=nightly(load(st,n)); t,s=x[:,0],np.maximum(x[:,2],.004); y=x[:,1].copy()
        for q in np.unique(x[:,3]): y[x[:,3]==q]-=np.median(y[x[:,3]==q])
        o=dict(r); o.update(tests(t,y,s,r['P'],off(x),r['t0'],r['te'],np.array(r['hp']))); return o
    except Exception as e: return dict(r,err=repr(e)[:80])
if __name__=='__main__':
    for st in sys.argv[1:]:
        R=json.load(open(f'work/md/mira_{st}.json')); q=[r for r in R if 'd' in r]; S=[r for r in q if r['ok']]
        with Pool(4,init) as p: W=list(p.imap_unordered(f,[(st,r) for r in S],2))
        json.dump(W,open(f'work/md/re_{st}.json','w')); K=[r for r in W if r.get('det',0)>=100]
        print(st,'scanned',len(R),'usable',len(q),'star-yr %.0f'%(sum(r['span'] for r in q)/365.25),'stage1',len(S),'err',sum('err' in r for r in W),'det',len(K),'+shape',sum(r['shape']>=10 for r in K),'pass',sum(map(G,K)))
        for r in sorted(K,key=lambda r:-r['shape'])[:18]: print('PASS' if G(r) else '    ',r['id'],*(f'{k}={r[k]:.4g}' for k in('mag','P','det','source','shape','gt0','gte','gu0','nl','nr','chin')))
