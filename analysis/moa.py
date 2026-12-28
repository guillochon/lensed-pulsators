import sys,re,numpy as np; src=open('py/xm.py').read().split("for lim in (0.5")[0]; sys.argv=['x','dl']; exec(src)
f=open('dl/moa/x/metadata.ipac'); hdr=None; rows=[]; n=0; tags={}
for l in f:
    if l[0]=='\\': continue
    if l[0]=='|':
        if hdr is None: hdr=[h.strip() for h in l.strip().strip('|').split('|')]; b=[k for k,c in enumerate(l) if c=='|']; S={h:(b[k]+0,b[k+1]) for k,h in enumerate(hdr)}
        continue
    n+=1; g=lambda h:l[S[h][0]:S[h][1]].strip(); tg=g('tag'); tags[tg]=tags.get(tg,0)+1
    try: rows.append((float(g('ra_j2000')),float(g('dec_j2000')),tg,g('field')+'-'+g('chip')+'-'+g('subframe')+'-'+g('id'),g('pspl_t0'),g('pspl_tE'),g('pspl_u0'),g('alert_id1'),g('chi_squared_outside_search_window')))
    except ValueError: pass
print('rows',n,'tags',tags)
import pickle; pickle.dump(rows,open('work/moa.pkl','wb'))
a=np.array([r[:2] for r in rows]); t=np.array([r[2] for r in rows]); TT=cKDTree(xyz(a[:,0],a[:,1]))
for tt in ('blg_rrlyr','blg_dsct','blg_t2cep','blg_cep'):
    I=np.where(typ==tt)[0]; d,j=TT.query(xyz(va[I,0],va[I,1]),distance_upper_bound=2*as2); ok=np.isfinite(d); print(tt,'any MOA variable object <2"',ok.sum())
    for q in sorted(set(t)):
        K=np.where(t==q)[0]
        if len(K)>20000 : continue
        T2=cKDTree(xyz(a[K,0],a[K,1])); d,j=T2.query(xyz(va[I,0],va[I,1]),distance_upper_bound=2*as2); m=np.where(np.isfinite(d))[0]
        if len(m): print('  tag',q,len(K),'matches',[(V[I[k]][0],round(d[k]/as2,2))+rows[K[j[k]]][3:] for k in m][:12])
for nm,r0,d0 in (('14277','18:08:26.85','-26:40:54.0'),('05506','17:52:29.85','-29:55:34.7'),('04308','17:50:45.35','-33:58:01.4')):
    d=np.hypot((a[:,0]-ra(r0))*np.cos(np.radians(dec(d0))),a[:,1]-dec(d0))*3600; k=d.argsort()[:3]; print(nm,[(round(d[x],2),)+rows[x][2:] for x in k])
