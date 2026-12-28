import sys,re; src=open(sys.argv[1]+'/xm.py').read().split("for lim in (0.5")[0]; sys.argv=[sys.argv[0],sys.argv[2]]; exec(src)
for tt in ('blg_rrlyr','blg_dsct','blg_lpv','blg_t2cep','blg_cep'):
    k=typ==tt; T=cKDTree(xyz(va[k,0],va[k,1])); o=[]
    for lim in (.3,.5,1,2):
        cnt=lambda dr,dd: np.isfinite(T.query(xyz(ea[:,0]+dr/np.cos(np.radians(ea[:,1])),ea[:,1]+dd),distance_upper_bound=lim*as2)[0]).sum()
        c=[cnt(R/3600*np.cos(a),R/3600*np.sin(a)) for R in (15,20,25,30,40,50,60,75) for a in np.arange(12)*np.pi/6]; o.append(f'r<{lim}: real {cnt(0,0)} chance {np.mean(c):.2f}')
    print(tt,k.sum(),' | '.join(o))
