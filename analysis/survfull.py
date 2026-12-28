import sys; sys.path.insert(0,'py'); from injfull import *
for sc,d in(('o3','o3rr/phot/I'),('o4','blg_rrlyr/phot/I')):
    P=periods('dl','blg')
    for r in json.load(open(f'work/sv_{sc}.json')):
        if r.get('det',0)<100 or r['source']<25 or r['shape']<10: continue
        t,m,e=load(f'dl/x/{d}/{r["id"]}.dat'); f=mag(m-np.median(m)); z=Set('OGLE_I',t,f,np.maximum(f*e*.921,.002*f),P[r['id']][:1],8 if len(t)>200 else 5); F=Fit([z],'18:00:00','-29:00:00',r['s']['t0'],min(r['s']['te'],120)); x=[r['t0'],np.log(r['te']),r['u0']]; fl=flat(z,x); print(sc,r['id'],'det %.0f te %.2f nin %d flat %.1f ratio %.3f'%(r['det'],r['te'],int((abs((t-r['t0'])/r['te'])<1).sum()),fl,fl/r['det']))
