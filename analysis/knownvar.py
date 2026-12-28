# do the two old events repeat? later OGLE-IV behaviour of 04308 and 05506; ASAS-SN / ZTF reach at the known events
import sys; sys.path.insert(0,'py'); from scan import *
P={l.split()[0]:float(l.split()[3]) for l in open('dl/cat/blg_RRab.dat')}
for s in ('OGLE-BLG-RRLYR-04308','OGLE-BLG-RRLYR-05506'):
    for d in ('o3rr','blg_rrlyr'):
        f=f'dl/x/{d}/phot/I/{s}.dat'
        if not os.path.exists(f): print(s,d,'none'); continue
        t,m,e=load(f); q=10**(-.4*(m-np.median(m))); M,_,_=model(t,q,q*e*.921,[P[s]]); r=-2.5*np.log10(np.maximum(q/M,.1)); yr=np.floor((t-t.min())/365.25)
        print(s,d,'%.0f-%.0f'%(t.min(),t.max()),len(t),'seasonal median residual (mag):',[(round(float(np.median(t[yr==y]))),round(float(np.median(r[yr==y])),3),int((yr==y).sum())) for y in np.unique(yr)])
