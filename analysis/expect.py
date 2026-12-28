import sys; sys.path.insert(0,sys.argv[1]); from scan import *; import re
from astropy.coordinates import SkyCoord; import astropy.units as u
D=sys.argv[2]; W=sys.argv[3]
T=[l.split() for l in open(D+'/ev/maps_table7.dat') if not l.startswith('#')]; T=[r for r in T if len(r)>=8]
L=np.array([float(r[1]) for r in T]);B=np.array([float(r[2]) for r in T]);G=np.array([float(r[5]) for r in T])*1e-6
g=G>0; Q=np.c_[np.ones(g.sum()),np.abs(B[g]),np.abs(L[g]-0.5)]; c=np.linalg.lstsq(Q,np.log(G[g]),rcond=None)[0]; print('fields',len(T),'ln fit',c)
pos={}
for f in glob.glob(D+'/cat/[bg]*_ident.dat'):
    if 'cep_' in f and 't2' not in f and 'gd' in f: pass
    for l in open(f,errors='replace'):
        m=re.search(r'(\d\d):(\d\d):(\d\d\.\d+) +([+-])(\d\d):(\d\d):(\d\d\.\d)',l)
        if m: h=m.groups(); pos[l.split()[0]]=(15*(float(h[0])+float(h[1])/60+float(h[2])/3600),(-1 if h[3]=='-' else 1)*(float(h[4])+float(h[5])/60+float(h[6])/3600))
def rate(ids):
    a=np.array([pos[i] for i in ids]); s=SkyCoord(a[:,0]*u.deg,a[:,1]*u.deg).galactic; l=s.l.wrap_at(180*u.deg).deg; b=s.b.deg
    d=np.hypot(l[:,None]-L,b[:,None]-B); j=d.argmin(1); r=np.where(d.min(1)<1.0,G[j],np.exp(c[0]+c[1]*np.abs(b)+c[2]*np.abs(l-.5))); return r,l,b,d.min(1)
J=lambda n:[r for r in json.load(open(f'{W}/{n}.json')) if 'd' in r and r['id'] in pos]
from sel import ok
def eff(n): 
    q=J(n); return {r['id']:ok(r) and abs(r['t0']-r['it0'])<max(5,r['ite']) for r in q}
for name,sc,inj in (('OGLE-IV bulge RRL','scan_rr','inj_rr'),('OGLE-III bulge RRL','scan_o3rr','inj_o3rr'),('OGLE-IV bulge dSct','scan_ds','inj_ds'),('OGLE-III dSct','scan_o3ds',None),('OGLE-IV bulge T2Cep','scan_t2',None),('OGLE-IV bulge Cep','scan_cep',None),('OGLE-IV disc RRL','scan_gdrr',None)):
    S=J(sc); r,l,b,dm=rate([x['id'] for x in S]); sp=np.array([x['span'] for x in S])/365.25; N=(r*sp).sum()
    s=f'{name}: N={len(S)} mean rate {r.mean()*1e6:.1f}e-6/yr star-years {sp.sum():.0f} raw events u0<1 {N:.2f}'
    if inj:
        e=eff(inj); q=[x for x in e]; rr,_,_,_=rate(q); spd={x['id']:x['span'] for x in S}; w=rr*np.array([spd.get(x,0) for x in q]); E=(w*np.array([e[x] for x in q])).sum()/w.sum(); s+=f' weighted eff {E:.2f} expected {N*E:.2f}'
    print(s,'| frac in Mroz fields %.2f'%(dm<1).mean())
for t,f in (('RRL',['blg_rrlyr']),('dSct',['blg_dsct']),('Mira',['blg_lpv']),('T2Cep',['blg_t2cep']),('Cep',['blg_cep'])):
    ids=[l.split()[0] for x in f for l in open(D+f'/cat/{x}_ident.dat',errors='replace') if l.split() and l.split()[0] in pos]; r,l,b,dm=rate(ids)
    rom=(l>-.6)&(l<1.9)&(b>-2.1)&(b<-.8); print(t,len(ids),'sum rate /yr %.3f'%r.sum(),'Rubin 10yr raw %.1f'%(10*r.sum()),'KMT area(|l|<9,-7<b<5,dm<1) sum/yr %.3f'%r[dm<1].sum(),'Roman-like box %.2f deg2 N %d density/deg2 %.0f mean rate %.1f'%(2.5*1.3,rom.sum(),rom.sum()/3.25,r[rom].mean()*1e6))
