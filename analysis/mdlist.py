# merged list of Miras and delta Scuti stars: OGLE (bulge, disk, LMC, SMC), ZTF (Chen 2020), ASAS-SN variables catalog
import re,glob,numpy as np,pandas as pd; from astropy.coordinates import SkyCoord; import astropy.units as u
R=[]
def ogle(reg,cl,dat,ident):
    P={}
    for l in open(dat):
        q=l.split(); P[q[0]]=(float(q[3]) if q[3]!='-' else np.nan, float(q[1]) if q[1] not in('-','99.999') else np.nan, float(q[2]) if q[2] not in('-','99.999') else np.nan)
    n=0
    for l in open(ident):
        q=l.split()
        if q[0] not in P: continue
        m=re.search(r'(\d\d:\d\d:\d\d\.\d+) +([+-]\d\d:\d\d:\d\d\.\d+)',l)
        if m: R.append((q[0],'ogle_'+reg,cl,m[1],m[2],*P[q[0]])); n+=1
    print(reg,cl,len(P),n)
C='dl/cat/';M='dl/md/cat/'
ogle('blg','mira',C+'blg_Miras.dat',C+'blg_lpv_ident.dat'); ogle('gd','mira',C+'gd_Miras.dat',C+'gd_lpv_ident.dat'); ogle('blg','dsct',C+'blg_dsct.dat',C+'blg_dsct_ident.dat'); ogle('gd','dsct',C+'gd_dsct.dat',C+'gd_dsct_ident.dat')
for r in('lmc','smc'): ogle(r,'mira',M+r+'_Miras.dat',M+r+'_lpv_ident.dat'); ogle(r,'dsct',M+r+'_dsct.dat',M+r+'_dsct_ident.dat')
o=pd.DataFrame(R,columns='id survey cls ra de per m1 m2'.split()); c=SkyCoord(o.ra.values,o.de.values,unit=('hourangle','deg')); o['ra']=c.ra.deg; o['de']=c.dec.deg
def tsv(f):
    L=[l.rstrip('\n').split('\t') for l in open(f,encoding='utf8') if l.strip() and l[0]!='#']; d=pd.DataFrame(L[3:],columns=L[0]); return d
Z=[]
for t,cl in(('DSCT','dsct'),('Mira','mira')):
    d=tsv(M+f'ztf_{t}.tsv'); n=lambda k:pd.to_numeric(d[k].str.strip(),errors='coerce'); Z.append(pd.DataFrame(dict(id=d.ID.str.strip(),survey='ztf',cls=cl,ra=n('RAJ2000'),de=n('DEJ2000'),per=n('Per'),m1=n('rmag'),m2=n('gmag'),npt=n('Ng').fillna(0)+n('Nr').fillna(0))))
for t,cl in(('DSCT','dsct'),('HADS','dsct'),('M','mira')):
    d=tsv(M+f'asn_{t}.tsv'); n=lambda k:pd.to_numeric(d[k].str.strip(),errors='coerce'); Z.append(pd.DataFrame(dict(id=d['ASASSN-V'].str.strip(),survey='asassn',cls=cl,ra=n('_RAJ2000'),de=n('_DEJ2000'),per=n('Per'),m1=n('Vmag'),K=n('Ksmag'),J=n('Jmag'))))
z=pd.concat([o]+Z,ignore_index=True); c=SkyCoord(z.ra.values*u.deg,z.de.values*u.deg); z['l'],z['b']=c.galactic.l.deg,c.galactic.b.deg
# unique stars: friends within 2" of the same class
i,j,_,_=c.search_around_sky(c,2*u.arcsec); from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
k=(z.cls.values[i]==z.cls.values[j]); z['star']=connected_components(coo_matrix((np.ones(k.sum()),(i[k],j[k])),shape=(len(z),)*2))[1]
z.to_pickle('work/md/list.pkl'); print(z.groupby(['cls','survey']).size()); print('unique',z.drop_duplicates('star').cls.value_counts().to_dict())
z[z.cls=='mira'][['ra','de']].reset_index().rename(columns={'index':'n'}).to_csv('work/md/xm.csv',index=False)
