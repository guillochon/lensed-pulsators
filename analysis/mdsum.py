import json,numpy as np,pandas as pd
z=pd.read_pickle('work/md/rate.pkl').drop_duplicates('id').set_index('id').rate; z=z.fillna(0)
G=lambda r,m=0:'det' in r and r['det']>=100 and r['source']>=25 and r['shape']>=10 and (r['nl']+r['nr']>=5 if m else True)
def row(n,f,e,m=0,cap=1e9):
    S=[r for r in json.load(open(f)) if 'd' in r or 'span' in r]; S=[r for r in S if r.get('span')]; sy=np.array([min(r['span'],cap) for r in S])/365.25; N=float((z.reindex([r['id'] for r in S]).fillna(0).values*sy).sum()); s=f'{n}: stars {len(S)} star-yr {sy.sum():.0f} N {N:.4f}'
    if e:
        R=json.load(open(e)); p=np.mean([G(r,m) for r in R]); s+=f' eff {p:.3f}+-{np.sqrt(max(p*(1-p),1/len(R))/len(R)):.3f} n{len(R)} exp {N*p:.4f}'
    print(s)
row('bulge mira','work/md/mira_blg.json','work/md/inj_blg_src.json',1); row('disk mira','work/md/mira_gd.json','work/md/inj_gd_src.json',1)
row('bulge ds4','work/scan_ds.json','work/md/if_ds4.json'); row('gd ds','work/ext/mc_gd_dsct.json','work/md/if_gdds.json'); row('lmc ds','work/ext/mc_lmc_dsct.json',None,cap=3000); row('smc ds','work/ext/mc_smc_dsct.json',None,cap=3000)
row('asn mira','work/md/asn_mira_scan.json','work/md/asn_mira_src.json',1); row('asn ds','work/md/asn_dsct_scan.json','work/md/asn_dsct_src.json')
