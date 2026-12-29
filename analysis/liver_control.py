"""Positive control: FinnGen R12 fibrosis and cirrhosis of liver (K11_FIBROCHIRLIV)."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import norm, chi2

HOME = Path(__file__).resolve().parent
def inputs(src):
    u = pd.read_csv(src/'core/univariable/output/qc_PDFF_LVM.csv',float_precision='round_trip')
    u = u.loc[u.qc.eq('keep')].rename(columns=dict(chromosome='chr',effect_allele_x='EA',
        other_allele_x='OA',effect_allele_frequency_x='pdff_eaf',beta_x='bx',standard_error_x='sx'))
    folder = src/'core/MVMR/results'
    m = pd.read_csv(folder/'instruments.csv',float_precision='round_trip').query("model=='primary'")
    s = pd.read_csv(folder/'selection.csv',float_precision='round_trip').query("model=='primary' and qc=='keep'")
    m = m.merge(s[['rsid','pdff_eaf']],validate='one_to_one')
    assert len(u)==10 and len(m)==116
    basic = ['rsid','chr','EA','OA','pdff_eaf','bx','sx']
    return [('PDFF',u[basic]),('PDFF + BMI',m[basic+['bm','sm']])]

def harmonise(t,raw):
    records=[]
    for r in t.to_dict('records'):
        rows=raw[raw.rsid.eq(r['rsid'])]
        a,b=r['EA'],r['OA']
        same=rows[(rows['#chrom'].astype(str)==str(r['chr'])) &
                  (((rows.alt==a)&(rows.ref==b))|((rows.alt==b)&(rows.ref==a)))]
        if len(same)!=1:
            r['status']='missing' if not len(rows) else ('mismatch' if not len(same) else 'duplicate')
        else:
            y=same.iloc[0]
            sign=1 if a==y.alt else -1
            f=y.af_alt if sign==1 else 1-y.af_alt
            r.update(pos38=y.pos,alt=y.alt,ref=y.ref,eaf_outcome=f,by=sign*y.beta,sy=y.sebeta)
            r['status']='keep'
            if not np.isfinite([y.beta,y.sebeta,f,r['pdff_eaf']]).all() or y.sebeta<=0 or not 0<f<1:
                r['status']='invalid'
            elif abs(f-r['pdff_eaf'])>.05:
                r['status']='frequency'
            elif {a,b} in [{'A','T'},{'G','C'}] and min(abs(f-.5),abs(r['pdff_eaf']-.5))<.08:
                r['status']='palindrome'
        records.append(r)
    return pd.DataFrame(records)

def fit(label,table):
    d=table.loc[table.status.eq('keep')]
    multi='bm' in d
    x=d[['bx','bm'] if multi else ['bx']].to_numpy()
    y=d.by.to_numpy()
    s=d.sy.to_numpy()
    n,k=x.shape
    a=x/s[:,None]
    b=y/s
    beta,_,rank,_=np.linalg.lstsq(a,b,rcond=None)
    assert n>k and rank==k
    q=np.sum((b-a@beta)**2)
    se=np.sqrt(np.linalg.inv(a.T@a)[0,0]*max(1.,q/(n-k)))
    z=norm.ppf(.975)
    def strength(x,sx,m,sm):
        slope=(m@x)/(m@m)
        return np.sum((x-slope*m)**2/(sx**2+(slope*sm)**2))/(n-1)
    return dict(model=label,candidates=len(table),retained=n,log_OR=beta[0],SE=se,
        OR=np.exp(beta[0]),lower95=np.exp(beta[0]-z*se),upper95=np.exp(beta[0]+z*se),
        P=2*norm.sf(abs(beta[0]/se)),Q=q,df=n-k,Q_P=chi2.sf(q,n-k),
        min_F_uni=None if multi else min((d.bx/d.sx)**2),
        conditional_F_PDFF=strength(d.bx,d.sx,d.bm,d.sm) if multi else None,
        conditional_F_BMI=strength(d.bm,d.sm,d.bx,d.sx) if multi else None)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--source',type=Path,default=HOME.parent/'reference')
    ap.add_argument('--output',type=Path,default=HOME.parent/'results'/'liver')
    args=ap.parse_args()
    raw=pd.read_table(HOME/'liver/associations.tsv',float_precision='round_trip')
    raw=raw.assign(rsid=raw.rsids.str.split(',')).explode('rsid')
    tabs=[]; results=[]
    for label,x in inputs(args.source):
        h=harmonise(x,raw)
        results.append(fit(label,h))
        tabs.append(h.assign(model=label))
    args.output.mkdir(parents=True,exist_ok=True)
    pd.concat(tabs,ignore_index=True).to_csv(args.output/'harmonisation.csv',index=False)
    pd.DataFrame(results).to_csv(args.output/'estimates.csv',index=False)
    print(pd.DataFrame(results).to_string(index=False))
