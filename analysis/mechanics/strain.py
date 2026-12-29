"""Two-exposure MVMR post hoc strain-rate screen. No outcome effect-based selection."""
from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import norm,chi2
import check_mvmr
out=Path('results');out.mkdir(exist_ok=True)
def harmonize(i):
    instr=pd.read_csv('inputs/tools.csv')
    raw=pd.read_csv('inputs/%d.tsv'%i,sep='\t')
    assert len(instr)==116 and instr.rsid.is_unique
    audit=[]
    for r in instr.to_dict('records'):
        g=raw[(raw.chromosome==r['chr'])&(raw.base_pair_location==r['bp37'])]
        both={r['EA'],r['OA']}
        pal=both in [{'A','T'},{'G','C'}]
        rec=dict(r,pal=pal,qc='missing_position')
        audit.append(rec)
        if not len(g):continue
        g=g[g.effect_allele.isin(both)&g.other_allele.isin(both)&(g.effect_allele!=g.other_allele)]
        if len(g)!=1:
            rec['qc']='allele_or_duplicate';continue
        a=g.iloc[0]
        direction=1 if a.effect_allele==r['EA'] else -1
        f=a.effect_allele_frequency if direction==1 else 1-a.effect_allele_frequency
        rec.update(raw_rsid=a.variant_id,sign=direction,by=direction*a.beta,sy=a.standard_error,aligned_eaf=f,info=a.INFO)
        if a.variant_id!=r['rsid']:rec['qc']='different_rsid'
        elif not np.isfinite([a.beta,a.standard_error,a.INFO,f]).all() or a.standard_error<=0 or a.INFO<.8:rec['qc']='se_or_info'
        elif pal and abs(f-.5)<.08:rec['qc']='palindrome'
        elif abs(f-r['pdff_eaf'])>.05:rec['qc']='frequency'
        else:rec['qc']='keep'
    d=pd.DataFrame(audit)
    d.to_csv(out/f'audit_{i}.csv',index=False)
    print(i,d.qc.value_counts().to_dict())
    return d[d.qc=='keep'].copy()
def mvmr(d,label):
    x,sx,m,sm,y,sy=d[['bx','sx','bm','sm','by','sy']].values.T
    def strength(x,sx,m,sm):
        slope=x@m/(m@m)
        return np.sum((x-slope*m)**2/(sx**2+slope**2*sm**2))/(len(x)-1)
    X=np.column_stack([x,m])/sy[:,None]
    Y=y/sy
    mat=np.linalg.inv(X.T@X)
    P=mat@X.T
    b=P@Y
    h=(P.T*X).sum(1);u=Y-X@b
    Q=u@u; df=len(u)-2
    se=np.sqrt(np.diag(mat)*max(1,Q/df))
    robust=np.linalg.norm(P*(u/(1-h)),axis=1)
    qa=np.sum((u*sy)**2/(sy**2+(sx*b[0])**2+(sm*b[1])**2))
    row=dict(model=label,n=len(x),n_liver=sum(d.source!='BMI'),F_PDFF=strength(x,sx,m,sm),F_BMI=strength(m,sm,x,sx),Q=Q,Qp=chi2.sf(Q,df),QA=qa,QAp=chi2.sf(qa,df))
    for j,title in enumerate(['PDFF','BMI']):
        row[title+'_b']=b[j]
        for method,s in [('MRE',se[j]),('HC3',robust[j])]:
            for key,value in dict(SE=s,lo=b[j]-1.95996398454*s,hi=b[j]+1.95996398454*s,p=2*norm.sf(abs(b[j]/s))).items():
                row[title+'_'+method+'_'+key]=value
    return row
def run():
    results=[];leave=[]
    for i in [13,14]:
        d=harmonize(i)
        d[['rsid','bx','sx','bm','sm','by','sy']].to_csv(out/f'fit_{i}.tsv',sep='\t',index=False)
        for name,a in [('all',d),('exclude_palindromes',d[~d.pal]),('no_PNPLA3',d[d.gene!='PNPLA3']),('no_TM6SF2',d[d.gene!='TM6SF2']),('no_both',d[~d.gene.isin(['PNPLA3','TM6SF2'])])]:
            results.append(dict(gwas='GCST900190'+str(i),**mvmr(a,name)))
        for rs in d.rsid:
            leave.append(dict(gwas='GCST900190'+str(i),**mvmr(d[d.rsid!=rs],rs)))
    s=pd.DataFrame(results);s.to_csv(out/'strain_checks.csv',index=False)
    pd.DataFrame(leave).to_csv(out/'strain_loo.csv',index=False)
    print(s[['gwas','model','n','F_PDFF','PDFF_b','PDFF_MRE_lo','PDFF_MRE_hi','PDFF_MRE_p','PDFF_HC3_lo','PDFF_HC3_hi','PDFF_HC3_p','QAp']].round(5).to_string(index=False))
if __name__=='__main__':run()
