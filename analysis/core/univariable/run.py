"""Exploratory single-exposure linear IVW with multiplicative random effects."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import norm,chi2
base=Path(__file__).resolve().parent
inputs=base/'input'
out=base/'output'
out.mkdir(exist_ok=True)
def read(file):
    return pd.read_table(inputs/(file+'.tsv'),keep_default_na=False)
def save(df,name):
    df.to_csv(out/(name+'.csv'),index=False,float_format='%.10g',encoding='utf-8-sig')
names=['rsid','chromosome','effect_allele','other_allele','effect_allele_frequency','beta','standard_error','p_value']
x1=read('S5')
x2=read('S2').rename(columns=dict(zip(['Variant ID','CHR','A1','A2','A1Freq','Beta','SE','P','Nearest gene'],names+['gene'])))
assert len(x1)==12 and len(x2)==60
y=read('LVM')
def harmonize(x,y):
    yy=y[names].drop_duplicates()
    assert yy.rsid.is_unique and x.rsid.is_unique
    m=x[names+['gene']].merge(yy,on=names[:2],how='left',suffixes=('_x','_y'))
    m['qc']='keep'
    m['by']=np.nan
    for i,r in m.iterrows():
        a,b=r.effect_allele_x,r.other_allele_x
        c,d=r.effect_allele_y,r.other_allele_y
        if len(a)!=1 or len(b)!=1 or not r.rsid.startswith('rs'):
            m.loc[i,'qc']='non_SNV_or_non_rsID'
            continue
        if pd.isna(c):
            m.loc[i,'qc']='no_exact_match'
            continue
        if {a,b}!={c,d}:
            m.loc[i,'qc']='allele_mismatch'
            continue
        f,g=r.effect_allele_frequency_x,r.effect_allele_frequency_y
        g=g if a==c else 1-g
        if abs(f-g)>.05:
            m.loc[i,'qc']='EAF_mismatch'
            continue
        if {a,b} in [{'A','T'},{'C','G'}] and (abs(f-.5)<.08 or abs(g-.5)<.08):
            m.loc[i,'qc']='ambiguous_palindrome'
            continue
        m.loc[i,'by']=r.beta_y if a==c else -r.beta_y
    m['F']=(m.beta_x/m.standard_error_x)**2
    m['wald']=m.by/m.beta_x
    m['raw_information']=(m.beta_x/m.standard_error_y)**2
    return m
top=['rs738408','rs58542926']
def fit(z,label,analysis):
    b=z.beta_x.to_numpy()
    a=z.by.to_numpy()
    w=1/np.square(z.standard_error_y.to_numpy())
    v=sum(w*b*b)
    k=len(z)
    be=sum(w*a*b)/v
    Q=sum(w*(a-be*b)**2)
    se=np.sqrt(max(1,Q/(k-1))/v)
    return dict(dataset=label,analysis=analysis,k=k,estimate=be,se=se,lower=be-1.95996398*se,upper=be+1.95996398*se,
                p=2*norm.sf(abs(be/se)),Q=Q,Qp=chi2.sf(Q,k-1),min_F=z.F.min(),max_F=z.F.max(),
                top2_weight=z.loc[z.rsid.isin(top),'raw_information'].sum()/v,
                rough_MDE80=(norm.ppf(.975)+norm.ppf(.8))*se)
res=[]
loo=[]
def run_set(x,y,name,ld):
    m=harmonize(x,y)
    for i,r in m.loc[m.qc=='keep'].sort_values('p_value_x').iterrows():
        if m.at[i,'qc']!='keep':continue
        for a,b in ld:
            if r.rsid in [a,b]:
                other=a if r.rsid==b else b
                m.loc[(m.rsid==other)&(m.qc=='keep'),'qc']='LD_with_'+r.rsid
    ds=m[m.qc=='keep'].copy()
    m['weight']=np.where(m.qc=='keep',m.raw_information/ds.raw_information.sum(),0)
    save(m,'qc_'+name)
    tests={'main':[], 'omit_PNPLA3':top[:1],'omit_TM6SF2':top[1:],'omit_both':top,'omit_all_palindromes':[r.rsid for r in ds.itertuples() if {r.effect_allele_x,r.other_allele_x} in [{'A','T'},{'C','G'}]]}
    for desc,skip in tests.items():
        res.append(fit(ds[~ds.rsid.isin(skip)],name,desc))
    for rec in ds.itertuples():
        loo.append(fit(ds[ds.rsid!=rec.rsid],name,'omit_'+rec.rsid))
    print(name, m.qc.value_counts().to_dict())
def pairs(file):
    d=read(file)
    return d.loc[(d.dosage_r2>=.001)&((d.posA_GRCh37-d.posB_GRCh37).abs()<=10000000),['rsA','rsB']].values.tolist()
ld1=pairs('S5_pairs_EUR')
run_set(x1,y,'PDFF_LVM',ld1)
ld2=pairs('S2_pairs_EUR')
run_set(x2,y,'PDFF_BMIadj_LVM',ld2)
vol=read('lvedv').rename(columns=dict(zip(['SNP','CHR','ALLELE1','ALLELE0','A1FREQ','BETA','SE','P_BOLT_LMM'],names)))
run_set(x1,vol,'PDFF_LVEDV',ld1)
run_set(x2,vol,'PDFF_BMIadj_LVEDV',ld2)
save(pd.DataFrame(loo),'leave_one_out')
save(pd.DataFrame(res),'summary')
print(pd.DataFrame(res).round(4).to_string(index=False))
# Post hoc diagnostic: BMI-adjusted PDFF coefficients for the same variants and heart data.
# The adjusted subgroup is slightly smaller and the dosing frequency is used only for orientation.
adjusted=x1.merge(read('S5_BMI_effects'),on='rsid',validate='1:1')
sgn=np.where(adjusted.effect_allele==adjusted.allele1,1,-1)
assert len(adjusted)==12 and np.allclose(sgn*adjusted.beta_unadjusted,adjusted.beta)
assert np.all(np.where(sgn==1,adjusted.allele2,adjusted.allele1)==adjusted.other_allele)
adjusted['beta']=sgn*adjusted.beta_bmi
adjusted['standard_error']=np.abs(adjusted.beta)/norm.isf(adjusted.p_bmi/2)
adjusted['p_value']=adjusted.p_bmi
sensitive=[]
for label,yy in [('LVM',y),('LVEDV',vol)]:
    ds=harmonize(x1,yy)
    base_ids=ds[(ds.qc=='keep')&(~ds.rsid.isin(['rs344790','rs60204587']))].rsid
    for name,xx in [('S5_unadjusted',x1),('S5_BMI_adjusted',adjusted)]:
        part=harmonize(xx,yy)
        part=part[part.rsid.isin(base_ids)]
        assert len(part)==10 and (part.qc=='keep').all()
        sensitive.append(fit(part,label,name+'_same10'))
    # Additional diagnostic with lower LD cutoff stringency.
    for tag,xx,ld_file in [('S5',x1,'S5_pairs_EUR'),('S2',x2,'S2_pairs_EUR')]:
        r=harmonize(xx,yy)
        ld=read(ld_file)
        skip=set()
        for s in r[r.qc=='keep'].sort_values('p_value_x').rsid:
            if s not in skip:
                for u,v in ld.loc[ld.dosage_r2>=0.01,['rsA','rsB']].values:
                    if s in (u,v):skip.add(u if u!=s else v)
        sensitive.append(fit(r[(r.qc=='keep')&(~r.rsid.isin(skip))],label,tag+'_LD01'))
save(pd.DataFrame(sensitive),'checks')
