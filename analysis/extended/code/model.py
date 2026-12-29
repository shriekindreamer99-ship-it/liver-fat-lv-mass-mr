"""Fit the extended MVMR expansions by weighted regression. Report one F for each column."""
from prepare import *
from scipy.stats import norm,chi2
import pandas as pd
def fit(m,end,rho):
    data=pd.read_table(F/f'fit_{m}_{end}.tsv',float_precision='round_trip')
    v=models[m]
    x=data[['b'+a for a in v]].values
    sx=data[['s'+a for a in v]].values
    y=data.by.values
    sy=data.sy.values
    n,k=x.shape;df=n-k
    assert n>k and np.all(sx>0) and np.all(sy>0)
    key=dict(model=m,endpoint=end,n=n)
    cols=[exposure[a] for a in v]
    R=rho.loc[cols,cols].to_numpy()
    X=x/sy[:,None];Y=y/sy
    U,T=np.linalg.qr(X,mode='reduced')
    assert np.linalg.matrix_rank(T)==k
    A=np.linalg.solve(T,U.T);b=A@Y
    h=np.sum(U**2,axis=1);residual=Y-X@b
    q=residual@residual
    def var(a,c):
        vec=sx*a
        return ((vec@c)*vec).sum(1)
    def qa(c):return np.sum((y-x@b)**2/(sy**2+var(b,c)))
    q0=qa(np.eye(k));qR=qa(R)
    se=np.linalg.norm(A,axis=1)*max(1,np.sqrt(q/df))
    robust=np.linalg.norm(A*(residual/(1-h)),axis=1)
    stat=dict(**key,df=df,Q=q,Q_P=chi2.sf(q,df),QA=q0,QA_P=chi2.sf(q0,df),QA_corr=qR,QA_corr_P=chi2.sf(qR,df))
    fs={};fr={}
    for j,label in enumerate(cols):
        tmp=np.arange(k)!=j
        a=-np.ones(k)
        a[tmp]=np.linalg.lstsq(x[:,tmp],x[:,j],rcond=None)[0]
        def strength(C):return np.sum((x@a)**2/var(a,C))/(n-k+1)
        fs[label]=strength(np.eye(k));fr[label]=strength(R)
    row=dict(**key,**{'F_'+z:fs.get(z,'') for z in exposure.values()},**{'F_corr_'+z:fr.get(z,'') for z in exposure.values()},minF=min(fs.values()),minF_corr=min(fr.values()),F_warning=','.join(z for z in cols if min(fs[z],fr[z])<10) or 'none')
    results=[]
    for j,label in enumerate(cols):
        line=dict(**key,exposure=label,F_cond=fs[label],F_corr=fr[label],beta=b[j])
        for method,s in [('MRE',se[j]),('HC3',robust[j])]:
            for z,val in [('SE',s),('lo',b[j]-1.959963984540054*s),('hi',b[j]+1.959963984540054*s),('P',2*norm.sf(abs(b[j]/s)))]:line[method+'_'+z]=val
        if j==0:
            line['planned_tests']=ends[end];line['P_Bonferroni']=min(1.,line['MRE_P']*ends[end])
        results.append(line)
    return row,stat,results
if __name__=='__main__':
    rho=pd.read_csv(O/'error_corr.csv',index_col=0)
    rows=[];fr=[];stats=[];summary=[]
    for y in ends:
        for m in models:
            f,a,r=fit(m,y,rho)
            rows.extend(r);fr.append(f);stats.append(a);summary.append(dict(**r[0],**{k:v for k,v in f.items() if k not in r[0]},QA_P=a['QA_P'],QA_corr_P=a['QA_corr_P']))
    for fn,items in [('coefficients',rows),('conditional_F',fr),('heterogeneity',stats),('PDFF',summary)]:dump(O/(fn+'.csv'),items)
    print(pd.DataFrame(summary)[['endpoint','model','n','beta','MRE_lo','MRE_hi','MRE_P','P_Bonferroni','HC3_P','F_PDFF','F_BMI','F_SBP','F_T2D','F_corr_PDFF','F_warning']].to_string(index=False,float_format=lambda x:f'{x:.5g}'))
