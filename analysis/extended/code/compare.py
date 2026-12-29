"""Compare 18 matrices with WSpiller/MVMR results from R."""
import pandas as pd,numpy as np
from pathlib import Path
d=Path('results')
a=pd.read_csv(d/'coefficients.csv').merge(pd.read_csv(d/'heterogeneity.csv'),on=['model','endpoint','n'])
a['file']='fit_'+a.model+'_'+a.endpoint+'.tsv'
audit=[]
for fn,co in [('R_check.csv',''),('R_check_corr.csv','_corr')]:
    r=pd.read_csv(d/fn)
    c=a.merge(r,on=['file','exposure'],suffixes=('','_R'),validate='one_to_one')
    assert len(a)==len(r)==len(c)==60
    assert np.all(c.n==c.N_SNP)
    for k,q in [('beta','beta_R'),('F_cond' if not co else 'F_corr','F_cond_R'),('MRE_SE','SE_mre'),('MRE_P','P_z'),('HC3_SE','HC3_SE_R'),('HC3_P','HC3_P_R'),('Q','Q_IVW'),('QA'+co,'Q_A')]:
        err=abs(c[k]-c[q]).max()
        np.testing.assert_allclose(c[k],c[q],rtol=1e-7,atol=1e-10)
        audit.append(dict(source=fn,item=k,n=len(c),max_absolute_error=err))
print('Checked',len(a),'coefficient rows; maximum absolute error',max(x['max_absolute_error'] for x in audit))
pd.DataFrame(audit).to_csv(d/'check_summary.csv',index=False)
