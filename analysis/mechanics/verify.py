"""Independent QR-based validation of estimates and HC3 leave-one-out identities."""
import numpy as np
import pandas as pd
from check_mvmr import check
for i in (13,14):
    label='GCST900190'+str(i)
    full=pd.read_csv('results/strain_checks.csv').query("model=='all' and gwas==@label").iloc[0]
    dat=pd.read_csv(f'results/fit_{i}.tsv',sep='\t')
    x=dat[['bx','sx','bm','sm','by','sy']].to_numpy()
    qr=next(check(x))
    for k,q in [('beta','PDFF_b'),('F_cond','F_PDFF'),('SE_mre','PDFF_MRE_SE'),('Q_A','QA'),('Q_IVW','Q')]:
        np.testing.assert_allclose(qr[k],full[q],rtol=1e-7,atol=1e-12)
    loo=pd.read_csv('results/strain_loo.csv').query("gwas==@label").set_index('model').loc[dat.rsid]
    beta_without=np.array([next(check(np.delete(x,j,axis=0)))['beta'] for j in range(len(dat))])
    np.testing.assert_allclose(loo.PDFF_b,beta_without,rtol=1e-7,atol=1e-12)
    np.testing.assert_allclose(np.linalg.norm(beta_without-qr['beta']),full.PDFF_HC3_SE,rtol=1e-7)
    print(label, 'OK',len(dat),'SNPs, leave-one-out beta range',np.min(beta_without),np.max(beta_without))
