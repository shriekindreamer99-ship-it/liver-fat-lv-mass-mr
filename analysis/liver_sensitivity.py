"""Exploratory two-variant exclusion for the BMI-conditional liver control."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from liver_control import fit

def main():
    root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=root/'reference/liver/harmonisation.csv')
    parser.add_argument('--output',type=Path,default=root/'results/liver')
    args=parser.parse_args()
    panel=pd.read_csv(args.input,float_precision='round_trip')
    base=panel[(panel.model=='PDFF + BMI') & (panel.status=='keep')].copy()
    exclude={'rs738408','rs58542926'}
    if not (len(base)==87 and base.rsid.is_unique and exclude<=set(base.rsid)):
        raise ValueError('Unexpected instrument set for the BMI-conditional positive control')
    sub=base[~base.rsid.isin(exclude)].copy()
    result=fit('PDFF + BMI',sub)
    result.update(parent_n=len(base),omitted='PNPLA3 rs738408, TM6SF2 rs58542926',
                  analysis='exploratory',weak_PDFF=result['conditional_F_PDFF']<10)
    # Independent normal-equation check, with inverse outcome variance weights.
    x=sub[['bx','bm']].to_numpy()
    w=1/sub.sy.to_numpy()**2
    y=sub.by.to_numpy()
    cov=np.linalg.inv(x.T@(x*w[:,None]))
    coef=cov@x.T@(w*y)
    Q=w@((y-x@coef)**2)
    se=np.sqrt(cov[0,0]*max(1,Q/(len(x)-2)))
    slope=np.linalg.lstsq(x[:,1:],x[:,0],rcond=None)[0][0]
    F=np.sum((x[:,0]-slope*x[:,1])**2/(sub.sx**2+(slope*sub.sm)**2))/(len(x)-1)
    np.testing.assert_allclose([coef[0],se,Q,F],[result[k] for k in ('log_OR','SE','Q','conditional_F_PDFF')],rtol=1e-10)
    args.output.mkdir(parents=True,exist_ok=True)
    pd.DataFrame([result]).to_csv(args.output/'exclusion.csv',index=False)
    print('Two-variant exclusion', result['retained'], 'OR',result['OR'],'conditional F',F)
if __name__=='__main__':
    main()
