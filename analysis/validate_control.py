"""Verify the control with the cardiac IVW estimators and raw FinnGen alleles."""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
import numpy as np
import pandas as pd
import runpy
D=Path(__file__).resolve().parent
with redirect_stdout(StringIO()):
    uni=runpy.run_path(str(D/'core/univariable/run.py'))['fit']
    multi=runpy.run_path(str(D/'core/MVMR/run.py'))['regress']
raw=pd.read_table(D/'liver/associations.tsv')
raw=raw.assign(rsid=raw.rsids.str.split(',')).explode('rsid')
est=pd.read_csv(D/'liver/estimates.csv')
data=pd.read_csv(D/'liver/harmonisation.csv')
for r in est.itertuples():
    z=data[(data.model==r.model)&(data.status=='keep')].copy()
    for v in z.itertuples():
        row=raw.loc[(raw.rsid==v.rsid)&(raw.pos==v.pos38)].squeeze()
        assert (row.alt,row.ref) in [(v.EA,v.OA),(v.OA,v.EA)]
        np.testing.assert_allclose([v.by,v.sy],[row.beta if row.alt==v.EA else -row.beta,row.sebeta],rtol=1e-10)
    if r.model=='PDFF':
        a=uni(z.assign(beta_x=z.bx,standard_error_y=z.sy,F=(z.bx/z.sx)**2,raw_information=(z.bx/z.sy)**2),r.model,'IVW')
        vals=[a['estimate'],a['se'],a['p'],a['Q']]
    else:
        rows=z.assign(b_control=z.by,s_control=z.sy,source='control').to_dict('records')
        a=multi(rows,'control','PDFF + BMI')
        vals=[a['pdff_beta'],a['pdff_se'],a['pdff_p'],a['Q']]
        np.testing.assert_allclose([a['F_PDFF'],a['F_BMI']],[r.conditional_F_PDFF,r.conditional_F_BMI])
    np.testing.assert_allclose(vals,[r.log_OR,r.SE,r.P,r.Q],rtol=1e-8,atol=0)
    print(r.model,'PASS')
