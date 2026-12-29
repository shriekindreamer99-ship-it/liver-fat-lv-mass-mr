#!/usr/bin/env python3
"""Reproduce cardiac MR estimates from harmonised summary data."""
from pathlib import Path
import argparse, csv, datetime, hashlib, os, shutil, subprocess, sys, tempfile, platform
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
os.environ['PYTHONHASHSEED']='0'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
os.environ['PYTHONUTF8']='1'
import numpy as np
import pandas as pd
import scipy

HOME=Path(__file__).resolve().parent
REF=HOME/'reference'
SRC=HOME/'analysis'
UNI='core/univariable'
BASE='core/MVMR'
EXT='extended'
SENS='pleiotropy'
LVMI='lvmi_hc3'
LVMI_TABLES=('Data_S6_LVMI','Table_S4a','Table_S4b','Table_S4c','Table_S4d','Table_S5','leave_one_out_HC3')
# Input tables that serve more than one step are stored once and copied into the run folder.
SHARED={'core/MVMR/data/PDFF12.tsv':('core/univariable/input/S5.tsv','extended/data/PDFF12.tsv'),
        'core/MVMR/data/PDFF60.tsv':('core/univariable/input/S2.tsv',),
        'core/MVMR/data/EstBB_leads.tsv':('extended/data/EstBB_leads.tsv',)}
def read(p):
    return pd.read_csv(p,sep='\t' if p.suffix=='.tsv' else ',',float_precision='round_trip',
                       encoding='utf-8-sig',low_memory=False)
def checksums():
    for line in (HOME/'analysis.sha256').read_text(encoding='utf8').splitlines():
        digest,rel=line.split('  ',1)
        data=(HOME/rel).read_bytes()
        # Git on Windows may have turned LF into CRLF, which changes no value.
        if digest not in [hashlib.sha256(d).hexdigest() for d in (data,data.replace(b'\r\n',b'\n'))]:
            raise ValueError('Checksum mismatch, download the repository again: '+rel)

def compare(root,relative,audit,keys=None):
    """Compare with the reference row by row, allowing rounding differences between numerical libraries."""
    actual=read(root/relative)
    expected=read(REF/relative)
    if keys:
        actual=actual.sort_values(keys).reset_index(drop=True)
        expected=expected.sort_values(keys).reset_index(drop=True)
    try:
        pd.testing.assert_frame_equal(actual,expected,check_dtype=False,check_exact=False,
                                      rtol=1e-7,atol=1e-10,check_like=True)
    except AssertionError as e:
        raise ValueError('Differs from the reference: '+str(relative)) from e
    audit.append((str(relative),len(actual),'PASS'))

def overview(root):
    """Two rows for model B and 18 for the extended models. The tier-wise correction does not apply to model B."""
    base=root/BASE/'results'
    more=root/EXT/'results'
    h=read(base/'robustness.csv').query("model=='primary'")
    b=read(base/'summary.csv').query("model=='primary' and omit=='none'").merge(h,on=['outcome','model','k'])
    a=read(more/'PDFF.csv').merge(read(more/'heterogeneity.csv')[['endpoint','model','n','Q','QA']],on=['endpoint','model','n'])
    entries=[]
    for _,r in b.iterrows():
        entries.append([r.outcome.upper(),'B',r.k,r.pdff_beta,r.pdff_lo,r.pdff_hi,r.pdff_p,None,None,
                        r.HC3_P,r.F_PDFF,r.F_BMI,None,None,r.Q,r.QA,r.QA_p])
    for _,r in a.iterrows():
        entries.append([r.endpoint,r.model,r.n,r.beta,r.MRE_lo,r.MRE_hi,r.MRE_P,r.P_Bonferroni,r.planned_tests,
                        r.HC3_P,r.F_PDFF,r.F_BMI,r.F_SBP,r.F_T2D,r.Q,r.QA,r.QA_P])
    df=pd.DataFrame(entries,columns='endpoint model n beta low high P P_adj tests P_HC3 F_PDFF F_BMI F_SBP F_T2D Q_IVW Q_A P_QA'.split())
    endpoints=['LVM','LVEDV','WT','PDSR_L','PDSR_R','MVR']
    labels=['LV mass','LV end-diastolic volume','Mean LV wall thickness','Longitudinal peak early-diastolic strain rate',
            'Radial peak early-diastolic strain rate','LV mass-to-volume ratio']
    units=['g','transformed SD','GWAS scale','GWAS scale','GWAS scale','transformed SD']
    df['order']=df.endpoint.map({k:i for i,k in enumerate(endpoints)})
    df=df.sort_values('order',kind='stable').drop(columns='order')
    df.insert(0,'tier',df.endpoint.map(dict(zip(endpoints,['primary','secondary','secondary']+3*['exploratory']))))
    df.insert(1,'outcome',df.endpoint.map(dict(zip(endpoints,labels))))
    df.insert(2,'unit',df.endpoint.map(dict(zip(endpoints,units))))
    assert len(df)==20 and not df.duplicated(['model','endpoint']).any()
    assert len(df[df.model=='B'])==2 and df.P_adj.notna().sum()==18
    df.to_csv(root/'PDFF_overview.csv',index=False,encoding='utf-8-sig')
    return df

def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument('--quick',action='store_true',help='skip the eight post hoc pleiotropy analyses')
    arg.add_argument('--lvmi-hc3-only', action='store_true',
                     help='repeat only the instrument selection, LVMI and HC3 analyses, and check Data S6 and Tables S4a-S5')
    arg.add_argument('--workers',type=int,default=2,choices=range(1,9),help='parallel processes, default 2')
    arg.add_argument('--r',action='store_true',help='repeat the R checks with the local Rscript and MVMR')
    opt=arg.parse_args()
    if opt.lvmi_hc3_only and (opt.r or opt.quick):
        arg.error('--lvmi-hc3-only is a separate Python workflow. Use it on its own.')
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        raise RuntimeError('Run without -O or PYTHONOPTIMIZE; the checks need assertions.')
    checksums()
    if opt.r and not shutil.which('Rscript'):
        raise SystemExit('Rscript not found. Leave out --r, or install R and add it to PATH.')
    rsrc=os.environ.get('MVMR_SRC')
    if rsrc: rsrc=str(Path(rsrc).expanduser().resolve())
    runs=HOME/'runs'
    runs.mkdir(exist_ok=True)
    root=Path(tempfile.mkdtemp(prefix='MR_',dir=runs))
    shutil.copytree(SRC,root,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__'))
    for source,targets in SHARED.items():
        for target in targets: shutil.copy2(root/source,root/target)
    audit=[]
    def say(msg):
        print(msg,flush=True)
        with (root/'diagnostics.txt').open('a',encoding='utf8') as log: print(msg,file=log)
    def call(folder,*args):
        cwd=root/folder
        command=list(map(str,args))
        with (root/'diagnostics.txt').open('a',encoding='utf8') as log:
            print('>>',folder,*command,file=log,flush=True)
            result=subprocess.run(command,cwd=cwd,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode:
            print((root/'diagnostics.txt').read_text(encoding='utf8',errors='replace')[-1400:])
            raise RuntimeError('Run failed, see '+str(root/'diagnostics.txt'))
    def py(folder,*a):call(folder,sys.executable,*a)
    def r(folder,*a):call(folder,'Rscript',*a)
    def prior(folder,name):
        p=Path(folder)/'results'/name
        shutil.copy2(REF/p,root/p)
    say('Output folder '+str(root))
    say(f'Python {platform.python_version()} | NumPy {np.__version__} | pandas {pd.__version__} | SciPy {scipy.__version__}')
    def finish():
        with (root/'checks.csv').open('w',newline='',encoding='utf8') as f:
            w=csv.writer(f)
            w.writerow(['comparison_to_reference','rows','status'])
            w.writerows(audit)
        say('PASS: '+str(len(audit))+' result tables match the reference, see checks.csv.')
    if opt.lvmi_hc3_only:
        say('1/2  Instrument selection and the PDFF + BMI models')
    else:
        say('R checks: '+('repeated now' if opt.r else 'compared with the stored R results'))
        say('1/7  Univariable MR and sensitivity checks')
        py(UNI,'run.py')
        compare(root,f'{UNI}/output/summary.csv',audit)
        say('2/7  Instrument selection and the PDFF + BMI models')
    py(BASE,'run.py')
    py(BASE,'influence.py')
    for fn in ('summary','selection','instruments','leave_one_out','liver_only'):
        compare(root,f'{BASE}/results/{fn}.csv',audit)
    say(('2/2' if opt.lvmi_hc3_only else '3/7')+'  Indexed LV mass, HC3 analyses and Data S6')
    py(BASE, 'lvmi_hc3.py', '--output', root/LVMI)
    for name in LVMI_TABLES:
        keys=['rsID'] if name=='Data_S6_LVMI' else None
        compare(root, f'{LVMI}/{name}.csv', audit, keys)
    a=read(root/LVMI/'Table_S4d.csv')
    say(a[['outcome','omit','n','PDFF','PDFF_lo','PDFF_hi','PDFF_P',
           'PDFF_lo_HC3','PDFF_hi_HC3','PDFF_P_HC3']].round(5).to_string(index=False))
    if opt.lvmi_hc3_only:
        finish()
        return
    if opt.r:
        r(BASE,'verify.R',*([rsrc] if rsrc else []))
    else:
        z=read(root/BASE/'results/summary.csv').query("omit=='none'")
        u=read(REF/BASE/'results/R_verification.csv')
        both=z.merge(u,on=['model','outcome'],suffixes=('','_R'),validate='1:1')
        assert len(both)==24
        for a,b in [('pdff_beta','PDFF'),('bmi_beta','BMI'),('F_PDFF','F_PDFF_R'),('F_BMI','F_BMI_R'),('QA','QA_R')]:
            np.testing.assert_allclose(both[a],both[b],rtol=1e-7,atol=1e-10)
    say('4/7  Diastolic strain rates')
    py('mechanics','strain.py')
    py('mechanics','verify.py')
    compare(root,'mechanics/results/strain_checks.csv',audit)
    say('5/7  Six outcomes in three extended models: conditional F, heterogeneity and corrected P values')
    py(EXT,'code/prepare.py')
    py(EXT,'code/model.py')
    for name in ['R_check.csv','R_check_corr.csv']:
        if opt.r:
            add=['results/error_corr.csv'] if 'corr' in name else []
            r(EXT,'code/verify.R','results/fits','results/'+name,rsrc or '-',*add)
        else:prior(EXT,name)
    py(EXT,'code/compare.py')
    for name in ['coefficients','conditional_F','heterogeneity','selection']:
        compare(root,f'{EXT}/results/{name}.csv',audit)
    say('6/7  '+('MR-Egger and weighted median skipped (--quick)' if opt.quick else 'Eight MR-Egger and weighted median analyses, 10,000 samples each'))
    if not opt.quick:
        # The inputs are the variant tables fitted above. sensitivity.py checks them against input.sha256.
        (root/SENS/'input').mkdir()
        for end in ('LVM','LVEDV'):
            shutil.copy2(root/BASE/f'results/fit_primary_{end.lower()}.tsv',root/SENS/f'input/fit_B_{end}.tsv')
            for m in ('S','T','ST'): shutil.copy2(root/EXT/f'results/fits/fit_{m}_{end}.tsv',root/SENS/'input')
        py(SENS,'code/sensitivity.py','--workers',opt.workers)
        compare(root,f'{SENS}/results/sensitivity.csv',audit)
    result=overview(root)
    compare(root,"PDFF_overview.csv",audit)
    say('7/7  Positive control: liver fibrosis and cirrhosis')
    py('.', 'liver_control.py', '--source', root, '--output', root/'liver')
    compare(root,'liver/estimates.csv',audit)
    compare(root,'liver/harmonisation.csv',audit)
    py('.', 'validate_control.py')
    py('.', 'liver_sensitivity.py', '--input', root/'liver/harmonisation.csv', '--output', root/'liver')
    compare(root,'liver/exclusion.csv',audit)
    say(result.query("endpoint=='LVM'")[['model','n','beta','low','high','P','P_HC3','F_PDFF']].round(5).to_string(index=False))
    finish()
if __name__=='__main__':main()
