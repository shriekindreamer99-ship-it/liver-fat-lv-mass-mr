"""Post hoc MR-Egger and weighted median analyses. Inputs are checked against input.sha256.
Runs from any folder. --workers 1 is supported. No outcomes enter SNP selection.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import csv,hashlib,warnings,argparse,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import norm,chi2
from scipy.optimize import linprog,OptimizeWarning
from multiprocessing import get_context
D=Path(__file__).resolve().parents[1]
out=D/'results'
suff={'B':'xm','S':'xms','T':'xmt','ST':'xmst'}
tests=[(y,m) for y in ('LVM','LVEDV') for m in ('B','S','T','ST')]
NBOOT=10_000
ROOT_SEED=20261213
def dump(path,rows):
    with path.open('w',newline='',encoding='utf8') as h:
        w=csv.DictWriter(h,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def load(y,m):
    with (D/'input'/f'fit_{m}_{y}.tsv').open() as h: data=list(csv.DictReader(h,delimiter='\t'))
    assert len({d['rsid'] for d in data})==len(data)
    def table(p):return np.array([[float(r[p+k]) for k in suff[m]+'y'] for r in data])
    b,se=table('b'),table('s')
    assert np.isfinite(b).all() and np.isfinite(se).all() and (se>0).all() and (b[:,0]!=0).all()
    return b,se
def record(p,b,s):
    q=norm.ppf(.975)
    return {p+k:x for k,x in [('beta',b),('se',s),('lo',b-q*s),('hi',b+q*s),('p',2*norm.sf(abs(b/s)))]}
def wls(x,y,sy):
    n,k=x.shape
    X=x/sy[:,None];Y=y/sy
    u,r=np.linalg.qr(X,mode='reduced')
    assert np.linalg.matrix_rank(r)==k
    inv=np.linalg.solve(r,u.T);b=inv@Y
    q=np.sum((Y-X@b)**2)
    return b,np.linalg.norm(inv,axis=1)*max(1.,np.sqrt(q/(n-k))),q
def median(x,y,bounds):
    # Dual form of min_b sum w_i |y_i-X_i b|. Solved with k equality constraints.
    # Sign of c = y gives the regression slopes as the equality marginals.
    ans=linprog(y,A_eq=x.T,b_eq=np.zeros(x.shape[1]),bounds=bounds,method='highs-ds',
            options={'presolve':False,'threads':1,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    if not ans.success: raise RuntimeError(ans.message)
    b=ans.eqlin.marginals
    val=bounds[:,1]@np.abs(y-x@b)
    gap=abs(val+ans.fun)/(1+val)
    if not np.isfinite(gap) or gap>1e-7:raise ValueError(('dual gap',gap))
    return b,gap
def analyze(arg):
    warnings.filterwarnings('ignore',category=OptimizeWarning,message='Unrecognized options detected.*threads.*')
    j,seed=arg
    yname,m=tests[j]
    B,SE=load(yname,m)
    x,y=B[:,:-1],B[:,-1];sy=SE[:,-1]
    n,k=x.shape
    iv,ivse,q=wls(x,y,sy)
    qa=np.sum((y-x@iv)**2/(sy**2+np.sum((SE[:,:-1]*iv)**2,axis=1)))
    ori=np.sign(x[:,0])
    slopes,ses,qe=wls(np.column_stack([np.ones(n),x*ori[:,None]]),y*ori,sy)
    w=sy**-2;w/=np.mean(w)
    bounds=np.column_stack([-w,w])
    med,gap=median(x,y,bounds)
    base=dict(endpoint=yname,model=m,n=n,n_flipped=int((ori<0).sum()),k=k,**record('IVW_',iv[0],ivse[0]),QA=qa,QA_p=chi2.sf(qa,n-k),
              **record('Egger_',slopes[1],ses[1]),**record('intercept_',slopes[0],ses[0]),Q_Egger=qe,df_Egger=n-k-1)
    medpt={'endpoint':yname,'model':m,**dict(zip(['b'+s for s in 'xmst'],[med[suff[m].index(s)] if s in suff[m] else '' for s in 'xmst']))}
    dump(out/f'point_{m}_{yname}.csv',[medpt])
    rng=np.random.default_rng(seed);boot=np.empty((NBOOT,k))
    for i in range(NBOOT):
        Z=rng.normal(B,SE)
        boot[i],g=median(Z[:,:-1],Z[:,-1],bounds)
        gap=max(g,gap)
    assert np.isfinite(boot).all()
    np.savez_compressed(out/f'bootstrap_{m}_{yname}.npz',pdff=boot[:,0])
    mse=np.std(boot,axis=0,ddof=1)
    res=dict(**base,**record('median_',med[0],mse[0]),bootstrap_n=len(boot),rng_root=ROOT_SEED,stream=j,max_dual_gap=gap)
    print(yname,m,'verified',len(boot),'bootstrap samples',flush=True)
    return res,medpt
if __name__=='__main__':
    args=argparse.ArgumentParser();args.add_argument('--workers',type=int,default=4);opt=args.parse_args()
    for line in (D/'input.sha256').read_text().splitlines():
        sig,rel=line.split('  ',1)
        assert hashlib.sha256((D/rel).read_bytes()).hexdigest()==sig,rel
    out.mkdir(exist_ok=True)
    jobs=list(enumerate(np.random.SeedSequence(ROOT_SEED).spawn(len(tests))))
    with ProcessPoolExecutor(max_workers=opt.workers,mp_context=get_context('spawn')) as pool:
        ans=list(pool.map(analyze,jobs))
    dump(out/'sensitivity.csv',[v[0] for v in ans])
    dump(out/'median_pts.csv',[v[1] for v in ans])
    for y,m in tests:(out/f'point_{m}_{y}.csv').unlink(missing_ok=True)
