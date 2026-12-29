"""Post hoc HC3 WLS precision and influence diagnostics. These do not fix weak instruments, overlap or pleiotropy."""
from run import *
def load(n):
    return list(csv.DictReader(open(result/(n+'.csv'),encoding='utf-8-sig')))
summ=load('summary')
loo=load('leave_one_out')
records=[]
checks=[]
for label in settings:
    for ep in ['lvm','lvedv']:
        d=list(csv.DictReader(open(result/('fit_'+label+'_'+ep+'.tsv')),delimiter='\t'))
        x,m,y,sy=np.array([[float(r[k]) for k in ('bx','bm','by','sy')] for r in d]).T
        X=np.stack([x/sy,m/sy]).T
        P=np.linalg.inv(X.T@X)@X.T
        b=P@(y/sy)
        h=(P.T*X).sum(axis=1)
        u=y/sy-X@b
        se=np.linalg.norm(P*(u/(1-h)),axis=1)
        g=(P[0]**2)/np.sum(P[0]**2)
        ind=[j for j,r in enumerate(d) if r['rsid'] in ['rs738408','rs58542926','rs10401969']]
        sub=[l for l in loo if l['model']==label and l['outcome']==ep]
        stat=dict(model=label,outcome=ep,k=len(d),beta=b[0],HC3_SE=se[0],HC3_lower=b[0]-1.95996398454*se[0],HC3_upper=b[0]+1.95996398454*se[0],HC3_P=2*norm.sf(abs(b[0]/se[0])),top2_information=sum(g[j] for j in ind))
        if sub:
            assert len(sub)==len(d)
            eff=[float(r['pdff_beta']) for r in sub]
            p=[float(r['pdff_p']) for r in sub]
            stat.update(LOO_min=min(eff),LOO_max=max(eff),max_p=max(p),LOO_P_ge05=sum(v>=.05 for v in p))
        for j,r in enumerate(d):
            drop=b[0]-P[0,j]*u[j]/(1-h[j])
            if sub:
                assert abs(drop-next(float(k['pdff_beta']) for k in sub if k['omit']==r['rsid']))<1e-8
            records.append(dict(model=label,outcome=ep,rsid=r['rsid'],leverage=h[j],contribution_Q=u[j]**2,partial_PDFF_info=g[j],beta_omit=drop))
        checks.append(stat)
export('robustness',checks)
export('influence',records)
