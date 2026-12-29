"""two-exposure MVMR from the included summary-data extracts.
All information used to choose SNPs comes from exposure / LD files and availability
or quality of heart data. Cardiac effect sizes never enter instrument selection.
"""
from pathlib import Path
from collections import Counter, defaultdict
import csv, math, re
import numpy as np
from scipy.stats import norm, chi2, t
root=Path(__file__).resolve().parent
result=root/'results'
result.mkdir(exist_ok=True)
def read(name):
    with open(root/'data'/(name+'.tsv'),encoding='utf-8-sig') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def export(name,rows,sep=','):
    with open(result/(name+('.tsv' if sep=='\t' else '.csv')),'w',encoding='utf-8-sig' if sep==',' else 'utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),delimiter=sep)
        w.writeheader()
        w.writerows(rows)
def canon(i):
    return 'rs9581854' if i=='rs12016871' else i
def keyed(rows,key='rsid'):
    d={canon(row[key]):row for row in rows}
    assert len(d)==len(rows)
    return d
def snv(a,b): return len(a)==len(b)==1 and a!=b and {a,b}<=set('ACGT')
def load_associations(name,key='rsid'):
    d={}
    for r in read(name):
        if name=='giant':
            i=canon(r['SNP'])
            af=gn[i]['eaf_paper'] if i in gn else r['Freq1.Hapmap']
            a,b,beta,se,p=r['A1'],r['A2'],r['b'],r['se'],r['p']
        else:
            i=canon(r[key])
            a,b,beta,se,p,af=[r[k] for k in ('effect_allele','other_allele','beta','standard_error','p_value','effect_allele_frequency')]
        assert i not in d
        d[i]=(a,b,float(beta),float(se),float(p),float(af) if af not in ('','NA','.') else np.nan)
    return d
# Reconstruct the 1-Mb BMI lead list from all genome-wide significant Estonian hits.
records=[r for r in read('Estonian_hits') if snv(r['effect_allele'],r['other_allele']) and .01<float(r['effect_allele_frequency'])<.99 and float(r['p_value'])<5e-8 and float(r['standard_error'])>0]
records.sort(key=lambda r:(float(r['p_value']),-abs(float(r['beta'])/float(r['standard_error'])),int(r['chromosome']),int(r['base_pair_location'])))
pos=defaultdict(list)
eleads=[]
for z in records:
    q=int(z['base_pair_location'])
    if all(abs(q-p)>1000000 for p in pos[z['chromosome']]):
        pos[z['chromosome']].append(q)
        eleads.append(z)
assert len(eleads)==208 and keyed(eleads)==keyed(read('EstBB_leads'))
en=keyed(eleads)
gn=keyed(read('Locke77'))
plain=keyed(read('PDFF12'))
adj=keyed([r for r in read('PDFF60') if snv(r['A1'],r['A2']) and r['Variant ID'].startswith('rs')],'Variant ID')
assert (len(gn),len(plain),len(adj))==(77,12,47)
x0=load_associations('PDFF_unadjusted')
x1=load_associations('PDFF_BMI_adjusted','ID')
eb=load_associations('est')
gb=load_associations('giant','SNP')
mass=load_associations('LVM')
volume=load_associations('EDV')
for d,src,key in [(plain,x0,'beta'),(adj,x1,'Beta'),(en,eb,'beta')]:
    for i,r in d.items():
        assert i in src and abs(float(r[key])-src[i][2])<1.e-6,(i,key)
proxy={r['target']:r['proxy'] for r in read('proxy') if float(r['dosage_r2'])>=.90}
ref=keyed(read('withproxy_variants'))
pairs=read('withproxy_pairs')
def make_set(code,adjusted=False,bmi='EstBB',cutoff=5e-8,eaf=.05,ld=.001,pal=True):
    pdff=adj if adjusted else plain
    xs=x1 if adjusted else x0
    ms=gb if bmi=='GIANT' else eb
    bd=en if bmi=='EstBB' else gn
    m_ids={i for i,r in bd.items() if float(r['p_value'])<cutoff}
    p_ids={i:i for i in pdff}
    if bmi=='GIANT':
        for i,j in proxy.items():
            if i in p_ids and i not in ms:
                del p_ids[i]
                p_ids[j]=i
    kept=[]
    qc=[]
    for i in sorted(set(p_ids)|m_ids):
        orig=p_ids.get(i,i)
        gene=(pdff[orig].get('gene') or pdff[orig].get('Nearest gene')) if i in p_ids else ''
        src=('both' if i in m_ids else 'liver') if i in p_ids else 'BMI'
        info=dict(model=code,rsid=i,source=src,gene=gene,original_id=orig,qc='keep')
        qc.append(info)
        tables={'PDFF':xs,'BMI':ms,'LVM':mass,'LVEDV':volume,'reference':ref}
        missing=[n for n,r in tables.items() if i not in r]
        if missing:
            info['qc']='missing_'+'_'.join(missing)
            continue
        a,b,x,sx,px,fx=xs[i]
        A=ref[i]
        tab=[ms[i],mass[i],volume[i]]
        if not snv(a,b) or {a,b}!={A['A1'],A['A2']} or any({r[0],r[1]}!={a,b} for r in tab):
            info['qc']='alleles'
            continue
        def align(rec):
            j=1 if rec[0]==a else -1
            return j*rec[2],rec[3],rec[5] if j==1 else 1-rec[5]
        (m,sm,fm),(y,sy,fy),(v,sv,fv)=map(align,tab)
        freqs=[fx,fm,fy,fv]
        info.update(EA=a,OA=b,pdff_eaf=fx,bmi_eaf=fm,lvm_eaf=fy,lvedv_eaf=fv)
        if not np.isfinite(freqs).all() or min(sx,sm,sy,sv)<=0:
            info['qc']='missing_frequency_or_SE'
            continue
        ispal={a,b} in [{'A','T'},{'G','C'}]
        if ispal and (not pal or any(abs(f-.5)<.08 for f in freqs)):
            info['qc']='palindrome'
            continue
        if max(abs(fx-f) for f in freqs[1:])>(.05 if ispal else eaf):
            info['qc']='frequency'
            continue
        if i in p_ids and px>=5.e-8 and i not in m_ids:
            info['qc']='proxy_below_threshold'
            continue
        pm=float(bd[i]['p_value']) if i in m_ids else 1.
        priority=min(px if i in p_ids else 1.,pm)
        info.update(priority=priority)
        kept.append((priority,i,info,dict(rsid=i,chr=A['chr'],bp37=A['bp_GRCh37'],gene=gene,source=src,original_id=orig,EA=a,OA=b,bx=x,sx=sx,bm=m,sm=sm,b_lvm=y,s_lvm=sy,b_lvedv=v,s_lvedv=sv)))
    bad=defaultdict(set)
    for r in pairs:
        if float(r['dosage_r2'])>=ld and abs(int(r['posA_GRCh37'])-int(r['posB_GRCh37']))<=10000000:
            bad[r['rsA']].add(r['rsB'])
            bad[r['rsB']].add(r['rsA'])
    use=[]
    accepted=set()
    for _,i,q,rec in sorted(kept):
        links=accepted&bad[i]
        if links:q['qc']='LD_'+sorted(links)[0]
        else:
            accepted.add(i)
            use.append(rec)
    assert all((bad[v]&accepted)==set() for v in accepted)
    return use,qc
def regress(rows,endpoint,label,omit='none',full=False):
    x,sx,m,sm,y,sy=np.array([[r[k] for k in ['bx','sx','bm','sm','b_'+endpoint,'s_'+endpoint]] for r in rows],float).T
    Z=np.column_stack([x,m])
    W=sy**(-2)
    V=np.linalg.inv(Z.T@(W[:,None]*Z))
    b=V@(Z.T@(W*y))
    resid=y-Z@b
    q=W@resid**2
    df=len(y)-2
    qa=(resid**2/(sy**2+(b[0]*sx)**2+(b[1]*sm)**2)).sum()
    se=np.sqrt(np.diag(V)*max(1.,q/df))
    def F(a,sa,c,sc):
        d=(c@a)/(c@c)
        return np.sum((a-d*c)**2/(sa**2+(d*sc)**2))/(len(a)-1)
    metrics=dict(model=label,outcome=endpoint,omit=omit,k=len(y),liver=sum(r['source']!='BMI' for r in rows),both=sum(r['source']=='both' for r in rows),F_PDFF=F(x,sx,m,sm),F_BMI=F(m,sm,x,sx),Q=q,df=df,Q_p=chi2.sf(q,df),QA=qa,QA_p=chi2.sf(qa,df))
    for j,title in enumerate(('pdff','bmi')):
        for col,val in zip(['beta','se','lo','hi','p','p_t'],[b[j],se[j],b[j]-1.95996398454*se[j],b[j]+1.95996398454*se[j],2*norm.sf(abs(b[j]/se[j])),2*t.sf(abs(b[j]/se[j]),df)]):
            metrics[title+'_'+col]=val
    if full:
        data=[dict(rsid=r['rsid'],bx=r['bx'],sx=r['sx'],bm=r['bm'],sm=r['sm'],by=r['b_'+endpoint],sy=r['s_'+endpoint]) for r in rows]
        export('fit_'+label+'_'+endpoint,data,'\t')
    return metrics
def uni(rows,ep,model):
    rows=[r for r in rows if r['source']!='BMI']
    x,y,sy=np.array([[r[k] for k in ['bx','b_'+ep,'s_'+ep]] for r in rows],float).T
    info=np.sum((x/sy)**2)
    b=np.sum(x*y/sy**2)/info
    q=np.sum(((y-b*x)/sy)**2)
    se=math.sqrt(max(1.,q/(len(x)-1))/info)
    return dict(model=model,outcome=ep,k=len(x),beta=b,se=se,lo=b-1.95996398454*se,hi=b+1.95996398454*se,p=2*norm.sf(abs(b/se)),Q=q,Q_p=chi2.sf(q,len(x)-1))
settings={
    'primary':{}, 'adjBMI':dict(adjusted=True),
    'GIANT_select':dict(bmi='GIANT_select'), 'GIANT_estimate':dict(bmi='GIANT'),
    'EAF10':dict(eaf=.10),'noPAL':dict(pal=False),'LD01':dict(ld=.01),
    'BMI_5e10':dict(cutoff=5e-10), 'BMI_5e12':dict(cutoff=5e-12),
    'adjBMI_GIANT_select':dict(adjusted=True,bmi='GIANT_select'),
    'adjBMI_EAF10':dict(adjusted=True,eaf=.10),'adjBMI_noPAL':dict(adjusted=True,pal=False)}
def main():
    quality=[];table=[];excl=[];one=[];inside=[]
    for label,params in settings.items():
        rows,q=make_set(label,**params)
        quality.extend(q)
        inside.extend([dict(model=label,**r) for r in rows])
        for ep in ['lvm','lvedv']:
            table.append(regress(rows,ep,label,full=True))
            one.append(uni(rows,ep,label))
            if label in ['primary','adjBMI','GIANT_estimate','GIANT_select']:
                for k in rows:
                    excl.append(regress([r for r in rows if r['rsid']!=k['rsid']],ep,label,k['rsid']))
                for skip in [{'PNPLA3'},{'TM6SF2'},{'TM6SF2','PNPLA3'}]:
                    table.append(regress([r for r in rows if r['gene'] not in skip],ep,label,'+'.join(sorted(skip))))
    for name,rows in [('selection',quality),('instruments',inside),('summary',table),('leave_one_out',excl),('liver_only',one)]:
        export(name,rows)
    for r in table:
        if r['omit'] not in ('none','PNPLA3+TM6SF2'): continue
        print(r['model'],r['outcome'],r['omit'],r['k'],*(round(r[k],5) for k in ['F_PDFF','F_BMI','pdff_beta','pdff_lo','pdff_hi','pdff_p','bmi_beta','bmi_p','Q_p','QA_p']))
if __name__=='__main__':main()
