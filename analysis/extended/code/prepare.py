"""Build MVMR inputs from a fixed union of exposure hits, decision rules and LD pairs.
Run from the package root. No heart effect estimate or p value ranks an instrument.
"""
import csv,math,itertools
from pathlib import Path
from collections import defaultdict, Counter, namedtuple
import numpy as np
D=Path('data')
O=Path('results')
F=O/'fits'
F.mkdir(exist_ok=True,parents=True)
def read(fn):
    with open(fn,encoding='utf-8-sig') as f:yield from csv.DictReader(f,delimiter='\t')
def dump(fn,items,delim=','):
    items=list(items)
    with open(fn,'w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in items for k in r)),delimiter=delim)
        w.writeheader();w.writerows(items)
def num(x):
    try:return float(x)
    except (ValueError,TypeError):return math.nan
A=namedtuple('A','c pos ea oa freq b se p info')
exposure={'x':'PDFF','m':'BMI','s':'SBP','t':'T2D'}
ends={'LVM':3,'LVEDV':6,'WT':6,'PDSR_L':9,'PDSR_R':9,'MVR':9}
models={'S':'xms','T':'xmt','ST':'xmst'}
def datafile(s):
    d=defaultdict(list)
    for a in read(D/'extract'/(s+'.tsv')):
        if s=='s':
            c,pos,ref,alt=a['variant'].split(':')
            if a['low_confidence_variant']!='false' or a['minor_allele'] not in (alt,ref):continue
            maf=num(a['minor_AF'])
            af=maf if alt==a['minor_allele'] else 1-maf
            b,se,p=a['beta'],a['se'],a['pval']
            if np.isfinite(af) and abs(af-num(a['AC'])/(2*num(a['n_complete_samples'])))>2e-5:raise ValueError(a)
            keys=[(c,pos)]
        elif s=='t':
            c,pos,ref,alt,af,b,se,p=[a[z] for z in ['#chrom','pos','ref','alt','af_alt','beta','sebeta','pval']]
            keys=a['rsids'].split(',')
        elif s=='LVEDV':
            c,pos,alt,ref,af,b,se,p=[a[z] for z in ['CHR','BP','ALLELE1','ALLELE0','A1FREQ','BETA','SE','P_BOLT_LMM']]
            keys=[a['SNP']]
        else:
            c,pos,alt,ref,af,b,se,p=[a[z] for z in ['chromosome','base_pair_location','effect_allele','other_allele','effect_allele_frequency','beta','standard_error','p_value']]
            keys=[a['variant_id'] if s.startswith('PDSR') else a['rsid']]
        info=num(a.get('INFO',a.get('info',1)))
        for i in keys:d[i].append(A(c,pos,alt,ref,num(af),num(b),num(se),num(p),info))
    return d
def fine(v):return np.isfinite([v.freq,v.b,v.se]).all() and 0<v.freq<1 and v.se>0
def match(s,r,g):
    i=(r['chr'],r.get('bp_GRCh37',r.get('bp37'))) if s=='s' else r['rsid']
    matches=[a for a in g[s].get(i,[]) if a.c==r['chr'] and {a.ea,a.oa}=={r['A1'],r['A2']}]
    if len(matches)!=1:return None
    return matches[0]
def covariance(g):
    # Diagnostic only: proxy sampling-error correlation from sparse, nonpalindromic background markers.
    z=[]
    for r in read(D/'background_ids.tsv'):
        if r['rsid'] in union: continue
        x=match('x',r,g);s=match('s',r,g)
        if x is None or s is None or not fine(x) or not fine(s):continue
        sign=1 if s.ea==x.ea else -1
        sf=s.freq if sign==1 else 1-s.freq
        if min(x.freq,sf,1-x.freq,1-sf)<.05 or abs(x.freq-sf)>.05 or min(s.p,x.p)<.001 or x.info<.8: continue
        z.append((x.b/x.se,sign*s.b/s.se))
    assert len(z)>500
    rho=np.corrcoef(np.array(z).T)[0,1]
    corr=np.eye(4);corr[0,2]=corr[2,0]=rho
    with open(O/'error_corr.csv','w') as f:
        w=csv.writer(f);w.writerow(['trait',*exposure.values()])
        for k,v in zip(exposure.values(),corr):w.writerow([k,*v])
    dump(O/'error_corr_source.csv',[dict(n=len(z),rho_PDFF_SBP=rho)])
    print('background for F only',len(z),rho)
def candidates():
    roles=defaultdict(dict)
    for s,file in zip('xmst',['PDFF12','EstBB_leads','sbp_leads','t2d_leads']):
        for r in read(D/(file+'.tsv')):
            i=r['rsid'] or 'unmapped_'+s+'_'+r['name']
            assert s not in roles[i],(i,s)
            roles[i][s]=float(r['p_value'] if s in 'xm' else r['p'])
    return roles
def prepare(g,ref,ld):
    qa=[];info=[];sets=[]
    for m,var in models.items():
        ids={i:dict((s,a[s]) for s in var if s in a) for i,a in union.items() if any(s in var for s in a)}
        for y in ends:
            keep=[];tmp=[]
            for i,pr in sorted(ids.items()):
                source='+'.join(exposure[k] for k in pr)
                rec=dict(model=m,endpoint=y,rsid=i,source=source,rank_p=min(pr.values()),status='no_LD_reference')
                qa.append(rec);tmp.append(rec)
                if i not in ref:continue
                r=ref[i]
                subset=list(var)+[y]
                maps={s:match(s,r,g) for s in subset}
                fail=[s for s,a in maps.items() if a is None]
                if fail:rec['status']='unmatched_'+'+'.join(fail);continue
                if not all(fine(a) for a in maps.values()):rec['status']='invalid_SE_or_frequency';continue
                if y in ['PDSR_L','PDSR_R','MVR','WT'] and not maps[y].info>=.8:rec['status']='outcome_info';continue
                if any(maps[s].pos!=r['bp_GRCh37'] for s in subset if s in ('LVEDV','PDSR_L','PDSR_R','s')):rec['status']='GRCh37_mismatch';continue
                if any(maps[s].pos!=maps['x'].pos for s in subset if s in ('m','t','LVM','WT','MVR')):rec['status']='GRCh38_mismatch';continue
                x=maps['x']; pal={x.ea,x.oa} in ({'A','T'},{'C','G'})
                dat=dict(rsid=i,EA=x.ea,OA=x.oa,chr=x.c,bp37=r['bp_GRCh37'],bp38=x.pos,source=source)
                fs={}
                for k,a in maps.items():
                    h=k if k!=y else 'y'
                    j=1 if a.ea==x.ea else -1
                    dat['b'+h]=j*a.b;dat['s'+h]=a.se
                    fs[h]=a.freq if j==1 else 1-a.freq
                    dat['f'+h]=fs[h]
                rec.update(EA=x.ea,OA=x.oa,**{'eaf_'+h:v for h,v in fs.items()})
                if pal and any(abs(v-.5)<.08 for v in fs.values()):rec['status']='palindrome';continue
                if any(abs(x.freq-v)>.05 for v in fs.values()):rec['status']='frequency';continue
                if any(maps[s].p>=5e-8 for s in pr):rec['status']='lead_mismatch';continue
                keep.append((min(pr.values()),i,rec,dat))
            seen=set();chosen=[]
            for p,i,q,d in sorted(keep):
                blocked=ld[i]&seen
                if blocked:
                    q['status']='LD';q['blocking_rsid']=sorted(blocked)[0];continue
                q['status']='keep';chosen.append(d);seen.add(i)
            assert all(not (ld[i]&seen) for i in seen)
            cnt=Counter(r['status'].split('_')[0] for r in tmp)
            print(m,y,len(ids),len(chosen),cnt,flush=True)
            assert len(chosen)>len(var)+2
            info.append(dict(model=m,endpoint=y,union_n=len(ids),kept=len(chosen),**{'from_'+exposure[k]:sum(k in union[i] for i in seen) for k in var},**dict(cnt)))
            dump(F/f'fit_{m}_{y}.tsv',chosen,'\t')
    dump(O/'selection.csv',qa);dump(O/'flow.csv',info)
if __name__=='__main__':
    union=candidates()
    ref={r['rsid']:r for r in read(D/'four_variants.tsv')}
    ld=defaultdict(set)
    for a in read(D/'four_pairs.tsv'):
        if float(a['dosage_r2'])>=.001 and abs(int(a['posA_GRCh37'])-int(a['posB_GRCh37']))<=10000000:
            ld[a['rsA']].add(a['rsB']);ld[a['rsB']].add(a['rsA'])
    g={s:datafile(s) for s in [*exposure,*ends]}
    covariance(g);prepare(g,ref,ld)
