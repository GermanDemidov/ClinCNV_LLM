#!/usr/bin/env python3
"""chrX vs chr1-5 sensitivity (all frequencies) by sex, and chrX calls per person.

usage: score_chrx.py CALLS_DIR(normal) SEX_TSV(flag_truth_wgs.py --sex-out) TRUTH_DIR [EXCLUDED_SAMPLES,...]
TRUTH_DIR holds del_min1.tsv, del_clean.tsv, dupall_min1_comb.tsv, dupall_clean.tsv.
A truth event is found if a call of the same kind overlaps it in that sample (expected copies 1 on non-PAR chrX in men).
"""
import sys
import glob, collections, statistics
CALLS, SEXF, TD = sys.argv[1:4]
sex={l.split('\t')[0]:l.split('\t')[1] for l in open(SEXF).readlines()[1:]}
excl=set(sys.argv[4].split(',')) if len(sys.argv) > 4 else set()
PAR=[(10001,2781479),(155701383,156030895)]
def inpar(c,s,e): return c=='chrX' and any(s<b and e>a for a,b in PAR)
calls=collections.defaultdict(list)
for f in glob.glob(CALLS + '/*/*_cnvs.tsv'):
    smp=f.split('/')[-2]
    for l in open(f):
        if l.startswith('#'): continue
        x=l.rstrip('\r\n').split('\t'); calls[(smp,x[0])].append((int(x[1]),int(x[2]),int(x[3])))
def found(smp,c,s,e,gain):
    for a,b,cn in calls.get((smp,c),[]):
        if a<e and b>s:
            ex = 1 if (c=='chrX' and sex[smp]=='M' and not inpar(c,a,b)) else 2
            if (cn>ex) if gain else (cn<ex): return True
    return False
def sizebin(n): n=int(n); return '1' if n==1 else '2' if n==2 else '3-5' if n<=5 else '6+'
for kind,fn,gain in (('del','del',False),('dup','dupall',True)):
    for truth in ('min1' if kind=='del' else 'min1_comb','clean'):
        path=f'{TD}/{fn}_{truth}.tsv'
        res=collections.defaultdict(lambda:[0,0])
        for l in open(path).readlines()[1:]:
            r=l.rstrip('\n').split('\t'); smp,c,s,e=r[0],r[1],int(r[2]),int(r[3])
            if smp not in sex: continue
            if c=='chrX':
                if smp in excl or inpar(c,s,e): continue
                grp='chrX '+('men' if sex[smp]=='M' else 'women')
            elif c in ('chr1','chr2','chr3','chr4','chr5'): grp='chr1-5'
            else: continue
            for key in (grp,grp+' '+sizebin(r[7])):
                res[key][1]+=1; res[key][0]+=found(smp,c,s,e,gain)
        for k in sorted(res): print(kind,truth,k,f'{res[k][0]}/{res[k][1]}',f'{100*res[k][0]/res[k][1]:.0f}%')
# calls per person on chrX non-PAR and chr1-5
cnt=collections.defaultdict(list)
for smp in sex:
    if smp in excl: continue
    for c,lab in (('chrX','chrX'),):
        d=sum(1 for a,b,cn in calls.get((smp,c),[]) if not inpar(c,a,b) and cn<(1 if sex[smp]=='M' else 2))
        g=sum(1 for a,b,cn in calls.get((smp,c),[]) if not inpar(c,a,b) and cn>(1 if sex[smp]=='M' else 2))
        cnt[(sex[smp],'del')].append(d); cnt[(sex[smp],'dup')].append(g)
for k,v in sorted(cnt.items()): print('chrX calls per person',k,statistics.median(v))
