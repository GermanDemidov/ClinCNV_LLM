import numpy as np, sys, collections, bisect
cov='/tmp/wgs/wgs199_chr1_3.cov'
hdr=open(cov).readline().rstrip('\n').split('\t'); samples=hdr[3:]
m=np.loadtxt(cov,skiprows=1,usecols=range(3,3+len(samples)),dtype=np.float32)
pos=[l.split('\t')[:3] for l in open(cov).readlines()[1:]]
chrom=np.array([p[0] for p in pos]); st=np.array([int(p[1]) for p in pos]); en=np.array([int(p[2]) for p in pos])
m=m/np.median(m,axis=0); bm=np.median(m,axis=1); ok=bm>0.3
ratio=np.where(ok[:,None], 2*m/np.maximum(bm[:,None],1e-6), np.nan)
idx={c:np.where(chrom==c)[0] for c in set(chrom)}
si={s:i for i,s in enumerate(samples)}
for tin,tout in [(a,b) for a,b in zip(sys.argv[1::2],sys.argv[2::2])]:
    rows=[l.rstrip('\n').split('\t') for l in open(tin)]
    h=rows[0]; gain=h[5]=='copies_gained'
    with open(tout,'w') as o:
        o.write('\t'.join(h+['norm_cn','suspect'])+'\n')
        for r in rows[1:]:
            s,c,a,b,k=r[0],r[1],int(r[2]),int(r[3]),int(r[5])
            if s not in si or c not in idx: o.write('\t'.join(r+['NA','NA'])+'\n'); continue
            ii=idx[c]; sel=ii[(st[ii]>=a)&(en[ii]<=b)]
            v=ratio[sel,si[s]]; v=v[~np.isnan(v)]
            if len(v)==0: o.write('\t'.join(r+['NA','NA'])+'\n'); continue
            # median over contained bins (1 kb bins are less noisy than exome targets)
            x=float(np.median(v))
            sus = (x<=2.3) if gain else (x >= (1.7 if k==1 else 1.4))
            o.write('\t'.join(r+[f'{x:.2f}','1' if sus else '0'])+'\n')
