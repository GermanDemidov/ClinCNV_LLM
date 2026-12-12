# flag truth deletions with no coverage drop at any fully contained target (ClinCNV normalised CN from *_cov.seg)
import sys, collections, bisect, os
truth, outdir, out = sys.argv[1], sys.argv[2], sys.argv[3]
rows=[l.rstrip('\n').split('\t') for l in open(truth)]
hdr, rows = rows[0], rows[1:]
gain = hdr[5]=='copies_gained'
by=collections.defaultdict(list)
for r in rows: by[r[0]].append(r)
o=open(out,'w'); o.write('\t'.join(hdr+['min_norm_cn','suspect'])+'\n')
for s, rs in by.items():
    f=f'{outdir}/normal/{s}/{s}_cov.seg'
    if not os.path.exists(f):
        for r in rs: o.write('\t'.join(r+['NA','NA'])+'\n')
        continue
    d=collections.defaultdict(list)
    for l in open(f):
        if l[0] in '#I': continue
        x=l.split('\t')
        try: d[x[1]].append((int(x[2]),int(x[3]),float(x[5])))
        except ValueError: pass
    for c in d: d[c].sort()
    st={c:[y[0] for y in v] for c,v in d.items()}
    for r in rs:
        c,a,b,k=r[1],int(r[2]),int(r[3]),int(r[5])
        lst=d.get(c,[]); i=bisect.bisect_left(st.get(c,[]),a); vals=[]
        while i<len(lst) and lst[i][0]<b:
            if lst[i][1]<=b: vals.append(lst[i][2])
            i+=1
        if not vals: o.write('\t'.join(r+['NA','NA'])+'\n'); continue
        if gain:  # expected CN 3 (one extra copy) or more; suspect if no rise
            m=max(vals); sus = m <= 2.3
        else:  # expected CN 1 (het) or 0 (hom); suspect if no drop
            m=min(vals); sus = m >= (1.7 if k==1 else 1.4)
        o.write('\t'.join(r+[f'{m:.2f}', '1' if sus else '0'])+'\n')
