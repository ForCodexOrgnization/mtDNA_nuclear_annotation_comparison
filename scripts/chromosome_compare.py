"""Bounded-memory chromosome scan and exact frequency-weighted comparisons."""
import collections
import csv
import itertools
import json
import pathlib
import subprocess
import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon
from scipy.stats import wasserstein_distance
import matplotlib.pyplot as plt

def parse_chroms(spec):
    result=set()
    for token in spec.split(','):
        token=token.strip().removeprefix('chr')
        if '-' in token:
            a,b=map(int,token.split('-'))
            if a>b: raise ValueError('Reversed chromosome range')
            result.update(range(a,b+1))
        else: result.add(int(token))
    if not result or min(result)<1 or max(result)>22:
        raise ValueError('Select autosomes 1–22')
    return sorted(result)

def empty(features):
    return {'values':{c:collections.Counter() for c in [*features,'GC','CpG']},
            'aa':collections.Counter(),'consequence':collections.Counter(),
            'qc':collections.Counter()}

def scan(cadd,chrom,seed,core):
    s=empty(core.FEATURES)
    proc=subprocess.Popen(['tabix','-h',str(cadd),chrom],stdout=subprocess.PIPE,text=True,bufsize=1024*1024)
    def rows():
        ix=None
        for line in proc.stdout:
            if line.startswith('##'): continue
            if line.startswith('#') or line.startswith('Chrom\t'):
                h={x.lower():i for i,x in enumerate(line.rstrip('\n').lstrip('#').split('\t'))}
                ix=[h[c.lower()] for c in core.N_COLS]
                continue
            if ix is None: raise ValueError('Missing CADD header')
            f=line.rstrip('\n').split('\t')
            r={c:f[i] for c,i in zip(core.N_COLS,ix)}
            if len(r['Ref'])==len(r['Alt'])==1 and r['Ref'] in 'ACGT' and r['Alt'] in 'ACGT' and r['Ref']!=r['Alt']:
                yield r
    last=0
    try:
        for key,records in itertools.groupby(rows(),key=lambda r:int(r['Pos'])):
            if key<=last: raise ValueError('CADD positions are not strictly grouped/sorted')
            last=key
            best={}; ctx={'GC':set(),'CpG':set()}
            for r in records:
                s['qc']['rows_read']+=1
                for c in ctx:
                    v=core.number(r[c])
                    if np.isfinite(v): ctx[c].add(v)
                allele=(r['Ref'],r['Alt'])
                rank=core.choice(r,seed)
                if allele not in best or rank<best[allele][0]: best[allele]=(rank,r)
            s['qc']['unique_positions']+=1
            s['qc']['context_conflicts']+=int(any(len(v)>1 for v in ctx.values()))
            for c,v in ctx.items():
                if len(v)==1:s['values'][c][next(iter(v))]+=1
            for _,r in best.values():
                cat=core.category(r['Consequence'],r['ConsDetail'])
                s['consequence'][cat]+=1
                s['qc']['unique_snvs']+=1
                if cat!='missense':continue
                s['qc']['missense_before_aa_filter']+=1
                a,b=r['oAA'],r['nAA']
                if len(a)!=1 or len(b)!=1 or a not in core.AA or b not in core.AA or a==b:continue
                s['qc']['missense_final']+=1
                s['aa'][(a,b)]+=1
                for c in core.FEATURES:
                    v=core.number(r[c])
                    if np.isfinite(v):s['values'][c][v]+=1
    except BaseException:
        proc.kill()
        raise
    finally:
        proc.stdout.close()
        rc=proc.wait()
    if rc:raise RuntimeError(f'tabix failed for {chrom}: {rc}')
    if not s['qc']['unique_positions']:raise ValueError(f'No records for {chrom}')
    return s

def save(s,path):
    # Atomic completed-chromosome checkpoint; no raw variant rows.
    tmp=path.with_suffix('.tmp')
    with tmp.open('w') as f:
        json.dump({'values':{c:list(v.items()) for c,v in s['values'].items()},
                   'aa':[[a,b,n] for (a,b),n in s['aa'].items()],
                   'consequence':dict(s['consequence']),'qc':dict(s['qc'])},f)
    tmp.replace(path)

def load(path):
    with path.open() as f:d=json.load(f)
    return {'values':{c:collections.Counter(dict(v)) for c,v in d['values'].items()},
            'aa':collections.Counter({(a,b):n for a,b,n in d['aa']}),
            'consequence':collections.Counter(d['consequence']),'qc':collections.Counter(d['qc'])}

def merge(dst,src):
    for c,v in src['values'].items():dst['values'][c].update(v)
    for c in ['aa','consequence','qc']:dst[c].update(src[c])

def support(counter):
    v=np.array(sorted(counter),dtype=float)
    w=np.array([counter[x] for x in v],dtype=np.int64)
    return v,w

def quantile(v,w,q):
    # Same linear quantile as expanding observations, without expanding.
    cum=np.cumsum(w); p=(cum[-1]-1)*q
    a,b=int(np.floor(p)),int(np.ceil(p))
    return float(v[np.searchsorted(cum,a,side='right')]*(1-(p-a))+v[np.searchsorted(cum,b,side='right')]*(p-a))

def report(s,m,mc,mtctx,out,core,label):
    out.mkdir(parents=True,exist_ok=True)
    specs=[(c,mtc,status,m,'missense SNVs','missense_final') for c,(mtc,status) in core.FEATURES.items()]
    specs += [(c,c,'computed_using_CADD_formula',mtctx,'unique genomic positions','unique_positions') for c in ['GC','CpG']]
    results=[]
    for c,mtc,status,md,cohort,den in specs:
        x=md[mtc].dropna().to_numpy(float); x=x[np.isfinite(x)]
        y,w=support(s['values'][c])
        if not len(x) or not len(y):continue
        xv,xw=np.unique(x,return_counts=True)
        ym=np.average(y,weights=w); yvar=np.average((y-ym)**2,weights=w)
        sd=np.sqrt((np.var(x)+yvar)/2)
        grid=np.union1d(xv,y)
        def cdf(v,w,g):
            return np.r_[0,np.cumsum(w)/w.sum()][np.searchsorted(v,g,side='right')]
        ks=np.max(np.abs(cdf(xv,xw,grid)-cdf(y,w,grid)))
        results.append(dict(feature=c,mt_field=mtc,status=status,cohort=cohort,mt_n=len(x),nuclear_n=int(w.sum()),
          mt_missing_fraction=1-len(x)/len(md),nuclear_missing_fraction=1-w.sum()/s['qc'][den],
          mt_median=np.median(x),nuclear_median=quantile(y,w,.5),mt_q1=np.quantile(x,.25),mt_q3=np.quantile(x,.75),
          nuclear_q1=quantile(y,w,.25),nuclear_q3=quantile(y,w,.75),mt_mean=np.mean(x),nuclear_mean=ym,
          SMD_mt_minus_nuclear=(np.mean(x)-ym)/sd if sd else np.nan,KS_D=ks,
          Wasserstein_native_units=wasserstein_distance(xv,y,u_weights=xw,v_weights=w)))
        fig,ax=plt.subplots(figsize=(5.6,4.2))
        for v,ww,name,color in [(xv,xw,'mtDNA','#16877b'),(y,w,label,'#64748b')]:
            ax.step(np.r_[v[0],v],np.r_[0,np.cumsum(ww)/ww.sum()],where='post',label=f'{name} (n={ww.sum():,})',color=color)
        ax.set(xlabel=c,ylabel='Empirical cumulative probability',title=f'{c}: {cohort}')
        ax.legend(frameon=False);fig.tight_layout()
        for ext in ['pdf','png']:fig.savefig(out/f'ecdf_{c}.{ext}')
        plt.close(fig)
    pd.DataFrame(results).to_csv(out/'distribution_statistics.tsv',sep='\t',index=False)
    idx=pd.MultiIndex.from_product([list(core.AA),list(core.AA)],names=['oAA','nAA'])
    am=m.groupby(['oAA','nAA']).size().reindex(idx,fill_value=0)/len(m)
    an=pd.Series([s['aa'][k] for k in idx],index=idx,dtype=float)
    if an.sum():an/=an.sum()
    else:an[:]=np.nan
    pd.DataFrame({'mt_fraction':am,'nuclear_fraction':an,'difference_mt_minus_nuclear':am-an}).to_csv(out/'aa_substitution_frequencies.tsv',sep='\t')
    for i,c in enumerate(['oAA','nAA']):
        pd.DataFrame({'mt_fraction':am.groupby(level=i).sum(),'nuclear_fraction':an.groupby(level=i).sum(min_count=1)}).to_csv(out/f'{c}_frequencies.tsv',sep='\t')
    if an.notna().all():
        fig,axs=plt.subplots(1,3,figsize=(14,5),constrained_layout=True)
        v=max(am.max(),an.max()); diff=(am-an).unstack().to_numpy();lim=max(abs(diff.min()),abs(diff.max())) or 1e-9
        for ax,mat,title,cmap,lo,hi in [(axs[0],am.unstack(),'mtDNA','viridis',0,v),(axs[1],an.unstack(),label,'viridis',0,v),(axs[2],diff,'mtDNA - nuclear','RdBu_r',-lim,lim)]:
            im=ax.imshow(mat,cmap=cmap,vmin=lo,vmax=hi);ax.set_xticks(range(20),list(core.AA));ax.set_yticks(range(20),list(core.AA));ax.set(xlabel='ALT amino acid',ylabel='REF amino acid',title=title);fig.colorbar(im,ax=ax,shrink=.65,label='Fraction')
        for ext in ['pdf','png']:fig.savefig(out/f'aa_substitution_heatmaps.{ext}')
        plt.close(fig)
    ct=pd.DataFrame({'mt_count':pd.Series(mc),'nuclear_count':pd.Series(s['consequence'])}).reindex(list(core.ORDER)).fillna(0).astype(int)
    for k in ['mt','nuclear']:ct[k+'_fraction']=ct[k+'_count']/ct[k+'_count'].sum()
    ct.to_csv(out/'consequence_distribution.tsv',sep='\t')
    ax=ct[['mt_fraction','nuclear_fraction']].plot.bar(figsize=(7,4),color=['#16877b','#64748b'])
    ax.set(ylabel='Fraction of unique SNVs',xlabel='Harmonized broad consequence');ax.legend(['mtDNA',label],frameon=False);ax.figure.tight_layout();ax.figure.savefig(out/'consequence_distribution.pdf');plt.close(ax.figure)
    with (out/'categorical_distances.json').open('w') as f:json.dump({'aa_substitution_Jensen_Shannon_distance_base2':float(jensenshannon(am,an,base=2)) if an.notna().all() else None,'consequence_Jensen_Shannon_distance_base2':float(jensenshannon(ct.mt_fraction,ct.nuclear_fraction,base=2))},f,indent=2)
    with (out/'qc.json').open('w') as f:json.dump(dict(s['qc']),f,indent=2)
    with (out/'nuclear_feature_counts.tsv').open('w') as f:
        writer=csv.writer(f,delimiter='\t');writer.writerow(['feature','value','count'])
        for c,counts in s['values'].items():
            for v,n in sorted(counts.items()):writer.writerow([c,v,n])

def run(args,m,mc,mtctx,out,core):
    if not args.cadd or args.nuclear_tsv:raise ValueError('Chromosome mode requires indexed --cadd, not --nuclear-tsv')
    chroms=parse_chroms(args.chroms)
    contigs=subprocess.check_output(['tabix','-l',str(args.cadd)],text=True).splitlines()
    cache=out/'checkpoints';cache.mkdir(exist_ok=True)
    stat=pathlib.Path(args.cadd).stat()
    index=next((p for p in [pathlib.Path(str(args.cadd)+'.csi'),pathlib.Path(str(args.cadd)+'.tbi')] if p.exists()),None)
    if index is None:raise ValueError('Missing index')
    istat=index.stat()
    manifest={'cadd':str(pathlib.Path(args.cadd).resolve()),'size':stat.st_size,'mtime_ns':stat.st_mtime_ns,'index_size':istat.st_size,'index_mtime_ns':istat.st_mtime_ns,'seed':args.seed,'schema':1}
    mp=cache/'manifest.json'
    if mp.exists() and json.loads(mp.read_text())!=manifest:raise ValueError('Checkpoint inputs changed; choose a new output directory')
    mp.write_text(json.dumps(manifest,indent=2))
    pooled=empty(core.FEATURES)
    for i in chroms:
        chrom=str(i) if str(i) in contigs else 'chr'+str(i)
        if chrom not in contigs:raise ValueError(f'Index missing chromosome {i}')
        p=cache/f'chr{i}.json'
        print(f'Chromosome {i}: '+('reuse checkpoint' if p.exists() else 'scanning'),flush=True)
        s=load(p) if p.exists() else scan(args.cadd,chrom,args.seed,core)
        if not p.exists():save(s,p)
        report(s,m,mc,mtctx,out/f'chr{i}',core,f'chr{i}')
        merge(pooled,s)
    report(pooled,m,mc,mtctx,out/'pooled',core,'Nuclear pooled')
    return dict(pooled['qc'])
