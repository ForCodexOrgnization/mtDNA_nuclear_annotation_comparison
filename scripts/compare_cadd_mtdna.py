#!/usr/bin/env python3
"""Compare native-scale CADD v1.7 and mtDNA SNV annotations; no full decompression.
Requires Python 3, pandas, numpy, scipy, matplotlib and tabix for indexed sampling.
"""
import argparse, collections, csv, gzip, hashlib, itertools, json, pathlib, random, subprocess
import numpy as np
import pandas as pd
from scipy.stats import ks_2samp, wasserstein_distance
from scipy.spatial.distance import jensenshannon
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
AA = 'ACDEFGHIKLMNPQRSTVWY'
KEY = ['POS','REF','ALT']
MT_COLS = KEY + ['symbol','consequence','most_severe_consequence','amino_acids','protein_position','grantham_score','relative_amino_acid_distance','bp_from_gene_start','relative_bp_distance','bp_from_transcript_start','relative_bp_from_transcript_start']
MT_NUM = MT_COLS[7:]
N_COLS = ['Chrom','Pos','Ref','Alt','Consequence','ConsDetail','oAA','nAA','Grantham','protPos','relProtPos','CDSpos','relCDSpos','cDNApos','relcDNApos','FeatureID','GeneName','CCDS','GC','CpG']
LENS = [248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468]
ORDER = {'stop_gained':0,'start_lost':1,'stop_lost':2,'missense':3,'synonymous':4,'other':5}
CODING = set(ORDER)-{'other'}
FEATURES = {
 'Grantham':('grantham_score','primary'),
 'protPos':('protein_position','descriptive_length_dependent'),
 'relProtPos':('rel_prot_harmonized','exploratory_harmonized'),
 'CDSpos':('cds_pos_harmonized','exploratory_harmonized'),
 'relCDSpos':('rel_cds_harmonized','exploratory_harmonized'),
 # cDNA is deliberately not included: mitochondrial polycistronic transcripts are not equivalent.
}

def category(consequence,detail=''):
    s = str(consequence).lower(); t = str(detail).lower()
    # CADD ConsDetail can use trimmed VEP terms; check start loss before broad NON_SYNONYMOUS.
    for term, name in [('stop_gained','stop_gained'),('start_lost','start_lost'),('initiator_codon','start_lost'),('stop_lost','stop_lost')]:
        if term in s or term in t: return name
    if 'non_synonymous' in s or 'missense' in s or 'missense' in t: return 'missense'
    if s in ('synonymous','synonymous_variant'): return 'synonymous'
    return 'other'

def number(x):
    try:
        v=float(x); return v if np.isfinite(v) else np.nan
    except (ValueError,TypeError): return np.nan

def mt_data(path,app_path,out):
    d=pd.read_csv(path,sep='\t',usecols=MT_COLS,dtype=str)
    qc={'mt_rows':len(d),'mt_unique_snvs':len(d.drop_duplicates(KEY)),'mt_unique_positions':d.POS.nunique(),'mt_rows_at_duplicate_snvs':int(d.duplicated(KEY,False).sum())}
    d['cat']=d.most_severe_consequence.map(category)
    # use a common explicit severity hierarchy for the variant-level consequence plot
    d['rank']=d.cat.map(ORDER)
    counts=d.sort_values('rank').drop_duplicates(KEY).cat.value_counts().to_dict()
    # Restrict protein comparisons to unambiguous SNVs with exactly one record and one consequence.
    m=d[(~d.duplicated(KEY,False)) & (d.consequence=='missense_variant') & (d.most_severe_consequence=='missense_variant')].copy()
    qc['mt_strict_missense_before_aa_filter']=len(m)
    valid=m.amino_acids.str.fullmatch(f'[{AA}]/[{AA}]',na=False)
    m=m[valid].copy(); m['oAA']=m.amino_acids.str[0];m['nAA']=m.amino_acids.str[2];m=m[m.oAA!=m.nAA].copy()
    if app_path:
        acols=KEY+['symbol','protein_position']
        needed=['amino_acids','grantham_score','protein_position','relative_amino_acid_distance','bp_from_gene_start','relative_bp_distance']
        a=pd.read_csv(app_path,sep='\t',usecols=acols+['applicability__'+c for c in needed],dtype=str)
        if not d[acols].fillna('').equals(a[acols].fillna('')): raise ValueError('Applicability rows do not match annotation rows/order')
        for c in needed:
            ok=a.loc[m.index,'applicability__'+c].isin(['applicable_value','applicable_zero'])
            if c=='amino_acids': m=m.loc[ok[ok].index].copy()
            else: m.loc[~ok,c]=np.nan
    for c in MT_NUM: m[c]=pd.to_numeric(m[c],errors='coerce')
    # Empirical formulas in supplied mt table: relative AA=(position-1)/protein length;
    # relative gene bp=zero-based offset/(gene length-1). Infer denominators by gene,
    # require consistent integer ratios; provisional until pipeline definitions confirmed.
    m['pden']=(m.protein_position-1)/m.relative_amino_acid_distance.replace(0,np.nan)
    m['bden']=m.bp_from_gene_start/m.relative_bp_distance.replace(0,np.nan)
    den=m.groupby('symbol')[['pden','bden']].median().round()
    for col in ['pden','bden']:
        expected=m.symbol.map(den[col]); vals=m[col].notna()
        if not np.allclose(m.loc[vals,col],expected[vals],atol=0.01,rtol=0):
            raise ValueError('Inconsistent inferred mt denominator: '+col)
    m['rel_prot_harmonized']=(m.protein_position/m.symbol.map(den.pden)).where(m.relative_amino_acid_distance.notna())
    m['cds_pos_harmonized']=m.bp_from_gene_start+1
    m['rel_cds_harmonized']=(m.cds_pos_harmonized/(m.symbol.map(den.bden)+1)).where(m.relative_bp_distance.notna())
    den.to_csv(out/'mt_inferred_position_denominators.tsv',sep='\t')
    qc['mt_strict_missense_final']=len(m)
    m.to_csv(out/'mt_missense_selected.tsv.gz',sep='\t',index=False,compression='gzip')
    stats=[]
    for n,(c,status) in FEATURES.items():
        v=m[c].dropna();stats.append({'feature':n,'mt_field':c,'status':status,'n':len(v),'median':v.median(),'q1':v.quantile(.25),'q3':v.quantile(.75),'mean':v.mean(),'sd':v.std()})
    pd.DataFrame(stats).to_csv(out/'mt_summary.tsv',sep='\t',index=False)
    # Reconstruct the reference from the complete set of SNVs. rCRS position 3107 is N.
    ref=d[['POS','REF']].drop_duplicates().copy();ref.POS=ref.POS.astype(int)
    if ref.POS.duplicated().any() or set(range(1,16570))-set(ref.POS)!={3107} or set(ref.POS)-set(range(1,16570)):
        raise ValueError('Unexpected mt reference coverage; cannot reconstruct circular reference safely')
    seq=['N']*16569
    for pos,base in ref.itertuples(index=False,name=None):
        if base not in 'ACGT' or len(base)!=1: raise ValueError('Unexpected mt REF base')
        seq[pos-1]=base
    seq=''.join(seq); extended=seq[-75:]+seq+seq[:75]; context=[]
    for pos in sorted(ref.POS):
        w=extended[pos-1:pos+150]; nn=w.count('N')
        gc=(w.count('C')+w.count('G')+nn*0.41)/len(w)
        cpg=2*(w.count('CG')+nn*0.01)/(len(w)-1)
        context.append((pos,round(gc,3),round(cpg,3)))
    ctx=pd.DataFrame(context,columns=['POS','GC','CpG']);ctx.to_csv(out/'mt_sequence_context.tsv.gz',sep='\t',index=False,compression='gzip')
    ctx[['GC','CpG']].describe().to_csv(out/'mt_sequence_context_summary.tsv',sep='\t')
    return m,counts,qc,ctx

def sample_regions(cadd,n,window,seed,out):
    contigs=subprocess.check_output(['tabix','-l',str(cadd)],text=True).splitlines()
    chroms=[str(i) if str(i) in contigs else 'chr'+str(i) for i in range(1,23)]
    if not all(c in contigs for c in chroms): raise ValueError('CADD index missing expected GRCh38 autosomes')
    # Equal-probability sample of non-overlapping full-length bins across autosomes.
    ends=np.cumsum([l//window for l in LENS]); total=int(ends[-1])
    if n>total: raise ValueError('Too many windows')
    bins=sorted(random.Random(seed).sample(range(total),n)); bed=out/'nuclear_sample_regions.bed'
    with bed.open('w') as f:
        for i in bins:
            j=int(np.searchsorted(ends,i,side='right')); start=(i-(int(ends[j-1]) if j else 0))*window
            f.write(f'{chroms[j]}\t{start}\t{start+window}\n')
    return bed

def choice(row,seed):
    # Stable score-independent transcript tie break, prioritizing CCDS records.
    cat=category(row['Consequence'],row['ConsDetail'])
    is_ccds=row['CCDS'] not in ('NA','','.','None')
    tie=hashlib.blake2b((str(seed)+'|'+row['FeatureID']+'|'+row['GeneName']).encode(),digest_size=8).digest()
    return ORDER[cat],not is_ccds,tie

def nuclear_data(args,out):
    proc=None
    if args.nuclear_tsv:
        stream=gzip.open(args.nuclear_tsv,'rt') if str(args.nuclear_tsv).endswith('.gz') else open(args.nuclear_tsv)
    else:
        bed=sample_regions(args.cadd,args.windows,args.window_bp,args.seed,out)
        proc=subprocess.Popen(['tabix','-h','-R',str(bed),str(args.cadd)],stdout=subprocess.PIPE,text=True,bufsize=1024*1024)
        stream=proc.stdout
    ix=None
    def rows():
        nonlocal ix
        for line in stream:
            if line.startswith('##'):continue
            if line.startswith('#') or line.startswith('Chrom\t'):
                header=line.rstrip('\n').lstrip('#').split('\t'); h={x.lower():i for i,x in enumerate(header)}
                missing=[c for c in N_COLS if c.lower() not in h]
                if missing:raise ValueError('CADD columns missing: '+str(missing))
                ix=[h[c.lower()] for c in N_COLS];continue
            if ix is None:raise ValueError('No CADD header found')
            fields=line.rstrip('\n').split('\t'); r={c:fields[i] for c,i in zip(N_COLS,ix)}
            if r['Ref'] in 'ACGT' and r['Alt'] in 'ACGT' and len(r['Ref'])==len(r['Alt'])==1 and r['Ref']!=r['Alt']:yield r
    counts=collections.Counter(); kept=[]; raw=0; nvariants=0; nmiss=0; context=[]; ctx_conflicts=0
    try:
        # Group by genomic position first, then alleles: robust to alternate ordering within positions.
        for poskey,posrows in itertools.groupby(rows(),key=lambda r:(r['Chrom'],r['Pos'])):
            groups=collections.defaultdict(list); gcs=set(); cpgs=set()
            for r in posrows:
                groups[(r['Ref'],r['Alt'])].append(r);raw+=1
                if np.isfinite(number(r['GC'])):gcs.add(number(r['GC']))
                if np.isfinite(number(r['CpG'])):cpgs.add(number(r['CpG']))
            ctx_conflicts+=int(len(gcs)>1 or len(cpgs)>1)
            context.append((poskey[0],int(poskey[1]),next(iter(gcs)) if len(gcs)==1 else np.nan,next(iter(cpgs)) if len(cpgs)==1 else np.nan))
            for g in groups.values():
                r=min(g,key=lambda x:choice(x,args.seed)); cat=category(r['Consequence'],r['ConsDetail']);counts[cat]+=1;nvariants+=1
                if cat!='missense':continue
                nmiss+=1
                if r['oAA'] not in AA or r['nAA'] not in AA or len(r['oAA'])!=1 or len(r['nAA'])!=1 or r['oAA']==r['nAA']:continue
                kept.append(r)
    finally:
        stream.close()
        if proc is not None:
            rc=proc.wait()
            if rc:raise RuntimeError(f'tabix failed: exit {rc}')
    if not kept:raise ValueError('No usable nuclear missense variants; inspect input and sampling')
    n=pd.DataFrame(kept)
    for col in FEATURES:n[col]=pd.to_numeric(n[col],errors='coerce')
    n.to_csv(out/'nuclear_missense_selected.tsv.gz',sep='\t',index=False,compression='gzip')
    ctx=pd.DataFrame(context,columns=['Chrom','Pos','GC','CpG'])
    if ctx.duplicated(['Chrom','Pos']).any():raise ValueError('Repeated nuclear positions; input not correctly grouped')
    ctx.to_csv(out/'nuclear_sequence_context.tsv.gz',sep='\t',index=False,compression='gzip')
    return n,dict(counts),{'nuclear_rows_read':raw,'nuclear_unique_snvs':nvariants,'nuclear_selected_missense_before_aa_filter':nmiss,'nuclear_selected_missense_final':len(n),'nuclear_unique_positions':len(ctx),'nuclear_context_conflicts':ctx_conflicts},ctx

def compare(m,n,mc,nc,mtctx,nctx,out):
    results=[]
    specs=[(c,mtc,status,m,n,'missense SNVs') for c,(mtc,status) in FEATURES.items()]+[(c,c,'computed_using_CADD_formula',mtctx,nctx,'unique genomic positions') for c in ['GC','CpG']]
    for c,mtc,status,md,nd,cohort in specs:
        x=md[mtc].dropna().to_numpy(float); y=nd[c].dropna().to_numpy(float)
        if not len(x) or not len(y):continue
        sd=np.sqrt((np.var(x)+np.var(y))/2)
        r={'feature':c,'mt_field':mtc,'status':status,'cohort':cohort,'mt_n':len(x),'nuclear_n':len(y),'mt_missing_fraction':1-len(x)/len(md),'nuclear_missing_fraction':1-len(y)/len(nd),'mt_median':np.median(x),'nuclear_median':np.median(y),'mt_q1':np.quantile(x,.25),'mt_q3':np.quantile(x,.75),'nuclear_q1':np.quantile(y,.25),'nuclear_q3':np.quantile(y,.75),'mt_mean':np.mean(x),'nuclear_mean':np.mean(y),'SMD_mt_minus_nuclear':(np.mean(x)-np.mean(y))/sd if sd else np.nan,'KS_D':ks_2samp(x,y).statistic,'Wasserstein_native_units':wasserstein_distance(x,y)}
        results.append(r)
        fig,ax=plt.subplots(figsize=(5.6,4.2))
        for vals,label,color in [(x,'mtDNA','#16877b'),(y,'Nuclear','#64748b')]:
            s=np.sort(vals);ax.step(s,np.arange(1,len(s)+1)/len(s),where='post',label=f'{label} (n={len(s):,})',color=color)
        ax.set(xlabel=c,ylabel='Empirical cumulative probability',title=f'{c}: {cohort}');ax.legend(frameon=False);fig.tight_layout();fig.savefig(out/f'ecdf_{c}.pdf');fig.savefig(out/f'ecdf_{c}.png',dpi=200);plt.close(fig)
    pd.DataFrame(results).to_csv(out/'distribution_statistics.tsv',sep='\t',index=False)
    index=pd.MultiIndex.from_product([list(AA),list(AA)],names=['oAA','nAA'])
    def aa_freq(d):return d.groupby(['oAA','nAA']).size().reindex(index,fill_value=0)/len(d)
    am,an=aa_freq(m),aa_freq(n)
    t=pd.DataFrame({'mt_fraction':am,'nuclear_fraction':an,'difference_mt_minus_nuclear':am-an});t.to_csv(out/'aa_substitution_frequencies.tsv',sep='\t')
    for which in ['oAA','nAA']:
        pd.DataFrame({'mt_fraction':m[which].value_counts(normalize=True),'nuclear_fraction':n[which].value_counts(normalize=True)}).reindex(list(AA)).fillna(0).to_csv(out/f'{which}_frequencies.tsv',sep='\t')
    fig,axs=plt.subplots(1,3,figsize=(14,5),constrained_layout=True);v=max(am.max(),an.max());diff=(am-an).unstack().to_numpy();lim=max(abs(diff.min()),abs(diff.max())) or 1e-9
    for ax,mat,title,cmap,lo,hi in [(axs[0],am.unstack(),'mtDNA','viridis',0,v),(axs[1],an.unstack(),'Nuclear','viridis',0,v),(axs[2],diff,'mtDNA - nuclear','RdBu_r',-lim,lim)]:
        im=ax.imshow(mat,cmap=cmap,vmin=lo,vmax=hi);ax.set_xticks(range(20),list(AA));ax.set_yticks(range(20),list(AA));ax.set(xlabel='ALT amino acid',ylabel='REF amino acid',title=title);fig.colorbar(im,ax=ax,shrink=.65,label='Fraction')
    fig.savefig(out/'aa_substitution_heatmaps.pdf');fig.savefig(out/'aa_substitution_heatmaps.png',dpi=200);plt.close(fig)
    ct=pd.DataFrame({'mt_count':pd.Series(mc),'nuclear_count':pd.Series(nc)}).reindex(list(ORDER)).fillna(0).astype(int)
    for k in ['mt','nuclear']:ct[k+'_fraction']=ct[k+'_count']/ct[k+'_count'].sum()
    ct.to_csv(out/'consequence_distribution.tsv',sep='\t')
    ax=ct[['mt_fraction','nuclear_fraction']].plot.bar(figsize=(7,4),color=['#16877b','#64748b']);ax.set(ylabel='Fraction of unique SNVs',xlabel='Harmonized broad consequence');ax.legend(['mtDNA','Nuclear'],frameon=False);ax.figure.tight_layout();ax.figure.savefig(out/'consequence_distribution.pdf');plt.close(ax.figure)
    with (out/'categorical_distances.json').open('w') as f:json.dump({'aa_substitution_Jensen_Shannon_distance_base2':float(jensenshannon(am,an,base=2)),'consequence_Jensen_Shannon_distance_base2':float(jensenshannon(ct.mt_fraction,ct.nuclear_fraction,base=2))},f,indent=2)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--mt',required=True);p.add_argument('--applicability');p.add_argument('--cadd');p.add_argument('--nuclear-tsv',help='Optional pre-extracted, position-sorted CADD TSV with header');p.add_argument('--outdir',required=True);p.add_argument('--windows',type=int,default=2000);p.add_argument('--window-bp',type=int,default=1000);p.add_argument('--seed',type=int,default=42);p.add_argument('--mode',choices=['windows','chromosome'],default='windows');p.add_argument('--chroms',default='1,3,5',help='Autosomes, e.g. 1,3,5 or 1-22');p.add_argument('--mt-only',action='store_true');a=p.parse_args();out=pathlib.Path(a.outdir);out.mkdir(parents=True,exist_ok=True)
    m,mc,qc,mtctx=mt_data(a.mt,a.applicability,out);qc['mt_consequence_counts']=mc
    if not a.mt_only:
        if not (a.cadd or a.nuclear_tsv):p.error('Supply --cadd or --nuclear-tsv')
        if a.mode=='chromosome':
            import sys, chromosome_compare
            qc['nuclear_pooled']=chromosome_compare.run(a,m,mc,mtctx,out,sys.modules[__name__])
        else:
            n,nc,nq,nctx=nuclear_data(a,out);qc.update(nq);qc['nuclear_consequence_counts']=nc;compare(m,n,mc,nc,mtctx,nctx,out)
    qc['parameters']=vars(a)
    with (out/'qc.json').open('w') as f:json.dump(qc,f,indent=2)
    print(json.dumps(qc,indent=2))
if __name__=='__main__':main()
