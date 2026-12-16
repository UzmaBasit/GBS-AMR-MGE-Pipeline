#!/usr/bin/env python3
"""Conservative AMR-associated published-MGE homology reporting.

Only strong, compact, collinear reference matches explain AMR hits.
All partial and alternative reference matches are retained for audit.
Coordinates are 1-based inclusive; reference homology is not attL/attR validation.
"""
import argparse
import collections
import csv
import json
import pathlib

AMR_FIELDS = ['isolate_id','subclade','contig_id','amr_gene','amr_start','amr_end','amr_strand','reason','closest_reference','closest_reference_coverage_pct','closest_reference_identity_pct','closest_reference_status']
MATCH_FIELDS = ['isolate_id','subclade','contig_id','published_mge','reference_id','reference_source','accession','mge_type','evidence_status','reference_length_bp','reference_covered_bp','reference_unaligned_bp','reference_coverage_pct','identity_pct','match_start','match_end','aligned_blocks','collinear','compact','span_ratio','match_status']
ASSOC_FIELDS = ['isolate_id','subclade','contig_id','published_mge','reference_id','match_start','match_end','aligned_blocks','reference_coverage_pct','identity_pct','amr_gene','amr_start','amr_end','amr_strand','placement']
ISOLATE_FIELDS = ['isolate_id','subclade','total_amr_hits','distinct_amr_genes','all_amr_genes','published_mge_match_count','published_mge_names','amr_genes_within_published_matches','unresolved_amr_genes','overall_status']
PREV_FIELDS = ['published_mge','reference_id','distinct_isolates','match_count','min_coverage_pct','max_coverage_pct','min_identity_pct','max_identity_pct']
AUDIT_FIELDS = MATCH_FIELDS + ['amr_genes_fully_within','selection_status','selection_reason']
FINAL_FIELDS = ['isolate_id','subclade','contig_id','amr_gene','amr_start','amr_end','amr_strand','classification','reference_name','reference_id','reference_source','reference_coverage_pct','identity_pct','aligned_blocks','reason']


def read_tsv(path):
    with open(path, newline='') as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def write_tsv(path, columns, records):
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(records)


def merged(intervals):
    result = []
    for left, right in sorted((min(a,b), max(a,b)) for a,b in intervals):
        if result and left <= result[-1][1] + 1:
            result[-1] = (result[-1][0], max(right, result[-1][1]))
        else:
            result.append((left,right))
    return result


def union_length(intervals):
    return sum(b-a+1 for a,b in merged(intervals))


def inside(blocks, start, end):
    return any(a <= start and end <= b for a,b in merged(blocks))


def overlap_bp(left, right):
    a = merged(left)
    b = merged(right)
    return sum(max(0, min(x2,y2)-max(x1,y1)+1) for x1,x2 in a for y1,y2 in b)


def blast_hits(path, label, min_hsp_identity, min_hsp_length):
    grouped = collections.defaultdict(list)
    with open(path) as handle:
        for line_no, line in enumerate(handle,1):
            if not line.strip():
                continue
            fields = line.rstrip('\r\n').split('\t')
            if len(fields) != 14:
                raise ValueError(f'{path}:{line_no}: expected 14 BLAST columns, found {len(fields)}')
            q,s,identity,length,mm,gaps,qs,qe,ss,se,evalue,bits,ql,sl = fields
            identity = float(identity)
            length = int(length)
            if float(evalue) > 1e-5 or identity < min_hsp_identity or length < min_hsp_length:
                continue
            grouped[(q,s,label)].append(dict(identity=identity,length=length,qs=int(qs),qe=int(qe),ss=int(ss),se=int(se),slen=int(sl),bits=float(bits)))
    return grouped


def coherent_hsps(hsps):
    """Choose a nonredundant HSP chain to avoid duplicated coverage and identity."""
    selected=[]
    for h in sorted(hsps,key=lambda x:(-x['bits'],-x['length'])):
        q=(min(h['qs'],h['qe']),max(h['qs'],h['qe']))
        s=(min(h['ss'],h['se']),max(h['ss'],h['se']))
        # Suppress redundant alternative HSPs substantially overlapping on both axes.
        if any(overlap_bp([q],[t['qinterval']]) / min(q[1]-q[0]+1,t['qinterval'][1]-t['qinterval'][0]+1) >= .5 and
               overlap_bp([s],[t['sinterval']]) / min(s[1]-s[0]+1,t['sinterval'][1]-t['sinterval'][0]+1) >= .5 for t in selected):
            continue
        selected.append(dict(h, qinterval=q, sinterval=s))
    return selected


def assess(hsps, min_coverage, min_identity, max_span_ratio):
    hsps=coherent_hsps(hsps)
    ref_length=max(h['slen'] for h in hsps)
    ref_intervals=merged([h['sinterval'] for h in hsps])
    query_intervals=merged([h['qinterval'] for h in hsps])
    covered=min(ref_length,union_length(ref_intervals))
    coverage=100*covered/ref_length
    identity=sum(h['identity']*h['length'] for h in hsps)/sum(h['length'] for h in hsps)
    orientations={1 if h['ss']<=h['se'] else -1 for h in hsps}
    collinear=False
    if len(orientations)==1:
        strand=next(iter(orientations))
        ordered=sorted(hsps,key=lambda h:h['sinterval'][0])
        positions=[h['qinterval'][0] if strand==1 else -h['qinterval'][1] for h in ordered]
        collinear=positions==sorted(positions)
    span=query_intervals[-1][1]-query_intervals[0][0]+1
    ratio=span/max(1,union_length(query_intervals))
    compact=ratio<=max_span_ratio
    strong=coverage>=min_coverage and identity>=min_identity and collinear and compact
    return dict(reference_length_bp=ref_length,reference_covered_bp=covered,reference_unaligned_bp=ref_length-covered,reference_coverage_pct=round(coverage,3),identity_pct=round(identity,3),match_start=query_intervals[0][0],match_end=query_intervals[-1][1],aligned_blocks=';'.join(f'{a}-{b}' for a,b in query_intervals),collinear=collinear,compact=compact,span_ratio=round(ratio,4),match_status='strong_known_like' if strong else 'partial_or_divergent',_blocks=query_intervals)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reports',required=True)
    parser.add_argument('--samples',required=True)
    parser.add_argument('--manifest',required=True)
    parser.add_argument('--min-identity',type=float,default=95)
    parser.add_argument('--min-coverage',type=float,default=90)
    parser.add_argument('--max-span-ratio',type=float,default=1.5)
    parser.add_argument('--min-hsp-identity',type=float,default=70)
    parser.add_argument('--min-hsp-length',type=int,default=100)
    parser.add_argument('--min-partial-coverage',type=float,default=20)
    parser.add_argument('--min-partial-aligned-bp',type=int,default=5000)
    parser.add_argument('--min-partial-identity',type=float,default=90)
    parser.add_argument('--outdir',default='.')
    args=parser.parse_args()
    out=pathlib.Path(args.outdir)
    out.mkdir(parents=True,exist_ok=True)
    samples=list(csv.DictReader(open(args.samples,newline='')))
    if len({r['isolate_id'] for r in samples})!=len(samples):
        raise ValueError('Duplicate isolate IDs')
    metadata={}
    for row in read_tsv(args.manifest):
        if row.get('source_id'):
            metadata[row['source_id']]=row
            if row.get('representative_id'):
                metadata.setdefault(row['representative_id'],row)
    all_matches=[]; all_assoc=[]; all_unresolved=[]; isolate_rows=[]; audit=[]; final_amr=[]
    base=pathlib.Path(args.reports)
    for sample in samples:
        sid=sample['isolate_id']; sub=sample['subclade']
        amrs=[]
        for row in read_tsv(base/f'{sid}.amr.tsv'):
            if row.get('Type','').upper()!='AMR' or not row.get('Element symbol','').strip():
                continue
            start,end=sorted((int(row['Start']),int(row['Stop'])))
            amrs.append(dict(gene=row['Element symbol'].strip(),contig=row['Contig id'],start=start,end=end,strand=row.get('Strand','')))
        grouped=collections.defaultdict(list)
        for label in ('curated','iceberg'):
            for key,hits in blast_hits(base/f'{sid}.{label}.tsv',label,args.min_hsp_identity,args.min_hsp_length).items():
                grouped[key].extend(hits)
        candidates=[]
        for (contig,ref,source),hsps in grouped.items():
            metrics=assess(hsps,args.min_coverage,args.min_identity,args.max_span_ratio)
            full=[g for g in amrs if g['contig']==contig and inside(metrics['_blocks'],g['start'],g['end'])]
            if not full:
                continue
            md=metadata.get(ref,{}) if source=='iceberg' else {}
            c=dict(isolate_id=sid,subclade=sub,contig_id=contig,published_mge=md.get('element_name') or ref,reference_id=ref,reference_source=source,accession=md.get('genbank_accession',''),mge_type=md.get('mge_type','ICE_like_unverified'),evidence_status=md.get('evidence_status','curated'),**metrics)
            c['_genes']=full
            candidates.append(c)
        # Strong matches are the ONLY candidates allowed to explain AMR hits.
        strong=[c for c in candidates if c['match_status']=='strong_known_like']
        strong.sort(key=lambda c:(len(c['_genes']),c['reference_coverage_pct'],c['identity_pct'],c['reference_length_bp'],c['reference_id']),reverse=True)
        chosen=[]; explained=set()
        for c in strong:
            gene_keys={(g['contig'],g['start'],g['end'],g['gene']) for g in c['_genes']}
            if not gene_keys-explained:
                continue
            # Avoid calling highly overlapping homology blocks independent MGEs.
            if any(x['contig_id']==c['contig_id'] and
                   overlap_bp(c['_blocks'],x['_blocks'])/min(union_length(c['_blocks']),union_length(x['_blocks']))>=.5
                   for x in chosen):
                continue
            chosen.append(c)
            all_matches.append({k:v for k,v in c.items() if not k.startswith('_')})
            for g in c['_genes']:
                key=(g['contig'],g['start'],g['end'],g['gene'])
                if key in explained:
                    continue
                explained.add(key)
                final_amr.append(dict(isolate_id=sid,subclade=sub,contig_id=g['contig'],amr_gene=g['gene'],amr_start=g['start'],amr_end=g['end'],amr_strand=g['strand'],classification='STRONG_PUBLISHED_MGE_LIKE',reference_name=c['published_mge'],reference_id=c['reference_id'],reference_source=c['reference_source'],reference_coverage_pct=c['reference_coverage_pct'],identity_pct=c['identity_pct'],aligned_blocks=c['aligned_blocks'],reason='selected_strong_reference_match'))
                all_assoc.append(dict(isolate_id=sid,subclade=sub,contig_id=g['contig'],published_mge=c['published_mge'],reference_id=c['reference_id'],match_start=c['match_start'],match_end=c['match_end'],aligned_blocks=c['aligned_blocks'],reference_coverage_pct=c['reference_coverage_pct'],identity_pct=c['identity_pct'],amr_gene=g['gene'],amr_start=g['start'],amr_end=g['end'],amr_strand=g['strand'],placement='fully_within_homology_block'))
        selected_ids={id(c) for c in chosen}
        for c in candidates:
            status='selected_strong' if id(c) in selected_ids else 'alternative_strong' if c['match_status']=='strong_known_like' else 'partial_or_divergent'
            audit.append(dict({k:v for k,v in c.items() if not k.startswith('_')},amr_genes_fully_within=';'.join(sorted({g['gene'] for g in c['_genes']})),selection_status=status,selection_reason='selected' if status=='selected_strong' else 'overlap_or_gene_already_explained' if status=='alternative_strong' else 'below_coverage_identity_or_structure_threshold'))
        for g in amrs:
            key=(g['contig'],g['start'],g['end'],g['gene'])
            if key in explained:
                continue
            alternatives=[c for c in candidates if c['contig_id']==g['contig'] and inside(c['_blocks'],g['start'],g['end'])]
            alternatives.sort(key=lambda c:(c['match_status']=='strong_known_like',c['reference_coverage_pct'],c['identity_pct']),reverse=True)
            # Partial evidence must cover substantial reference sequence, not just an AMR gene.
            partials=[c for c in alternatives if c['reference_coverage_pct']>=args.min_partial_coverage and c['identity_pct']>=args.min_partial_identity and c['reference_covered_bp']>=args.min_partial_aligned_bp]
            partials.sort(key=lambda c:(c['reference_coverage_pct'],c['identity_pct'],c['reference_covered_bp']),reverse=True)
            alt=partials[0] if partials else (alternatives[0] if alternatives else {})
            category='PARTIAL_OR_DIVERGENT_MGE_LIKE' if partials else 'NO_CONVINCING_PUBLISHED_MGE_ASSOCIATION'
            final_amr.append(dict(isolate_id=sid,subclade=sub,contig_id=g['contig'],amr_gene=g['gene'],amr_start=g['start'],amr_end=g['end'],amr_strand=g['strand'],classification=category,reference_name=alt.get('published_mge',''),reference_id=alt.get('reference_id',''),reference_source=alt.get('reference_source',''),reference_coverage_pct=alt.get('reference_coverage_pct',''),identity_pct=alt.get('identity_pct',''),aligned_blocks=alt.get('aligned_blocks',''),reason='substantial_partial_reference_homology' if partials else 'no_qualifying_substantial_reference_homology'))
            reason='strong_match_not_selected_due_to_overlap' if alt.get('match_status')=='strong_known_like' else 'only_partial_or_divergent_reference_homology' if alt else 'no_published_reference_homology_fully_contains_gene'
            all_unresolved.append(dict(isolate_id=sid,subclade=sub,contig_id=g['contig'],amr_gene=g['gene'],amr_start=g['start'],amr_end=g['end'],amr_strand=g['strand'],reason=reason,closest_reference=alt.get('published_mge',''),closest_reference_coverage_pct=alt.get('reference_coverage_pct',''),closest_reference_identity_pct=alt.get('identity_pct',''),closest_reference_status=alt.get('match_status','')))
        isolate_rows.append(dict(isolate_id=sid,subclade=sub,total_amr_hits=len(amrs),distinct_amr_genes=len({g['gene'] for g in amrs}),all_amr_genes=';'.join(sorted({g['gene'] for g in amrs})),published_mge_match_count=len(chosen),published_mge_names=';'.join(sorted({c['published_mge'] for c in chosen})),amr_genes_within_published_matches=';'.join(sorted({g['gene'] for g in amrs if (g['contig'],g['start'],g['end'],g['gene']) in explained})),unresolved_amr_genes=';'.join(sorted({g['gene'] for g in amrs if (g['contig'],g['start'],g['end'],g['gene']) not in explained})),overall_status='published_like_with_unresolved_amr' if chosen and len(explained)<len(amrs) else 'published_like_only' if chosen else 'no_strong_published_amr_mge_match'))
    groups=collections.defaultdict(list)
    for row in all_matches:
        groups[(row['published_mge'],row['reference_id'])].append(row)
    prevalence=[]
    for (name,ref),rows in sorted(groups.items()):
        prevalence.append(dict(published_mge=name,reference_id=ref,distinct_isolates=len({r['isolate_id'] for r in rows}),match_count=len(rows),min_coverage_pct=min(r['reference_coverage_pct'] for r in rows),max_coverage_pct=max(r['reference_coverage_pct'] for r in rows),min_identity_pct=min(r['identity_pct'] for r in rows),max_identity_pct=max(r['identity_pct'] for r in rows)))
    for filename,columns,rows in [
        ('01_isolate_summary.tsv',ISOLATE_FIELDS,isolate_rows),
        ('02_published_mge_matches.tsv',MATCH_FIELDS,all_matches),
        ('03_amr_mge_coordinates.tsv',ASSOC_FIELDS,all_assoc),
        ('04_unresolved_amr.tsv',AMR_FIELDS,all_unresolved),
        ('05_mge_prevalence.tsv',PREV_FIELDS,prevalence),
        ('06_reference_match_audit.tsv',AUDIT_FIELDS,audit),
        ('07_final_amr_classification.tsv',FINAL_FIELDS,final_amr)]:
        write_tsv(out/filename,columns,rows)
    summary=dict(isolates=len(samples),amr_hits=sum(r['total_amr_hits'] for r in isolate_rows),isolates_with_published_matches=sum(r['published_mge_match_count']>0 for r in isolate_rows),selected_reference_matches=len(all_matches),fully_covered_amr_associations=len(all_assoc),unresolved_amr_hits=len(all_unresolved),partial_or_alternative_reference_matches=len(audit)-len(all_matches),thresholds=dict(min_identity_pct=args.min_identity,min_reference_coverage_pct=args.min_coverage,max_span_ratio=args.max_span_ratio,min_hsp_identity_pct=args.min_hsp_identity,min_hsp_length_bp=args.min_hsp_length),warning='Reference homology is not validated ICE boundaries, completeness, or transfer ability. Alternative reference names may be ambiguous.')
    summary['amr_classification_counts']=dict(collections.Counter(r['classification'] for r in final_amr))
    summary['thresholds'].update(min_partial_reference_coverage_pct=args.min_partial_coverage,min_partial_reference_aligned_bp=args.min_partial_aligned_bp,min_partial_identity_pct=args.min_partial_identity)
    if summary['amr_hits']!=len(final_amr) or summary['amr_hits']!=len(all_assoc)+len(all_unresolved):
        raise RuntimeError('AMR hit accounting failed')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    main()
