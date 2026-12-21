#!/usr/bin/env python3
"""Conservative single-CDS annotation of a bacterial gene FASTA.
Requires Biopython. Coordinates are always relative to the unchanged FASTA.
"""
import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import quote, unquote
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable


@dataclass(frozen=True)
class CDS:
    start: int
    end: int
    strand: str
    phase: int = 0


def inspect(seq, cds, table):
    raw = seq[cds.start-1:cds.end]
    if cds.strand == '-':
        raw = str(Seq(raw).reverse_complement())
    coding = raw[cds.phase:]
    tail = len(coding) % 3
    usable = coding[:len(coding)-tail] if tail else coding
    codons = [usable[i:i+3] for i in range(0, len(usable), 3)]
    stops = set(table.stop_codons)
    start = codons[0] if codons else ''
    stop = codons[-1] if codons else ''
    internal = sum(c in stops for c in codons[:-1])
    longest = run = 0
    for c in codons:
        if c in stops:
            run = 0
        else:
            run += 1
            longest = max(longest, run)
    return dict(Start_Codon=start, Stop_Codon=stop,
                Valid_Start=start in table.start_codons and cds.phase == 0,
                Valid_Stop=stop in stops and tail == 0,
                Internal_Stops=internal, CDS_Ambiguous_Bases=sum(c not in 'ACGT' for c in raw),
                Trailing_Bases=tail, Complete_Codons=len(codons),
                Longest_ORF_nt=longest*3, ORF_Coverage=round(100*longest*3/len(seq), 3) if seq else 0,
                CDS_Coverage=round(100*len(raw)/len(seq), 3) if seq else 0)


def complete(m, cds):
    return (cds.phase == 0 and m['Valid_Start'] and m['Valid_Stop']
            and m['Complete_Codons'] >= 2 and not m['Internal_Stops']
            and not m['CDS_Ambiguous_Bases'] and not m['Trailing_Bases'])


def describe(c):
    return f'{c.start}-{c.end}:{c.strand}:phase{c.phase}'


def read_gff(path):
    """Only single contiguous CDSs are supported. Preserve all rows to detect multiplicity."""
    data = defaultdict(list)
    if not path:
        return data
    model_table = None
    with open(path) as f:
        for n, line in enumerate(f, 1):
            if line.startswith('##FASTA'):
                break
            if line.startswith('# Model Data:'):
                match = re.search(r'transl_table=(\d+)', line)
                model_table = int(match.group(1)) if match else None
            if line.startswith('#') or not line.strip():
                continue
            p = line.rstrip('\r\n').split('\t')
            if len(p) != 9:
                raise ValueError(f'{path}:{n}: expected 9 tab-separated columns')
            if p[2] != 'CDS':
                continue
            attrs = dict(x.split('=', 1) for x in p[8].split(';') if '=' in x)
            attrs = {k: unquote(v) for k,v in attrs.items()}
            try:
                c = CDS(int(p[3]), int(p[4]), p[6], int(p[7]))
            except ValueError:
                raise ValueError(f'{path}:{n}: invalid CDS coordinates or phase')
            t = attrs.get('transl_table', model_table)
            data[unquote(p[0])].append((c, attrs, int(t) if t is not None else None))
    return data


def supported(seq, rows, table, table_id, coverage, source):
    """Return one externally supported candidate, or a reason for rejection."""
    if len(rows) != 1:
        return None, 'no_CDS' if not rows else 'multiple_CDS_rows'
    c, attrs, t = rows[0]
    if not (1 <= c.start <= c.end <= len(seq) and c.strand in ('+', '-') and c.phase in (0,1,2)):
        return None, 'invalid_coordinates_strand_or_phase'
    if t is not None and t != table_id:
        return None, 'translation_table_mismatch'
    if source == 'Prodigal' and t is None:
        return None, 'unknown_Prodigal_translation_table'
    if 'transl_except' in attrs:
        return None, 'translation_exception_not_supported'
    m = inspect(seq, c, table)
    if m['CDS_Coverage'] < coverage:
        return None, 'low_CDS_coverage'
    if m['CDS_Ambiguous_Bases'] or m['Internal_Stops'] or m['Complete_Codons'] < 2:
        return None, 'ambiguous_or_interrupted_CDS'
    if source == 'Prodigal':
        partial = attrs.get('partial', '')
        if partial not in ('00','01','10','11'):
            return None, 'missing_Prodigal_partial_status'
        # Prodigal flags refer to left and right genomic edges.
        p5, p3 = (partial if c.strand == '+' else partial[::-1])
        p5, p3 = p5 == '1', p3 == '1'
        if (not p5 and not m['Valid_Start']) or (not p3 and not m['Valid_Stop']):
            return None, 'inconsistent_Prodigal_end_status'
    else:
        # Explicitly trusted original annotation; completeness inferred, not proven.
        p5, p3 = not m['Valid_Start'], not m['Valid_Stop']
    if not p5 and not p3 and not complete(m, c):
        return None, 'invalid_complete_CDS'
    status = ('partial_both' if p5 and p3 else 'partial_5prime' if p5 else
              'partial_3prime' if p3 else 'complete_CDS')
    return (c, status, source), 'accepted_candidate'


def gff_write(handle, gene, cds, status, method, table_id):
    # Escape attribute values, keeping sequence IDs identical for ordinary FASTA IDs.
    gid = quote(gene, safe='._-:|+')
    g = 'gene:' + gid
    t = 'transcript:' + gid
    common = [gene, 'validated_CDS', '', str(cds.start), str(cds.end), '.', cds.strand, '.']
    for feature, phase, attrs in [
        ('gene', '.', f'ID={g};Name={gid};biotype=protein_coding'),
        ('transcript', '.', f'ID={t};Parent={g};biotype=protein_coding'),
        ('exon', '.', f'Parent={t}'),
        ('CDS', str(cds.phase), f'ID=CDS:{gid};Parent={t};transl_table={table_id};cds_status={status};annotation_method={method}')]:
        row = common.copy(); row[2] = feature; row[7] = phase
        handle.write('\t'.join(row + [attrs]) + '\n')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fasta', required=True)
    p.add_argument('--output-prefix', default='database')
    p.add_argument('--translation-table', type=int, default=11)
    p.add_argument('--original-gff')
    p.add_argument('--prodigal-gff')
    p.add_argument('--trust-original-gff', action='store_true', help='Allow original CDS coordinates as evidence; otherwise comparison only.')
    p.add_argument('--min-coverage', type=float, default=90, help='Minimum percent of contig covered by externally supported CDS (default 90).')
    p.add_argument('--allow-reverse-complete', action='store_true', help='Allow unique full-length reverse-strand complete CDS without external evidence.')
    args = p.parse_args()
    if args.trust_original_gff and not args.original_gff:
        p.error('--trust-original-gff requires --original-gff')
    if not 0 < args.min_coverage <= 100:
        p.error('--min-coverage must be in (0,100]')
    try:
        table = CodonTable.unambiguous_dna_by_id[args.translation_table]
    except KeyError:
        p.error('Unknown NCBI translation table')
    if set(table.stop_codons) & set(table.forward_table):
        p.error('Context-dependent stop codon tables are not supported')
    original = read_gff(args.original_gff)
    prodigal = read_gff(args.prodigal_gff)
    records = list(SeqIO.parse(args.fasta, 'fasta'))
    ids = [r.id for r in records]
    if not ids or len(ids) != len(set(ids)):
        p.error('FASTA is empty or contains duplicate first-token identifiers')
    if any(not re.fullmatch(r'[A-Za-z0-9.:^*$@!+_?\-|]+', i) for i in ids):
        p.error('FASTA IDs contain unsupported GFF3 seqid characters; do not rename without updating VCF')
    for name, data in [('original', original), ('Prodigal', prodigal)]:
        unknown = set(data) - set(ids)
        if unknown:
            print(f'WARNING: {name} GFF has {len(unknown)} CDS seqids absent from FASTA', file=sys.stderr)
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    paths = {k: Path(str(prefix)+v) for k,v in dict(strict='_strict.gff3', validated='_validated.gff3', qc='_annotation_QC.csv', frames='_six_frame_QC.csv', uncertain='_uncertain_genes.fasta', summary='_annotation_summary.csv').items()}
    inputs = {Path(x).resolve() for x in (args.fasta,args.original_gff,args.prodigal_gff) if x}
    if any(x.resolve() in inputs for x in paths.values()):
        p.error('An output would overwrite an input')
    metric_fields = list(inspect('ATGTAA', CDS(1,6,'+'), table))
    qc_fields = ['Gene_ID','Sequence_Length','Length_Mod_3','Ambiguous_Bases','CDS_Start','CDS_End','Strand','Phase'] + metric_fields + ['Translation_Table','CDS_Status','Confidence','Annotation_Method','Include_In_Strict_GFF','Include_In_GFF','Complete_Frame_Candidates','Original_CDS','Original_Review','Original_Agreement','Prodigal_CDS','Prodigal_Review','Prodigal_Agreement','QC_Notes']
    counts = Counter()
    with paths['strict'].open('w') as strict, paths['validated'].open('w') as valid, paths['qc'].open('w',newline='') as qf, paths['frames'].open('w',newline='') as ff, paths['uncertain'].open('w') as uf:
        strict.write('##gff-version 3\n'); valid.write('##gff-version 3\n')
        for r in records:
            if len(r):
                directive = f'##sequence-region {r.id} 1 {len(r)}\n'
                strict.write(directive); valid.write(directive)
        qc = csv.DictWriter(qf,fieldnames=qc_fields); qc.writeheader()
        frames = csv.DictWriter(ff,fieldnames=['Gene_ID','Strand','Phase','Complete_CDS']+metric_fields); frames.writeheader()
        for r in records:
            seq = str(r.seq).upper(); n = len(seq); amb = sum(x not in 'ACGT' for x in seq)
            full = []; notes = []; chosen = None
            for strand in ('+','-'):
                for phase in range(3):
                    c = CDS(1,n,strand,phase)
                    m = inspect(seq,c,table)
                    yes = complete(m,c)
                    if yes: full.append(c)
                    frames.writerow(dict(Gene_ID=r.id,Strand=strand,Phase=phase,Complete_CDS=yes,**m))
            o, oreason = supported(seq, original[r.id],table,args.translation_table,args.min_coverage,'Original_GFF')
            d, dreason = supported(seq, prodigal[r.id],table,args.translation_table,args.min_coverage,'Prodigal')
            strict_ok = len(full)==1 and (full[0].strand=='+' or args.allow_reverse_complete)
            if strict_ok:
                chosen = (full[0],'complete_CDS','strict_sequence')
                for evidence in (o,d):
                    if evidence and evidence[0] != full[0]:
                        notes.append('external_coordinates_disagree_with_strict_CDS')
            else:
                if len(full)>1: notes.append('multiple_full_length_complete_frames')
                elif full: notes.append('reverse_complete_requires_support_or_opt_in')
                evidence = [x for x in (d, o if args.trust_original_gff else None) if x]
                if len(evidence)==2 and evidence[0][:2] != evidence[1][:2]:
                    notes.append('conflicting_external_CDS_candidates')
                elif evidence:
                    chosen = evidence[0]
                    if len(evidence)==2:
                        chosen = (chosen[0],chosen[1],'Prodigal_and_original')
                else:
                    notes.append('no_accepted_external_CDS_evidence')
            row = dict(Gene_ID=r.id,Sequence_Length=n,Length_Mod_3=n%3,Ambiguous_Bases=amb,
                       Translation_Table=args.translation_table,Include_In_Strict_GFF=strict_ok,Include_In_GFF=bool(chosen),
                       Complete_Frame_Candidates=';'.join(map(describe,full)),Original_CDS=';'.join(describe(x[0]) for x in original[r.id]),
                       Original_Review=oreason if args.original_gff else 'not_provided',Prodigal_CDS=';'.join(describe(x[0]) for x in prodigal[r.id]),
                       Prodigal_Review=dreason if args.prodigal_gff else 'not_provided')
            if chosen:
                c,status,method = chosen
                m = inspect(seq,c,table)
                row.update(CDS_Start=c.start,CDS_End=c.end,Strand=c.strand,Phase=c.phase,CDS_Status=status,
                           Confidence='sequence_supported' if strict_ok else 'external_candidate',Annotation_Method=method,**m)
                for label, data in [('Original',original),('Prodigal',prodigal)]:
                    rows = data[r.id]
                    row[label+'_Agreement'] = ('not_available' if not rows else 'multiple_CDS_rows' if len(rows)>1 else 'exact' if rows[0][0]==c else 'different')
                if c.phase or m['Trailing_Bases'] or status!='complete_CDS':
                    notes.append('partial_CDS_check_consequence_tool_end_handling')
                if strict_ok: gff_write(strict,r.id,c,status,method,args.translation_table)
                gff_write(valid,r.id,c,status,method,args.translation_table)
            else:
                status = 'ambiguous_sequence' if amb else 'uncertain_CDS'
                row.update(CDS_Status=status,Confidence='unresolved',Annotation_Method='none')
                SeqIO.write(r,uf,'fasta')
            row['QC_Notes']=';'.join(dict.fromkeys(notes)); qc.writerow(row)
            counts['total']+=1; counts['strict']+=int(strict_ok); counts['validated']+=int(bool(chosen)); counts['uncertain']+=int(not chosen); counts['status:'+status]+=1
    with paths['summary'].open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['Metric','Count']); w.writerows(counts.items())
    for k in ('total','strict','validated','uncertain'):
        print(f'{k}: {counts[k]}')
    for path in paths.values(): print(path)


if __name__ == '__main__':
    main()
