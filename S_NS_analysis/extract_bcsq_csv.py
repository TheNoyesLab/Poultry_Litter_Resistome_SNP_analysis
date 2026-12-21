#!/usr/bin/env python3
"""Convert bcftools csq INFO/BCSQ annotations in a VCF/VCF.GZ to tidy CSV.

No third-party Python dependencies.  This is a site/consequence-level export,
NOT an individual-sample genotype/haplotype-level consequence analysis.

BCSQ does not have a guaranteed ALT field.  We associate an alternate allele
only when the DNA-change string explicitly supports it; ambiguous assignments
are labeled, never silently duplicated across ALT alleles.
"""
import argparse
import csv
import gzip
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

FIELDS = [
    'CHROM', 'POS', 'REF', 'ALT', 'VCF_ID', 'QUAL', 'FILTER',
    'Consequence', 'Consequence_Class', 'Gene', 'Transcript', 'Biotype', 'Strand',
    'AA_Change', 'AA_Position', 'Ref_AA', 'Alt_AA', 'DNA_Change',
    'BCSQ_Raw', 'Annotation_Source', 'Pointer_Target', 'Allele_Assignment',
    'Component_Count', 'Linked_Variant', 'Annotation_Status'
]

@dataclass
class Record:
    chrom: str
    pos: int
    id: str
    ref: str
    alts: tuple
    qual: str
    filt: str
    entries: tuple


def opengz(path):
    return gzip.open(path, 'rt', encoding='utf-8') if str(path).lower().endswith('.gz') else open(path, 'rt', encoding='utf-8')


def extract_info(info, key='BCSQ'):
    for field in info.split(';'):
        if field.startswith(key + '='):
            return field[len(key) + 1:]
    return '.'


def read_vcf(path):
    records = []
    by_locus = defaultdict(list)
    with opengz(path) as fh:
        found_header = False
        for line_num, line in enumerate(fh, 1):
            if not line.strip() or line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                found_header = True
                continue
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n\r').split('\t')
            if len(fields) < 8:
                raise ValueError(f'Line {line_num}: expected >=8 VCF fields')
            chrom, pos, vid, ref, alt, qual, filt, info = fields[:8]
            try:
                pos = int(pos)
            except ValueError as exc:
                raise ValueError(f'Line {line_num}: invalid POS {pos!r}') from exc
            entries = extract_info(info)
            r = Record(chrom, pos, vid, ref, tuple(alt.split(',')) if alt != '.' else (), qual, filt,
                       tuple(entries.split(',')) if entries not in ('.', '') else ())
            records.append(r)
            by_locus[(chrom, pos)].append(r)
    if not found_header:
        raise ValueError('Missing #CHROM VCF header line')
    return records, by_locus


def split_annotation(entry):
    # Format normally: consequence|gene|transcript|strand|aa|dna
    # or consequence|gene|transcript|biotype|strand|aa|dna; extra -F fields possible.
    p = entry.split('|')
    if len(p) < 6:
        return dict(Consequence='', Gene='', Transcript='', Biotype='', Strand='',
                    AA_Change='', DNA_Change='', Annotation_Status='malformed_bcsq')
    if p[3] in ('+', '-'):
        consequence, gene, transcript, strand, aa, dna = p[:6]
        biotype = ''
    elif len(p) >= 7 and p[4] in ('+', '-'):
        consequence, gene, transcript, biotype, strand, aa, dna = p[:7]
    else:
        return dict(Consequence=p[0], Gene=p[1] if len(p)>1 else '', Transcript=p[2] if len(p)>2 else '',
                    Biotype='', Strand='', AA_Change='', DNA_Change='', Annotation_Status='unrecognized_bcsq_layout')
    return dict(Consequence=consequence, Gene=gene, Transcript=transcript, Biotype=biotype,
                Strand=strand, AA_Change=aa, DNA_Change=dna, Annotation_Status='ok')


def classify(consequence):
    terms = consequence.lstrip('*').split('&')
    if any(t == 'synonymous' or t == 'synonymous_variant' for t in terms):
        return 'synonymous' if len(terms) == 1 else 'mixed'
    if any(t in ('missense', 'missense_variant') for t in terms):
        return 'nonsynonymous_missense' if len(terms) == 1 else 'mixed'
    if any(t in ('stop_gained','stop_lost','start_lost','frameshift','frameshift_variant','inframe_insertion','inframe_deletion','inframe_indel') for t in terms):
        return 'other_coding_change'
    return 'other_or_unknown' if consequence else 'unannotated'


AA_PATTERN = re.compile(r'^([0-9]+)([A-Za-z*]+)>(?:([0-9]+))?([A-Za-z*]+)$')
DNA_PATTERN = re.compile(r'^(\d+)([^>]+)>(.+)$')


def parse_aa(change):
    match = AA_PATTERN.fullmatch(change)
    if not match:
        return '', '', ''
    first_pos, ref_aa, other_pos, alt_aa = match.groups()
    return first_pos if not other_pos or other_pos == first_pos else f'{first_pos}>{other_pos}', ref_aa, alt_aa


def dna_components(dna):
    """Return parsed positional DNA changes, or None if not interpretable."""
    out = []
    for item in dna.split('+'):
        match = DNA_PATTERN.fullmatch(item)
        if not match:
            return None
        pos, ref, alt = match.groups()
        out.append((int(pos), ref, alt))
    return out


def alleles_for_record(record, dna):
    comps = dna_components(dna)
    if comps is None:
        return [('', 'unresolved_dna_change', '')], ''
    matched = [alt for alt in record.alts if (record.pos, record.ref, alt) in comps]
    nmatch = len(matched)
    linked = 'yes' if len(comps)>1 else 'no'
    if nmatch == 1:
        return [(matched[0], 'exact_dna_match', linked)], len(comps)
    if nmatch > 1:
        return [('', 'multiple_matching_alts', linked)], len(comps)
    # Especially for linked annotations at different sites, report that this
    # annotation was not proven to be for the current ALT.
    return [('', 'no_matching_alt', linked)], len(comps)


def annotation_rows(rec, entry, by_locus, resolve_pointers):
    if entry.startswith('@'):
        pointer = entry[1:]
        if not pointer.isdecimal():
            return [(entry, 'pointer_unresolved', pointer)]
        if not resolve_pointers:
            return [(entry, 'pointer_not_resolved', pointer)]
        targets = by_locus.get((rec.chrom, int(pointer)), [])
        concrete = []
        for target in targets:
            concrete.extend(a for a in target.entries if not a.startswith('@'))
        concrete = list(dict.fromkeys(concrete))
        if not concrete:
            return [(entry, 'pointer_target_missing', pointer)]
        return [(a, 'resolved_pointer', pointer) for a in concrete]
    return [(entry, 'direct', '')]


def render(path, records, by_locus, keep_unannotated, resolve_pointers):
    stats = Counter()
    with open(path, 'w', encoding='utf-8', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        for rec in records:
            stats['vcf_records'] += 1
            if not rec.entries:
                stats['unannotated_records'] += 1
                if keep_unannotated:
                    for alt in rec.alts or ('',):
                        writer.writerow(dict(CHROM=rec.chrom, POS=rec.pos, REF=rec.ref, ALT=alt,
                             VCF_ID=rec.id, QUAL=rec.qual, FILTER=rec.filt,
                             Consequence_Class='unannotated', Annotation_Status='no_bcsq',
                             Annotation_Source='none', Allele_Assignment='no_annotation'))
                        stats['output_rows'] += 1
                continue
            seen = set()
            for entry in rec.entries:
                for actual, source, pointer in annotation_rows(rec, entry, by_locus, resolve_pointers):
                    # deduplicate if a direct annotation and a pointer resolve to the same thing
                    if (actual, source, pointer) in seen:
                        continue
                    seen.add((actual, source, pointer))
                    parsed = split_annotation(actual)
                    if source.startswith('pointer_'):
                        parsed['Annotation_Status'] = source
                    aa_pos, ref_aa, alt_aa = parse_aa(parsed['AA_Change'])
                    parsed.update(AA_Position=aa_pos, Ref_AA=ref_aa, Alt_AA=alt_aa,
                                  Consequence_Class=classify(parsed['Consequence']))
                    if source.startswith('pointer_'):
                        alleles, ncomp = [('', 'pointer_unresolved', '')], ''
                    else:
                        alleles, ncomp = alleles_for_record(rec, parsed['DNA_Change'])
                    for alt, assignment, linked in alleles:
                        row = dict(CHROM=rec.chrom, POS=rec.pos, REF=rec.ref, ALT=alt,
                                   VCF_ID=rec.id, QUAL=rec.qual, FILTER=rec.filt,
                                   BCSQ_Raw=actual, Annotation_Source=source,
                                   Pointer_Target=pointer, Allele_Assignment=assignment,
                                   Component_Count=ncomp, Linked_Variant=linked)
                        row.update(parsed)
                        writer.writerow(row)
                        stats['output_rows'] += 1
                        stats[assignment] += 1
                        stats['class_' + parsed['Consequence_Class']] += 1
    return stats


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('--vcf', required=True, help='bcftools csq-annotated VCF or VCF.GZ')
    p.add_argument('--output', required=True, help='CSV to write (cannot overwrite input)')
    p.add_argument('--drop-unannotated', action='store_true', help='omit VCF records lacking INFO/BCSQ')
    p.add_argument('--no-resolve-pointers', action='store_true', help='do not follow BCSQ=@POS references')
    args = p.parse_args()
    if Path(args.vcf).resolve() == Path(args.output).resolve():
        p.error('output cannot overwrite input')
    try:
        records, by_locus = read_vcf(args.vcf)
        stats = render(args.output, records, by_locus, not args.drop_unannotated, not args.no_resolve_pointers)
    except (OSError, ValueError) as exc:
        p.exit(1, f'ERROR: {exc}\n')
    print(f'Wrote {stats["output_rows"]:,} CSV rows from {stats["vcf_records"]:,} VCF records to {args.output}')
    print(f'VCF records without BCSQ: {stats["unannotated_records"]:,}')
    for key in ('exact_dna_match', 'no_matching_alt', 'multiple_matching_alts',
                'unresolved_dna_change', 'pointer_unresolved'):
        if stats[key]:
            print(f'  {key}: {stats[key]:,}')
    print('NOTE: This is a site-level export; INFO/BCSQ is not a per-sample consequence assignment.')


if __name__ == '__main__':
    main()
