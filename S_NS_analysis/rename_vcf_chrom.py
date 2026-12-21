#!/usr/bin/env python3
"""Rename CHROM values and contig declarations in a plain-text or gzipped VCF."""
import argparse
import csv
import os
import re
import tempfile


def load_mapping(path, no_header=False):
    mapping = {}
    reverse = {}
    with open(path, encoding='utf-8-sig', newline='') as handle:
        rows = csv.reader(handle)
        if not no_header:
            next(rows, None)
        for row in rows:
            if not row or all(not x.strip() for x in row):
                continue
            if len(row) != 2:
                raise ValueError(f'Mapping line {rows.line_num}: expected exactly two columns')
            old, new = (x.strip() for x in row)
            if not old or not new or not re.fullmatch(r'[A-Za-z0-9_.-]+', new):
                raise ValueError(f'Mapping line {rows.line_num}: empty ID or unsafe new ID {new!r}')
            if old in mapping:
                raise ValueError(f'Duplicate original ID: {old!r}')
            if new in reverse:
                raise ValueError(f'Duplicate shortened ID: {new!r}')
            mapping[old] = new
            reverse[new] = old
    if not mapping:
        raise ValueError('No mapping entries found')
    return mapping

import gzip


def open_text(path, mode):
    if path.endswith('.gz'):
        return gzip.open(path, mode + 't', encoding='utf-8', newline='')
    return open(path, mode, encoding='utf-8', newline='')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--vcf', required=True)
    p.add_argument('--mapping', required=True)
    p.add_argument('--output', required=True, help='Uncompressed .vcf output; use bgzip afterward if needed')
    p.add_argument('--no-header', action='store_true', help='CSV has no header row')
    args = p.parse_args()
    tmp = None
    try:
        if not args.output.lower().endswith('.vcf'):
            raise ValueError('Output must end in .vcf (uncompressed text)')
        if any(os.path.realpath(args.output) == os.path.realpath(x) for x in (args.vcf, args.mapping)):
            raise ValueError('Output must differ from input files')
        mapping = load_mapping(args.mapping, args.no_header)
        seen = set()
        declared = set()
        count = 0
        header_seen = False
        contig_pattern = re.compile(r'([<,]ID=)("[^"]*"|[^,>]+)')
        with open_text(args.vcf, 'r') as src, tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='', dir=os.path.dirname(os.path.abspath(args.output)), delete=False) as dst:
            tmp = dst.name
            for line_no, line in enumerate(src, 1):
                if line.startswith('##contig=<'):
                    m = contig_pattern.search(line)
                    if not m:
                        raise ValueError(f'Line {line_no}: contig declaration has no ID')
                    old = m.group(2).strip('"')
                    if old not in mapping:
                        raise ValueError(f'Unmapped contig declaration: {old!r}')
                    if old in declared:
                        raise ValueError(f'Duplicate contig declaration: {old!r}')
                    declared.add(old)
                    seen.add(old)
                    dst.write(line[:m.start(2)] + mapping[old] + line[m.end(2):])
                elif line.startswith('#CHROM\t'):
                    header_seen = True
                    dst.write(line)
                elif line.startswith('#'):
                    dst.write(line)
                elif not line.strip():
                    dst.write(line)
                else:
                    if not header_seen:
                        raise ValueError(f'Line {line_no}: variant before #CHROM header')
                    fields = line.split('\t')
                    if len(fields) < 8:
                        raise ValueError(f'Line {line_no}: expected at least eight VCF columns')
                    old = fields[0]
                    if old not in mapping:
                        raise ValueError(f'Line {line_no}: unmapped CHROM ID {old!r}')
                    if '[' in fields[4] or ']' in fields[4]:
                        raise ValueError(f'Line {line_no}: breakend ALT requires additional remote-contig renaming; use a specialized workflow')
                    if re.search(r'(?:^|;)CHR2=', fields[7]):
                        raise ValueError(f'Line {line_no}: INFO/CHR2 requires additional contig renaming')
                    seen.add(old)
                    fields[0] = mapping[old]
                    dst.write('\t'.join(fields))
                    count += 1
            if not header_seen:
                raise ValueError('Missing #CHROM header')
        os.replace(tmp, args.output)
        tmp = None
        print(f'Renamed {count} variant records and {len(declared)} contig declarations; {len(mapping)-len(seen)} unused mapping entries.')
    except (OSError, ValueError) as exc:
        p.exit(1, f'Error: {exc}\n')
    finally:
        if tmp is not None:
            os.unlink(tmp)


if __name__ == '__main__':
    main()
