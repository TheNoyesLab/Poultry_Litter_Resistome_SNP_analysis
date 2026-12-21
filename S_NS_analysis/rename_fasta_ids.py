#!/usr/bin/env python3
"""Rename FASTA identifiers using a two-column CSV (old ID, new ID)."""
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


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fasta', required=True)
    p.add_argument('--mapping', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--no-header', action='store_true', help='CSV has no header row')
    p.add_argument('--full-header', action='store_true', help='Match the entire text after > instead of the first whitespace-delimited token')
    p.add_argument('--keep-description', action='store_true', help='Retain description after the first ID (default: remove it)')
    args = p.parse_args()
    tmp = None
    try:
        if args.full_header and args.keep_description:
            raise ValueError('--full-header and --keep-description cannot be combined')
        if any(os.path.realpath(args.output) == os.path.realpath(x) for x in (args.fasta, args.mapping)):
            raise ValueError('Output must differ from input files')
        mapping = load_mapping(args.mapping, args.no_header)
        seen = set()
        count = 0
        with open(args.fasta, encoding='utf-8', newline='') as src, tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='', dir=os.path.dirname(os.path.abspath(args.output)), delete=False) as dst:
            tmp = dst.name
            for line in src:
                if line.startswith('>'):
                    header = line[1:].rstrip('\r\n').strip()
                    parts = header.split(None, 1)
                    if not parts:
                        raise ValueError('Empty FASTA header')
                    old = header if args.full_header else parts[0]
                    if old not in mapping:
                        raise ValueError(f'Unmapped FASTA ID: {old!r}')
                    if old in seen:
                        raise ValueError(f'Duplicate FASTA ID: {old!r}')
                    seen.add(old)
                    description = ' ' + parts[1] if args.keep_description and len(parts) > 1 else ''
                    dst.write('>' + mapping[old] + description + '\n')
                    count += 1
                else:
                    if not count and line.strip():
                        raise ValueError('Sequence data before first FASTA header')
                    dst.write(line)
            if not count:
                raise ValueError('No FASTA records found')
        os.replace(tmp, args.output)
        tmp = None
        print(f'Renamed {count} FASTA records; {len(mapping)-len(seen)} unused mapping entries.')
    except (OSError, ValueError) as exc:
        p.exit(1, f'Error: {exc}\n')
    finally:
        if tmp is not None:
            os.unlink(tmp)


if __name__ == '__main__':
    main()
