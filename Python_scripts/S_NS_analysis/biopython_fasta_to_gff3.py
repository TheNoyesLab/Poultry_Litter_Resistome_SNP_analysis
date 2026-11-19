#!/usr/bin/env python3

# -*- coding: utf-8 -*-

import sys
from Bio import SeqIO
from Bio.Data import CodonTable


def find_longest_orf(seq, table_id=1):
    """Scans all 6 reading frames (3 forward, 3 reverse) using a Biopython codon table

    and returns the longest ORF as (start_1based, end_1based, strand).
    """
    table = CodonTable.unambiguous_dna_by_id[table_id]
    start_codons = set(table.start_codons)
    stop_codons = set(table.stop_codons)
    seq_len = len(seq)

    best_orf = None
    max_len = 0

    for strand, nuc in [("+", seq), ("-", seq.reverse_complement())]:
        nuc_str = str(nuc).upper()
        for frame in range(3):
            # Walk through the sequence in steps of 3 nucleotides
            i = frame
            while i <= seq_len - 3:
                codon = nuc_str[i : i + 3]
                if codon in start_codons:
                    # Found a start codon; scan forward in-frame for a stop codon
                    for j in range(i + 3, seq_len - 2, 3):
                        stop_codon = nuc_str[j : j + 3]
                        if stop_codon in stop_codons:
                            orf_len = (j + 3) - i
                            if orf_len > max_len:
                                max_len = orf_len
                                if strand == "+":
                                    best_orf = (i + 1, j + 3, "+")
                                else:
                                    # Map reverse-complement indices back to forward 1-based coordinates
                                    fwd_start = seq_len - (j + 3) + 1
                                    fwd_end = seq_len - i
                                    best_orf = (fwd_start, fwd_end, "-")
                            # Move outer loop past this ORF
                            i = j
                            break
                i += 3

    return best_orf


def main(fasta_path, gff_path, table_id=1):
    with open(gff_path, "w") as out:
        out.write("##gff-version 3\n")

        for record in SeqIO.parse(fasta_path, "fasta"):
            seq_id = record.id
            seq = record.seq
            seq_len = len(seq)

            if seq_len == 0:
                continue

            orf = find_longest_orf(seq, table_id=table_id)

            if orf:
                orf_start, orf_end, strand = orf

                # Write full-length gene and mRNA oriented to the detected strand
                out.write(
                    f"{seq_id}\tBiopython\tgene\t1\t{seq_len}\t.\t{strand}\t.\tID={seq_id}_gene;Name={seq_id}\n"
                )
                out.write(
                    f"{seq_id}\tBiopython\tmRNA\t1\t{seq_len}\t.\t{strand}\t.\tID={seq_id}_mrna;Parent={seq_id}_gene\n"
                )

                # CDS always spans the entire ORF (start_codon through stop_codon)
                out.write(
                    f"{seq_id}\tBiopython\tCDS\t{orf_start}\t{orf_end}\t.\t{strand}\t0\tID={seq_id}_cds;Parent={seq_id}_mrna\n"
                )

                if strand == "+":
                    # + strand: start_codon is at the low coordinate end, stop_codon at the high end
                    out.write(
                        f"{seq_id}\tBiopython\tstart_codon\t{orf_start}\t{orf_start + 2}\t.\t+\t0\tParent={seq_id}_mrna\n"
                    )
                    out.write(
                        f"{seq_id}\tBiopython\tstop_codon\t{orf_end - 2}\t{orf_end}\t.\t+\t0\tParent={seq_id}_mrna\n"
                    )
                else:
                    # - strand: start_codon is at the high coordinate end, stop_codon at the low end
                    out.write(
                        f"{seq_id}\tBiopython\tstart_codon\t{orf_end - 2}\t{orf_end}\t.\t-\t0\tParent={seq_id}_mrna\n"
                    )
                    out.write(
                        f"{seq_id}\tBiopython\tstop_codon\t{orf_start}\t{orf_start + 2}\t.\t-\t0\tParent={seq_id}_mrna\n"
                    )
            else:
                # Fallback if no complete start-to-stop ORF exists in any frame
                out.write(
                    f"{seq_id}\tBiopython\tgene\t1\t{seq_len}\t.\t+\t.\tID={seq_id}_gene;Name={seq_id};Note=no_complete_orf\n"
                )


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(
            "Usage: python3 biopython_fasta_to_gff3.py input.fasta output.gff3 [codon_table_id]"
        )
        sys.exit(1)

    table = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    main(sys.argv[1], sys.argv[2], table_id=table)

