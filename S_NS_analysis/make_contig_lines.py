#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Nov 20 16:38:29 2026

@author: jared
"""

import sys

def write_contig_lines(csv_in, txt_out):
    """
    Parameters
    ----------
    vcf_in : vcf_file
        A raw VCF file that contains SNPs in genes with the MEGARes v3 label "RequiresSNPConfirmation"
    vcf_out : vcf_file
        A VCF file with MEGARes v3 genes with "RequiresSNPConfirmation" removed
    """
    with open(csv_in,'r') as infile, open(txt_out,'w') as outfile:
        for line in infile:
            line = line.strip()
            line = line.split("\t")
            contig = line[0]
            length = line[1]
            txt_row = [
                "##contig=<ID=",
                contig,
                ",length=",
                length,
                ">"]
            outfile.write("".join(txt_row)+ "\n")

if __name__ == "__main__":
    csv_in = sys.argv[1]
    txt_out = sys.argv[2]
    write_contig_lines(csv_in,txt_out)