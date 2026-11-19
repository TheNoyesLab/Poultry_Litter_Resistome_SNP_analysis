#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 19 13:49:08 2026

@author: jared
"""
import sys

def remove_SNPconf_vcf(vcf_in, vcf_out):
    """
    Parameters
    ----------
    vcf_in : vcf_file
        A raw VCF file that contains SNPs in genes with the MEGARes v3 label "RequiresSNPConfirmation"
    vcf_out : vcf_file
        A VCF file with MEGARes v3 genes with "RequiresSNPConfirmation" removed
    """
    with open(vcf_in,'r') as infile, open(vcf_out,'w') as outfile:
        for line in infile:
            line = line.strip()
            if not line or line.startswith("#"):
                outfile.write(line)
            line = line.split("\t")
            if line[0].split("|")[-1] == "RequiresSNPConfirmation":
                continue
            outfile.write("\t".join(line) + "\n")

if __name__ == "__main__":
    invcf = sys.argv[1]
    outvcf = sys.argv[2]
    remove_SNPconf_vcf(invcf,outvcf)