#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Nov 19 13:37:44 2026

@author: jared
"""

import sys

def convert_metasnv_to_vcf(input_file, output_file, sample_names):
    """
    Converts metaSNV v2 called_SNPs output into standard VCF v4.2 format
    with haploid GT, total read depth (DP), and allelic depths (AD).
    """
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        # 1. Write Standard VCF v4.2 Header
        outfile.write("##fileformat=VCFv4.2\n")
        outfile.write("##source=metaSNV_v2_custom_converter\n")
        outfile.write("##reference=file://megares_database_v3.00.fasta\n")
        outfile.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Dominant allele genotype (haploid)">\n')
        outfile.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total read depth across REF and ALT alleles">\n')
        outfile.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">\n')
        
        header_cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + sample_names
        outfile.write("\t".join(header_cols) + "\n")

        # 2. Process each SNP row
        for line in infile:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            cols = line.split("\t")
            chrom = cols[0]
            pos = cols[2]
            ref = cols[3].upper()
            
            # Index 4: Reference counts across samples ("|" delimited)
            ref_counts = [int(round(float(x))) if x not in (".", "-", "") else 0 for x in cols[4].split("|")]

            # Index 5: Alternate allele strings ("," delimited for multiple variants, "|" delimited inside)
            raw_alt_entries = cols[5].split(",")
            
            parsed_alts = []
            for entry in raw_alt_entries:
                parts = entry.split("|")
                total_sum = float(parts[0])
                alt_base = parts[1].upper()
                # parts[2] is "."
                sample_counts = [int(round(float(x))) if x not in (".", "-", "") else 0 for x in parts[3:]]
                parsed_alts.append((total_sum, alt_base, sample_counts))

            # Sort variants by global abundance descending and cap at top 3
            parsed_alts.sort(key=lambda x: x[0], reverse=True)
            parsed_alts = parsed_alts[:3]

            alt_alleles = [item[1] for item in parsed_alts]
            alt_col_str = ",".join(alt_alleles)
            
            # Transpose variant sample counts so each tuple corresponds to one sample's alt counts
            alt_counts_per_sample = list(zip(*(item[2] for item in parsed_alts)))

            # 3. Pair Reference & Alternate counts in sample order and build GT:DP:AD strings
            sample_vcf_fields = []
            for ref_cnt, sample_alts in zip(ref_counts, alt_counts_per_sample):
                all_counts = [ref_cnt] + list(sample_alts)
                total_depth = sum(all_counts)

                if total_depth == 0:
                    # Missing data for this sample: GT=".", DP=0, AD="0,0..."
                    ad_str = ",".join(["0"] * len(all_counts))
                    sample_vcf_fields.append(f".:0:{ad_str}")
                    continue

                # Determine Dominant Allele for Haploid GT (0=REF, 1=ALT1, 2=ALT2, 3=ALT3)
                dominant_idx = all_counts.index(max(all_counts))
                gt_str = str(dominant_idx)

                # Format DP (Integer) and AD (Comma-separated Integers: REF,ALT1,ALT2...)
                dp_str = str(total_depth)
                ad_str = ",".join(str(cnt) for cnt in all_counts)

                sample_vcf_fields.append(f"{gt_str}:{dp_str}:{ad_str}")

            # 4. Assemble and write VCF row
            vcf_row = [
                chrom,
                pos,
                ".",          # ID
                ref,
                alt_col_str,
                ".",          # QUAL
                "PASS",       # FILTER
                ".",          # INFO
                "GT:DP:AD"    # FORMAT
            ] + sample_vcf_fields

            outfile.write("\t".join(vcf_row) + "\n")

# --- Example Usage ---
if __name__ == "__main__":
    # Replace with your actual sample names in the exact order they appear in metaSNV

     if len(sys.argv) < 4:
         print("Usage: python metasnv_to_vcf.py <called_SNPs_file> <output.vcf> <all_samples_list>")
         sys.exit(1)
         
     snp_file = sys.argv[1]
     vcf_file = sys.argv[2]
     
     # Extract sample names from the all_samples BAM list passed to metaSNV
     with open(sys.argv[3], 'r') as s_file:
         samples = [line.strip().split("/")[-1].replace(".bam", "") for line in s_file if line.strip()]
         
     convert_metasnv_to_vcf(snp_file, vcf_file, samples)
