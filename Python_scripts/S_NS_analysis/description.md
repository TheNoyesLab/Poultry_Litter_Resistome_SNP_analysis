## Description of Synonymous Non-Synonymous Variant Analysis

This document describes the prediction of synonymous and non-synonymous variants reported within the publication. Please note, prediction of variants was performed on unassembled short reads using a database of only reference genes. As such, there are multiple limitations with the method used. 
Prediction of wether variants were synonymous or non-synonymous was performed using (insert tool name here). Prior to prediction, several input files needed to be generated. 
- GFF3 formatted MEGARes v3 database
- vcf file of SNPs called by metaSNV v2, which does not natively produce VCF files as output

Both sets of files were generated using custom python scripts, explained below. 

#### GFF3 file
First, MEGARes v.3 was converted to a GFF3 file using a custom python script "biopython_fasta_to_gff3.py". As reference genes in this database are decontextualized from their genome of origin and don't have existing annotation data, a custom approach was necessary. In essence, this script searches for the longest ORF (using a six-based scanning window), accounts for strand orientation, and uses Biopython NCBI translation table 11. 
This script uses Biopython SeqIO and CodonTable 11. It takes a raw database.fasta as input and outputs a .gff3 file, where each reference gene is its own chromosome. 
Run syntax of this script is as follows. 

```
python3 biopython_fasta_to_gff3.py megares_database_v3.00.fasta megares_v3.00.gff3 11

# where arguments are
## 1 input gene database
## 2 output gff3 name
## codon table (11 for bacterial) 
```

#### VCF file
This custom python script "metasnv_to_vcf_1.02.py" takes raw metaSNV v2 output and converts it to a .vcf formatted file, one line per position in each reference. The VCF accounts for multi-allelic alternate variant sites, where appropriate. 
Note, this is not a "comprehensive" vcf, as would be expected from a more dedicated tool. It does, however, contain some basic per-sample information for each position in the GT:DP:AD format. 
- GT = haploid formatted genotype (0 = ref, 1 = alt1, 2 = alt2, etc.)
- DP = read depth at the location (= sum of reads at this position for all variants)
- AD = read depth for each allele (ref,alt1,alt2...)

The reference file is currently hard-coded in the script as "megares_database_v3.00.fasta". However, this can be updated.
Input files:
- all_samples = list of sample names, in the order they were processed by metaSNV v2
- called_SNPs = called (population level) variants in raw metaSNV v2 output format

Run Syntax: 
```
python3 metasnv_to_vcf_1.02.py called_SNPs output.vcf all_samples

# input order
## 1 = called snps (+/- path to file)
## 2 = output vcf file name
## 3 = all_samples (+/- path to file)
```

A secondary script, "rm_SNPconf_meta2vcf.py", removes MEGARes entries with the designation "RequiresSNPConfirmation". This is an optional step, depending on desired filtering. 
Run Syntax: 
```
python3 rm_SNPconf_meta2vcf.py input_vc output_vcf
```
