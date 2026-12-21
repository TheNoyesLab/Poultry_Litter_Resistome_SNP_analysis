
## Step 1: Generate input files

**GFF3 File**
A GFF3 file of the MEGARes v3 database was generated following this workflow: 
1)  If needed, update gene name headers into a "chr###" format so it will work better with annotation tools, which expect simpler chromosome names:
```
python rename_fasta_ids.py --fasta database.fasta --mapping sequence_mapping.csv --output database_renamed.fasta

# path: S_NS_analysis/rename_fasta_ids.py
```

2) Make GFF3 that predicts longest ORF using 6-base aware steps and bacterial translation table 11. 
```
# dependency: biopython 
python3 biopython_fasta_to_gff3.py your_genes.fasta output.gff3 11

# path: S_NS_analysis/biopython_fasta_to_gff3.py
```

3) Generate a GFF3 file using prodigal 
```
# prodigal v2.5
prodigal -i database.fasta -o database_prodigal.gff -a database_prodigal.faa -f gff -p meta
```

4) Generate a consensus GFF3 file, using initial two predictions as input, for a final refined set of annotated genes. This "validation" step is important, as MEGARes v3 does not have corresponding whole-genome data for genes, necessitating ORF prediction outside the context of complete bacterial genomes. 
```
python generate_validated_gff.py --fasta database.fasta --original-gff database.gff3 --prodigal-gff database_prodigal.gff --output-prefix database --translation-table 11

# path: S_NS_analysis/generate_validated_gff.py
# dependency: biopython 
```

5) In the command line, you may need to update the GFF3 coordinates if a phasing issue arrises that throws errors late in the workflow. This can be done with the following command: 
```
awk 'BEGIN {FS=OFS="\t"} $3 == "exon" {$8=0} {print}' mrv3_simple_validated.gff3 > mrv3_validated_bcftools.gff3
```


**VCF File**

1) In this step, we convert the raw output of metaSNV v2 into a GFF3 file using appropriate specifications. 

```
python metasnv_to_vcf_v1.02.py output/snpCaller/called_SNPs output.vcf all_samples

# path: S_NS_analysis/metasnv_to_vcf_v1.02.py
```

2) Now, we update the vcf file with the expected contig names, rather than the longer MEGARes formatted names. 
```
python rename_vcf_chrom.py --vcf variants.vcf --mapping sequence_mapping.csv --output variants_renamed.vcf

# path: S_NS_analysis/rename_vcf_chrom.py
```

3) Since BCF tools likes to have all of the contigs defined in the vcf header, update the vcf to include the "contig headers", one per gene. I used a .txt file for this. Be sure that the required VCF file headers are not deleted in this process, and add them to the contigs.txt file if necessary. Contig lines can be generated with "make_contig_lines.py", if needed. 
```
bcftools reheader -h contigs.txt simple_poult_mrv3.vcf.gz.vcf.gz -o head_simple_poult_mrv3.vcf.gz
```

**VCF and GFF3 Harmonizing**
To reduce any issues that may arise from consequence calling on so many genes, we can filter the GFF3 and fasta files to only include those genes actually in the VCF file. 

I subset the GFF3 with this command: 
```
awk -F '\t' 'BEGIN {OFS="\t"} NR==FNR {ids[$1]=1; next} !/^#/ && ($1 in ids) {print}' shared_ids.txt mrv3_validated_bcftools.gff3 > mrv3_valbcf_subset.gff3
```

I have filtered the fasta file to only contain those genes that were also shared by the vcf. 
```
samtools faidx -r shared_ids.txt megares_simple_v3.fasta > megaresv3_subset.fasta
samtools faidx megaresv3_subset.fasta
```


## Step 2: Predict annotations with BCFtools

Index the VCF file with BCFtools after bgzipping the VCF file. 
```
# BCFtools v1.24
bgzip head_simple_poult_mrv3.vcf
bcftools index head_simple_poult_mrv3.vcf.gz
```

Perform functional annotations with bcftools 

```
bcftools csq --local-csq --genetic-code 11 -f megaresv3_subset.fasta -g mrv3_valbcf_subset.gff3 -Oz -o filt_poult_ann.vcf.gz filt_head_simple_poult_mrv3.vcf.gz
```

Test the output to make sure this worked. 

```
bcftools view -h variants_annotated.vcf.gz | grep 'ID=BCSQ'
```

Extracted the basic, per variant data using this command: 
```
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/BCSQ\n' filt_poult_ann.vcf.gz > poult_var_consequences.tsv
```

Another script to extract the data in an r-friendly way: 
```
python3 extract_bcsq_csv.py --vcf filt_poult_ann.vcf.gz --output poultry_variant_ann.csv

# path: S_NS_analysis/extract_bcsq_csv.py
```

Remaining analysis was performed in R. See "generate_study_data_metrics.rds" to see how data were processed. 


