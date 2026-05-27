# -*- coding: utf-8 -*-
"""
Created on Mon May 19 13:21:18 2025

@author: Jared Young
"""
# import modules 
import csv 
import pandas as pd
# load multiqc data
mult_qc = 'multiqc_general_stats.txt'
trimm = 'trimmomatic.stats'
host = 'host.removal.stats'
raw = 'raw_broiler_metadata.csv'
batches = 'Poultry_seq_batches.csv'


# Load in multi-QC data, clean names 
mqc_names = ['Sample','Perc_duplicates','Perc_GC','Avg_seq_len','Median_seq_len','Perc_fails','Total_seq']
data_frame = []
s_add = "S_" 
with open(mult_qc,'r') as file:
    reader = csv.reader(file, delimiter='\t')
    next(reader)
    for row in reader:
        samples = row[0].split('_R')
        row[0] = samples[0]
        if '-' in row[0]:
            temp_name = row[0].split('-')
            temp_name = "_".join(temp_name)
            row[0] = s_add + temp_name
        else:
            row[0] = s_add + row[0]
        data_frame.append(row)

# average values in multiQC data frame
df = pd.DataFrame(data_frame) # convert DF with clean sample names to pandas df
cov_cols =[1,2,3,4,5,6] # select columns to average across
df[cov_cols] = df[cov_cols].apply(pd.to_numeric) # convert column values to integers
average_df = df.groupby(0)[cov_cols].mean().reset_index() # find average value of each column by sample name
average_df.columns = mqc_names # add sample names

# load trimmomatic data and clean sample names
trimm_names = ['Sample','Input_reads_Trimm','Forward_surviving','Reverse_surviving','Dropped']
data_frame_2 = []
with open(trimm,'r') as file:
    reader = csv.reader(file,delimiter='\t')
    next(reader)
    for row in reader:
        if '-' in row[0]:
            temp_name = row[0].split('-')
            temp_name = "_".join(temp_name)
            row[0] = s_add + temp_name
        else:
            row[0] = s_add + row[0]
        data_frame_2.append(row)
        
df2 = pd.DataFrame(data_frame_2)
df2.columns = trimm_names

# load host removal and clean sample names
host_names = ['Sample','Input_HR_reads','Host_reads','Nonhost_reads']
data_frame_3 = []
with open(host,'r') as file:
    reader = csv.reader(file,delimiter='\t')
    next(reader)
    for row in reader:
        if '-' in row[0]:
            temp_name = row[0].split('-')
            temp_name = "_".join(temp_name)
            row[0] = s_add + temp_name
        else:
            row[0] = s_add + row[0]
        data_frame_3.append(row)

df3 = pd.DataFrame(data_frame_3)
df3.columns = host_names

# load in raw metadata as df4
df4 = pd.read_csv(raw)

# load in batches as df5
df5 = pd.read_csv(batches)

# merge data 
merged_data = pd.merge(df4, df5, on='Sample', how='inner')
merged_data = pd.merge(merged_data, df3, on='Sample', how='inner')
merged_data = pd.merge(merged_data, df2, on='Sample', how='inner')
merged_data = pd.merge(merged_data, average_df, on='Sample', how='inner')

# save metadata file
merged_data.to_csv('Poultry_metadata_2025.csv',index=False)


# note: multi QC indexes
# Sample	percent_duplicates	percent_gc	avg_sequence_length	median_sequence_length	percent_fails	total_sequences
# [0]       [1]                 [2]         [3]                 [4]                     [5]             [6] 
## 1 = need to average across R1 and R2
## 2 = need to average across R1 and R2
## 5 = need to average across R1 and R2