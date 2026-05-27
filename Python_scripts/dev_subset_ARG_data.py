# -*- coding: utf-8 -*-
"""
Created on Fri Jun 20 12:13:43 2025

@author: Jared Young
"""

import pandas as pd
import sys
import csv

def main():
    # ── User‐configurable file paths ──────────────────────────────────────
    count_matrix_file   = "ngless_SNPconfirmed_AMR_analytic_matrix.csv"
    annotation_file     = "megares_annotations_v3.00.csv"
    metadata_file       = "utd_Poultry_metadata_2025.csv"
    # ─────────────────────────────────────────────────────────────────────

    # 1. Load data
    # ====================
    # a) load and augment annotations
    ann_df = []
    with open(annotation_file) as file:
        reader = csv.reader(file)
        next(reader)
        for row in reader:
            heads = row[0].split("|")
            acc = heads[0]
            if "RequiresSNPConfirmation" in heads:
                heads.append(acc)
                joined_acc = "|".join(heads)
                ann_df.append([joined_acc] + [row[1]] + [row[2]] + [row[3]] + [row[4]] + [row[5]]+ [acc])
            else:
                add = "NoSNPConfirmation"
                heads.append(add+"|"+acc)
                row[5] = add
                joined_acc = "|".join(heads)
                ann_df.append([joined_acc] + [row[1]] + [row[2]] + [row[3]] + [row[4]] + [row[5]]+ [acc])
    # b) add header row
    ann_df.insert(0,["header", "type", "class", "mechanism", "group", "snp", "accession_ID"])
    # c) save new annotations file
    with open('acc_megares_annotations_v3.00.csv', 'w', newline='') as file:  # space of blank rows between each row will appear without newline = ''
        writer = csv.writer(file)
        writer.writerows(ann_df)

    
    ## Load and augment data for rest of file
    # Count matrix: rows = "accession|type|class|mechanism|group|snp", cols = sample IDs
    counts = pd.read_csv(count_matrix_file, index_col=0, dtype=str).astype(int)
    
    # Metadata: index = sample ID, cols include Flock_txt, Treatment, Seq_batch
    meta = pd.read_csv(metadata_file, index_col=0, dtype=str)
    
    # 2. Parse accession_ID and "rest" of header from the count matrix
    # =================================================================
    # Split the full annotation string in the index at the first "|" only
    full_annotations = counts.index.to_series(name="full_header")
    full_annotations = pd.DataFrame(full_annotations)
    search_string = 'RequiresSNPConfirmation'
    add_string = "|NoSNPConfirmation"
    missing_mask = ~full_annotations['full_header'].str.contains(search_string, case=False)

# Add the string to the elements where 'pie' is missing
    full_annotations.loc[missing_mask, 'full_header'] = full_annotations.loc[missing_mask, 'full_header'] + add_string
    
    #full_annotations.loc[full_annotations['full_header'].str.contains(search_string, na=False), 'full_header'] += add_string
    parsed = full_annotations["full_header"].str.split("|", n=1, expand=True)
    parsed.columns = ["accession_ID", "rest"]
    
    # 4. Augment the count‐matrix row labels
    # ======================================
    # Append accession_ID to each existing annotation index
    new_index = full_annotations["full_header"] + "|" + parsed["accession_ID"]
    counts.index = new_index

    # Save augmented count matrix
    counts.to_csv("acc_ngless_SNPconfirmed_AMR_analytic_matrix.csv")

    # 5. Sum across all samples (per gene)
    # =====================================
    summed = counts.sum(axis=1).rename("sum_across_samples")
    summed_df = summed.reset_index().rename(columns={"index": "gene_annotation"})
    summed_df.to_csv("summed_ARG_counts.csv", index=False)

    # 6. Sum counts by metadata groups
    # =================================
    def sum_by(meta_col, outfile):
        # Map each sample → its metadata value
        if meta_col not in meta.columns:
            print(f"ERROR: metadata column '{meta_col}' not found.", file=sys.stderr)
            return
        mapping = meta[meta_col].to_dict()
        # Rename count‐matrix columns
        renamed = counts.rename(columns=mapping)
        # Sum columns by identical metadata values
        grouped = renamed.groupby(axis=1, level=0).sum()
        # Write out
        grouped.to_csv(outfile)

    sum_by("Flock_txt",  "Flock_summed_ARG_counts.csv")
    sum_by("Treatment",  "Treatment_summed_ARG_counts.csv")
    sum_by("Seq_batch",  "Batch_summed_ARG_counts.csv")

    print("All files written successfully.")

if __name__ == "__main__":
    main()
    
## Old code 
  #  parsed["full_ann"] = parsed["accession_ID"]+"|"+parsed["rest"]+"|"+parsed["accession_ID"]
  #  parsed["old_ann"] = parsed["accession_ID"]+"|"+parsed["rest"]
    # 3. Augment the annotation table
    # ================================
    # The annotation file's "header" column should match parsed["rest"]
    # Merge to pull in accession_ID
  #  ann_aug = ann.merge(
  #      parsed.reset_index()[["old_ann", "accession_ID"]],
  #      left_on="header", right_on="old_ann",
  #      how="left"
  #  ).drop(columns=["old_ann"])
    
    # Update the header field itself by appending the accession to the end
   # ann_aug["header"] = ann_aug["header"] + "|" + ann_aug["accession_ID"]