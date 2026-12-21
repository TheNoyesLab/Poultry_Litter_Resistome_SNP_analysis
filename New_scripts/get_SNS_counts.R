library(dplyr)

get_snp_counts <- function(metadata,called_snps,annotations) {
  nrows <- 630
  final_df <- data.frame(
    Sample = character(nrows),
    PredVars = character(nrows),
    N_syn_snps = numeric(nrows),
    N_mssns_snps = numeric(nrows),
    N_snpconf = numeric(nrows),
    N_nonsnpconf = numeric(nrows)
  )
  S_snps <- annotations |> dplyr::filter(Consequence == "synonymous")
  S_snps <- as.list(S_snps$fSNP_annotation)
  SNPconf <- annotations |> dplyr::filter(SNP_conf == "RequiresSNPConfirmation")
  SNPconf <- as.list(SNPconf$fSNP_annotation)
  for (i in 1:nrow(metadata)) {
    val1 <- metadata$Sample[i]
    R_snps <- called_snps[,c("fSNP_annotation",paste0(val1))]
    R_snps <- R_snps |> dplyr::filter(!!sym(val1) >= 1)
    Pred_vars <- n_distinct(R_snps$fSNP_annotation) ## ! output - number vars with predictions
    Sfilt <- R_snps |> dplyr::filter(fSNP_annotation %in% S_snps)
    SNfilt <- R_snps |> dplyr::filter(!fSNP_annotation %in% S_snps)
    Conf <- R_snps |> dplyr::filter(fSNP_annotation %in% SNPconf)
    NoConf <- R_snps |> dplyr::filter(!fSNP_annotation %in% SNPconf)
    N_syn_snps <- n_distinct(Sfilt$fSNP_annotation)
    N_mssns_snps <- n_distinct(SNfilt$fSNP_annotation)
    N_snpconf <- n_distinct(Conf$fSNP_annotation)
    N_nonsnpconf <- n_distinct(NoConf$fSNP_annotation)
    final_df[i, ] <- list(val1,Pred_vars,N_syn_snps,N_mssns_snps,N_snpconf,N_nonsnpconf)
  }
  return(final_df)
}