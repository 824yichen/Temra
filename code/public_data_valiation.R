{
  
  library(Seurat)
  library(data.table)
  library(tidyr)
  library(dplyr)
  library(tidyverse)
  library(missForest)
  
}

###GSE285888
{
  
  mt = fread('/realspace/project/proj_SS3X_ABio_ZHM_2023_01/Proj_Abio_human_SPM/SHFK.WJQ/public/GSE285888/GSM8712033_matrix.txt.gz')
  mt = mt %>% column_to_rownames('V1')
  mt[1:4, 1:4]
  
  ma = read.csv('/realspace/project/proj_SS3X_ABio_ZHM_2023_01/Proj_Abio_human_SPM/SHFK.WJQ/public/GSE285888/GSM8712033_metadata.csv.gz',row.names = 1)
  
  mca = CreateSeuratObject(
    counts = mt,
    project = "GSE285888",
    meta.data = ma,
    min.cells = 3,
    min.features = 200
  )
  
  gc()
  
  saveRDS(mca, file = '/realspace/project/proj_SS3X_ABio_ZHM_2023_01/Proj_Abio_human_SPM/SHFK.WJQ/public/GSE285888/all.seu.raw.rds')
  
  mca@meta.data$timepoint = 'PRE'
  mca@meta.data$cancer = 'NSCLC'
  mca@meta.data$response = ifelse(mca$SubType == 'CR','Yes',ifelse(mca$SubType == 'PD','No','unknown'))
  mca@meta.data$DB = 'GSE285888'
  mca@meta.data$treatment = 'aPD1'
  
  filter.mca = FetchData(mca, vars = c('CD3D','CD3E','CD3G','CD8A','CD8B',
                                       'CX3CR1','CD19','MS4A1',
                                       'LYZ', 'C1QA', 'CD68',
                                       'EPCAM', 'KRT18', 'KRT19'), slot = 'count')
  
  filter.mca = filter.mca[(filter.mca$CD3D > 0 | filter.mca$CD3E > 0 | filter.mca$CD3G > 0) &
                            (filter.mca$CD8A > 0 | filter.mca$CD8B > 0) & filter.mca$CX3CR1 > 0 &
                            (filter.mca$CD19 == 0 & filter.mca$MS4A1 == 0 & filter.mca$LYZ == 0 &
                               filter.mca$C1QA == 0 & filter.mca$CD68 == 0 & filter.mca$EPCAM == 0 &
                               filter.mca$KRT18 == 0),]
  
  mca.filter = mca[,rownames(mca@meta.data) %in% rownames(filter.mca)]
  saveRDS(mca.filter, file = '/realspace/project/proj_SS3X_ABio_ZHM_2023_01/Proj_Abio_human_SPM/SHFK.WJQ/public/GSE285888/CX3CR1.seu.filter.rds')
  
  filter.dat = cbind(mca.filter@meta.data, as.data.frame(t(as.matrix(mca.filter@assays$RNA@counts))))
  colnames(filter.dat)[1] = 'sample'
  
  filter.sample = filter.dat[,c('sample','timepoint','cancer','response','DB','treatment',
                                rownames(mca.filter))] %>%
    dplyr::group_by(sample,timepoint,cancer,response,DB,treatment) %>%
    dplyr::summarise_each(funs = sum)
  filter.sample = filter.sample[,c(colnames(filter.sample)[colSums(filter.sample[,c(7:28917)]) > 0])]
  
  # library(GenomicFeatures)
  # txdb <- makeTxDbFromGFF("/workspace/liyong/reference_file/Homo_sapiens.GRCh38.107.gtf",format="gtf")
  # exons.list.per.gene <- exonsBy(txdb,by="gene")
  # exonic.gene.sizes <- sum(width(GenomicRanges::reduce(exons.list.per.gene)))
  # gfe <- data.frame(gene_id=names(exonic.gene.sizes),
  #                   length=exonic.gene.sizes)
  # 
  # Counts2TPM <- function(counts, effLen){
  #   rate <- log(counts) - log(effLen)
  #   denom <- log(sum(exp(rate)))
  #   exp(rate - denom + log(1e6))
  # }
  
  
  exp_tpm <- count2tpm(
    t(filter.sample[,c(7:25728)]), #表达矩阵， 行为基因
    idType = "SYMBOL", #"Ensembl" "ENTREZ","SYMBOL" 
  )
  
  tpm.sample = cbind(filter.sample[,c(1:6)], as.data.frame(t(exp_tpm)))
  
  write.csv(tpm.sample, file = '/realspace/project/proj_SS3X_ABio_ZHM_2023_01/Proj_Abio_human_SPM/SHFK.WJQ/public/GSE285888/GSE285888.CX3CR1.filter.tpm.sample.csv', quote = F, row.names = F)
  
}


{
  
  library(Seurat)
  library(data.table)
  library(tidyr)
  library(dplyr)
  library(tidyverse)
  library(missForest)
  
}

###data_merge###################################################################
{
  
  
  temra.dat = fread('/realspace/project/proj_SS3X_ABio_ZHM_2023_01/Proj_Abio_human_SPM/SHFK.WJQ/public/GSE272993.temra.exp.csv')
  temra.dat$patient = temra.list$GSE272993$patient_alias
  temra.dat$cancer = 'melanoma'
  temra.dat = as.data.frame(temra.dat)
  temra.dat = temra.dat[,c('patient','sample','timepoint','treatment','response','cancer',
                           intersect(colnames(temra.dat)[9:36606],
                                     colnames(temra.list$GSE235863)))]
  
  temra.list[['GSE272993']] = temra.dat
  
  
  
  saveRDS(temra.list, file = '/realspace/project/proj_SS3X_ABio_ZHM_2023_01/Proj_Abio_human_SPM/SHFK.WJQ/public/temra.merge.list.rds')
  
}

###data_normalized##############################################################
{
  
  temra.dat = rbindlist(temra.list, idcol = 'DB', fill = T)
  temra.dat[,8:26499][is.na(temra.dat[,8:26499])] = 0
  temra.sample = temra.dat %>%
    dplyr::group_by(patient,sample,timepoint,treatment,response,cancer,DB) %>%
    dplyr::summarise(across(where(is.numeric), mean), .groups = "drop")
  temra.sample$timepoint = ifelse(temra.sample$timepoint == "Baseline",'PRE',
                                  ifelse(temra.sample$timepoint %in% 
                                           unique(temra.sample$timepoint)[grepl('Follow Up',unique(temra.sample$timepoint))],'POST',temra.sample$timepoint))
  
  missing_ratio <- colMeans(is.na(temra.sample[, 8:26496]))
  # summary(missing_ratio)
  filtered_data <- temra.sample[, 8:26496][ , missing_ratio <= 0.8]
  
  temra.impute <- impute.knn(as.matrix(filtered_data),k=15)
  temra.impute.dat = temra.impute$data
  
  temra.impute.dat = cbind.data.frame(temra.sample[,c(1:7)], (temra.impute.dat))
  
  temra.impute.dat[,c(8:26496)][temra.impute.dat[,c(8:26496)] == 0] <- NA
  temra.impute.dat[,c(8:26496)] = scale(temra.impute.dat[,c(8:26496)])
  
  temra.sample.filter = temra.impute.dat[,colnames(temra.impute.dat) %in% c('patient','sample','timepoint','treatment','response','cancer','DB',
                                                                            'CD9','COPE','SFRP4','AIP','ATP5F1B','GPR108','ABHD17A',
                                                                            'IL21','FGD4','HAPLN3','RCN3','ARF1','SCUBE1','DUSP19',
                                                                            'A2ML1','ABCD2','MMRN2','CD7','ADA','LAYN')]
  
  temra.sample.filter$reponse = ifelse(temra.sample.filter$response %in% c( "CR","PR","R"),'Yes',
                                       ifelse(temra.sample.filter$response %in% c("PD","SD","NR"),'No',NA))
  
  
}

###missing_Data_impute##########################################################
{
  
  temra.bulk = read.csv('/workspace/liyong/proj.CDx/data/bulk.wl.csv')
  impute_model <- missForest(temra.bulk[,1:20], verbose = TRUE, maxiter = 100)
  
  valid_imputed <- missForest(temra.sample.filter[,c(8:27)], xtrue = temra.bulk[,1:20])$ximp
  
  model_g1 <- lm(SCUBE1 ~ DUSP19+ABCD2+RCN3+LAYN+FGD4+IL21, data=temra.bulk)
  model_g2 <- lm(A2ML1 ~ DUSP19+ABCD2+RCN3+LAYN+FGD4+IL21, data=temra.bulk)
  
  valid_imputed$SCUBE1 = predict(model_g1,valid_imputed)
  valid_imputed$A2ML1 = predict(model_g2,valid_imputed)
  
  write.csv(valid_imputed, file = 'public.temra.dat.filter.allscale.valid_imputed.csv', quote = F, row.names = F)
  
}