#!/usr/bin/env Rscript
# ==============================================================================
# Project:      T2D Islet Regulatory Genomics: donor-level beta-cell transcriptomics in type 2 diabetes
# Script:       scripts/robustness/center_sensitivity.R
#
# Author:       Md Tariqul Islam
# Affiliation:  Northeastern University
# ORCID:        https://orcid.org/0009-0009-6545-8040
# Repository:   https://github.com/mtariqi/t2d-islet-regulatory-genomics
# License:      See LICENSE in the repository root
# Citation:     See CITATION.cff in the repository root
# Version:      Tracked in git; cite the tagged release used for analysis
# ==============================================================================

suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(edgeR))

root <- 'results/robustness/GSE221156/center_feasibility'
out <- 'results/robustness/GSE221156/center_sensitivity'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
readtsv <- function(p) read.delim(p, check.names=FALSE, stringsAsFactors=FALSE)
D <- readtsv(file.path(root,'primary_joined_metadata.tsv'))
A <- readtsv(file.path(root,'center_design_feasibility.tsv'))
S <- readtsv('metadata/GSE221156_beta_pseudobulk_samples.tsv')
ann <- readtsv('metadata/GSE221156_beta_gene_annotations.tsv')
stopifnot(nrow(D)==34L,!anyDuplicated(D$donor_id),nrow(S)==48L)
cc <- D[!is.na(D$Center)&nzchar(trimws(D$Center)),,drop=FALSE]
stopifnot(nrow(cc)==26L, all(cc$donor_id %in% S$donor_id),
          all(cc$donor_id %in% D$donor_id), !anyDuplicated(cc$donor_id))
# Align with original donor order and exact original model settings
cc <- cc[match(S$donor_id[S$donor_id %in% cc$donor_id],cc$donor_id),,drop=FALSE]
stopifnot(!anyNA(cc$donor_id), identical(cc$donor_id,S$donor_id[S$donor_id %in% cc$donor_id]))
cc$disease_status <- factor(cc$disease_status,levels=c('ND','T2D'))
cc$chemistry <- droplevels(factor(cc$chemistry))
cc$sex <- droplevels(factor(cc$sex))
cc$Center <- droplevels(factor(cc$Center))
# Original script scales age/BMI within each analysis cohort
cc$age_z <- as.numeric(scale(as.numeric(cc$age)))
cc$BMI_z <- as.numeric(scale(as.numeric(cc$BMI)))
forms <- list(M0_CC= ~chemistry+sex+age_z+disease_status,
              M2_CENTER= ~chemistry+sex+age_z+Center+disease_status,
              M1_CC= ~chemistry+sex+age_z+BMI_z+disease_status,
              M3_CENTER_BMI= ~chemistry+sex+age_z+BMI_z+Center+disease_status)
# Do not proceed unless all matched-pair models pass the saved feasibility audit.
required <- names(forms)
stopifnot(all(required %in% A$model))
for(nm in required){
  a <- A[A$model==nm,,drop=FALSE]
  stopifnot(nrow(a)==1L, isTRUE(as.logical(a$algebraically_feasible)),
            isTRUE(as.logical(a$full_rank)),isTRUE(as.logical(a$disease_estimable)),
            a$n_donors==26L)
}
mm <- lapply(forms,function(f) model.matrix(f,data=cc))
stopifnot(all(vapply(mm,function(x) qr(x)$rank==ncol(x),logical(1))))
for (nm in names(mm)) stopifnot('disease_statusT2D' %in% colnames(mm[[nm]]))
cat('PASS: all four design matrices full rank; 26 matched donors\n')

cnt <- as.matrix(read.delim(gzfile('data/processed/GSE221156/beta_pseudobulk_counts.tsv.gz'),row.names=1,check.names=FALSE))
stopifnot(setequal(colnames(cnt),S$donor_id), !anyDuplicated(rownames(cnt)),
          all(is.finite(cnt)),all(cnt>=0),all(cnt==floor(cnt)),
          max(cnt)<=.Machine$integer.max)
cnt <- cnt[,cc$donor_id,drop=FALSE]
storage.mode(cnt)<-'integer'
stopifnot(all(colSums(cnt)==S$total_counts[match(cc$donor_id,S$donor_id)]))
# Capture design-specific masks as provenance, use intersection across all four designs
masks <- lapply(mm, function(x) edgeR::filterByExpr(edgeR::DGEList(counts=cnt),design=x))
filter_stats <- data.frame(model=names(masks), design_specific_genes=vapply(masks,sum,integer(1)))
keep <- Reduce('&',masks)
stopifnot(sum(keep)>1000)
cts <- cnt[keep,,drop=FALSE]
write.table(filter_stats,file.path(out,'filter_audit.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(data.frame(gene_id=rownames(cts)),file.path(out,'common_tested_genes.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
cat('Common filtered genes:',nrow(cts),'\n')

run_fit <- function(nm){
  f <- forms[[nm]]; X <- mm[[nm]]
  dds <- DESeq2::DESeqDataSetFromMatrix(countData=cts,colData=cc,design=f)
  dds <- DESeq2::DESeq(dds,minReplicatesForReplace=Inf,quiet=TRUE)
  native <- DESeq2::results(dds,contrast=c('disease_status','T2D','ND'),alpha=.05)
  comparison <- DESeq2::results(dds,contrast=c('disease_status','T2D','ND'),alpha=.05,independentFiltering=FALSE)
  y <- edgeR::DGEList(counts=cts)
  y <- edgeR::calcNormFactors(y,method='TMM')
  y <- edgeR::estimateDisp(y,X,robust=TRUE)
  fit <- edgeR::glmQLFit(y,X,robust=TRUE)
  coef <- match('disease_statusT2D',colnames(X));stopifnot(!is.na(coef))
  er <- edgeR::topTags(edgeR::glmQLFTest(fit,coef=coef),n=Inf,sort.by='none')$table
  er <- er[rownames(cts),,drop=FALSE]
  tab <- data.frame(gene_id=rownames(cts),gene_symbol=ann$gene_symbol[match(rownames(cts),ann$gene_id)],
    DESeq2_log2FC=unname(native$log2FoldChange),DESeq2_pvalue=unname(native$pvalue),
    DESeq2_FDR_native=unname(native$padj),DESeq2_FDR_no_independent_filter=unname(comparison$padj),
    edgeR_log2FC=er$logFC,edgeR_pvalue=er$PValue,edgeR_FDR=er$FDR)
  tab$significant_both <- !is.na(tab$DESeq2_FDR_no_independent_filter)&tab$DESeq2_FDR_no_independent_filter<.05 & !is.na(tab$edgeR_FDR)&tab$edgeR_FDR<.05
  tab$same_effect_direction <- sign(tab$DESeq2_log2FC)==sign(tab$edgeR_log2FC)
  write.table(tab,file.path(out,paste0(nm,'_DE.tsv')),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
  cat(nm,': n=',nrow(tab),' joint_FDR05=',sum(tab$significant_both & tab$same_effect_direction,na.rm=TRUE),'\n',sep='')
  tab
}
res <- lapply(names(forms),run_fit);names(res)<-names(forms)
for(pair in list(c('M0_CC','M2_CENTER'),c('M1_CC','M3_CENTER_BMI'))){
  a<-res[[pair[1]]];b<-res[[pair[2]]]
  stopifnot(identical(a$gene_id,b$gene_id))
  tab <- data.frame(gene_id=a$gene_id,gene_symbol=a$gene_symbol,baseline_model=pair[1],center_model=pair[2],
       baseline_DESeq2_log2FC=a$DESeq2_log2FC,center_DESeq2_log2FC=b$DESeq2_log2FC,
       baseline_edgeR_log2FC=a$edgeR_log2FC,center_edgeR_log2FC=b$edgeR_log2FC,
       baseline_DESeq2_FDR=a$DESeq2_FDR_no_independent_filter,center_DESeq2_FDR=b$DESeq2_FDR_no_independent_filter,
       baseline_edgeR_FDR=a$edgeR_FDR,center_edgeR_FDR=b$edgeR_FDR)
  write.table(tab,file.path(out,paste0(pair[1],'_vs_',pair[2],'.tsv')),sep='\t',row.names=FALSE,quote=FALSE)
}
# Core signature stability, without redefining them
signatures <- c(Primary913='Primary913',Core285='Core285',Core279='Core279',Potassium5='Potassium5',Proteasome29='Proteasome29')
sg <- lapply(signatures,function(n){q<-readtsv(file.path('data/processed/literature/v26_signatures',paste0(n,'.tsv')));stopifnot(!anyDuplicated(q$gene_id));q})
summ <- list()
for(pair in list(c('M0_CC','M2_CENTER'),c('M1_CC','M3_CENTER_BMI'))){
 a<-res[[pair[1]]];b<-res[[pair[2]]];bi<-match(b$gene_id,a$gene_id)
 for(sname in names(sg)){
  ids<-sg[[sname]]$gene_id; ii<-match(ids,a$gene_id); jj<-match(ids,b$gene_id)
  use<-!is.na(ii)&!is.na(jj); x<-a$DESeq2_log2FC[ii[use]];z<-b$DESeq2_log2FC[jj[use]]
  xu<-a$edgeR_log2FC[ii[use]];zu<-b$edgeR_log2FC[jj[use]]
  summ[[length(summ)+1L]]<-data.frame(baseline=pair[1],center=pair[2],signature=sname,n_signature=length(ids),n_tested=sum(use),
    same_direction_DESeq2=sum(sign(x)==sign(z),na.rm=TRUE),same_direction_edgeR=sum(sign(xu)==sign(zu),na.rm=TRUE),
    DESeq2_spearman=if(length(x)>2)cor(x,z,method='spearman',use='complete.obs') else NA_real_,
    edgeR_spearman=if(length(xu)>2)cor(xu,zu,method='spearman',use='complete.obs') else NA_real_,
    center_both_FDR05=sum(b$significant_both[jj[use]] & b$same_effect_direction[jj[use]],na.rm=TRUE))
 }
}
write.table(do.call(rbind,summ),file.path(out,'signature_stability.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
cat('PASS: sensitivity models completed, frozen discovery outputs untouched\n')
