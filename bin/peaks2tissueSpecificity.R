#!/usr/bin/env Rscript
suppressPackageStartupMessages(library("optparse"))

##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
## parse command line arguments
##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
option_list <- list(
	make_option(c("-i", "--inFile"), help="bed file (can be stdin)
                [format: chr start end name score (comma sep.) strand tissue (comma sep.)]
                             OR
                [format: chr start end name score strand score (tab sep.; one per sample)"),
	make_option(c("-M", "--useMeuleman"), action="store_true", help="compute using data from Meuleman et al. 2020"),
	make_option(c("-R", "--rawCounts"), action="store_true", help="input score values are raw counts. normalize to cpm before tau calculation"),
	make_option(c("-L", "--noLogTransform"), action="store_true", help="do not perform log transformation of counts before tau calculation eg. for methylation beta values")
)

parser <- OptionParser(usage = "%prog [options]", option_list=option_list)
opt <- parse_args(parser)

##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
## check, if all required arguments are given
##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
if(is.null(opt$inFile)) {
	cat("\nProgram: peaks2tissueSpecificity.R (R script to compute tissue specificity using score and tissue information)\n")
	cat("Author: BRIC, University of Copenhagen, Denmark\n")
	cat("Version: 1.0\n")
	cat("Contact: sachin.pundhir@finsenlab.dk\n");
	print_help(parser)
	q()
}

##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
## load packages
##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(ggpubr))
suppressPackageStartupMessages(library(plyr))
suppressPackageStartupMessages(library(RColorBrewer))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(tidyr))

##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
## load custom functions
##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
##-----------------------------------------##
## Calculate tau index (cell type specificity)
## Paper: https://academic.oup.com/bib/article/18/2/205/2562739
##-----------------------------------------##
#Function require a vector with expression of one gene in different tissues.
#If expression for one tissue is not known, gene specificity for this gene is NA
#Minimum 2 tissues
vector2tau <- function(x)
{
  if(all(!is.na(x)))
  {
    if(min(x, na.rm=TRUE) >= 0)
    {
      if(max(x)!=0)
      {
        x <- (1-(x/max(x)))
        res <- sum(x, na.rm=TRUE)
        res <- res/(length(x)-1)
      } else {
        res <- 0
      }
    } else {
      res <- NA
      #print("Expression values have to be positive!")
    } 
  } else {
    res <- NA
    #print("No data for this gene avalable.")
  } 
  return(res)
}

## @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
## read input file
## @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
if (identical(opt$inFile, "stdin") == T) {
  df <- read.table(file("stdin"), header = F)
} else {
  df <- read.table(opt$inFile, header = F)
}
## check if file has header (all elements in the first row are non-numeric)
if(length(grep("FALSE", unlist(lapply(df[1,], function(x) is.na(suppressWarnings(as.numeric(x)))))))==0) {
    colnames(df) <- unlist(df[1,]); 
    df <- df[-1,];
} 

## format column names
colnames(df)[c(1:6)] <- c("chr", "start", "end", "name", "score", "strand")
if(length(which(grepl(",", df[,5])==T))>0) {
    df <- df[,c(1:7)]
    colnames(df)[c(7)] <- c("tissue")
}
#df <- read.table(pipe("zcat /home/xfd783/data/09_ALL_PUBLIC/database/02_accessibilityCatalog/chipAtlas/hg38/hg38_atac_tissueSpecificity.bed.gz | head -n 10"), header=T)[,c(1:7)] %>% 'colnames<-'(c("chr", "start", "end", "name", "score", "strand", "tissue"))

##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
## start analysis based on input bed file
##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
if(!is.null(opt$useMeuleman)) {
    counts <- fread("~/data/09_ALL_PUBLIC/database/02_accessibilityCatalog/paper/hg38/dat_FDR01_hg38.txt.gz", header=F)
    metaData <- fread("~/data/09_ALL_PUBLIC/database/02_accessibilityCatalog/paper/hg38/DHS_Index_and_Vocabulary_metadata.tsv", header=T)
    
    #mat <- as.data.frame(lapply(unique(metaData[which(metaData$Organ!=""),]$Organ), function(x) {
    #                                                                      i <- which(metaData$Organ==x)
    #                                                                      rowMeans(counts[,..i])
    #                                                                    }
    #                            )
    #                     )
    #df$tau <- apply(mat, 1, vector2tau)
    #df$meanSignal <- rowMeans(mat)

    df$tau <- apply(counts, 1, vector2tau)
    df$meanSignal <- rowMeans(counts)
    df <- df %>% relocate(tau, .before=strand) %>% 
      relocate(meanSignal, .after=strand) %>% 
      relocate(scoreRaw=score, .after=meanSignal) %>% 
      relocate(tissueRaw=tissue, .after=scoreRaw)
    #df$gini <- apply(counts, 1, function(x) DescTools::Gini(x, na.rm = T))
    #ggscatter_with_contour(df, var_x="numsamples", var_y="tau")
} else if(length(which(grepl(",", df$score)==T))>0) {
    dfE <- cbind((df %>% separate_longer_delim(score, delim = ",") %>% dplyr::select(!tissue)), (df %>% separate_longer_delim(tissue, delim = ",") %>% dplyr::select(tissue)))
    dfE <- aggregate(as.numeric(score) ~ chr + start + end + name + strand + tissue, dfE, FUN = mean) %>% 
              'colnames<-'(c("chr", "start", "end", "name", "strand", "tissue", "score")) %>% 
              dplyr::select(c("chr", "start", "end", "name", "score", "strand", "tissue")) %>% 
              dplyr::arrange(chr, start, end, name)
    mat <- matrix(0, length(unique(dfE$name)), length(unique(dfE$tissue)), dimnames = list(unique(dfE$name), unique(dfE$tissue)))
    mat[cbind(dfE$name, dfE$tissue)] <- as.numeric(dfE$score)

    mat <- as.data.frame(mat)
    #mat <- apply(mat, 2, function(x) {
    #            min_val <- min(x[x > 0], na.rm = TRUE)
    #            if (is.finite(min_val)) {
    #                x[x == 0] <- min_val
    #            }
    #            x
    #        }) %>% as.data.frame %>% 'colnames<-'(colnames(mat))

    if(!is.null(opt$rawCounts)) {
        mat <- edgeR::cpm(mat, log = FALSE)
    }
    if(is.null(opt$noLogTransform)) {
        mat$tau <- apply(log2(mat+1), 1, vector2tau)
    } else {
        mat$tau <- apply(mat, 1, vector2tau)
    }
    mat$meanSignal <- rowMeans(mat)
    df <- merge(df, mat, by.x="name", by.y="row.names")
    df <- df[,c(2:4,1,5:ncol(df))] %>% relocate(tau, .before=strand) %>% 
      relocate(meanSignal, .after=strand) %>% 
      relocate(scoreRaw=score, .after=meanSignal) %>% 
      relocate(tissueRaw=tissue, .after=scoreRaw)
} else {
    df[,c(7:ncol(df))] <- df[,c(7:ncol(df))] %>%
                            dplyr::mutate(across(everything(), as.numeric)) %>%
                            dplyr::mutate(across(where(is.numeric), ~ pmax(.x, 0)))
    if(!is.null(opt$rawCounts)) {
        df[,c(7:ncol(df))] <- edgeR::cpm(df[,c(7:ncol(df))], log = FALSE)
    }
    if(is.null(opt$noLogTransform)) {
        df$tau <- apply(log2(df[,c(7:ncol(df))]+1), 1, vector2tau)
    } else {
        df$tau <- apply(df[,c(7:ncol(df))], 1, vector2tau)
    }
    df$meanSignal <- rowMeans(df[,c(7:ncol(df))])
    df$tissue = NA
    df <- df %>% relocate(tau, .before=strand) %>% 
      relocate(meanSignal, .after=strand) %>% 
      relocate(scoreRaw=score, .after=meanSignal) %>% 
      relocate(tissueRaw=tissue, .after=scoreRaw)
}

##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
## output file containing tissue specificity information
##@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@##
write.table(df, file="", sep="\t", col.names = T, row.names = F, quote = F)

q()
