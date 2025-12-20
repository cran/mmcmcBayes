#' Cancer Methylation Demo Data
#'
#' A demonstration dataset containing methylation M-values for cancer samples.
#' Used for testing and examples in the mmcmcBayes package.
#'
#' @format A data frame with CpG sites and methylation values.
#' @source The first 5000 CpG sites of Chromosome 6 of 450K dataset. 
#' @examples
#' data(cancer_demo)
#' head(cancer_demo)
"cancer_demo"

#' Normal Methylation Demo Data
#'
#' A demonstration dataset containing methylation M-values for normal samples.
#' Used for testing and examples in the mmcmcBayes package.
#'
#' @format A data frame with CpG sites and methylation values.
#' @source Derived from the first 5000 CpG sites of Chromosome 6 of the 450K dataset  
#' (processed and reduced for example use only). 
#' @examples
#' data(normal_demo)
#' head(normal_demo)
"normal_demo"