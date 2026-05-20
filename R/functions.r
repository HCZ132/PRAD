#' Calculate tumor purity based on iDMC (intergenic Differentially Methylated CpGs)
#'
#' This function estimates tumor purity by analyzing differentially methylated CpG sites
#' between tumor and normal samples. It identifies iDMCs and uses their methylation
#' patterns to calculate purity for each tumor sample.
#'
#' @param tumor.data A data frame or matrix containing methylation data for tumor samples.
#'   Rows represent CpG sites, columns represent tumor samples.
#' @param normal.data A data frame or matrix containing methylation data for normal samples.
#'   Rows represent CpG sites, columns represent normal samples.
#'   Must have the same CpG sites (rows) as tumor.data.
#'
#' @returns A named numeric vector of tumor purity estimates for each tumor sample.
#'   Values typically range from 0 to 1, where 1 indicates pure tumor (100% tumor cells).
#'   Returns NA for samples where purity calculation failed.
#'
#' @details
#' The function works as follows:
#' \enumerate{
#'   \item Identifies iDMCs (intergenic Differentially Methylated CpGs) using \code{get_iDMC()}
#'   \item For each iDMC, determines whether it is hypermethylated or hypomethylated in tumors
#'   \item For each tumor sample, extracts methylation values of hypermethylated iDMCs and
#'         (1 - methylation values) of hypomethylated iDMCs
#'   \item Estimates purity by finding the peak of the combined distribution using \code{get_peak()}
#' }
#'
#' @note
#' This function assumes that \code{tumor.sample} and \code{normal.sample} objects are defined
#' in the global environment, containing column names for tumor and normal samples respectively.
#'
#' The function \code{get_iDMC()} and \code{get_peak()} must be available.
#'
#' @seealso
#' \code{\link{get_iDMC}} for identifying differentially methylated CpGs
#' \code{\link{get_peak}} for peak detection in density distributions
#'
#' @examples
#' \dontrun{
#' # Assuming tumor_data and normal_data are your methylation matrices
#' # and tumor.sample, normal.sample are defined
#' purity_results <- getPurity(tumor.data = tumor_data,
#'                              normal.data = normal_data)
#' print(purity_results)
#' }
#'
#' @export
getPurity <- function(tumor.data,normal.data){
  iDMC <- get_iDMC(tumor.data,normal.data)

  idmc.dat <- data.frame(cbind(tumor.data[iDMC,tumor.sample],normal.data[iDMC,normal.sample]))
  colnames(idmc.dat) <- c(colnames(tumor.data),colnames(normal.data))
  idmc.dat$hyper <- rowMeans(idmc.dat[,tumor.sample],na.rm = TRUE) > rowMeans(idmc.dat[,normal.sample],na.rm = TRUE)

  cat("Calculating tumor purity ...\n")
  purity = rep(NA,length(tumor.sample))
  names(purity) = tumor.sample
  for(t in tumor.sample){
    beta.adj <- c(idmc.dat[idmc.dat$hyper == TRUE,t],1-idmc.dat[idmc.dat$hyper == FALSE,t])
    pu <- get_peak(beta.adj)
    purity[t] <- pu
  }
}

#' Identify iDMCs (intergenic Differentially Methylated CpGs) for tumor purity estimation
#'
#' This function identifies the top 1000 intergenic differentially methylated CpG sites
#' (iDMCs) that are most suitable for tumor purity calculation. It selects CpGs based on
#' differential methylation significance between tumor and normal samples, combined with
#' sufficient variability within tumor samples.
#'
#' @param tumor.data A data frame or matrix containing methylation data for tumor samples.
#'   Rows represent CpG sites, columns represent tumor samples.
#'   Values should be beta values (typically ranging from 0 to 1).
#' @param normal.data A data frame or matrix containing methylation data for normal samples.
#'   Rows represent CpG sites, columns represent normal samples.
#'   Must have the same CpG sites (rows) as tumor.data.
#'
#' @returns A character vector containing the row names (CpG site identifiers) of the
#'   top 1000 selected iDMCs. These CpGs exhibit:
#'   \itemize{
#'     \item Significant differential methylation between tumor and normal (by Wilcoxon rank-sum test)
#'     \item Sufficient variability in tumor samples (variance >= 0.005)
#'   }
#'
#' @details
#' The selection algorithm proceeds as follows:
#' \enumerate{
#'   \item Combines tumor and normal methylation data into a single matrix
#'   \item For each CpG site, performs Wilcoxon rank-sum test to assess differential
#'         methylation between tumor and normal samples using \code{myRanksum()}
#'   \item Calculates methylation variance across tumor samples using \code{myVar()}
#'   \item Filters CpGs with tumor variance < 0.005 (retains highly variable CpGs)
#'   \item Selects the top 1000 CpGs with the smallest p-values (most significantly differential)
#' }
#'
#' @note
#' This function relies on two helper functions that must be defined:
#' \itemize{
#'   \item \code{myRanksum()}: Performs Wilcoxon rank-sum test and returns the p-value
#'   \item \code{myVar()}: Calculates variance (likely with na.rm = TRUE handling)
#' }
#'
#' The threshold of 0.005 for tumor variance and the selection of top 1000 iDMCs are
#' empirical choices commonly used in tumor purity estimation methods (e.g., InfiniumPurify).
#'
#' @seealso
#' \code{\link{getPurity}} for calculating tumor purity using the identified iDMCs
#' \code{\link{wilcox.test}} for the underlying statistical test
#'
#' @examples
#' \dontrun{
#' # Assuming tumor_data and normal_data are your methylation matrices
#' iDMC_sites <- get_iDMC(tumor.data = tumor_data,
#'                         normal.data = normal_data)
#' length(iDMC_sites)  # Should be 1000
#' head(iDMC_sites)    # View first few selected CpG sites
#' }
#'
#' @export
get_iDMC <- function(tumor.data,normal.data){
  all.dat <- cbind(tumor.data,normal.data)
  tumor.sample <- colnames(tumor.data)
  normal.sample <- colnames(normal.data)

  ranksum.pval <- apply(all.dat,1,myRanksum)
  tumor.var <- apply(all.dat[,tumor.sample],1,myVar)

  out <- data.frame(ranksum.pval)
  out <- cbind(out,tumor.var)

  cDMC <- out[out$tumor.var >= 0.005,]
  idx <- order(cDMC$ranksum.pval,decreasing=FALSE)[1:1000]
  iDMC <- rownames(cDMC)[idx]

  return(iDMC)
}

#' Find the peak (mode) of a density distribution
#'
#' This function estimates the probability density distribution of input data using
#' Gaussian kernel density estimation and returns the value at which the density
#' reaches its maximum (the mode). This is commonly used to identify the dominant
#' component in a bimodal distribution, such as estimating tumor purity from
#' adjusted methylation beta values.
#'
#' @param dat A numeric vector containing the data points for which the density peak
#'   should be identified. For tumor purity estimation, this typically contains
#'   adjusted beta values from iDMCs (hypermethylated sites' beta values and
#'   1 - beta values from hypomethylated sites).
#'
#' @returns A numeric value representing the position (x-coordinate) of the highest
#'   peak in the density distribution. This value is the estimated tumor purity
#'   for a single sample.
#'
#' @details
#' The function uses \code{\link[stats]{density}} with:
#' \itemize{
#'   \item \code{na.rm = TRUE}: Missing values are removed before calculation
#'   \item \code{kernel = "gaussian"}: Gaussian (normal) kernel for smoothing
#' }
#' The density is estimated across the range of the data, and the x-value
#' corresponding to the maximum density (mode) is returned.
#'
#' @note
#' This function assumes the input data distribution is bimodal, where the higher mode
#' represents the tumor component and the lower mode represents the normal component.
#' The function returns the peak of the combined distribution, which in the context
#' of tumor purity estimation corresponds to the estimated purity value.
#'
#' @seealso
#' \code{\link[stats]{density}} for the underlying density estimation function
#' \code{\link{getPurity}} for the main function that uses this peak detection
#'
#' @examples
#' \dontrun{
#' # Example with bimodal distribution
#' set.seed(123)
#' bimodal_data <- c(rnorm(100, mean = 0.8, sd = 0.1),  # tumor component
#'                   rnorm(100, mean = 0.5, sd = 0.1))  # normal component
#' peak_value <- get_peak(bimodal_data)
#' print(peak_value)  # Should be around 0.8
#' }
#'
#' @export
get_peak <- function(dat){
  d <- density(dat,na.rm = TRUE,kernel = "gaussian")
  d$x[which.max(d$y)]
}

#' Calculate variance with automatic removal of missing values
#'
#' A wrapper function for \code{\link[stats]{var}} that sets \code{na.rm = TRUE} by default,
#' ensuring that missing values (NAs) are excluded from the variance calculation.
#'
#' @param x A numeric vector, matrix, or data frame for which variance should be calculated.
#'   For matrix or data frame input, column-wise variances are computed.
#'
#' @returns The variance of \code{x} with missing values removed. Returns a numeric value
#'   for vectors, or a numeric vector for matrices/data frames (one variance per column).
#'
#' @details
#' This function simply calls \code{var(x, na.rm = TRUE)}. It is designed as a convenience
#' wrapper to avoid repeatedly typing \code{na.rm = TRUE} when calculating variance,
#' particularly in \code{apply()} calls within the \code{get_iDMC} function.
#'
#' @seealso
#' \code{\link[stats]{var}} for the base variance function
#' \code{\link{get_iDMC}} for the main function that uses this variance calculation
#'
#' @examples
#' # Vector with missing values
#' x <- c(1, 2, NA, 4, 5)
#' myVar(x)  # Variance calculated using values 1, 2, 4, 5
#'
#' # Matrix input
#' mat <- matrix(c(1:5, NA, 7:10), nrow = 2)
#' myVar(mat)  # Column-wise variances
#'
#' @export
myVar <- function(x){
  var(x,na.rm = TRUE)
}

#' Perform Wilcoxon rank-sum test comparing tumor and normal samples for a CpG site
#'
#' This function performs the Wilcoxon rank-sum test (Mann-Whitney U test) to assess
#' whether methylation levels at a given CpG site differ significantly between
#' tumor and normal samples. It is designed to be applied row-wise (per CpG) within
#' the \code{get_iDMC} function.
#'
#' @param x A numeric vector containing methylation beta values for a single CpG site,
#'   with the first part corresponding to tumor samples and the second part to
#'   normal samples, concatenated in that order. Must include \code{tumor.sample}
#'   and \code{normal.sample} indices as defined in the calling environment.
#'
#' @returns A numeric p-value from the Wilcoxon rank-sum test, or \code{NA} if either
#'   the tumor or normal group contains no non-missing observations.
#'
#' @details
#' The function works as follows:
#' \enumerate{
#'   \item Extracts tumor samples using indices defined by the global/closure variable \code{tumor.sample}
#'   \item Extracts normal samples using indices defined by \code{normal.sample}
#'   \item Removes missing values (NAs) from both groups
#'   \item If either group has zero valid observations after removal, returns \code{NA}
#'   \item Otherwise, performs Wilcoxon rank-sum test and returns the p-value
#' }
#'
#' @note
#' \strong{Important:} This function is not stand-alone and relies on the existence of
#' \code{tumor.sample} and \code{normal.sample} objects in its environment. It is specifically
#' designed to be used within \code{get_iDMC()}, where these variables are defined.
#'
#' The function suppresses warnings from \code{wilcox.test()} (e.g., about ties or cannot
#' compute exact p-values) using \code{suppressWarnings()}.
#'
#' @seealso
#' \code{\link[stats]{wilcox.test}} for the underlying statistical test
#' \code{\link{get_iDMC}} for the main function that applies this test across CpG sites
#'
#' @examples
#' \dontrun{
#' # Within get_iDMC, tumor.sample and normal.sample are defined as:
#' # tumor.sample <- colnames(tumor.data)
#' # normal.sample <- colnames(normal.data)
#'
#' # For a single CpG site's methylation values:
#' # x contains [tumor sample values, normal sample values]
#' p_value <- myRanksum(x)
#' }
#'
#' @export
myRanksum <- function(x){
  ## only works within function get_iDMC
  if (length(na.omit(x[tumor.sample])) == 0 | length(na.omit(x[normal.sample])) == 0){
    return(NA)
  }
  else{
    pval <- suppressWarnings(wilcox.test(as.numeric(x[tumor.sample]),as.numeric(x[normal.sample]))$p.value)
    return(pval)
  }
}
