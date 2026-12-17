#' Run model with no windfarm impact
#'
#' Computes the null population model (without impact from windfarms) for the birds species of interest, using either JAGS or NIMBLE
#' /!\ There is a known error occurring if using Nimble when there is only one group of colonies. In such cases, you should use Jags by setting the 'nimble' argument to FALSE
#'
#' @param group_counts matrix giving annual bird counts for each group of colonies (rows) and each year of interest (columns), as outputted by [bdy_process_count_data]
#' @param ppa matrix giving the proportion of colonies monitored for each group of colonies (rows) and each year of interest (columns), as outputted by [bdy_process_count_data]
#' @param survival numeric vector giving the survival rates for the different age classes of the species of interest, for example from column 'survival' of [bdydata_vital_rates]
#' @param fecundity numeric vector giving the fecundity rates for the different age classes of the species of interest, for example from column 'fecundity' of [bdydata_vital_rates]
#' @param propRepro numeric vector giving the proportion of reproductive individual for the different age classes of the species of interest, for example from column 'propRepro' of [bdydata_vital_rates]
#' @param modelFile character, relative path for the text file containing the population model as jags code
#' @param nimble boolean, whether to use nimble or jags to compute the bayesian model. Jags must be installed on your local machine in order to use it.
#' @param lightResults boolean, whether the output should only be the estimated output useful for the model with impact, or the full posterior distribution (can be quite heavy)
#' @param ny_proj number of years from the last annual count for which to compute population projections
#' @param na Number of iterations to run in the JAGS adaptive phase
#' @param nb Number of iterations at the beginning of the chain to discard (i.e., the burn-in). Does not include the adaptive phase iterations.
#' @param ni Total number of iterations per chain (including burn-in).
#' @param nc Number of Markov chains to run.
#' @param nt Thinning rate. Must be a positive integer.
#'
#' @returns Data frame with nrow = ni. \cr
#' \itemize{
#'          \item If lightResults=T, columns contain estimated group size for the first year of projection (one column per group of colonies) and estimated annual growth rate (one column per group of colonies).
#'          \item If lightRestuls=F, columns contain the full posterior distribution: different estimated output for each group of colonies, and each year of interest (count years + projection years).
#'          } \cr
#'          Refer to the documentation of packages 'nimble' or 'jagsUI' for details.
#' @export
#'

bdy_model_no_impact <- function(group_counts,ppa,survival,fecundity,propRepro,modelFile,nimble=T,lightResults=T,
                                ny_proj=30,na=5000,nb=1000,ni=20000,nc=3,nt=5){

  ny_data <- ncol(group_counts)
  ny_full <- ny_data + ny_proj
  group_counts[, (ny_data+(1:ny_proj))] <- NA
  colnames(group_counts)[ny_data+(1:ny_proj)] <- paste0("X", as.numeric(gsub("X", "", names(group_counts)[ny_data])) + (1:ny_proj))
  ppa[, (ny_data+1:ny_proj)] <- 1

  ### VITAL RATES & SAD #####
  # Get Stable Age Distribution (SAD) factor "g"
  # from vital rates for that species
  g <- sum(bdy_get_pop_vector(nb_pair = 1000, s = survival, f = fecundity, pr = propRepro)[-1])/1000

  ### BAYESIAN ANALYSIS #####
  # Define max.N0 for the model
  max.N0 <- round(sum(group_counts[,1]/(ppa[,1]), na.rm = TRUE)*1.5)


  jags.data <- list(y = as.matrix(group_counts), I = nrow(group_counts), T = ny_full, ny_data = ny_data,
                    ny_proj = ny_proj, max.N0 = max.N0, PI=ppa, g=g)

  # Parameters monitored
  parameters <- c("mu.lam_0", "b0", "b1", "N", "n", "n_TOT", "N_TOT", "gamma", "sig.y",
                  "growth_i_data", "growth_i_proj", "growth_i_full",
                  "growth_N_data", "growth_N_proj","growth_N_full")

  if(nimble){

    m01 <- bdy_model_code()

    # Initial values
    y<-as.matrix(group_counts)
    inits <- function(){
      list(
        N = round(sum(y[,1], na.rm = TRUE)*(1+runif(1,0,0.5))),
        n = round(y)
      )
    }

    # Call NIMBLE
    outNimble <-
      nimbleMCMC(
        code = m01,
        constants = jags.data,
        inits = inits(),
        monitors = parameters,
        thin = nt,
        niter = ni + nb,
        nburnin = nb,
        nchains = nc,
        WAIC = FALSE
      )  # close nimbleMCMC

    posterior <- rbind(outNimble$chain1,outNimble$chain2,outNimble$chain3) # Number of rows = (ni / nt) * 3 (because 3 chains)
    nTotCol <- which(colnames(posterior) %in% paste0("n_TOT[", 1:nrow(group_counts), ", ", ny_data+1, "]"))
    growthCol <- which(colnames(posterior) %in% paste0("growth_i_proj[", 1:nrow(group_counts),"]"))

    no_impact_output <- posterior[,c(nTotCol,growthCol)]
    colnames(no_impact_output) <- str_replace(colnames(no_impact_output)," ","")

  }else{
    system.time(
      outJags <- jags(data = jags.data, inits = NULL,
                      parameters.to.save = parameters,
                      model.file = modelFile,
                      n.chains = nc, n.iter = ni + nb,
                      n.burnin = nb, n.adapt = na,
                      n.thin = nt, DIC = FALSE,
                      parallel = FALSE
      )
    )
    posterior <- rbind(outJags$samples[[1]],outJags$samples[[2]],outJags$samples[[3]])

    #to avoid errors if there is only one group
    colnames(posterior) <- revalue(colnames(posterior), c("growth_i_proj"="growth_i_proj[1]"),warn_missing = F)

    nTotCol <- which(colnames(posterior) %in% paste0("n_TOT[", 1:nrow(group_counts), ",", ny_data+1, "]"))
    growthCol <- which(colnames(posterior) %in% paste0("growth_i_proj[", 1:nrow(group_counts),"]"))

    no_impact_output <- posterior[,c(nTotCol,growthCol)]
  }
  if(lightResults){
    return(no_impact_output)
  }else{
    return(posterior)
  }
}
