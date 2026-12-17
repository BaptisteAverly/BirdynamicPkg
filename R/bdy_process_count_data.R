#' Process bird count data
#'
#' Uses bird counts and colony information to output several formatted tables used in the next steps of the analysis
#'
#' @param sp character, latin name of the species of interest; this has to be a single species (not a vector)
#' @param countData data frame of bird counts (at species level), where each line gives the number of individuals counted for a given colony, species, and year. Must have at least the following columns:
#'                    \itemize{
#'                    \item 'species_latin': character, latin name of the species
#'                    \item 'year': numeric, year during which the observation was made
#'                    \item 'colony': character, name of the colony where the observation was made, which should be found also in th column 'colony' of argument 'colonies'
#'                    \item 'count': numeric, the count value for this given year, colony, species
#'                    }
#' @param colonies sf table where each row is a colony of interest, as outputted by [bdy_summarise_colonies()]
#'                Must contain the columns:
#'                \itemize{
#'                \item 'colony': character, name of the colony
#'                \item 'colony_code': character, unique identifiers for each colony
#'                \item 'lat': numeric, latitude of the colony
#'                \item 'lon': numeric, longitude of the colony
#'                }
#' @param first_year numeric, minimum year of bird counts to integrate in trends estimates
#' @param last_year numeric, maximum year of bird counts to integrate in trends estimates
#' @param max_foraging_range_km numeric, maximum foraging range in kilometers for the species of interest
#' @param h_km bandwidth (in km) used by the Clustering Algorithm (colonies within that distance of another will be regrouped)
#' @param dist_regr_isol maximum distance to regroup an isolated colony to closest cluster
#' @param regroupIsolates logical; whether isolated colonies should be grouped with closest cluster (based on dist_regr_isol)
#'
#' @returns List of 5 objects:
#'          \itemize{
#'          \item species: character, latin name of the species of interest
#'          \item group_counts_sp: table of counts summarised by year and group of colonies
#'          \item ppa_yr_sp: table of proportion of colonies that are surveyed within a given group of colonies (rows) and a given year (columns)
#'          \item colonies_sp: table of colonies where the species of interest breeds
#'          \item sea_area_sp: numeric vector, proportion of sea area around each colony
#'          }
#' @export
#'
bdy_process_count_data <- function(sp, countData, colonies, first_year, last_year, max_foraging_range_km, h_km=5, dist_regr_isol=4*h_km,regroupIsolates=T){


  #selecting only the count data for the species of interest
  effecSp <- countData[which(countData$species_latin == sp &
                               countData$year >= first_year &
                               countData$year <= last_year), ]

  #adding colony code to count data
  effecSp$colony_code <- colonies$colony_code[match(effecSp$colony,colonies$colony)]

  #this is for consistency with original code, but unlikely to be used by users
  if(is.null(effecSp$regroup)){
    effecSp$regroup <- ""
  }
  effecSp$rgp <- FALSE
  effecSp$rgp[(effecSp$regroup != "")] <- TRUE

  #selecting only the colonies for the species of interest
  coloniesSp <- colonies[which(colonies$colony_code %in% effecSp$colony_code),]

  ## Add column "effectifs"
  if(! "count" %in% names(effecSp)){effecSp$count <- effecSp$count_mean} # The function also accepts count_mean (useful for GISOM data) if no other value is provided
  agrEff <- round(tapply(effecSp$count,effecSp$colony_code,mean),1)
  coloniesSp$mean <- agrEff[match(coloniesSp$colony_code,names(agrEff))]

  ## Remove colonies with effectif max = 0
  coloniesSp <- coloniesSp[which(coloniesSp$mean > 0), ]

  ## Sort colonies : north --> south
  coloniesSp <- arrange(coloniesSp, desc(lat))
  # colonies <- arrange(colonies, desc(scale(Lat*1 + Lon*0)))

  effecSp <- effecSp[which(effecSp$colony_code %in% coloniesSp$colony_code), ]

  ##make clusters
  coloniesSp$group <- bdy_clustering(coord=coloniesSp[c("lon","lat")], h_km=h_km, dist_regr_isol=dist_regr_isol,regroupIsolates=regroupIsolates)
  coloniesSp <- coloniesSp[order(coloniesSp$group),]
  n_group <- nlevels(coloniesSp$group)

  ## Get count data
  counts00 <- as.data.frame(tapply(effecSp$count,list(effecSp$colony_code,effecSp$year),mean))
  rgp00 <- as.data.frame(tapply(effecSp$rgp,list(effecSp$colony_code,effecSp$year),function(x)as.numeric(isTRUE(x))))

  ## Define missing year
  u_yr <- (effecSp$year %>% unique %>% sort)
  all_yr <- (first_year:last_year)
  miss_yr <- all_yr[!(all_yr %in% u_yr)]

  rowNames <- rownames(counts00)
  ## Add missing years (all NA's)
  if(length(miss_yr) > 0){
    for(k in 1:length(miss_yr)){
      counts00 <- counts00 %>% add_column(new = NA)
      colnames(counts00)[colnames(counts00) == "new"] <- paste(miss_yr[k])

      rgp00 <- rgp00 %>% add_column(new = NA)
      colnames(rgp00)[colnames(rgp00) == "new"] <- paste(miss_yr[k])
    } #k
  } # end if
  counts00 <- counts00[,order(colnames(counts00))]
  rgp00 <- rgp00[,order(colnames(rgp00))]

  rownames(counts00) <- rowNames
  rownames(rgp00) <- rowNames

  ## Total count et mean (over years) per colony

  ## Function "get_last survey"
  get_last <- function(x) x[max(which(!is.na(x)))]

  counts01 <- as.matrix(counts00)
  for(j in 1:nrow(counts00)){
    sel <- which(rgp00[j,] == 0) # use only data that are not part of a "regroup" thing
    if(length(sel)>0){
      counts00$tot[j] <- sum(counts01[j,sel])
      counts00$avg[j] <- mean(counts01[j,sel])
      counts00$last[j] <- get_last(counts01[j,sel])
    }else{
      counts00$tot[j] <- sum(counts01[j,], na.rm = TRUE)
      counts00$avg[j] <- mean(counts01[j,], na.rm = TRUE)
      counts00$last[j] <- get_last(counts01[j,])
    }

  } # j
  rm(counts01)

  ## Rename years
  names(counts00)[names(counts00) %in% first_year:last_year] <- paste0("X",first_year:last_year)
  counts00 <- cbind("colony_code"=row.names(counts00),
                    "group"=coloniesSp$group[match(row.names(counts00),coloniesSp$colony_code)],
                    counts00)

  ## Aggregate colonie_counts by groups
  sum2 <- function(x)ifelse(all(is.na(x)), NA, sum(x, na.rm = T))

  # B - added some steps for cases when there is only one group
  temp <- counts00[grep("X",colnames(counts00))]

  group_counts <- as.data.frame(matrix(apply(temp,2,
                                             FUN = function(x)tapply(x,counts00$group,sum2)),ncol = ncol(temp)))
  colnames(group_counts) = colnames(temp)


  ## Proportion of colonies (from a group) surveyed each year
  # as a measure of proportional "count effort"
  ncs_yr <- ppc_yr <- ppa_yr <- group_counts
  ncs_yr[] <- ppc_yr[] <- ppa_yr[] <- 0

  ## Loop over each group
  for(i in 1:n_group){
    gp_i <- levels(coloniesSp$group)[i]

    tbl00 <- as.data.frame(rbind(
      xtabs(as.formula(paste0("X", first_year, "~ colony_code")), data = counts00, addNA = TRUE, subset = group == gp_i)
    ))

    ## Loop over years
    for(yr in (first_year+1):last_year){
      tbl00 <- rbind(tbl00,
                     xtabs(as.formula(paste0("X", yr, "~ colony_code")), data = counts00, addNA = TRUE, subset = group == gp_i)
      )
    } # yr

    ## Proportion of abundance of each colony
    tot_avg <- xtabs(avg ~ colony_code, data = counts00, addNA = TRUE, subset = group == gp_i)
    ppa_col <- tot_avg/sum(tot_avg, na.rm = TRUE)

    ## Year x Colony : surveyed or not ?
    ppa_yr[i,] <- (ifelse(is.na(tbl00), 0, 1) %*% t(t(ppa_col)))

    ## Number and proportion of colonies surveyed each year
    ncs_yr[i,] <- (ifelse(is.na(tbl00), 0, 1) %>% rowSums)
    ppc_yr[i,] <- (ncs_yr[i,]/ncol(tbl00))

  } # i

  rownames(ncs_yr) <- rownames(ppc_yr) <- rownames(ppa_yr) <- paste("group", levels(coloniesSp$group))

  #calculating sea area for each colony
  sea_area <- bdy_calculate_sea_area(max_foraging_range = max_foraging_range_km,
                                     colonies=coloniesSp)

  return(list("species" = sp,
              "group_counts_sp" = group_counts,
              "ppa_yr_sp" = as.data.frame(ppa_yr),
              "colonies_sp" = coloniesSp,
              "sea_area_sp" = sea_area
  ))
}
