name<-function(landrun,location){
  ##############################################
  #   Wrangle full dataset to prep for analysis
  ##############################################


  # make lists and dataframes to store results;
  df_total = data.frame()
  n.doit = data.frame()
  datalist = list()

  lvl_loc <- levels(ready$lvl)
  sta_loc <- levels(ready$Station)
  sta_loctib<-tibble(sta_loc)


  #####################################################
  ### begin analysis using a series of nested for loops
  ### You need to highlight entire code block enclosing
  ### the "END LOOPS" comment
  #####################################################

  #pick level first
  for(k in 1:length(lvl_loc)){
    bylvl<-ready%>%
      filter(lvl==lvl_loc[[k]])


    ## then pull a station from level;
    for(j in 1:length(sta_loc)){
      TN<-bylvl%>%
        filter(Station==sta_loc[[j]])


      ########################################################################
      ## Perform seasonal kendall trend test using rkt package and a for loop
      ########################################################################

      # Make list of params within station and level
      stas <- unique(TN$Param)
      staname<-tibble(stas)

      # make list frame for results
      res <- data.frame(matrix(nrow = length(stas), ncol = 4))
      colnames(res)<-c("pval","slope","pval.corr","tau")

      # process by param, perform SKT, and output results to res
      for(i in 1:length(stas)){
        doit<-subset(TN,Param==stas[[i]])
        mod <- as.data.frame(unlist(rkt(doit$yr,doit$med_val,doit$mon,,TRUE,rep="m")))
        res[i,1]<- mod[1,]
        res[i,2]<- mod[3,]
        res[i,3]<- mod[5,]
        res[i,4]<- mod[12,]

      }

      ## returns  na's for corrected pvals due to [1 block with less than 4 points ignored]

      ##################################################
      # detect autocorrelation
      #################################################
      DW <- rep(NA, length(stas))
      autocorr <- rep(NA, length(stas))

      for(i in 1:length(stas)){
        doit<-subset(TN,Param==stas[[i]])
        doit<-na_interpolation(doit) #interpolate missing values for autocorr test only
        doit_ts<-ts(doit$med_val,frequency=tsfreq) #assign as timeseries with frequency interval
        fit.cr <- stl(doit_ts,s.window="period") #use residuals from deseasonal and detrended timeseries
        fit.cr2<-as.data.frame(fit.cr$time.series)#convert to dataframe to extract
        test<-serialCorrelationTest(fit.cr2$remainder, test = "AR1.mle") #this may have increased false positive due to asymptotic test
        autocorr[[i]] <-test$p.value
        DW[[i]]<-durbinWatsonTest(fit.cr2$remainder) #DW may be more appropriate for small sample size but results are different. Dont use

      }


      # gather results
      aucor<-data.frame(autocorr)
      colnames(aucor)<-"Autocorr.p"

      DWW<-data.frame(DW)
      colnames(DWW)<-"DW"


      ## create dataframe of all results
      TN_results<-cbind(staname,res,aucor,DWW)

      ########################################################################
      ### assign pvalue based on autocorr results
      ### use uncorrected p where autocorr failed to reject
      ### Apply Benjamini and Hochberg correction for multiple comparisons
      ########################################################################
      TN_result2<-TN_results%>%
        mutate(corrqual=ifelse(Autocorr.p<0.05,1,0),
               padj=ifelse(corrqual==1,pval.corr,pval),
               padj=ifelse(!is.na(padj),padj,pval),
               p.FDR=p.adjust(padj,"BH"),
               raw_td  =  ifelse(padj<0.05,"Trend","No Trend"),
               final_td = ifelse(p.FDR<0.05,"Trend","No Trend"),
               final_dir = ifelse(slope<0,"Decreasing","Not"),
               final_dir = ifelse(slope>0,"Increasing",final_dir),
               final_raw_est = ifelse(raw_td=="Trend",final_dir,"No Trend"),
               final_FDR_est = ifelse(final_td=="Trend",final_dir,"No Trend"),
               final_stat = as.factor(sta_loc[[j]]),
               final_lvl  = as.factor(lvl_loc[[k]]),
        )%>%
        arrange(stas)


      df_total <- rbind(df_total,TN_result2)

    }
  }

  ##############################
  ###   End loops            ###
  ##############################

  ### NOTE - THERE ARE CASES WHERE LESS THAN 4 DATA POINTS EXIST IN A PARTICULAR BLOCK (SAMPLE PERIOD)
  ###        WHICH THROWS A WARNING. IN THESE CASES THE BLOCK IS IGNORED


  df_total <- arrange(df_total,stas,final_stat,final_lvl)%>%ungroup()


  #add in nobs
  ndoit2<-cnt%>%
    filter(c.nomiss>59)%>%
    mutate(stas = Param,final_stat = as.factor(Station),final_lvl=lvl, counts = c.nomiss)%>%
    droplevels()%>% ungroup%>%
    arrange(stas,final_stat,final_lvl)


  # do two joins here to get 3 datasets merged since it doesn't seem to like joining three

  df_total2<-left_join(df_total,ndoit2,by=c("stas","final_stat","final_lvl"))|>
    mutate(rel_val = slope/grand_med,
           rel_mag = ifelse(rel_val>0.10,"Large","Small"))%>%  # calculate relative magnitude of slope
    arrange(final_stat)


  df_total3<-full_join(df_total2,location,by=c("final_stat"="StationNumber"))|>
   mutate(final_raw_est = if_else(is.na(final_raw_est),"Insufficient Data",final_raw_est),
          final_FDR_est = if_else(is.na(final_FDR_est),"Insufficient Data",final_FDR_est))
  
   
  

  
  # Ensure low_blocks is a tibble with required columns even if empty/NULL
  low_blocks <- low_blocks %||% tibble(
    Param       = character(),
    Station     = character(),
    lvl         = character(),
    blocks_lt4  = logical()      # or numeric/logical, match your real type
  )
  
  # Safe rename (skip silently if a column is missing using any_of)
  low_blocks <- low_blocks %>%
    rename(
      stas       = any_of("Param"),
      final_stat = any_of("Station"),
      final_lvl  = any_of("lvl")
    )
  
  # If blocks_lt4 might still be missing (e.g., upstream dropped it),
  # create it as all NA to keep downstream logic stable
  if (!"blocks_lt4" %in% names(low_blocks)) {
    low_blocks <- mutate(low_blocks, blocks_lt4 = NA)
  }
  
  df_total4 <- df_total3 %>%
    mutate(test_applied = "Seasonal Mann Kendall") %>%
    left_join(low_blocks, by = c("stas", "final_stat", "final_lvl")) %>%
    mutate(
      test_applied = if_else(!is.na(blocks_lt4), "Mann Kendall", test_applied)
    )
  
  return(df_total4)

}
