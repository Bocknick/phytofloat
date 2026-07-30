prep_merged_file <- function(){
  
  pig_data <- getPigData() %>% 
    mutate(pig = T) %>% 
    #filter(PF=="PF") %>% 
    dplyr::select(-Sample_code,-CTD) 
  
  bottle_data <- pig_data %>% 
    filter(PF == "PF")
  
  cytoData_clean <- getCytoData() %>% 
    filter(!is.na(bottle)) %>% 
    #rename(LAB = lab, CRUISE = cruise, STATION = station, BOTTLE = bottle_merge, DEPTH_BIN = depth_bin) %>% 
    dplyr::select(-replicate) %>% 
    group_by(lab,cruise,station,bottle,depth_bin) %>% 
    summarize_all(mean,na.rm=T) %>% 
    group_by(cruise,station,lab) %>% 
    mutate(bottle = bottle_matcher(input_cruise = cruise,
                                   input_station = station,
                                   input_bottles = bottle,
                                   threshold=3,
                                   pig_data=bottle_data))
  
  bio_data <- getBioData() %>% 
    #mutate(ID = paste(cruise,station,sep="_")) %>% 
    #dplyr::select(-depth,-Latitude,-Longitude)  %>% 
    mutate(bio = T) %>% 
    arrange(cruise,station,bottle) %>% 
    dplyr::select(-Latitude,Longitude,-depth)
  
  cytoData_wide <- cytoData_clean %>% 
    #merge(metaData, by = c("cruise", "bottle","LOC_ID"),all.y = T) %>% 
    #filter(is.na(BOTTLE)==FALSE) %>% 
    dplyr::select(lab,cruise,station,bottle,depth_bin,proc_ml,syn_ml,pico_ml,nano_ml,crypto_ml,bact_ml,hna_per,virus_ml) %>% 
    pivot_wider(id_cols = c("cruise","station","bottle","depth_bin"),names_from = lab, values_from = proc_ml:virus_ml,
                values_fn = mean) %>% 
    mutate(cyto = T) %>% 
    arrange(cruise,station,bottle)
  
  micro_data <- vroom("phytofloat_nick/microscopy/uniformData/micro_comp.csv") %>% 
    mutate(micro=T)
  
  poc_data <- vroom("phytofloat_nick/poc/ALL_POC.csv") %>% 
    mutate(poc = T)
  
  merged_data <- pig_data %>% 
    merge(cytoData_wide,by=c("cruise","station","bottle"),
          all.x = TRUE) %>% 
    merge(bio_data,by=c("cruise","station","bottle"),
          all.x = TRUE, all.y = TRUE) %>%
    merge(micro_data, by = c("cruise","station","bottle"),
          all.x = TRUE, all.y = TRUE) %>%
    merge(poc_data, by = c("cruise","station","bottle"),
          all.x=TRUE, all.y = TRUE) %>%
    group_by(cruise,station) %>%
    filter(!all(is.na(LAT))) %>%
    mutate(LAT = mean(LAT,na.rm=T),
           LON = mean(LON,na.rm=T),
           DATE = median(DATE,na.rm=T)) 
  
  data_summary <- merged_data %>% 
    group_by(cruise) %>% 
    summarize(CTD = sum(pig,na.rm=T),
              'Bio-optics' = sum(bio,na.rm=T),
              Cytometry = sum(cyto,na.rm=T),
              Microscopy = sum(micro,na.rm=T),
              #POC = sum(poc,na.rm=T),
              Complete = sum(CTD&cyto&bio&micro,na.rm=T)) %>% 
    gather(PARAM,VALUE,CTD:Complete) %>% 
    mutate(PARAM = factor(PARAM,levels = c("CTD","Bio-optics","Cytometry","Microscopy","Complete")),
           CRUISE = factor(cruise,levels = sort(unique(cruise),decreasing =T)))
    
  
  summary_plot <- ggplot(data_summary) +
    geom_tile(aes(PARAM,CRUISE,fill=VALUE),col="black") +
    geom_text(aes(PARAM,CRUISE,label =VALUE),size = 5)+
    scale_x_discrete(expand = c(0,0)) +
    scale_y_discrete(expand = c(0,0)) +
    scale_fill_distiller(palette = "Spectral") +
    theme_bw() +
    theme(axis.title = element_blank(),
          legend.position = "none",
          axis.text.x.top = element_text(),
          axis.text = element_text(face = "bold",size=10))
  
  ggsave(plot = summary_plot,
         "phytofloat_nick/dataSummary.png")
  
  data.table::fwrite(data_summary,
                     "phytofloat_nick/dataSummary.csv")
  
  merged_data_c <- pick_cyto_lab(inputData = merged_data) %>% 
    dplyr::select(-pig,-bio,-cyto,-micro,-poc)
  
  return(merged_data_c)
}

columnFixer <- function(inputData){
  desiredColumns <- c("lab","cruise","station",
                      "bottle",
                      "replicate","depth_bin",
                      #"beads_fsc","beads_ssc","beads_chl",
                      "proc_ml","proc_fsc","proc_ssc","proc_chl",
                      "syn_ml","syn_fsc","syn_ssc","syn_chl",
                      "pico_ml","pico_fsc","pico_ssc","peuk_Chl",
                      "nano_ml","nano_fsc","nano_ssc","nano_chl",
                      "crypto_ml",
                      "bact_ml","hna_per","virus_ml")
  tempData <- inputData[-1,]
  
  tempData <- tempData %>% 
    filter(!is.na(lab)) %>% 
    mutate(bottle = as.numeric(bottle)) %>% 
    dplyr::select(any_of(desiredColumns))
  
  missingCols <- desiredColumns[!desiredColumns %in% colnames(tempData)]
  placeholders <- as.data.frame(matrix(ncol = length(missingCols),
                                       nrow = nrow(tempData)))
  colnames(placeholders) <- missingCols
  outputData <- cbind(tempData,placeholders)
  
  return(outputData)
}

beadsJoiner <- function(inputData,cruise,lab){
  if(any(grepl(cruise,c("BOUSSOLE","TONGA","PERLE0","PERLE1","PERLE2","SOCLIM")))){
    inputData_adj <- inputData %>% 
      mutate(proc_fsc_norm = proc_fsc,proc_ssc_norm=proc_ssc,proc_chl_norm = proc_chl,
             syn_fsc_norm = syn_fsc,syn_ssc_norm = syn_ssc,syn_chl_norm = syn_chl,
             pico_fsc_norm = pico_fsc, pico_ssc_norm = pico_ssc, peuk_Chl_norm = peuk_Chl,
             nano_fsc_norm = nano_fsc, nano_ssc_norm = nano_ssc, nano_chl_norm = nano_chl,
             proc_fsc = NA, proc_ssc = NA, proc_chl = NA,
             syn_fsc = NA, syn_ssc = NA, syn_chl = NA,
             pico_fsc = NA, pico_ssc = NA, peuk_Chl = NA,
             nano_fsc = NA, nano_ssc = NA, nano_chl = NA,
             bead_size = NA, beads_count = NA, beads_ul = NA,beads_fsc=NA, beads_ssc=NA,beads_chl=NA)
    return(inputData_adj)
  }
  
  beadsFileList <- list.files("phytofloat_nick/fcsData/",recursive = T,pattern="BEADS.csv",full.names = T)
  if(lab == "ROS"){
    beadsFile <- vroom(beadsFileList[grepl(cruise,beadsFileList)&grepl(lab,beadsFileList)]) %>% 
      dplyr::select(lab,cruise,station,bottle_merge,protocol,replicate,bead_size,beads_count,beads_ul,beads_ssc,beads_fsc,beads_chl) %>% 
      filter(!is.na(station),
             !is.na(bottle_merge),
             protocol == "phyto") %>% 
      merge(inputData, by = c("cruise","lab","station","bottle_merge","replicate"))
    
    numericCols <- grep("bottle_merge|proc|syn|pico|nano|bact|hna|beads|bead_size",colnames(beadsFile))
    beadsFile[,numericCols] = apply(beadsFile[,numericCols],MARGIN = 2,FUN = as.numeric)
    
    beadsFile <- beadsFile %>% 
      mutate(proc_fsc_norm = proc_fsc/beads_fsc,
             syn_fsc_norm = syn_fsc/beads_fsc,
             pico_fsc_norm = pico_fsc/beads_fsc,
             nano_fsc_norm = nano_fsc/beads_fsc,
             proc_ssc_norm = proc_ssc/beads_ssc,
             syn_ssc_norm = syn_ssc/beads_ssc,
             pico_ssc_norm = pico_ssc/beads_ssc,
             nano_ssc_norm = nano_ssc/beads_ssc,
             proc_chl_norm = proc_chl/beads_chl,
             syn_chl_norm = syn_chl/beads_chl,
             peuk_Chl_norm = peuk_Chl/beads_chl,
             nano_chl_norm = nano_chl/beads_chl) %>% 
      #dplyr::select(-contains("beads")) %>% 
      group_by(cruise,lab,station,bottle_merge,replicate,depth_bin) %>% 
      dplyr::select(-any_of(c("protocol","sample","protocolNo"))) %>% 
      summarize_all(mean,na.rm=T)
    
    return(beadsFile)
  } 
  if(lab == "MRS"){
    beadsFile <- vroom(beadsFileList[grepl(cruise,beadsFileList)&grepl(lab,beadsFileList)]) %>% 
      dplyr::select(lab,cruise,station,bottle_merge,protocol,replicate,bead_size,beads_count,beads_ul,beads_ssc,beads_fsc,beads_chl) %>% 
      #mutate(station = as.numeric(station)) %>% 
      filter(!is.na(station)) %>% 
      merge(inputData, by = c("cruise","lab","station","bottle_merge","replicate"))
    
    numericCols <- grep("bottle_merge|proc|syn|pico|nano|bact|hna|beads|bead_size",colnames(beadsFile))
    beadsFile[,numericCols] = apply(beadsFile[,numericCols],MARGIN = 2,FUN = as.numeric)
    
    if("ProSyn" %in% unique(beadsFile$protocol)){
      beadsFile$proc_fsc_norm[beadsFile$protocol == "PiNa"] = beadsFile$proc_fsc[beadsFile$protocol == "PiNa"]/beadsFile$beads_fsc[beadsFile$protocol == "ProSyn"]
      beadsFile$syn_fsc_norm[beadsFile$protocol == "PiNa"] = beadsFile$syn_fsc[beadsFile$protocol == "PiNa"]/beadsFile$beads_fsc[beadsFile$protocol == "ProSyn"]
      beadsFile$proc_ssc_norm[beadsFile$protocol == "PiNa"] = beadsFile$proc_ssc[beadsFile$protocol == "PiNa"]/beadsFile$beads_ssc[beadsFile$protocol == "ProSyn"]
      beadsFile$syn_ssc_norm[beadsFile$protocol == "PiNa"] = beadsFile$syn_ssc[beadsFile$protocol == "PiNa"]/beadsFile$beads_ssc[beadsFile$protocol == "ProSyn"]
      beadsFile$proc_chl_norm[beadsFile$protocol == "PiNa"] = beadsFile$proc_chl[beadsFile$protocol == "PiNa"]/beadsFile$beads_chl[beadsFile$protocol == "ProSyn"]
      beadsFile$syn_chl_norm[beadsFile$protocol == "PiNa"] = beadsFile$syn_chl[beadsFile$protocol == "PiNa"]/beadsFile$beads_chl[beadsFile$protocol == "ProSyn"]
    } else{
      beadsFile$proc_fsc_norm = NA
      beadsFile$syn_fsc_norm = NA
      beadsFile$proc_ssc_norm = NA
      beadsFile$syn_ssc_norm = NA 
      beadsFile$proc_chl_norm = NA
      beadsFile$syn_chl_norm = NA
    }
    
    beadsFile$pico_fsc_norm[beadsFile$protocol == "PiNa"] = beadsFile$pico_fsc[beadsFile$protocol == "PiNa"]/beadsFile$beads_fsc[beadsFile$protocol == "PiNa"]
    beadsFile$nano_fsc_norm[beadsFile$protocol == "PiNa"] = beadsFile$nano_fsc[beadsFile$protocol == "PiNa"]/beadsFile$beads_fsc[beadsFile$protocol == "PiNa"]
    
    beadsFile$pico_ssc_norm[beadsFile$protocol == "PiNa"] = beadsFile$pico_ssc[beadsFile$protocol == "PiNa"]/beadsFile$beads_ssc[beadsFile$protocol == "PiNa"]
    beadsFile$nano_ssc_norm[beadsFile$protocol == "PiNa"] = beadsFile$nano_ssc[beadsFile$protocol == "PiNa"]/beadsFile$beads_ssc[beadsFile$protocol == "PiNa"]
    
    beadsFile$peuk_Chl_norm[beadsFile$protocol == "PiNa"] = beadsFile$peuk_Chl[beadsFile$protocol == "PiNa"]/beadsFile$beads_chl[beadsFile$protocol == "PiNa"]
    beadsFile$nano_chl_norm[beadsFile$protocol == "PiNa"] = beadsFile$nano_chl[beadsFile$protocol == "PiNa"]/beadsFile$beads_chl[beadsFile$protocol == "PiNa"]
    
    beadsFile <- beadsFile %>% 
      filter(protocol == "PiNa") %>% 
      group_by(cruise,lab,station,bottle_merge,replicate,depth_bin) %>% 
      dplyr::select(-any_of(c("protocol","sample","protocolNo"))) %>% 
      summarize_all(mean,na.rm=T)
    
    return(beadsFile)
  }
}

getCytoData <- function(){
  cytoFiles <- list.files("phytofloat_nick/fcsData/",recursive = T,pattern="CYTO.csv",full.names = T)
  cytoFiles_short <- list.files("phytofloat_nick/fcsData/",recursive = T,pattern="CYTO.csv")
  cruises <- c("BOUSSOLE","CE22009","DARKEDGE","MEIO","OISO","PERLE0","PERLE1","PERLE2","TONGA","SOCLIM","PIRATA","KEBAB")
  outputFile <- data.frame()
  
  for(i in 1:length(cytoFiles)){
    print(i)
    cytoFile <- vroom(cytoFiles[i],show_col_types = F) %>% select(-any_of("bottle_merge"))
    currentcruise <- str_split(cytoFiles_short[i],"/",simplify=T)[1,1]
    currentLab <- "ROS"
    if(grepl("MRS",cytoFiles_short[i])){currentLab <- "MRS"}
    cytoFile_adj <- columnFixer(inputData=cytoFile)
    # cytoFile_final <- beadsJoiner(inputData=cytoFile_adj,
    #                               cruise=currentcruise,
    #                               lab=currentLab)
    outputFile <- rbind(outputFile,cytoFile_adj)
    #colnames(outputFile)[which(!colnames(cytoFile_adj) %in% colnames(cytoFile_adj))]
    #colnames(cytoFile_adj)[which(!colnames(cytoFile_adj) %in% colnames(outputFile))]
  }
  
  
  numericCols <- grep("proc|syn|pico|nano|crypto|bact|hna|beads|bead_size|virus",colnames(outputFile))
  outputFile[,numericCols] = apply(outputFile[,numericCols],MARGIN = 2,FUN = as.numeric)
  
  #BOUSSOLE stations have an "B" prefix to remove
  outputFile$station[outputFile$cruise == "BOUSSOLE"] = str_remove(string = outputFile$station[outputFile$cruise == "BOUSSOLE"],
                                                             pattern="B")

  data.table::fwrite(outputFile,
                     "phytofloat_nick/fcsData/totalFCS.csv")
  
  return(outputFile)
}

getBioData <- function(){
  fileList_bio <- list.files("phytofloat_nick/bioData/",recursive = F,
                              full.names = T, pattern = ".csv|.xlsx")
  fileList_bio <- fileList_bio[!grepl("beads",fileList_bio,ignore.case = T)]
  fileList_bio <- fileList_bio[!grepl("~",fileList_bio,ignore.case = T)]
  
  aF <- read.csv("phytofloat_nick/bioData/FINAL_DATA_REFINE.csv") %>% 
    dplyr::select(cruise = Cruise, station, bottle = Bottle, depth = Depth_m,
           Latitude,Longitude,Sample_code,
           chl470v1,sd_chl470v1,chl470rem,sd_chl470rem,chl470v2,sd_chl470v2,chl435v2,
           sd_chl435v2,bbp700v1,sd_bbp700v1,bbp700v2,sd_bbp700v2,bbp700rem,
           sd_bbp700rem,crover,sd_crover,cstar,sd_cstar,chl_v1_NBdata,
           chl4_v2_NBdata,crover_NBdata,cstar_NBdata,chl4_v2_NBdata,crover_NBdata,
           cstar_NBdata,ZONEmea,Fcomment_ECOv2,Fcomment_ECOv1,Fcomment_rem,Fcomment_crover,
           Fcomment_cstar,PF) %>% 
    #filter(PF == "PF") %>% 
    #select(Cruise,station,Bottle) %>% 
    arrange(station,bottle)

  #Merge CHL_435 values
  aF$CHL_435 = aF$chl435v2
  aF$CHL_435_SD = aF$sd_chl435v2
  
  #Merge CHL_470 values
  aF$CHL_470 = aF$chl470v2
  aF$CHL_470[is.na(aF$CHL_470)] = aF$chl470v1[is.na(aF$CHL_470)]
  aF$CHL_470[is.na(aF$CHL_470)] = aF$chl470rem[is.na(aF$CHL_470)]
  #Merge sd_CHL_470 values
  aF$CHL_470_SD = aF$sd_chl470v2
  aF$CHL_470_SD[is.na(aF$CHL_470_SD)] = aF$sd_chl470v1[is.na(aF$CHL_470_SD)]
  aF$CHL_470_SD[is.na(aF$CHL_470_SD)] = aF$sd_chl470rem[is.na(aF$CHL_470_SD)]
  
  #Merge CHL_470 values
  aF$BBP_700 = aF$bbp700v2
  aF$BBP_700[is.na(aF$BBP_700)] = aF$bbp700v1[is.na(aF$BBP_700)]
  aF$BBP_700[is.na(aF$BBP_700)] = aF$bbp700rem[is.na(aF$BBP_700)]
  #Merge sd_CHL_470 values
  aF$BBP_700_SD = aF$sd_bbp700v2
  aF$BBP_700_SD[is.na(aF$BBP_700_SD)] = aF$sd_bbp700v1[is.na(aF$BBP_700_SD)]
  aF$BBP_700_SD[is.na(aF$BBP_700_SD)] = aF$sd_bbp700rem[is.na(aF$BBP_700_SD)]

  #Merge CP values
  aF$CP = aF$cstar
  aF$CP[is.na(aF$CP)] = aF$crover[is.na(aF$CP)] 
  #Merge sd_CP values
  aF$CP_SD = aF$sd_cstar
  aF$CP_SD[is.na(aF$CP_SD)] = aF$sd_cstar[is.na(aF$CP_SD)] 
  
  aF <- aF%>% 
    dplyr::select(cruise, station,bottle,depth,
                  Latitude, Longitude,Sample_code,
                  #Note: data is available for  chl435v2, chl470v2, chl470rem, beta700v2, beta700rem
                  CHL_435,CHL_435_SD,
                  CHL_470,CHL_470_SD,
                  BBP_700,BBP_700_SD,
                  CP,CP_SD)
  
  #TONGA station 5 has multiple casts
  aF$station[aF$cruise == "TONGA_2019" & grepl("J4",aF$Sample_code)] = "5_11"
  aF$station[aF$cruise == "TONGA_2019" & grepl("TW12",aF$Sample_code)] = "5_TW12"
  
  #OISO stations have an "O" prefix to remove
  aF$station[aF$cruise == "OISO_33"] = str_remove(string = aF$station[aF$cruise == "OISO_33"],
                                                   pattern="O")
  #DARK_EDGE 500 has aa "DE" prefix to remove
  aF$station[aF$cruise == "DARK_EDGE"] = str_remove(string = aF$station[aF$cruise == "DARK_EDGE"], pattern="DE")
  #DARK_EDGE bottles are from the last two values in the bottle column
  aF$bottle[aF$cruise=="DARK_EDGE"] = as.numeric(substr(aF$bottle[aF$cruise=="DARK_EDGE"],start=4,stop=10))
  #Rename Exploration Monaco
  aF$cruise[grep("Exp",aF$cruise)] = "MEIO2022"
  
  soclimFile <- vroom("phytofloat_nick/bioData/SOCLIM_BIO.csv")%>% 
    dplyr::select(station, bottle, depth,
                  Longitude,Latitude,
                  #Note: data is available for  chl435v2, chl470v2, chl470rem, beta700v2, beta700rem
                  CHL_470, BBP_700,CP) %>% 
    mutate(CHL_435 = NA, CHL_435_SD = NA,
           CHL_470_SD = NA,
           BBP_700_SD = NA,
           CP_SD = NA,
           depth = round(depth,0),
           cruise = "SOCLIM")
  
  ki <- 1.076
  #fpFiles/Data/Boussole/contribution_sw.txt is missing from this checkout, so the scalar it
  #reduced to has been recovered algebraically: BBP_700_PERLE = ((BBP_MED-BBP_DRK)*BBP_SLP -
  #contrib_sw)*2*pi*ki is invertible, and solving it on the 27 PERLE bottles that carry a
  #BBP_700 in the committed phytofloatData.csv gives the same residual every time
  #(sd 4.9e-19), so this is the author's value exactly, not an estimate.
  #Cross-checked physically: it is the pure-seawater volume scattering function at the
  #ECO-BB3's 700 nm channel and 124 deg centroid angle, per Zhang, Hu & He (2009), evaluated
  #at BOUSSOLE deep-water T/S (12.5 C, 38.4 PSU) and halved as the original line did --
  #betasw_ZHH2009() in betasw.R returns 2.519357e-05, 5e-6 relative from the value below.
  #The /2 the original code applied is preserved for reproducibility; note it makes the
  #correction half the physical beta_sw. See verify_contrib_sw.R.
  contrib_sw <- 2.5193696146e-05
  
  bpFile <- vroom("phytofloat_nick/bioData/BOUSSOLE_PERLE.csv") %>% 
    dplyr::select(cruise=Cruise,station=Station, bottle = Bottle, depth = PRES,
                  Latitude = latitude, Longitude = longitude,
           #Note: data is available for  chl435v2, chl470v2, chl470rem, beta700v2, beta700rem
           CHL_470, BBP_700,CP=CSTAR) %>% 
    mutate(CHL_435 = NA, CHL_435_SD = NA,
           CHL_470_SD = NA,
           BBP_700_SD = NA,
           CP_SD = NA,
           depth = round(depth,0))
  
  boussBBP <- vroom("phytofloat_nick/bioData/boussole_optical_data.csv") %>%
    mutate(cruise = "BOUSSOLE",
           station = paste0("B",station)) %>% 
    dplyr::select(cruise,station,depth, BBP_700_BOUSS = bbp) 
  
  perleBBP <- vroom("phytofloat_nick/bioData/perles_origData.csv") %>%
    mutate(BBP_700_PERLE = (BBP_MED - BBP_DRK)*BBP_SLP,
           BBP_700_PERLE = BBP_700_PERLE - contrib_sw,
           BBP_700_PERLE = BBP_700_PERLE*2*pi*ki) %>%
    dplyr::select(cruise = CRUISE, station=CAST,depth=PRESSURE, BBP_700_PERLE) %>% 
    group_by(cruise,station,depth) %>% 
    summarize_all(mean)
  
  bpFile <- bpFile %>% 
    merge(perleBBP,by=c("cruise","station","depth"),all.x=T) %>% 
    merge(boussBBP, by = c("cruise","station","depth"), all.x = T)
  
  bpFile$BBP_700[bpFile$cruise=="BOUSSOLE"] = bpFile$BBP_700_BOUSS[bpFile$cruise=="BOUSSOLE"]
  bpFile$BBP_700[grepl("PERLE",bpFile$cruise) & bpFile$BBP_700_PERLE >= 0] = bpFile$BBP_700_PERLE[grepl("PERLE",bpFile$cruise) & bpFile$BBP_700_PERLE >= 0]
  
  #BOUSSOLE has a "B" prefix to remove
  bpFile$station <- str_remove(string = bpFile$station,pattern = "B")
  
  bioData <- rbind(aF %>% dplyr::select(-Sample_code),bpFile %>% dplyr::select(-BBP_700_BOUSS,-BBP_700_PERLE),soclimFile)
  
  bioData <- bioData %>% 
    mutate(bottle = as.numeric(bottle))
  bioData[bioData <= 0] = NA
  
  return(bioData)
}

getPigData <- function(){
  pig_data <- vroom("phytofloat_nick/Phytoploat-pigments_all_11oct2024_NB.csv") %>%
    rename(depth = Depth_m,
           cruise = Cruise,
           bottle = Bottle,
           station = Station) %>% 
    mutate(date = ymd(paste(Date_Year,Date_Month,Date_Day,sep="-")),
           ID = paste(cruise,station,sep="_")) %>%
    dplyr::select(,cruise,station,CTD,bottle,DEPTH= depth,DATE = date,Sample_code,
           LAT = Latitude,LON = Longitude,
           TEMP = Temp, PSAL = Salinity,DOXY = Oxygen,
           Total_Chlorophyll_a,Chlorophyll_a,Chlorophyll_b,TChlb,
           Divinyl_Chlorophyll_a,Divinyl_Chlorophyll_b,
           '19-Butanoyloxyfucoxanthin','19-Hexanoyloxyfucoxanthin',
           Peridinin,Fucoxanthin,Alloxanthin,Zeaxanthin,PF)
  #Fill station values for PERLE based on CTD columns, which includes some numeric and alphanumeric values
  perle_stations <- pig_data$CTD[grepl("PERLE",pig_data$cruise)]
  perle_stations[is.na(as.numeric(perle_stations))] <- str_extract(perle_stations[is.na(as.numeric(perle_stations))],"\\d{2}")
  pig_data$station[grepl("PERLE",pig_data$cruise)] <- as.numeric(perle_stations)
  
  #Convert MEIO longname to MEIO2022
  pig_data$cruise[grepl("Monaco",pig_data$cruise)] = "MEIO2022"
  
  adjCols <- c(grep("LAT",colnames(pig_data)):grep("Zeaxanthin",colnames(pig_data)))
  pig_data[,adjCols][pig_data[,adjCols]=="LOD"]="0"
  pig_data[,adjCols] <- apply(pig_data[,adjCols],2, function(x) as.numeric(x))
  
  #TONGA station 5 has multiple casts
  pig_data$station[pig_data$cruise == "TONGA_2019" & grepl("J4",pig_data$Sample_code)] = "5_11"
  pig_data$station[pig_data$cruise == "TONGA_2019" & grepl("TW12",pig_data$Sample_code)] = "5_TW12"
  pig_data <- pig_data[-which(pig_data$cruise == "TONGA_2019" & grepl("T10",pig_data$Sample_code)),]
  
  #OISO stations have an "O" prefix to remove
  pig_data$station[pig_data$cruise == "OISO_33"] = str_replace(string = pig_data$station[pig_data$cruise == "OISO_33"],
                                                               pattern="O",replacement = "")
  #BOUSSOLE stations have an "B" prefix to remove
  pig_data$cruise[pig_data$cruise == "Boussole"] = "BOUSSOLE"
  pig_data$station[pig_data$cruise == "BOUSSOLE"] = str_replace(string = pig_data$station[pig_data$cruise == "BOUSSOLE"],
                                                                pattern="B",replacement = "")
  pig_data$station[pig_data$station=="Rade_Villefranche"] = "RADE"
  
  #DARK_EDGE 500 has a "DE" prefix to remove
  pig_data$station[pig_data$cruise == "DARK_EDGE"] = str_replace(string = pig_data$station[pig_data$cruise == "DARK_EDGE"],
                                                                 pattern="DE",replacement = "")
  #DARK_EDGE bottles are from the last two values in the bottle column
  de_bottles <- pig_data$Sample_code[pig_data$cruise=="DARK_EDGE"]
  de_bottles <- str_split(de_bottles,"_",simplify=T)[,3]
  de_bottles <- as.numeric(substr(de_bottles,start = 4, stop = 6))
  pig_data$bottle[pig_data$cruise=="DARK_EDGE"] = de_bottles
  
  #Fix coordinates for PERLE
  pig_data <- fix_perle_coords(inputData = pig_data)
  
  #Add CTD data for SOCLIM from fp file
  #pig_data <- add_soclim_data(inputData = pig_data)
  pig_data$bottle = as.numeric(pig_data$bottle)
  # test <- pig_data %>% 
  #   filter(cruise == "SOCLIM")
  
  data.table::fwrite(pig_data,"phytofloat_nick/pigData_processed.csv")
  
  return(pig_data)
  
}

add_soclim_data <- function(inputData){
    soclim_template <- inputData[0,]
    soclim_data <- vroom("phytofloat_nick/otherData/SOCLIM_CTD.csv")
    soclim_template <- as.data.frame(matrix(ncol = ncol(inputData),
                                            nrow = nrow(soclim_data)))
    colnames(soclim_template) = colnames(inputData)
    
    soclim_template$cruise = "SOCLIM"
    soclim_template$LAT = soclim_data$`Lat (deg. south)`
    soclim_template$LON = soclim_data$`Lon (deg. east)`
    soclim_template$PSAL = soclim_data$Salinity
    soclim_template$TEMP = soclim_data$`Temperature (deg. celcius)`
    soclim_template$DEPTH = soclim_data$`Depth (m)`
    soclim_template$DOXY = soclim_data$`Oxygen (micromol L-1)`
    soclim_template$DATE = as.Date(soclim_data$`Time (YYYY-MM-DDTHH:MM:SS)`)
    
    soclim_station = unique(soclim_data$Station_bis)
    soclim_station_split = str_split(soclim_station,"_",simplify = T)
    #If the third value is empty, the second value is part of the station name
    #If the third value is not empty, it corresponds to the bottle
    soclim_station = soclim_station_split[,1]
    soclim_station[soclim_station_split[,3]!=""] = paste(soclim_station_split[,1][soclim_station_split[,3]!=""],soclim_station_split[,2][soclim_station_split[,3]!=""],sep="_")
    
    soclim_bottle = soclim_station_split[,2]
    soclim_bottle[soclim_station_split[,3]!=""] = soclim_station_split[,3][soclim_station_split[,3]!=""]
    
    soclim_template$bottle = soclim_bottle
    soclim_template$station = soclim_station

    outputData <- rbind(inputData,soclim_template)   
}

fix_perle_coords <- function(inputData){
  fp_data <- vroom("phytofloat_nick/fpFiles/Data_to_share/ml_datasets/training_perle_boussole.csv") %>% 
    mutate(cruise = case_when(grepl("b",cast_id)~"BOUSSOLE",
                              grepl("P0",cast_id)~"PERLE_0",
                              grepl("P1",cast_id)~"PERLE_1",
                              grepl("P2",cast_id)~"PERLE_2"),
           station = as.numeric(str_extract(cast_id,"\\d{3}"))) 
  
  perle_coords <- fp_data %>% 
    filter(grepl("PERLE",cruise)) %>% 
    dplyr::select(cruise,station,latitude,longitude)
  
  for(i in 1:nrow(perle_coords)){
    currentstation = perle_coords$station[i]
    currentcruise = perle_coords$cruise[i]
    currentLat = as.numeric(perle_coords$latitude[i])
    currentLon = as.numeric(perle_coords$longitude[i])
    
    input_rows = grepl(currentcruise,inputData$cruise) & grepl(currentstation,inputData$station)
    
    print(paste(i,currentcruise,currentstation,sep="-"))
    print(paste("New",currentLon))
    print(paste("Orig",unique(inputData$LON[input_rows])))
    
    inputData$LAT[input_rows] = currentLat
    inputData$LON[input_rows] = currentLon
  }
  return(inputData)
}

pick_cyto_lab <- function(inputData){
  inputData$bact_ml = inputData$bact_ml_ROS
  inputData$virus_ml = inputData$virus_ml_ROS
  inputData$proc_ml = NA
  inputData$syn_ml = NA
  inputData$peuk_ml = NA
  inputData$nano_ml = NA
  inputData$crypto_ml = NA
  
  dataTally <- data.frame(cruise = unique(inputData$cruise),
                          PROC = NA,
                          SYN = NA,
                          PICO = NA,
                          CRYPTO = NA,
                          NANO = NA)
  
  for(i in c("proc","syn","pico","nano","crypto")){
    print(i)
    for(j in unique(inputData$cruise)){
      print(j)
      if(j %in% c("SR2114")){
        next
      }
      rows = which(inputData$cruise == j)
      if(i == "proc"){
        if(sum(is.na(inputData[rows,"proc_ml_MRS"]))>sum(is.na(inputData[rows,"proc_ml_ROS"]))){
          inputData$proc_ml[rows] = unlist(inputData[rows,"proc_ml_ROS"])
          dataTally$PROC[dataTally$cruise==j] = "ROS"
          next
        } 
        
        if(sum(is.na(inputData[rows,"proc_ml_ROS"]))>sum(is.na(inputData[rows,"proc_ml_MRS"]))){
          inputData$proc_ml[rows] = unlist(inputData[rows,"proc_ml_MRS"])
          dataTally$PROC[dataTally$cruise==j] = "MRS"
          next
        }
        
        test_mrs = cor.test(unlist(inputData[rows,"proc_ml_MRS"]),
                            unlist(inputData[rows,"Divinyl_Chlorophyll_a"]))
        test_ros = cor.test(unlist(inputData[rows,"proc_ml_ROS"]),
                            unlist(inputData[rows,"Divinyl_Chlorophyll_a"]))
        
        if(test_mrs$estimate > test_ros$estimate){
          inputData$proc_ml[rows] = unlist(inputData[rows,"proc_ml_MRS"])
          dataTally$PROC[dataTally$cruise==j] = "MRS"
        } else {
          inputData$proc_ml[rows] = unlist(inputData[rows,"proc_ml_ROS"])
          dataTally$PROC[dataTally$cruise==j] = "ROS"
        }
      }
      if(i == "syn"){
        if(sum(is.na(inputData[rows,"syn_ml_MRS"]))>sum(is.na(inputData[rows,"syn_ml_ROS"]))){
          inputData$syn_ml[rows] = unlist(inputData[rows,"syn_ml_ROS"])
          dataTally$SYN[dataTally$cruise==j] = "ROS"
          next
        }
        
        if(sum(is.na(inputData[rows,"syn_ml_MRS"]))<sum(is.na(inputData[rows,"syn_ml_ROS"]))){
          inputData$syn_ml[rows] = unlist(inputData[rows,"syn_ml_MRS"])
          dataTally$SYN[dataTally$cruise==j] = "MRS"
          next
        }
        
        test_mrs = cor.test(unlist(inputData[rows,"syn_ml_MRS"]),
                            unlist(inputData[rows,"Zeaxanthin"]))
        test_ros = cor.test(unlist(inputData[rows,"syn_ml_ROS"]),
                            unlist(inputData[rows,"Zeaxanthin"]))
        
        if(test_mrs$estimate > test_ros$estimate){
          inputData$syn_ml[rows] = unlist(inputData[rows,"syn_ml_MRS"])
          dataTally$SYN[dataTally$cruise==j] = "MRS"
        } else {
          inputData$syn_ml[rows] = unlist(inputData[rows,"syn_ml_ROS"])
          dataTally$SYN[dataTally$cruise==j] = "ROS"
        }
      }
      if(i == "pico"){
        if(sum(is.na(inputData[rows,"pico_ml_MRS"]))>sum(is.na(inputData[rows,"pico_ml_ROS"]))){
          inputData$peuk_ml[rows] = unlist(inputData[rows,"pico_ml_ROS"])
          dataTally$PICO[dataTally$cruise==j] = "ROS"
          next
        }
        
        if(sum(is.na(inputData[rows,"pico_ml_MRS"]))<sum(is.na(inputData[rows,"pico_ml_ROS"]))){
          inputData$peuk_ml[rows] = unlist(inputData[rows,"pico_ml_MRS"])
          dataTally$PICO[dataTally$cruise==j] = "MRS"
          next
        }
        
        test_mrs_19but = cor.test(unlist(inputData[rows,"pico_ml_MRS"]),
                                  unlist(inputData[rows,"19-Butanoyloxyfucoxanthin"]))$estimate
        test_ros_19but = cor.test(unlist(inputData[rows,"pico_ml_ROS"]),
                                  unlist(inputData[rows,"19-Butanoyloxyfucoxanthin"]))$estimate
        
        test_mrs_19hex = cor.test(unlist(inputData[rows,"pico_ml_MRS"]),
                                  unlist(inputData[rows,"19-Hexanoyloxyfucoxanthin"]))$estimate
        test_ros_19hex = cor.test(unlist(inputData[rows,"pico_ml_ROS"]),
                                  unlist(inputData[rows,"19-Hexanoyloxyfucoxanthin"]))$estimate
        
        test_mrs_allo = cor.test(unlist(inputData[rows,"pico_ml_MRS"]),
                                 unlist(inputData[rows,"Alloxanthin"]))$estimate
        test_ros_allo = cor.test(unlist(inputData[rows,"pico_ml_ROS"]),
                                 unlist(inputData[rows,"Alloxanthin"]))$estimate
        
        mrs_estimate = mean(test_mrs_19but,test_mrs_19hex,test_mrs_allo,na.rm=T)
        ros_estimate = mean(test_ros_19but,test_ros_19hex,test_ros_allo,na.rm=T)
        
        if(mrs_estimate > ros_estimate){
          inputData$peuk_ml[rows] = unlist(inputData[rows,"pico_ml_MRS"])
          dataTally$PICO[dataTally$cruise==j] = "MRS"
        } else {
          inputData$peuk_ml[rows] = unlist(inputData[rows,"pico_ml_ROS"])
          dataTally$PICO[dataTally$cruise==j] = "ROS"
        }
      }
      if(i == "nano"){
        if(sum(is.na(inputData[rows,"nano_ml_MRS"]))>sum(is.na(inputData[rows,"nano_ml_ROS"]))){
          inputData$nano_ml[rows] = unlist(inputData[rows,"nano_ml_ROS"])
          dataTally$NANO[dataTally$cruise==j] = "ROS"
          next
        }
        
        if(sum(is.na(inputData[rows,"nano_ml_MRS"]))<sum(is.na(inputData[rows,"nano_ml_ROS"]))){
          inputData$nano_ml[rows] = unlist(inputData[rows,"nano_ml_MRS"])
          dataTally$NANO[dataTally$cruise==j] = "MRS"
          next
        }
        
        test_mrs_fuco = cor.test(unlist(inputData[rows,"nano_ml_MRS"]),
                                 unlist(inputData[rows,"Fucoxanthin"]))$estimate
        test_ros_fuco = cor.test(unlist(inputData[rows,"nano_ml_ROS"]),
                                 unlist(inputData[rows,"Fucoxanthin"]))$estimate
        
        test_mrs_chl = cor.test(unlist(inputData[rows,"nano_ml_MRS"]),
                                unlist(inputData[rows,"Total_Chlorophyll_a"]))$estimate
        test_ros_chl = cor.test(unlist(inputData[rows,"nano_ml_ROS"]),
                                unlist(inputData[rows,"Total_Chlorophyll_a"]))$estimate
        
        mrs_estimate = mean(test_mrs_fuco,test_mrs_chl,na.rm=T)
        ros_estimate = mean(test_ros_fuco,test_ros_chl,na.rm=T)
        
        if(mrs_estimate > ros_estimate){
          inputData$nano_ml[rows] = unlist(inputData[rows,"nano_ml_MRS"])
          dataTally$NANO[dataTally$cruise==j] = "MRS"
        } else {
          inputData$nano_ml[rows] = unlist(inputData[rows,"nano_ml_ROS"])
          dataTally$NANO[dataTally$cruise==j] = "ROS"
        }
      }
      if(i == "crypto"){
        if(all(is.na(inputData[rows,"crypto_ml_MRS"]))&all(is.na(inputData[rows,"crypto_ml_ROS"]))){
          inputData$crypto_ml[rows] = unlist(inputData[rows,"crypto_ml_ROS"])
          dataTally$CRYPTO[dataTally$cruise==j] = NA
          next
        }
        
        if(sum(is.na(inputData[rows,"crypto_ml_MRS"]))>sum(is.na(inputData[rows,"crypto_ml_ROS"]))){
          inputData$crypto_ml[rows] = unlist(inputData[rows,"crypto_ml_ROS"])
          dataTally$CRYPTO[dataTally$cruise==j] = "ROS"
          next
        }
        
        if(sum(is.na(inputData[rows,"crypto_ml_MRS"]))<sum(is.na(inputData[rows,"crypto_ml_ROS"]))){
          inputData$crypto_ml[rows] = unlist(inputData[rows,"crypto_ml_ROS"])
          dataTally$CRYPTO[dataTally$cruise==j] = "MRS"
          next
        }
        
        test_mrs_fuco = cor.test(unlist(inputData[rows,"crypto_ml_MRS"]),
                                 unlist(inputData[rows,"Fucoxanthin"]))$estimate
        test_ros_fuco = cor.test(unlist(inputData[rows,"crypto_ml_ROS"]),
                                 unlist(inputData[rows,"Fucoxanthin"]))$estimate
        
        test_mrs_chl = cor.test(unlist(inputData[rows,"crypto_ml_MRS"]),
                                unlist(inputData[rows,"Total_Chlorophyll_a"]))$estimate
        test_ros_chl = cor.test(unlist(inputData[rows,"crypto_ml_ROS"]),
                                unlist(inputData[rows,"Total_Chlorophyll_a"]))$estimate
        
        mrs_estimate = mean(test_mrs_fuco,test_mrs_chl,na.rm=T)
        ros_estimate = mean(test_ros_fuco,test_ros_chl,na.rm=T)
        
        if(mrs_estimate > ros_estimate){
          inputData$crypto_ml[rows] = unlist(inputData[rows,"crypto_ml_MRS"])
          dataTally$CRYPTO[dataTally$cruise==j] = "MRS"
        } else {
          inputData$crypto_ml[rows] = unlist(inputData[rows,"crypto_ml_MRS"])
          dataTally$CRYPTO[dataTally$cruise==j] = "ROS"
        }
      }
    }
  }
  
  output <- list("pico_adj" = inputData,
                 "tallies" = dataTally)  
  return(inputData)
}

boussoleBiovolumes <- function(bouss_data){
  shapeData <- data.frame(shape = bouss_data$shape,
                          diam_1 = bouss_data$diam_1,
                          height = bouss_data$height,
                          taxon = bouss_data$taxon,
                          c = NA) %>% 
    mutate(c = case_when(taxon == "Chaetoceros spp." ~ 0.74*diam_1,
                         taxon == "Hemiaulus spp." ~ 0.4*diam_1,
                         taxon == "Hemidiscus spp." ~ 0.8*diam_1,
                         taxon == "Odontella spp." ~ 0.5*diam_1,
                         taxon == "Triceratium spp." ~ 0.5*diam_1,
                         taxon == "Asterionellopsis glacialis" ~ 0.75*diam_1,
                         taxon == "Diploneis spp." ~ 0.6*diam_1,
                         taxon == "Entomoneis spp." ~ 0.67*diam_1,
                         taxon == "Gyrosigma spp. - Pleurosigma spp." ~ diam_1,
                         taxon == "Haslea wawrikae" ~ 0.75*diam_1,
                         taxon == "Licmophora spp." ~ 0.75*diam_1,
                         taxon == "Lioloma spp." ~ diam_1,
                         taxon == "Mastogloia spp." ~ 0.75*diam_1,
                         taxon == "Naviculoid" ~ diam_1,
                         taxon == "Pseudo-nitzschia spp." ~ 0.75 * diam_1,
                         taxon == "Thalassionema spp." ~ diam_1,
                         taxon == "Thalassionema spp. nano & small" ~ diam_1,
                         taxon == "Thalassionema spp. large" ~ diam_1,
                         taxon == "Thalassiothrix spp." ~ diam_1,
                         taxon == "Nitzschioid" ~ diam_1,
                         taxon == "Unidentified pennate diatom" ~ diam_1,
                         TRUE ~ NA),
           diam_2 = case_when(taxon == "Dinophysis spp." ~ 0.45*diam_1,
                              taxon == "Phalacroma spp." ~ 0.28*diam_1,
                              taxon == "Amphidinium spp." ~ 0.7*diam_1,
                              taxon == "Akashiwo spp." ~ 0.67*diam_1,
                              taxon == "Cochlodinium spp.-Warnovia spp." ~ 0.8*diam_1,
                              taxon == "Karenia spp." ~ 0.67*diam_1,
                              taxon == "Katodinium spp." ~ 0.5*diam_1,
                              taxon == "Torodinium spp." ~ 0.9*diam_1,
                              taxon == "Gymnodiniales" ~ 0.67*diam_1,
                              taxon == "Pronoctiluca spp." ~ 0.85*diam_1,
                              taxon == "Prorocentrum spp." ~ 0.50*diam_1,
                              taxon == "Prorocentrum gracile" ~ 0.70*diam_1,
                              taxon == "Pyrocystis spp." ~ 0.90*diam_1,
                              TRUE ~ NA),
           hl1 = case_when(taxon == "Asterolampra spp." ~ 0.5 *diam_1,
                           taxon == "Asteromphalus spp." ~ 0.5 *diam_1,
                           taxon == "Bacteriastrum spp." ~ diam_1,
                           taxon == "Coscinodiscus spp." ~ 0.52*diam_1,
                           taxon == "Planktoniella spp." ~ 0.8*diam_1,
                           taxon == "Thalassiosira spp." ~ 0.49*diam_1,
                           taxon == "Unidentified centric diatom" ~ 0.5*diam_1,
                           taxon == "Centric diatom piece with cytoplasm" ~ 0.5*diam_1,
                           TRUE ~ height),
           biovolume = case_when(shape == "sphere" ~ pi/6*diam_1^3,
                                 shape == "sphere*0.5" ~ pi/6*diam_1^3*0.5,
                                 shape == "spheroid" ~ pi/6 * diam_1^2 * height,
                                 shape == "ellipsoid" ~ pi/6*diam_1*diam_2*height,
                                 shape == "cylinder" ~ pi/4 * diam_1 * height,
                                 shape == "cylinder*0.9" ~ pi/4 * diam_1 * height * 0.9,
                                 shape == "cylinder*0.86" ~ pi/4 * diam_1 * height * 0.86,
                                 shape == "elliptic cylinder" ~ pi/4*diam_1*height*c,
                                 shape == "elliptic cylinder*0.65" ~ pi/4*diam_1*height*c*0.65,
                                 shape == "lanceolate cylinder" ~ 2/pi*height*diam_1*c,
                                 shape == "cone" ~ pi/12*diam_1^2 * sqrt(height^2-diam_1^2/4),
                                 shape == "cone*0.5" ~ pi/12*diam_1^2 * sqrt(height^2-diam_1^2/4) * 0.5,
                                 shape == "double cone" ~ pi/12*diam_1^2*height,
                                 shape == "cuboid" ~ height*diam_1*c,
                                 shape == "rhombic prism" ~ height/2*c*diam_1,
                                 shape == "rhombic prism*1.15" ~ height/2*c*diam_1*1.15,
                                 shape == "rhombic prism*0.7" ~ height/2*c*diam_1*0.7,
                                 shape == "triangular prism" ~ diam_1/2*height*c,
                                 shape == "triangular prism (equilateral)" ~ diam_1/2*height*c,
                                 shape == "pyramid" ~ c/3*diam_1*height,
                                 shape == "pyramid*0.9" ~ c/3*diam_1*height*0.9,
                                 shape == "spindle" ~ 2 * pi/15 * diam_1^2*height,
                                 shape == "cone with half sphere" ~ pi/12*diam_1^2*(height+diam_1/2),
                                 shape == "Ceratium girdle diameter / Ceratium spp." ~ 0.32359*diam_1^2.9953,
                                 shape == "Ceratium girdle diameter / C.furca" ~ 2.3038*diam_1^2.532,
                                 shape == "Ceratium girdle diameter / C.fusus" ~ 35.198*diam_1^1.9156,
                                 shape == "Ceratium girdle diameter / C.candelabrum" ~ 0.32359*diam_1^2.9953,
                                 shape == "Ceratium girdle diameter / C.lineatum" ~ 1.2375*diam_1^2.5989,
                                 shape == "Ceratium girdle diameter / C.pentagonum" ~ 0.32359*diam_1^2.9953,
                                 shape == "Ceratium girdle diameter / C.tripos" ~ 0.32359*diam_1^2.9953,
                                 TRUE ~ NA_real_)) %>% 
    dplyr::select(biovolume)
  
  outputData <- cbind(bouss_data,shapeData)
  return(outputData)
}

bottle_matcher<-function(input_cruise,input_station,input_bottles,pig_data,
                         threshold = 2){
  #browser()
  #Copy input_bottles for error checking
  pig_bottles = unique(sort(as.numeric(pig_data$bottle[pig_data$cruise==unique(input_cruise) &
                                                         pig_data$station == unique(input_station)])))
  print(input_bottles)
  print(pig_bottles)
  
  #If all pig_bottles are in input bottles, there are no changes to be made
  #If all input_bottles are in pig_bottles, there are no changes to be made
  #Including both accounts for cases where input_bottles and pig_bottles are 
  #of different lengths
  if(all(input_bottles%in%pig_bottles)|
     all(pig_bottles%in%input_bottles)){
    return(input_bottles)
  }
  #Remove any direct matches to avoid unnecessary renumbering
  bottle_intersect <- intersect(pig_bottles,input_bottles)
  output_bottles <- setdiff(input_bottles,bottle_intersect)
  pig_bottles <- setdiff(pig_bottles,bottle_intersect)
  

  for(i in 1:length(output_bottles)){
    match = abs(pig_bottles - output_bottles[i]) == min(abs(pig_bottles - output_bottles[i])) &
      abs(pig_bottles - output_bottles[i]) <= threshold
    
    if(sum(match)==0){
      next
    } 
    
    output_bottles[i] = pig_bottles[match][1]
    pig_bottles <- pig_bottles[-1]
    
    if(length(pig_bottles)==0){
      return(sort(c(bottle_intersect,output_bottles)))
    }
  }
  return(sort(c(bottle_intersect,output_bottles)))
}
  
get_soca_data <- function(float_data){
  #browser()
  library(progress)
  fileList <- list.files("/Volumes/externalHD/SOCA_LIGHT_WEEKLY_CLIMATOLOGY//",
                         recursive = T, pattern = ".nc", full.names = T)
  
  float_data <- float_data %>% 
    mutate(WEEK = week(DATE),
           WEEK = case_when(WEEK==53~52,
                            TRUE ~ WEEK)) %>% 
    ungroup()
  
  float_data$ISO_01_SOCA = NA
  float_data$ISO_1_SOCA = NA
  
  pb <- progress_bar$new(total = 52)
  for(i in 1:52){
    pb$tick()
    
    soca_file <- rast(fileList[grepl(paste0("_",str_pad(i,width = 2,side = "left",pad = 0),"_"),fileList)])
    soca_file<-soca_file[[grepl("PAR_depth",names(soca_file))]]
    range <- which(float_data$WEEK == i)
    if(length(range)==0){
      next}
    depths <- as.numeric(str_extract(names(soca_file),"\\d+"))
    profiles <- extract(soca_file,float_data[range,] %>% select(LON,LAT))
    profiles <- cbind(float_data[range,] %>% select(LON,LAT),profiles)
    
    
    #x <- unlist(profiles[21,c(2:52)],use.names = F)
    #mld <- profiles[21,"MLD_SIG"]
    
    PAR_columns <- grep("PAR_",colnames(profiles))
    
    float_data$ISO_01_SOCA[range] <- apply(profiles,MARGIN = 1, function(row) find_ez_depth(row[PAR_columns],depths,iso=0.1))
    float_data$ISO_1_SOCA[range] <- apply(profiles,MARGIN = 1, function(row) find_ez_depth(row[PAR_columns],depths,iso=1))
    
  }
  return(float_data)
}
