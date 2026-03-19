library(vroom)
library(tidyverse)

columnFixer <- function(inputData){
  desiredColumns <- c("lab","cruise","station","bottle",
                      "bottle_pig","replicate","depth_bin",
                      "proc_ml","proc_fsc","proc_ssc","proc_chl",
                      "syn_ml","syn_fsc","syn_ssc","syn_chl",
                      "pico_ml","pico_fsc","pico_ssc","pico_chl",
                      "nano_ml","nano_fsc","nano_ssc","nano_chl",
                      "bact_ml","hna_per")
  tempData <- inputData[-1,]
  
  tempData <- tempData %>% 
    filter(!is.na(lab)) %>% 
    dplyr::select(any_of(desiredColumns))
  
  missingCols <- desiredColumns[!desiredColumns %in% colnames(tempData)]
  placeholders <- as.data.frame(matrix(ncol = length(missingCols),
                                       nrow = nrow(tempData)))
  colnames(placeholders) <- missingCols
  outputData <- cbind(tempData,placeholders)
  
  return(outputData)
}

beadsJoiner <- function(inputData,cruise,lab){

  if(any(grepl(cruise,c("BOUSSOLE","TONGA","PERLE0","PERLE1","PERLE2")))){
    return(inputData %>% mutate(bead_size = NA))
  }
  
  beadsFileList <- list.files("phytofloat/fcsData/",recursive = T,pattern="BEADS.csv",full.names = T)
  if(lab == "ROS"){
    beadsFile <- vroom(beadsFileList[grepl(cruise,beadsFileList)&grepl(lab,beadsFileList)]) %>% 
      select(lab,cruise,station,bottle,protocol,replicate,bead_size,beads_count,beads_ul,beads_ssc,beads_fsc,beads_chl) %>% 
      filter(!is.na(station)) %>% 
      pivot_wider(names_from = "protocol",
                  values_from = c("beads_ssc","beads_fsc","beads_chl")) %>% 
      merge(inputData, by = c("cruise","lab","station","bottle","replicate"))
    
    numericCols <- grep("proc|syn|pico|nano|bact|hna|beads",colnames(beadsFile))
    beadsFile[,numericCols] = apply(beadsFile[,numericCols],MARGIN = 2,FUN = as.numeric)
    
    beadsFile <- beadsFile %>% 
      mutate(proc_fsc = proc_fsc/beads_fsc_phyto,
             syn_fsc = syn_fsc/beads_fsc_phyto,
             pico_fsc = pico_fsc/beads_fsc_phyto,
             nano_fsc = nano_fsc/beads_fsc_phyto,
             proc_ssc = proc_ssc/beads_ssc_phyto,
             syn_ssc = syn_ssc/beads_ssc_phyto,
             pico_ssc = pico_ssc/beads_ssc_phyto,
             nano_ssc = nano_ssc/beads_ssc_phyto,
             proc_chl = proc_chl/beads_chl_phyto,
             syn_chl = syn_chl/beads_chl_phyto,
             pico_chl = pico_chl/beads_chl_phyto,
             nano_chl = nano_chl/beads_chl_phyto) %>% 
      dplyr::select(-contains("beads")) %>% 
      group_by(cruise,lab,station,bottle,bottle_pig,replicate,depth_bin) %>% 
      dplyr::select(-any_of(c("sample","protocolNo"))) %>% 
      summarize_all(mean,na.rm=T)
      
      return(beadsFile)
  } else{return(inputData %>% mutate(bead_size = NA))}
}

getCytoData <- function(){
  cytoFiles <- list.files("phytofloat/fcsData/",recursive = T,pattern="CYTO.csv",full.names = T)
  cytoFiles_short <- list.files("phytofloat/fcsData/",recursive = T,pattern="CYTO.csv")
  cruises <- c("BOUSSOLE","CE22009","DARKEDGE","MEIO","OISO","PERLE0","PERLE1","PERLE2","TONGA")
  outputFile <- data.frame()
  
  for(i in 1:length(cytoFiles)){
    print(i)
    cytoFile <- vroom(cytoFiles[i],show_col_types = F)
    currentCruise <- str_split(cytoFiles_short[i],"/",simplify=T)[1,1]
    currentLab <- "ROS"
    if(grepl("MRS",cytoFiles_short[i])){currentLab <- "MRS"}
    cytoFile <- columnFixer(inputData=cytoFile)
    cytoFile <- beadsJoiner(inputData=cytoFile,
                            cruise=currentCruise,
                            lab=currentLab)
    outputFile <- rbind(outputFile,cytoFile)
    colnames(outputFile)[which(!colnames(outputFile) %in% colnames(cytoFile))]
  }
  
  numericCols <- grep("proc|syn|pico|nano|bact|hna|beads",colnames(outputFile))
  outputFile[,numericCols] = apply(outputFile[,numericCols],MARGIN = 2,FUN = as.numeric)
  
  data.table::fwrite(outputFile,
                     "phytofloat/fcsData/totalFCS.csv")
  
  return(outputFile)
}
