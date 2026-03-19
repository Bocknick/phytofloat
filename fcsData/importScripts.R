getCytoData <- function(){
  fileList_cyto <- list.files(recursive = T,
                              full.names = T, pattern = ".csv|.xlsx")
  fileList_cyto <- fileList_cyto[!grepl("beads",fileList_cyto,ignore.case = T)]
  fileList_cyto <- fileList_cyto[!grepl("~",fileList_cyto,ignore.case = T)]
  
  
  outputData_cyto <- data.frame()
  #test<-data.frame(table(dataMeta$NEW_COLS))
  for(i in 1:length(fileList_cyto)){
    print(fileList[i])
    
    if(grepl(".xlsx",fileList[i])){
      inputTemp<-readxl::read_excel(fileList_cyto[i],sheet = 1)
    }
    if(grepl(".csv",fileList[i])){
      inputTemp<-vroom(fileList_cyto[i],show_col_types = F)
    }
    
    inputTemp <- inputTemp[-1,]
    inputTemp <- inputTemp %>% dplyr::select(lab,cruise,station,bottle_merge,depth_bin,replicate,proc_ml,syn_ml,pico_ml,nano_ml)
    outputData_cyto <- rbind(outputData_cyto,inputTemp)
  }
  outputData_cyto[,8:11] <- apply(outputData_cyto[,8:11],2, function(x) round(as.numeric(x),2))
  return(outputData)
}