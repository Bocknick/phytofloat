fileList <- list.files("/Users/nicholasbock/Projects/phytofloat/microscopy/data",pattern=".xlsx")
fileList <- fileList[!grepl("[$]",fileList)]

#####MEIO#####
meioData <- readxl::read_excel("/Users/nicholasbock/Projects/phytofloat/microscopy/data/MEIO_MICRO.xlsx",sheet=2,skip=1) %>% 
  gather(station, abundance, "EDM02-N13":"EDM39-N11") %>% 
  mutate(cruise = "MEIO")
