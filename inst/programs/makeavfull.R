library(mapcook)
library(AssessmentStats)
library(arrow)
cmap <- readshp(system.file("maps","ctracts.geojson",package="mapcook"))

pclass <- unique(avdata$class)
avfull <- read_parquet("./cookdata/CookCountyDataPortal/avfull.parquet")
avfull <- avfull[avfull$class2013%in%pclass,c("pin","av2013","class2013")]
names(avfull) <- c("pin","av","class")
avfull$pin10 <- substr(avfull$pin,1,10)

parcel <- read_parquet("./cookdata/CookCountyDataPortal/parcel.parquet")
parcel <- parcel[!duplicated(parcel$pin10),]
dim(avfull)
avfull <- merge(avfull,parcel,by="pin10")
dim(avfull)
avfull <- avfull[avfull$geoid10%in%unique(avdata$ctract),]
names(avfull) <- gsub("geoid10","ctract",names(avfull))
vnames <- c("av","class","ctract","latitude","longitude")
avfull <- avfull[,vnames]

cmap <- cmap[cmap$geoid10%in%unique(avdata$ctract),]
avdata$wgt1 <- ipweights(avdata$ctract,avfull$ctract,discrete=TRUE)
avdata$wgt2 <- ipweights(avdata$class,avfull$class,discrete=TRUE)
avdata$wgt3 <- ipweights(avdata$av,avfull$av,discrete=FALSE)
fit <- aggregate(avdata$wgt1,by=list(avdata$ctract),"mean")
mapplot(cmap,"geoid10",fit,legloc="bottomleft")
round(avstats(avdata$av,avdata$price),5)
round(avstats(avdata$av,avdata$price,weights=avdata$wgt1),5)
round(avstats(avdata$av,avdata$price,weights=avdata$wgt2),5)
round(avstats(avdata$av,avdata$price,weights=avdata$wgt3),5)

save(avfull,file="./rpackages/AssessmentStats/data/avfull.rda",compress="xz")



