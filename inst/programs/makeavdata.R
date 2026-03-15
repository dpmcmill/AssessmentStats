library(arrow)
library(AssessmentStats)

parcel <- read_parquet("./cookdata/CookCountyDataPortal/parcel.parquet")
parcel <- parcel[,c("pin10","longitude","latitude","geoid10","municipality","township")]
basedata <- read_parquet("./cookdata/data/cookdata.parquet")

makedata <- function(year,township,city,use=TRUE){
  sampvar <- basedata$class%in%c(200,202:212,234,278,295,299)&basedata$year%in%year &
    basedata$parcel_count==1&basedata$price>=10000&basedata$price<=10000000 & basedata$totval>0 &
    basedata$price==basedata$net_price & basedata$deed%in%c("Warranty","Trustee")
  data <- basedata[sampvar,c("pin","class","month","price","puse","use_current","year","totval")]
  if (use==TRUE){data <- data[data$use_current%in%c("Apartment (6 or less)","Residence"),]}
  data <- data[!duplicated(paste(data$pin,data$year)),]
  data$pin10 <- substr(data$pin,1,10)
  data <- merge(data,parcel,by="pin10")
  if (!missing(township)){data <- data[data$township==township,]}
  if (!missing(city)){data <- data[data$municipality==city,]}
  data$pin <- NULL
  names(data) <- gsub("totval","av",names(data))
  data <- data[,sort(names(data))]
  return(data)
}
data <- makedata(2014,township="Evanston",city="Evanston")
table(data$year)
table(data$puse,data$year)
table(data$use_current,data$year)
table(data$municipality)
avstats(data$av,data$price)

library(foreign)
pindex <- read.dta("./cookdata/data/pindex.dta")
pindex <- pindex[,c("year","month","repclass2")]
names(pindex)[3] = "pindex"
pbase <- pindex$pindex[pindex$year==2013&pindex$month==1]
pindex$pindex <- pindex$pindex/pbase
data <- merge(data,pindex,by=c("year","month"))
data$rprice <- data$price/data$pindex

pbase
data <- data[,c("av","class","geoid10","latitude","longitude","price","pindex","rprice")]
summary(data)
fit <- trimvar(data$av/data$rprice)
fit$qvect
c(fit$lo,fit$hi,fit$nlo,fit$nhi)
data <- data[fit$trimobs==F,]

avstats(data$av,data$price)
avstats(data$av,data$rprice)
data$ratio <- data$av/data$rprice
plot(log(data$rprice),data$ratio,xlab="Real Sale Price ($2013)",ylab="Assessment Ratio")
hist(data$ratio,nclass=75,xlab="Assessment Ratio",main="")
abline(v=0.10,col="red",lwd=3)

avdata <- data
names(avdata)[3] = "ctract"
save(avdata,file="./rpackages/AssessmentStats/data/avdata.rda")



