library(mgcv)


## everything below is based on the main file path set here
main.fp <- getwd()

fig.path <- file.path(main.fp, "results/figures")
data.path <- file.path(main.fp, "data")
results.path <- file.path(main.fp, "results/tables")

path <- paste0(main.fp, "/programs/")
rdatapath <- paste0(main.fp, "/programs/RData/")

mod.label <- "m15"



##load in individual survey files
SRVS <- read.csv (paste0(results.path, "/sGSL_2001_2025_1Kres_RV_Predictions_", mod.label,"ALL.csv"))
SRVS$survey <- "SRVS"

SRVS <- SRVS[!is.na(SRVS$SE_ratio),]

NS <- read.csv (paste0(results.path, "/sGSL_2001_2025_1Kres_NS_Predictions_", mod.label,"ALL.csv"))
NS$survey <- "NS"

NS <- NS[!is.na(NS$SE_ratio),]

mean(SRVS$pred_SE_modRV, na.rm=TRUE)
mean(SRVS$pred_SE_modALL, na.rm=TRUE)

mean(NS$pred_SE_modNS, na.rm=TRUE)
mean(NS$pred_SE_modALL, na.rm=TRUE)



plot(SRVS$depth, SRVS$CV_ratio, ylim=c(0,10))
plot(NS$depth, NS$SE_ratio)


###gamm



label<- c("SRVS", "NSS")
### three panel figure of CV ratio for SRVS, NS and MI

width <- 8.84/2.54

#height <- 10/2.54
height <- 7/2.54

xlim <- c(0,100)


#png(file = paste0(fig.path, "/sGSL_CVRatios", mod.label, ".png"), res = 500, units = "in", height = height, width = width)

grDevices::tiff(file = paste0(fig.path, "/sGSL_CVRatios", mod.label,  ".tiff"),  height = height, width = width, units="in",  res=600)


m <- kronecker(matrix(c(1:2), ncol = 1, byrow=TRUE), matrix(1, ncol = 10, nrow = 10)) 

#m <- rbind(0, cbind(0, m,  0), 0)
m <- rbind(0, cbind(0, m,0),0)
layout(m)
par(mar = c(2.5, 2, 0, 0))


for (i in 1:length(label) ){

data <- if (label[i] == "SRVS") {
  SRVS
}else if  (label[i] == "NSS"){
  NS
}

data$log.cvratio <- log(data$CV_ratio)

## determine percentage of biomass in grid points with <10kg/km2

a <- data[data$pred_modALL < 10, ]
  
if (nrow(a)>0){ ##throws up error for MI as no rows predicted to have less than 10 kg/km2

by1 <- a$year

a2 <- aggregate (a$pred_modALL, by=list (by1), sum)

by1 <- data$year

colnames(a2) <- c("year", "Biomass_lessThan10kg_kg")

a3 <- aggregate (data$pred_modALL, by=list (by1), sum)

colnames(a3) <- c("year", "TotalBiomass_kg")

a4 <- merge(a2, a3)

a4$perc_low_dens <- (a4$Biomass_lessThan10kg_kg/a4$TotalBiomass_kg) *100

print(label[i])
print(max(a4$perc_low_dens))
}



a <- gam(log.cvratio ~ s(depth, k=3), data = data, family = gaussian) ##logging or the SRVS one is no good due to high values

dn <- expand.grid(depth = seq(round(min(data$depth),0), round(max(data$depth),0),  by = 0.01))

res2  = predict(a, newdata = dn, se.fit=TRUE, type="response")



results <- data.frame(mean = (res2$fit),
                      lower.ci = ((res2$fit) - 1.96 * (res2$se.fit)),
                      upper.ci = ((res2$fit) + 1.96 * (res2$se.fit)))


results <- cbind(dn, results)


results$col <- ifelse(results$mean >= 0, "red", "blue")



##symmetrical y axis
ylim3 <- c( -max(c(abs(floor(min(data$log.cvratio))), abs(ceiling(max(data$log.cvratio))))), max(c(abs(floor(min(data$log.cvratio))), abs(ceiling(max(data$log.cvratio))))))

###graph of cv ratio to depth


plot(xlim, ylim3, type = "n", xlab = "", ylab = "", xaxs = "i", yaxs = "i", xaxt="n", axes = FALSE)
grid()


cols <- grDevices::adjustcolor(c("grey50"), alpha = 0.1)

points( data$depth, data$log.cvratio, pch=20,col = cols , cex=0.1)

axis(2, las=2, cex.axis=0.75) ##las=2 makes horizontal labels


points( results$depth, results$mean, pch=20,col = results$col , cex=0.4) ##plotting line as points to change colors based on position


lines(c(0, xlim[2]),c(0,0), col="grey20", lwd=1.5, lty=2)

text(0.01*(xlim[2]-xlim[1])+xlim[1],
     0.85 * (ylim3[2]-ylim3[1]) + ylim3 [1],
     label[i], cex = 1.5, pos = 4)


 if (i==2) {

   
   ax.lab <- sequence(nvec=11, from=xlim[1], to=xlim[2], by=10)
   par(mgp = c(3, 0.5, 0)) 
   axis(1, labels=ax.lab,at=ax.lab, cex.axis=0.75)
 }

box(col="grey50")


}



mtext("Log CV ratio", 2, -2.15, cex = 1, outer=TRUE)

mtext("Depth (m)", 1, -1.25, cex = 1, outer=TRUE)




dev.off()


