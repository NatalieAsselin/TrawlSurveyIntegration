##Script to make multi-panel figures of data and results
library(sf)
library(plotrix)

options(scipen = 999) ##this should take out scientific notation 


##set paths

main.fp <- getwd()

fig.path <- file.path(main.fp, "results/figures")
data.path <- file.path(main.fp, "data")
results.path <- file.path(main.fp, "results/tables")

path <- paste0(main.fp, "/programs/")
rdatapath <- paste0(main.fp, "/programs/RData/")

mod.label <- "m15"



##set up a summary table
columns <- c("survey", "mod.survey", "mod.all" )

sum.table <- as.data.frame( matrix(data=NA, nrow =2, ncol=length(columns), byrow=TRUE))
colnames(sum.table )<- columns

##list surveys

sum.table$survey <- c("NS", "RV")

##define best model for each survey
sum.table$mod.survey [sum.table$survey =="NS"] <- "m15"
sum.table$mod.survey [sum.table$survey =="RV"] <- "m6"


sum.table$mod.all <- "m15"

mod.label<- as.character(sum.table$mod.all[1])


##labels for file names #3reset after loading in data files as they include other info. 

##load general values from integrated dataset 

load( file = paste0(rdatapath, "sGSL_", "GeneralValues",   ".rdata")) 
label <- "commercial biomass"

##load models
##NS
load(file = paste0(rdatapath, "sGSL_",  sum.table$mod.survey [sum.table$survey =="NS"] , "_", label,  "_NS.rdata")) ##load model
modNS <- m

##RV
load(file = paste0(rdatapath, "sGSL_",  sum.table$mod.survey [sum.table$survey =="RV"], "_", label,  "_RV.rdata")) ##load model
modRV <- m


##ALL
load(file = paste0(rdatapath, "sGSL_",  sum.table$mod.all[1], "_", label,  "_ALL.rdata")) ##load model
modALL <- m

##labels for file names #3reset after loading in data files as they include other info. 
label <- "commercial biomass"

##bring in data used in individual survey analyses and append to identify as that survey

load(paste0(rdatapath, "/sGSL_commercial biomass_NS.rdata"))

data_NS <- data

load(paste0(rdatapath, "/sGSL_commercial biomass_RV.rdata"))
data_RV <- data

load(paste0(rdatapath, "/sGSL_commercial biomass_ALL.rdata"))
data_ALL <- data

##load  modelled dataset
glf <- read.csv(file = paste0(data.path, "/sGSL_SpatioTemporalModelDataset.csv"))

glf$survey <- ifelse (glf$survey %in% c("NS_Fall", "NS_Neph_Fall", "NS_Neph_Spring", "NS_Spring"), "NS", glf$survey)

glf$density <- (glf$commercial.weight / glf$swept.area) * 1000000


##load in individual survey results
SRVS <- read.csv (paste0(results.path, "/sGSL_2001_2025_1Kres_RV_Predictions_", mod.label, "ALL.csv"))
SRVS$survey <- "SRVS"
SRVS$CV_ratio_log <- log(SRVS$CV_ratio)

NS <- read.csv (paste0(results.path, "/sGSL_2001_2025_1Kres_NS_Predictions_", mod.label, "ALL.csv"))
NS$survey <- "NS"
NS$CV_ratio_log <- log(NS$CV_ratio)


ALL <- read.csv (paste0(results.path, "/sGSL_2001_2025_1Kres_ALL_Predictions_", mod.label, "ALL.csv"))
ALL$survey <- "integrated"




survey <- c("NS", "RV")


load(file = paste0(data.path, "/mapdata.rdata"))

##multi-panel figures of the three surveys

for (i in 1:length(survey)) {
  
  survey[i]
  

  yr.fig  <- if (survey [i] == "NS") {
    c(2001, 2005, 2010, 2015, 2020, 2025)
  }else if (survey [i] == "RV") {
    c(2001, 2005, 2010, 2015, 2020, 2025)

  }else {
    c(2001, 2005, 2010, 2015, 2020, 2025)
  }

  
  width <- 18.2 /2.54
  
  height <- if (survey [i] == "NS") {
   11.2/2.54
  }else if (survey [i] == "RV") {
   11.2/2.54
  }else if (survey [i] == "MI") {
    11.2/2.54
  }else {
    11.2/2.54
  }
  

#png(file = paste0(fig.path, "/sGSL_Multi_Panel_Results_", survey [i], "_", min(yr.fig), "_", max(yr.fig), ".png"), res = 500, units = "in", height = height, width = width)
grDevices::pdf(file = paste0(fig.path, "/sGSL_Multi_Panel_Results_", survey [i], "_", min(yr.fig), "_", max(yr.fig),  ".pdf"),  
               height = height, width = width, pointsize=7,
               compress=TRUE)


m <- kronecker(matrix(c(1:6, 8:13, 15:20, 22:27), ncol = 6, byrow=TRUE), matrix(1, ncol = 5, nrow = 5)) ##larger squares for the maps
n <-kronecker(matrix(c(7, 14, 21, 28), ncol = 1), matrix(1, ncol = 2, nrow = 5)) ##smaller squares for the maps

m <- rbind(0, cbind(0, m, n, 0), 0)
layout(m)
par(mar = c(0, 0, 0, 0))


##set up xlim and ylim

xlim.map <- if (survey[i]=="NS") {
  xlimNS 
}else if (survey[i]=="RV"){
  xlimRV
}

ylim.map <- if (survey[i]=="NS") {
  c(5055,5230)
}else if (survey[i]=="RV"){
ylimRV
}

###annual points

x <- glf [glf$survey ==survey [i],]

for (j in 1:length(yr.fig)) {

  y <- x [x$year == yr.fig [j],  ]
  

plot(xlim.map, ylim.map, type = "n", xlab = "", ylab = "", 
     xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n")
rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = "white")
plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey40" , main="", add=TRUE)



scale = 0.02    #play with scale for size of points here
index <- y$density == 0

points(y$X [index], y$Y[index], pch = 4, cex = 0.3, lwd = 0.5)  #zero points

col_circles <- grDevices::adjustcolor("black", alpha = 0.50)
points(y$X[!index], y$Y[!index], pch = 1, cex = scale*sqrt(y$density[!index]), col=col_circles)  #non-zero points adjusted to scale

v <- c(0, 500, 2500, 5000, 15000, 30000)  #vector of the number per hectare to identify in legend. keep same number of categories


# Display survey year:  top right    for NS and RV, bottom right for MI

bg <- grDevices::adjustcolor("white", alpha = 0.75)
  

if (survey[i]=="NS") {
  # text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
  #      0.9 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
  #      yr.fig [j], cex = 2, pos = 2)
  
  plotrix::boxed.labels(0.75*(xlim.map[2]-xlim.map[1])+xlim.map[1],
                        0.9 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
                        yr.fig [j], cex = 2, col="black", bg= bg, xpad=1.1, ypad=1.1, border=NA)
  
}else if (survey[i]=="RV"){
  plotrix::boxed.labels(0.22*(xlim.map[2]-xlim.map[1])+xlim.map[1],
       0.9 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
       yr.fig [j], cex = 2, col="black", bg= bg, xpad=1.1, ypad=1.1, border=NA)
}else if (survey[i]=="MI"){
  text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
       0.2 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
       yr.fig [j], cex = 2, pos = 2)
}


##add label with number of sets

nsets <- paste0("n = ", nrow(y))

if (survey[i]=="NS") {
  text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
       0.75 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
       nsets , cex = 1.5, pos = 2)
}else if (survey[i]=="RV"){
  text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
       0.92 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
       nsets , cex =1.5, pos = 2)
}else if (survey[i]=="MI"){
      text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
       0.13 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
       nsets , cex = 1.5, pos = 2)
}




##add probability of occurence 

p <- round((sum(y$commercial.weight > 0) )/ length(y$commercial.weight), 2)

p.occ = bquote(italic(P) == .(format(p, digits = 2)))##make label with italics for probability of occurrence



if (survey[i]=="NS") {
  text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
       0.65 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
       p.occ , cex = 1.5, pos = 2)
}else if (survey[i]=="RV"){
  text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
       0.82 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
       p.occ , cex =1.5, pos = 2)
}else if (survey[i]=="MI"){
  text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
       0.06 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
       p.occ , cex = 1.5, pos = 2)
}


box(col = "grey50")

}

##legend for points

leg_title <- expression(Kg/km^{2}) 
plot.new() 

vlabels <- format(v, big.mark = ",", scientific = FALSE)

legend("center",
       legend = vlabels,   #use vector v for legend
       pch = c(4, 1, 1, 1, 1, 1),  #symbols to use for the numbers (0, 1, 5, 25, 100)
       pt.cex = c(0.5, scale*sqrt(v[2:6])),  #size of the symbols with adjustment with scale for non-zero values
       bg = "white",     #background color of the legend
       bty="n",
       ncol=1,
       x.intersp = 1.7,
        y.intersp= c(0.9, 1.5, 1.5, 1.5, 1.5, 1.5) ,
      title = leg_title,
       cex=1)



box(col = "grey50")

###predictions 

##color scheme for survey predictions
cols <- colorRampPalette(c("blue4", "blue", "mediumturquoise", "yellow", "orange", "red", "firebrick4"))


breaks <- c(0, 10,  50, 100, 500, 1000, 5000, 10000, 25000, 50000, 100000)



x <- if (survey[i]=="NS") {
  NS 
}else if (survey[i]=="RV"){
  SRVS
}else if (survey[i]=="MI"){
  MI
}

###prediction from integrated survey model

for (j in 1:length(yr.fig)) {
  
  y <- x [x$year == yr.fig [j],  ]

  # Square out predictions: 
  zz <- if (survey[i]=="NS") {
    y$pred_modNS 
  }else if (survey[i]=="RV"){
    y$pred_modRV 
  }
  
  
  xgrid <- unique(y$X)
  ygrid <- unique(y$Y)
  dim(zz) <- c(length(xgrid), length(ygrid))
  

  
  # Plot map:

  plot(xlim.map, ylim.map, type = "n", xlab = "", ylab = "", 
       xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n")
  
  rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = "white")
  
  image(xgrid, ygrid, zz, col = cols(length(breaks)-1), 
        
        xaxt = "n", yaxt = "n", breaks = breaks, 
        xlim = xlim.map, ylim = ylim.map, add = TRUE)
  
   plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey15" , main="", add=TRUE)
   box(col = "grey50")
}

##legend for points

leg_title<- expression(Kg/km^{2}) 
plot.new() 

leg.breaks <- format(breaks, big.mark = ",", scientific = FALSE)
legend("center", legend = leg.breaks, pch = 22, pt.bg = cols(length(breaks)), 
       bty="n", pt.cex = 2, pt.lwd = 0.5, cex = 1, title =  leg_title,
       y.intersp= c(0.9, 0.9, 0.9, 0.9, 0.9, 0.9) )

box(col = "grey50")


###prediction from integrated survey model


for (j in 1:length(yr.fig)) {
  
  y <- x [x$year == yr.fig [j],  ]
  
  # Square out predictions: 
  zz <-  y$pred_modALL 
  xgrid <- unique(y$X)
  ygrid <- unique(y$Y)
  dim(zz) <- c(length(xgrid), length(ygrid))
  
  
  # Plot map:
  plot(xlim.map, ylim.map, type = "n", xlab = "", ylab = "", 
       xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n")
  rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = "white")
  
  image(xgrid, ygrid, zz, col = cols(length(breaks)-1), 
        
        xaxt = "n", yaxt = "n", breaks = breaks, 
        xlim = xlim.map, ylim = ylim.map, add = TRUE)
  
  plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey15" , main="", add=TRUE)
  box(col = "grey50")
}

##legend for points

leg_title<- expression(Kg/km^{2}) 
plot.new() 

leg.breaks <- format(breaks, big.mark = ",", scientific = FALSE)
legend("center", legend = leg.breaks, pch = 22, pt.bg = cols(length(breaks)), 
       bty="n", pt.cex = 2, pt.lwd = 0.5, cex = 1, title =  leg_title,
       y.intersp= c(0.9, 0.9, 0.9, 0.9, 0.9, 0.9) )

box(col = "grey50")
##CV ratio of integrated vs single survey model


for (j in 1:length(yr.fig)) {
  
  y <- x [x$year == yr.fig [j],  ]
  
  cols <-  colorRampPalette(c( "blue", "white", "red"))
# y$CV_ratio_map <- ifelse(y$CV_ratio>2, 2, y$CV_ratio)
  y$CV_ratio_log_map <- y$CV_ratio_log 
    
  y$CV_ratio_log_map <- ifelse(y$CV_ratio_log_map <= -1, -1 ,y$CV_ratio_log_map)
  y$CV_ratio_log_map <- ifelse(y$CV_ratio_log_map >= 1, 1, y$CV_ratio_log_map)

  
  breaks <-seq(from = -1, to = 1, by= 0.001)
  leg.breaks <- seq(from = -1, to = 1, by= 0.2)
 
  # leg.breaks.label <- c(seq(from = 0, to = 1.8, by= 0.2), expression(Value %>=% 2))

  
  # Square out predictions: 
  zz <-  y$CV_ratio_log_map
  xgrid <- unique(y$X)
  ygrid <- unique(y$Y)
  dim(zz) <- c(length(xgrid), length(ygrid))
  
# Plot map:
  plot(xlim.map, ylim.map, type = "n", xlab = "", ylab = "", 
       xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n")
  rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = "white")
  
  image(xgrid, ygrid, zz, col = cols(length(breaks)-1), 
        
        xaxt = "n", yaxt = "n", breaks = breaks, 
        xlim = xlim.map, ylim = ylim.map, add = TRUE)
  
  plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey15" , main="", add=TRUE)
  
  
  plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey15" , main="", add=TRUE)
  

  box(col = "grey50")
  

  
  }

##legend for points

leg_title<- "Log CV ratio"
plot.new() 
legend("center", legend =  c(expression(""<="-1"),seq(from = -0.8, to = 0.8, by= 0.2), expression("">="1") ), pch = 22, pt.bg = cols(length(leg.breaks)),
   bty="n",pt.cex = 2, pt.lwd = 0.5, cex = 1, title =  leg_title,
   y.intersp= c(0.9, 0.9, 0.9, 0.9, 0.9, 0.9) )



box(col = "grey50")

dev.off()
}

#density check

x <- rev(sort(ALL$pred_modALL))[1:100]

y <- rev(sort(NS$pred_modALL ))[1:100]


##Multi-panel figure

##integrated survey model resuls. 


{
 yr.fig  <- c(2001, 2005, 2010, 2015, 2020, 2025)
  

  
  width <- 18.2/2.54

  height <- 11.2/2.54
  
  
 # png(file = paste0(fig.path, "/sGSL_Multi_Panel_Results_", "ALL", "_", min(yr.fig), "_", max(yr.fig), ".png"), res = 500, units = "in", height = height, width = width)
  
  grDevices::pdf(file = paste0(fig.path, "/sGSL_Multi_Panel_Results_", "ALL", "_", min(yr.fig), "_", max(yr.fig), ".pdf"),  height = height, width = width, pointsize=7)
  
  
  m <- kronecker(matrix(c(1:6, 8:13, 15:20, 22:27), ncol = 6, byrow=TRUE), matrix(1, ncol = 5, nrow = 5)) ##larger squares for the maps
  n <-kronecker(matrix(c(7, 14, 21, 28), ncol = 1), matrix(1, ncol = 2, nrow = 5)) ##smaller squares for the legends
  
  m <- rbind(0, cbind(0, m, n, 0), 0)
  layout(m)
  par(mar = c(0, 0, 0, 0))
  
  
  ##set up xlim and ylim
  
  xlim.map <-  xlimRV
 
  
  ylim.map <-  ylimRV

  
  ###all points
  
  x <- glf 
  
  for (j in 1:length(yr.fig)) {
    
    y <- x [x$year == yr.fig [j],  ]
    
    
    plot(xlim.map, ylim.map, type = "n", xlab = "", ylab = "", 
         xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n")
    rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = "white")
    plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey40" , main="", add=TRUE)
    

    
    scale = 0.02    #play with scale for size of points here
    index <- y$density == 0
    
    points(y$X [index], y$Y[index], pch = 4, cex = 0.3, lwd = 0.5)  #zero points

    col_circles <- grDevices::adjustcolor("black", alpha = 0.50)
    points(y$X[!index], y$Y[!index], pch = 1, cex = scale*sqrt(y$density[!index]), col=col_circles)  #non-zero points adjusted to scale
    
    
    
    v <- c(0, 500, 2500, 5000, 15000, 30000)  #vector of the kg/km2 to identify in legend. keep same number of categories
    
    
    # Display survey year:  top right    for NS and RV, bottom right for MI
    
    

    plotrix::boxed.labels(0.22*(xlim.map[2]-xlim.map[1])+xlim.map[1],
           0.9 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
           yr.fig [j], cex = 2,  col="black", bg= bg, xpad=1.1, ypad=1.1, border=NA)
    


    
    
    ##add label with number of sets
    
    nsets <- paste0("n = ", nrow(y))

      text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
           0.92 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
           nsets , cex =1.5, pos = 2)

      ##add probability of occurence 
      
      p <- round((sum(y$commercial.weight > 0) )/ length(y$commercial.weight), 2)
      
      p.occ = bquote(italic(P) == .(format(p, digits = 2)))##make label with italics for probability of occurrence

      
      
      text(0.98*(xlim.map[2]-xlim.map[1])+xlim.map[1],
           0.82 * (ylim.map[2]-ylim.map[1]) + ylim.map [1],
           p.occ , cex =1.5, pos = 2)
      
      
    box(col = "grey50")
    
  }
  

  
  ##legend for points
  
  leg_title <- expression(Kg/km^{2}) 
  plot.new() 
  
  leg.v <- format(v, big.mark = ",", scientific = FALSE)
  
  legend("center",
         legend = leg.v,   #use vector v for legend
         pch = c(4, 1, 1, 1, 1, 1),  #symbols to use for the numbers (0, 1, 5, 25, 100)
         pt.cex = c(0.5, scale*sqrt(v[2:6])),  #size of the symbols with adjustment with scale for non-zero values
         bg = "white",     #background color of the legend
         bty="n",
         ncol=1,
 
         x.intersp = 1.8,

        y.intersp= c(0.9, 1.5, 1.5, 1.5, 1.5, 1.5) ,
    
         title = leg_title,
         cex=1)
  
  box(col = "grey50")
  
  ###predictions 
  
  ##color scheme for survey predictions
  cols <- colorRampPalette(c("blue4", "blue", "mediumturquoise", "yellow", "orange", "red", "firebrick4"))

  
  

breaks <- c(0, 10,  50, 100, 500, 1000, 5000, 10000, 25000, 50000, 100000)
  

  
  x <- ALL
  
  ###prediction from integrated survey model
  
  for (j in 1:length(yr.fig)) {
    
    y <- x [x$year == yr.fig [j],  ]
    
    # Square out predictions: 
    zz <- y$pred_modALL 
    
    xgrid <- unique(y$X)
    ygrid <- unique(y$Y)
    dim(zz) <- c(length(xgrid), length(ygrid))
    
    
    # Plot map:
    plot(xlim.map, ylim.map, type = "n", xlab = "", ylab = "", 
         xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n")
    rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = "white")
    
    image(xgrid, ygrid, zz, col = cols(length(breaks)-1), 
          
          xaxt = "n", yaxt = "n", breaks = breaks, 
          xlim = xlim.map, ylim = ylim.map, add = TRUE)

  
    
    plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey15" , main="", add=TRUE)
    box(col = "grey50")
  }
  
  ##legend for points
  
  leg.breaks <- format(breaks, big.mark = ",", scientific = FALSE)
  
  leg_title<- expression(Kg/km^{2}) 
  plot.new() 
  legend("center", legend = leg.breaks, pch = 22, pt.bg = cols(length(breaks)), 
         bty="n", pt.cex = 2, pt.lwd = 0.5, cex = 1, title =  leg_title,
         y.intersp= c(0.9, 0.9, 0.9, 0.9, 0.9, 0.9) )
  
  box(col = "grey50")
 
  
   ###SE from integrated survey model
  
 breaks <- c(0, 10,  50, 100, 500, 1000, 5000, 10000, 25000, 50000, 100000)

  
  for (j in 1:length(yr.fig)) {
    
    y <- x [x$year == yr.fig [j],  ]
    
    # Square out predictions: 
    zz <-  y$pred_SE_modALL
    xgrid <- unique(y$X)
    ygrid <- unique(y$Y)
    dim(zz) <- c(length(xgrid), length(ygrid))
    
    
    # Plot map:
    plot(xlim.map, ylim.map, type = "n", xlab = "", ylab = "", 
         xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n")
    rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = "white")
    
    image(xgrid, ygrid, zz, col = cols(length(breaks)-1), 
          
          xaxt = "n", yaxt = "n", breaks = breaks, 
          xlim = xlim.map, ylim = ylim.map, add = TRUE)
    
   
    plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey15" , main="", add=TRUE)
    box(col = "grey50")
  }
  
  ##legend for points
 
 leg.breaks <- format(breaks, big.mark = ",", scientific = FALSE) 
 
  leg_title<- expression(Kg/km^{2}) 
  plot.new() 
  legend("center", legend = leg.breaks, pch = 22, pt.bg = cols(length(breaks)), 
         bty="n", pt.cex = 2, pt.lwd = 0.5, cex = 1, title =  leg_title,
         y.intersp= c(0.9, 0.9, 0.9, 0.9, 0.9, 0.9) )
  
  box(col = "grey50")

  
  ##CV from integrated survey
  
  breaks <- c(0, 0.1,  0.2, 0.3, 0.4, 0.5 , 0.75, 1,2,5)
  
  for (j in 1:length(yr.fig)) {
    
    y <- x [x$year == yr.fig [j],  ]
    

    # Square out predictions: 
    zz <-  y$pred_CV_modALL
    xgrid <- unique(y$X)
    ygrid <- unique(y$Y)
    dim(zz) <- c(length(xgrid), length(ygrid))
    
    # Plot map:
    plot(xlim.map, ylim.map, type = "n", xlab = "", ylab = "", 
         xaxs = "i", yaxs = "i", xaxt = "n", yaxt = "n")
    rect(par("usr")[1],par("usr")[3],par("usr")[2],par("usr")[4],col = "white")
    

    image(xgrid, ygrid, zz, col = cols(length(breaks)-1), 
          xaxt = "n", yaxt = "n", breaks = breaks, 
          xlim = xlim.map, ylim = ylim.map, add = TRUE)
    
    
    ##block out areas of very low density
    y$mask <- ifelse(y$pred_modALL > 10, NA, 1 )

    zz <- y$mask
    xgrid <- unique(y$X)
    ygrid <- unique(y$Y)
    dim(zz) <- c(length(xgrid), length(ygrid))

    image(xgrid, ygrid, zz, col = "grey90",
          xaxt = "n", yaxt = "n",
          xlim = xlim.map, ylim = ylim.map, add = TRUE)

    plot(map_data[1],xlim=xlim.map, ylim=ylim.map, col= "grey75", border="grey15" , main="", add=TRUE)
    
    box(col = "grey50")
    
    
    
  }
  
  ##legend for points
  
  leg_title<- "CV"
  plot.new() 

  
  leg.cat <-c( breaks [c(1:(length(breaks))-1)], expression("">="5"))
  
  legend("center", legend = leg.cat, pch = 22, pt.bg = cols(length(breaks)),
         bty="n",pt.cex = 2, pt.lwd = 0.5, cex = 1, title =  leg_title,
         y.intersp= c(0.9, 0.9, 0.9, 0.9, 0.9, 0.9) )
  
  
  
  box(col = "grey50")
  
  dev.off()
}

