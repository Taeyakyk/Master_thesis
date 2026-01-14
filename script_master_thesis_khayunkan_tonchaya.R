require(dplyr)
require(vegan)
require(readxl)
require(divDyn)
require(chronosphere)
require(rgplates)
require(tidyr)
require(sf)
require(rgl)
require(ggplot2)
require(geosphere)
require(icosa)
require(mapplots)
require(ggforce)
library(mgcv)

#####1. Coral Growth Form Trends #####
### load PBDB ###
setwd("/Users/tonchayakhayankan/Documents/thesis/data")
load("pdbd_mar2024.RData")
dat <- subset(dat, genus!="")

## only coral from PBDB
# subset only Scleractinia
coral <- subset(dat, order =="Scleractinia")
# turn genus of PBDB coral into values for checking matching data
coral.gen <- unique(coral$genus)

# imported genus2024 data from Excel
coral_genus <- read_excel("coral_genus_traits2024.xlsx")
col_coral <- subset(coral_genus, GROWTH =="colonial")
# col_coral as values for checking matching data
col_coral <- subset(col_coral, ECOLOGY == "z")$genus

#check data from pbdb (coral.gen) that exist in genus2024 (reef.coral)
coral_pbdb <- coral.gen[coral.gen  %in% col_coral==T]
coral.dat <- subset(coral, genus %in% coral_pbdb) # use reef for sensitivity analysis

# prepare data for merging coral_genus_traits2024 with PBDB coral data
coral_genus <- read_excel("coral_genus_traits2024.xlsx")
col_coral <- subset(coral_genus, coral_genus$GROWTH =="colonial")
# reef.coral as values
col_coral <- subset(col_coral, col_coral$ECOLOGY == "z")

# merge coral_genus_traits2024 with PBDB coral data
coral.dat <- merge(coral.dat, col_coral, by="genus")
# add bin/stg into data
coral.dat <- merge(coral.dat, stages, by.x="stg", by.y="stg", all.x=TRUE)


## morphology (coral) for 5 groups
morph <- subset(coral.dat, coral.dat$MORPH !="cupolate")
morph <- subset(morph, morph$MORPH !="reptoid")
morph <- subset(morph, morph$MORPH !="flabellate")
morph <- subset(morph, morph$MORPH !="NA")
morph <- subset(morph, morph$MORPH !="fungiform")
morph <- subset(morph, morph$MORPH !="discoid")
morph <- subset(morph, morph$stg !="36")
unique(morph$MORPH)

### group data into 5 groups 
branching = c("dendroid", "phaceloid", "ramose","fasciculate")
encrusting =  c("encrusting")
columnar = c("columnar","lamellar")
foliaceous = c("foliaceous")
growth_PBDB <- rep("massive", nrow(morph))

growth_PBDB[morph$MORPH %in% branching] <- "branching"
growth_PBDB[morph$MORPH %in% encrusting] <- "encrusting"
growth_PBDB[morph$MORPH %in% columnar] <- "columnar"
growth_PBDB[morph$MORPH %in% foliaceous] <- "foliaceous"
table(growth_PBDB)


# add stg to growth
res_PBDB <- table(growth_PBDB, morph$stg) # 10 myr intervals
res_PBDB

pbdb_data <- as.table(res_PBDB)
# change growth form into proportional data
p.res_PBDB <- prop.table(res_PBDB, margin=2) 
?prop.table
p.res_PBDB
# error (for error bar)
err.res_PBDB <- sqrt(p.res_PBDB*(1-p.res_PBDB)/res_PBDB)
err.res_PBDB

### polygon plot
quartz()
mycols <- c("brown","blue","purple","darkgreen","orange")
#par(xpd = TRUE, mar = c(5, 4, 4, 8)) # Increase right margin
tsplot(stages, boxes="sys", shading="series", boxes.col="systemCol", xlim=c(54:95),
       plot.args=list(axes=FALSE, main="Proportional Coral Growth Forms"),
       ylab= "Proportion of occurrences")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.res_PBDB[1,]+p.res_PBDB[2,]+p.res_PBDB[3,]+p.res_PBDB[4,]+p.res_PBDB[5,])
        , col="orange", lwd=2) # massive

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.res_PBDB[1,]+p.res_PBDB[2,]+p.res_PBDB[3,]+p.res_PBDB[4,])
        , col="brown", lwd=2) # branching

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.res_PBDB[2,]+p.res_PBDB[3,]+p.res_PBDB[4,])
        , col="blue", lwd=2) # columnar

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.res_PBDB[3,]+p.res_PBDB[4,])
        , col="darkgreen", lwd=2) # foliaceous

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.res_PBDB[3,])
        , col="purple", lwd=2) # encrusting

legend("topright",legend = c("Branching", "Columnar","Encrusting","Foliaceous","Massive"),
       col= mycols, pch = 15, bg="white")


### data sheet
pbdb_sheet <- subset(stages, select=c("stg", "series", "stage", "mid"))
                     


##### diversity for 5 growth forms from PBDB #######
branching = c("dendroid", "phaceloid", "ramose","fasciculate")
encrusting =  c("encrusting")
columnar = c("columnar","lamellar")
foliaceous = c("foliaceous")
massive = c("massive", "submassive")

## create 2 groups by adding branching and massive into cleanmorph column
for ( i in 1:length(morph$MORPH)){
  if(morph$MORPH[i] %in% massive == T){
    morph$cleanmorph[i] <- "massive"
  }else if(morph$MORPH[i] %in% branching == T){
    morph$cleanmorph[i] <- "branching"
  }else if(morph$MORPH[i] %in% encrusting == T){
    morph$cleanmorph[i] <- "encrusting"
  }else if(morph$MORPH[i] %in% columnar == T){
    morph$cleanmorph[i] <- "columnar"
  }else if(morph$MORPH[i] %in% foliaceous == T){
    morph$cleanmorph[i] <- "foliaceous"
  } else{morph$cleanmorph[i] <- "error"}
}

unique(morph$cleanmorph)

## subset data
bra_morph <- subset(morph, morph$cleanmorph =="branching")
mas_morph <- subset(morph, morph$cleanmorph =="massive")
enc_morph <- subset(morph, morph$cleanmorph =="encrusting")
col_morph <- subset(morph, morph$cleanmorph =="columnar")
fol_morph <- subset(morph, morph$cleanmorph =="foliaceous")


#calculate origination & extinction using divDyn
dmc_br <- divDyn(bra_morph, tax="genus", bin="stg")[54:95,]
dmc_ma <- divDyn(mas_morph, tax="genus", bin="stg")[54:95,]
dmc_en <- divDyn(enc_morph, tax="genus", bin="stg")[54:95,]
dmc_co <- divDyn(col_morph, tax="genus", bin="stg")[54:95,]
dmc_fo <- divDyn(fol_morph, tax="genus", bin="stg")[54:95,]

## merge stage data to use mid
dmc_br <- merge(dmc_br, stages, by.x="stg", by.y="stg", all.x=TRUE)
dmc_ma <- merge(dmc_ma, stages, by.x="stg", by.y="stg", all.x=TRUE)
dmc_en <- merge(dmc_en, stages, by.x="stg", by.y="stg", all.x=TRUE)
dmc_co <- merge(dmc_co, stages, by.x="stg", by.y="stg", all.x=TRUE)
dmc_fo <- merge(dmc_fo, stages, by.x="stg", by.y="stg", all.x=TRUE)



###### diversity polygon ###
# Select only 'stg' and 'divSIB' from each and rename divSIB to match growth form
br <- dmc_br[, c("stg", "divSIB")]
colnames(br)[2] <- "branching"

ma <- dmc_ma[, c("stg", "divSIB")]
colnames(ma)[2] <- "massive"

en <- dmc_en[, c("stg", "divSIB")]
colnames(en)[2] <- "encrusting"

co <- dmc_co[, c("stg", "divSIB")]
colnames(co)[2] <- "columnar"

fo <- dmc_fo[, c("stg", "divSIB")]
colnames(fo)[2] <- "foliaceous"

# Merge all by 'stg'
div_merged <- Reduce(function(x, y) merge(x, y, by = "stg", all = TRUE), list(br, ma, en, co, fo))

# Optional: merge in mid-point time for plotting
div_merged <- merge(div_merged, stages[, c("stg", "mid")], by = "stg", all.x = TRUE)

# Reorder columns if needed
div_merged <- div_merged[order(div_merged$mid), ]

# First, make sure your growth form columns are correctly named
# and that your data frame is sorted by time if needed

# Create a new column with total diversity across all growth forms per stage
div_merged$total <- rowSums(div_merged[, c("branching", "massive", "encrusting", "columnar", "foliaceous")], na.rm = TRUE)

# Convert to proportional diversity
div_merged$branching_prop   <- div_merged$branching   / div_merged$total
div_merged$massive_prop     <- div_merged$massive     / div_merged$total
div_merged$encrusting_prop  <- div_merged$encrusting  / div_merged$total
div_merged$columnar_prop    <- div_merged$columnar    / div_merged$total
div_merged$foliaceous_prop  <- div_merged$foliaceous  / div_merged$total

## proportional data
p.div <- subset(div_merged, select=c("branching","massive","encrusting",
                                     "columnar","foliaceous"))
p.div[is.na(p.div)] <- 0
p.div <- prop.table(as.matrix(p.div), margin=1)
p.div[,1]


### polygon plot
quartz()
mycols <- c("brown","blue","purple","darkgreen","orange")
#par(xpd = TRUE, mar = c(5, 4, 4, 8)) # Increase right margin
tsplot(stages, boxes="sys", shading="series", boxes.col="systemCol", xlim=c(54:95),
       plot.args=list(axes=FALSE, main="Proportional Coral Growth Forms Diversity"),
       ylab= "Proportion of diversity")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)


polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.div[,1]+p.div[,2]+p.div[,3]+p.div[,4]+p.div[,5])
        , col="orange", lwd=2) # massive

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.div[,1]+p.div[,3]+p.div[,4]+p.div[,5])
        , col="brown", lwd=2) # branching

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0,p.div[,3]+p.div[,4]+p.div[,5])
        , col="blue", lwd=2) # columnar

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.div[,3]+p.div[,5])
        , col="darkgreen", lwd=2) # foliaceous

polygon(c(0, 245, stages$mid[c(54:95)]), 
        c(0,0, p.div[,3])
        , col="purple", lwd=2) # encrusting

legend("topright",legend = c("Branching", "Columnar","Encrusting","Foliaceous","Massive"),
       col= mycols, pch = 15, bg="white")








###### diversity plots ########
#error bar
dmc_ma$err_bar <- sd(dmc_ma$divCSIB)/sqrt(dmc_ma$divCSIB)
dmc_br$err_bar <- sd(dmc_br$divCSIB)/sqrt(dmc_br$divCSIB)
dmc_en$err_bar <- sd(dmc_en$divCSIB)/sqrt(dmc_en$divCSIB)
dmc_co$err_bar <- sd(dmc_co$divCSIB)/sqrt(dmc_co$divCSIB)
dmc_fo$err_bar <- sd(dmc_fo$divCSIB)/sqrt(dmc_fo$divCSIB)


##plot diversity for 5 growth forms
mycols <- c("brown","blue","purple","darkgreen","orange")
tsplot(stages, boxes="sys", shading="sys", xlim=52:95, ylim = c(0,100),ylab = "Corrected sampled in bin diversity",
       plot.args=list(axes=FALSE),boxes.col="systemCol")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)
legend("topright",legend = c("Branching", "Columnar","Encrusting","Foliaceous","Massive"),
       col= mycols, pch = 15, bg="white")
lines(dmc_br$mid, dmc_br$divCSIB, col="brown", lwd=2) 
#segments(dmc_br$mid, dmc_br$divCSIB-dmc_br$err_bar,dmc_br$mid, dmc_br$divCSIB+dmc_br$err_bar)
lines(dmc_ma$mid, dmc_ma$divCSIB, col="orange", lwd=2) 
#segments(dmc_ma$mid, dmc_ma$divCSIB-dmc_ma$err_bar,dmc_ma$mid, dmc_ma$divCSIB+dmc_ma$err_bar)
lines(dmc_en$mid, dmc_en$divCSIB, col="purple", lwd=2) 
#segments(dmc_en$mid, dmc_en$divCSIB-dmc_en$err_bar,dmc_en$mid, dmc_en$divSIB+dmc_en$err_bar)
lines(dmc_co$mid, dmc_co$divCSIB, col="blue", lwd=2) 
#segments(dmc_co$mid, dmc_co$divCSIB-dmc_co$err_bar,dmc_co$mid, dmc_co$divSIB+dmc_co$err_bar)
lines(dmc_fo$mid, dmc_fo$divCSIB, col="darkgreen", lwd=2) 
#segments(dmc_fo$mid, dmc_fo$divCSIB-dmc_fo$err_bar,dmc_fo$mid, dmc_fo$divSIB+dmc_fo$err_bar)


###### GAM branching occurrence #####
# H
gm <- gam(as.numeric(p.res_PBDB[1, ]) ~ s(stages$mid[c(54:95)]), method = "REML")
temp <- plot(gm)
# Gam in divDyn

tsplot(stages, boxes = "sys", shading = "sys",
       xlim = c(250, 0), ylim=c(-0.2,0.5),
       boxes.col = "systemCol", ylab = "Effect (H)", xlab = "Age (Ma)",
       plot.args = list(main = "Branching Coral Proportion Over Time (GAM)"))
lines(temp[[1]]$x, temp[[1]]$fit)
lines(temp[[1]]$x, temp[[1]]$fit+temp[[1]]$se, lty=2)
lines(temp[[1]]$x, temp[[1]]$fit-temp[[1]]$se, lty=2)


############# Coral Porportions: 5 groups (Polygon) ARTD ########## 
## imported ARTD ##
coral <- read.csv("download-3.csv")
bins <- read.csv("l_intervall_2024_99stages.csv") # this current also for 100 stages but we are using 10 myr intervals
# Load time scale
data(stages)
data(tens)
age <- stages$mid
# merge
dat2 <- merge(coral, bins, by.x="max_interval", by.y="Interval", all.x=TRUE)
# add bin to dat2
dat2$bin <- dat2$reef_bin -1 

morphology <- subset(dat2, trait_name=="Growth form")

## Exclude these traits
morphology <- subset(morphology, morphology$value_freetext !="solitary")
morphology <- subset(morphology, morphology$value_freetext !="2.26")
morphology <- subset(morphology, morphology$value_freetext !="flabelliform")
morphology <- subset(morphology, morphology$value_freetext !="ceratoid")
morphology <- subset(morphology, morphology$value_freetext !="trochoid")
morphology <- subset(morphology, morphology$value_freetext !="conical")
morphology <- subset(morphology, morphology$value_freetext !="subcylindrical")
morphology <- subset(morphology, morphology$value_freetext !="discoid")
morphology <- subset(morphology, morphology$value_freetext !="subconical")
morphology <- subset(morphology, morphology$value_freetext !="discoidal")
morphology <- subset(morphology, morphology$value_freetext !="subturbinate")
morphology <- subset(morphology, morphology$value_freetext !="cerioid")
morphology <- subset(morphology, morphology$value_freetext !="patellate")
morphology <- subset(morphology, morphology$value_freetext !="cupolate")
morphology <- subset(morphology, morphology$value_freetext !="tympanoid")
morphology <- subset(morphology, morphology$value_freetext !="low cup-shaped/flat")
morphology <- subset(morphology, morphology$value_freetext !="cup-shaped/concave")
morphology <- subset(morphology, morphology$value_freetext !="discoidal/convex")
morphology <- subset(morphology, morphology$value_freetext !="umbrella shaped/ convex")
morphology <- subset(morphology, morphology$value_freetext !="flat/uneven")
morphology <- subset(morphology, morphology$value_freetext !="flat/concave")
morphology <- subset(morphology, morphology$value_freetext !="cup-shaped/convex")
morphology <- subset(morphology, morphology$value_freetext !="cup-shaped/flat")
morphology <- subset(morphology, morphology$value_freetext !="flat/concave to flat")
morphology <- subset(morphology, morphology$value_freetext !="crustose/concave")
morphology <- subset(morphology, morphology$value_freetext !="concave")
morphology <- subset(morphology, morphology$value_freetext !="discoidal/concave")
morphology <- subset(morphology, morphology$value_freetext !="cup-shaped/flat concave")
morphology <- subset(morphology, morphology$value_freetext !="umbrella-shaped/flat")
morphology <- subset(morphology, morphology$value_freetext !="discoidal/uneven")
morphology <- subset(morphology, morphology$value_freetext !="wedge-shaped/flat")
morphology <- subset(morphology, morphology$value_freetext !="conical or patellate")

unique(morphology$value_freetext)

###################
### group data into 5 groups
branching = c("branching", "bifurcating branching", "thick branched", "ramose", "phaceloid"
              ,"subcylindrical branches","dendroid","fragmentary","thin-branched","creeping on phaceloid corals"
              ,"branching, acutely","fragmented","branches","ramose to pedunculate"
              ,"intermediate branched", "subramose","subdendroid","branching ramose","subfasciculate"
              ,"branching, obtuse","arborescent","thin branched","ramose to flat","knobby to ramose")
encrusting = c("ramose, branching, or encrusting","encrusting lamellar  or irregular multicolumnar-ramose"
               ,"lamellar, incrusting", "incrusting", "encrusting lamellar, knobby or massive"
               ,"encrusting or submassive","incrusting to massive"," incrusting to massive"
               ,"incrusting  to massive to ramose", "incrusting to massive to ramose","small encruster"
               ,"encrusting to massive, or ramose to subreptoid","encrusting or massive"
               ,"lamellar-encrusting","encrusting", "Encrusting-lamellar or massive", "encrusting-lamellar"
               ,"large encruster","irregular encrusting","encrusting, ramose-tubular, or digitate")
columnar = c("branching, digitate to sublamellar","thick branched","digital","columnar" ,"Columnar","mushroom shaped to columnar"
             ,"ramose, columnar","massive or columnar","discoidal, pebbly to columnar", "columniform", "massive to columnar"
             ,"columnar or lamellar","knobby-sublamellar","knob-like","knobby to finger-like projections")
foliaceous = c("tabular","lamellar/platy","platy","flat","flat, nodular","plate","flat and plate-like"
               ,"massive or platy","platy, unifacoal or digitiform", "flat or fungi-form", "flat or fungiform","flat/uneven"
               ,"cup-shaped/flat", "flat/concave to flat", "flat/concave", "cup-shaped/flat concave","wedge-shaped/flat"
               ,"umbrella-shaped/flat","flat plate", "flat frond","foliaceous", "foliose","laminar","laminar, mound shaped"  )
growth_ARTD <- rep("massive", nrow(morphology))

growth_ARTD[morphology$value_freetext %in% branching] <- "branching"
growth_ARTD[morphology$value_freetext %in% encrusting] <- "encrusting"
growth_ARTD[morphology$value_freetext %in% columnar] <- "columnar"
growth_ARTD[morphology$value_freetext %in% foliaceous] <- "foliaceous"
growth_ARTD[morphology$value_freetext %in% massive] <- "massive"
table(growth_ARTD)

?rep

# rank data in r.stage (stg)
morphology <- morphology %>%
  arrange(r.stage) %>% 
  mutate(r.stage_rank = dense_rank(r.stage))

# lack of data at bin 63,68,84-88
res <- table(growth_ARTD, morphology$r.stage) # 10 myr intervals
res

# change growth form into proportional data
p.res <- prop.table(res, margin=2) 
# Convert table to a data frame
p.res <- as.data.frame.matrix(p.res)
# Remove the column corresponding to stage 1,36,43
p.res <- p.res %>% select(-`1`)
p.res <- p.res %>% select(-`36`)
p.res <- p.res %>% select(-`43`)
p.res
# error (for error bar)
err.res <- sqrt(p.res*(1-p.res)/res)
err.res

### polygon plot ARTD: massive>branching>foliaceous>encrusting>columnar
quartz()
mycols <- c("brown","blue","purple","darkgreen","orange")
#par(xpd = TRUE, mar = c(5, 4, 4, 8)) 
tsplot(stages, boxes="sys", shading="series", boxes.col="systemCol", xlim=c(54:95),
       plot.args=list(axes=FALSE, main="Proportional Coral Growth Forms"),
       ylab= "Proportion of occurrences")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)

# Plot for Massive (Bottom Layer - p.res[5,])
polygon(c(0, 245, stages$mid[c(54:67, 69:84, 88:94)]),
        c(0,0, p.res[2,] + p.res[3,] + p.res[4,] + p.res[1,] + p.res[5,]),  
        col = "orange", lwd = 2)

# Plot for Branching (Next Layer - p.res[1,])
polygon(c(0, 245, stages$mid[c(54:67, 69:84, 88:94)]),
        c(0,0, p.res[2,] + p.res[3,] + p.res[4,] + p.res[1,]),  # Branching stacked on top of Massive
        col = "brown", lwd = 2)

# Plot for Foliaceous (Next Layer - p.res[4,])
polygon(c(0, 245, stages$mid[c(54:67, 69:84, 88:94)]),
        c(0,0, p.res[2,] + p.res[3,] + p.res[4,]),  # Foliaceous stacked on top of Branching + Massive
        col = "darkgreen", lwd = 2)

# Plot for Encrusting (Next Layer - p.res[3,])
polygon(c(0, 245, stages$mid[c(54:67, 69:84, 88:94)]),
        c(0,0, p.res[2,] + p.res[3,]),  # Encrusting stacked on top of Foliaceous + Branching + Massive
        col = "purple", lwd = 2)

# Plot for Columnar (Top Layer - p.res[2,])
polygon(c(0, 245, stages$mid[c(54:67, 69:84, 88:94)]),
        c(0,0, p.res[3,]),  # Columnar stacked on top of all others
        col = "blue", lwd = 2)

legend("topright",legend = c("Branching", "Columnar","Encrusting","Foliaceous","Massive"),
       col= mycols, pch = 15, bg="white")




###################
##### diversity for 5 growth forms from ARTD #######
branching = c("branching", "bifurcating branching", "thick branched", "ramose", "phaceloid"
              ,"subcylindrical branches","dendroid","fragmentary","thin-branched","creeping on phaceloid corals"
              ,"branching, acutely","fragmented","branches","ramose to pedunculate"
              ,"intermediate branched", "subramose","subdendroid","branching ramose","subfasciculate"
              ,"branching, obtuse","arborescent","thin branched","ramose to flat","knobby to ramose")
encrusting = c("ramose, branching, or encrusting","encrusting lamellar  or irregular multicolumnar-ramose"
               ,"lamellar, incrusting", "incrusting", "encrusting lamellar, knobby or massive"
               ,"encrusting or submassive","incrusting to massive"," incrusting to massive"
               ,"incrusting  to massive to ramose", "incrusting to massive to ramose","small encruster"
               ,"encrusting to massive, or ramose to subreptoid","encrusting or massive"
               ,"lamellar-encrusting","encrusting", "Encrusting-lamellar or massive", "encrusting-lamellar"
               ,"large encruster","irregular encrusting","encrusting, ramose-tubular, or digitate")
columnar = c("branching, digitate to sublamellar","thick branched","digital","columnar" ,"Columnar","mushroom shaped to columnar"
             ,"ramose, columnar","massive or columnar","discoidal, pebbly to columnar", "columniform", "massive to columnar"
             ,"columnar or lamellar","knobby-sublamellar","knob-like","knobby to finger-like projections")
foliaceous = c("tabular","lamellar/platy","platy","flat","flat, nodular","plate","flat and plate-like"
               ,"massive or platy","platy, unifacoal or digitiform", "flat or fungi-form", "flat or fungiform","flat/uneven"
               ,"cup-shaped/flat", "flat/concave to flat", "flat/concave", "cup-shaped/flat concave","wedge-shaped/flat"
               ,"umbrella-shaped/flat","flat plate", "flat frond","foliaceous", "foliose","laminar","laminar, mound shaped"  )
massive = c("massive","massive to ramose","massive or ramose","subhemispherical","hemispherical","sub-hemispherical"
            ,"submassive","massive-knobby","massive-domal","knobby-sublamellar","massive–subfasciculate","pedunculated"
            ,"massive to lamellar","massive-subfasciculate","encrusting lamellar, knobby or massive","submassive to ramose"
            ,"flat to moderately hemispherical","spherical to massive","compound, massive","massive, sub-patellate"
            ,"massive or columnar","incrusting  to massive to ramose" ,"incrusting to massive","massive, large, conical"
            ,"massive ramose","mound","thick branched","mound-shaped or explanate" ,"triangular","small encruster"
            ,"intermediate branched","massive or platy","oval disc","Encrusting-lamellar or massive","columniform"
            ,"turbinate-patellate","ramose or massive","Massive","massive to columnar","encrusting or massive"
            ,"massive or columniform","thick-branching","massive to subfoliaceous"," encrusting to massive, or ramose to subreptoid"
            ,"massive, columniform or ramose","massive–bulbous","massive-subhemispherical","fungiform","massive or small knobby"
            ,"lamellar-encrusting","massive, sublamellar","massive-semiglobular","spherical","tabular","irregular"
            ,"massive-globular","submassive plates","flat or massive","massive, hemispherical","compound, massive, globular"
            ,"globular","subspherical","massive to pseudocolumnar","massive, sub-spherical","massive, fungiform"
            ,"knob-like" ,"convex massive","massive to submassive" ,"free-living or attached ﬂabelloid and foliaceous to submassive"
            ,"submassive-subramose","ramose to submassive","massive or globular","circular","massive or knobby","massive, knobby"
            ,"massive to dome-shaped, or knobby","columniform, ramose, or irregularly massive","massive to subramose","massive bulbous")


## create 5 groups by adding growth forms into cleanmorph column
for ( i in 1:length(morphology$value_freetext)){
  if(morphology$value_freetext[i] %in% massive == T){
    morphology$cleanmorph[i] <- "massive"
  }else if(morphology$value_freetext[i] %in% branching == T){
    morphology$cleanmorph[i] <- "branching"
  }else if(morphology$value_freetext[i] %in% encrusting == T){
    morphology$cleanmorph[i] <- "encrusting"
  }else if(morphology$value_freetext[i] %in% columnar == T){
    morphology$cleanmorph[i] <- "columnar"
  }else if(morphology$value_freetext[i] %in% foliaceous == T){
    morphology$cleanmorph[i] <- "foliaceous"
  } else{morphology$cleanmorph[i] <- "error"}
}



## subset data
bra_morphology <- subset(morphology, morphology$cleanmorph =="branching")
mas_morphology <- subset(morphology, morphology$cleanmorph =="massive")
enc_morphology <- subset(morphology, morphology$cleanmorph =="encrusting")
col_morphology <- subset(morphology, morphology$cleanmorph =="columnar")
fol_morphology <- subset(morphology, morphology$cleanmorph =="foliaceous")

unique(morphology$bin)
unique(morphology$r.stage2)


#calculate origination & extinction using divDyn
dmc_bra <- divDyn(bra_morphology, tax="genus_name", bin="r.stage2")[54:95,]
dmc_mas <- divDyn(mas_morphology, tax="genus_name", bin="r.stage2")[54:95,]
dmc_enc <- divDyn(enc_morphology, tax="genus_name", bin="r.stage2")[54:95,]
dmc_col <- divDyn(col_morphology, tax="genus_name", bin="r.stage2")[54:95,]
dmc_fol <- divDyn(fol_morphology, tax="genus_name", bin="r.stage2")[54:95,]

## merge stage data to use mid
dmc_bra <- merge(dmc_bra, stages, by.x="r.stage2", by.y="stg", all.x=TRUE)
dmc_mas <- merge(dmc_mas, stages, by.x="r.stage2", by.y="stg", all.x=TRUE)
dmc_enc <- merge(dmc_enc, stages, by.x="r.stage2", by.y="stg", all.x=TRUE)
dmc_col <- merge(dmc_col, stages, by.x="r.stage2", by.y="stg", all.x=TRUE)
dmc_fol <- merge(dmc_fol, stages, by.x="r.stage2", by.y="stg", all.x=TRUE)


###### diversity plots ########
#error bar
dmc_mas$err_bar <- sd(dmc_mas$divCSIB)/sqrt(dmc_mas$divCSIB)
dmc_bra$err_bar <- sd(dmc_bra$divCSIB)/sqrt(dmc_bra$divCSIB)
dmc_enc$err_bar <- sd(dmc_enc$divCSIB)/sqrt(dmc_enc$divCSIB)
dmc_col$err_bar <- sd(dmc_col$divCSIB)/sqrt(dmc_col$divCSIB)
dmc_fol$err_bar <- sd(dmc_fol$divCSIB)/sqrt(dmc_fol$divCSIB)


##plot diversity for 5 growth forms
mycols <- c("brown","blue","purple","darkgreen","orange")
tsplot(stages, boxes="sys", shading="stage", xlim=52:95, ylim = c(0,100),ylab = "Corrected sampled in bin diversity",
       plot.args=list(axes=FALSE),boxes.col="systemCol")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)
legend("topright",legend = c("Branching", "Columnar","Encrusting","Foliaceous","Massive"),
       col= mycols, pch = 15, bg="white")
lines(dmc_bra$mid, dmc_bra$divCSIB, col="brown", lwd=2) 
#segments(dmc_bra$mid, dmc_bra$divCSIB-dmc_bra$err_bar,dmc_bra$mid, dmc_bra$divSIB+dmc_bra$err_bar)
lines(dmc_mas$mid, dmc_mas$divCSIB, col="orange", lwd=2) 
#segments(dmc_mas$mid, dmc_mas$divCSIB-dmc_mas$err_bar,dmc_mas$mid, dmc_mas$divSIB+dmc_mas$err_bar)
lines(dmc_enc$mid, dmc_enc$divCSIB, col="purple", lwd=2) 
#segments(dmc_en$mid, dmc_en$divCSIB-dmc_en$err_bar,dmc_en$mid, dmc_en$divSIB+dmc_en$err_bar)
lines(dmc_col$mid, dmc_col$divCSIB, col="blue", lwd=2) 
#segments(dmc_co$mid, dmc_co$divCSIB-dmc_co$err_bar,dmc_co$mid, dmc_co$divSIB+dmc_co$err_bar)
lines(dmc_fol$mid, dmc_fol$divCSIB, col="darkgreen", lwd=2) 
#segments(dmc_fo$mid, dmc_fo$divCSIB-dmc_fo$err_bar,dmc_fo$mid, dmc_fo$divSIB+dmc_fo$err_bar)







#################################
##### 2. Coral growth form diversity trends & Subsampling only for 2 groups #########
### extinction & origination ####
morphology <- subset(coral.dat, coral.dat$MORPH !="lamellar")
morphology <- subset(morphology, morphology$MORPH !="encrusting")
morphology <- subset(morphology, morphology$MORPH !="foliaceous")
morphology <- subset(morphology, morphology$MORPH !="columnar")
morphology <- subset(morphology, morphology$MORPH !="cupolate")
morphology <- subset(morphology, morphology$MORPH !="reptoid")
morphology <- subset(morphology, morphology$MORPH !="flabellate")
morphology <- subset(morphology, morphology$MORPH !="NA")
morphology <- subset(morphology, morphology$MORPH !="fungiform")
morphology <- subset(morphology, morphology$MORPH !="discoid")
morphology <- subset(morphology, morphology$stg !="36")
unique(morphology$MORPH)

branching = c("dendroid", "phaceloid", "ramose","fasciculate")
massive = c("massive","submassive")


### prepare data for proportional data for 2 growth forms
### group data into 2 groups
# New table
morp <- morphology %>%
  group_by(stg) %>%
  summarise(
    sum = sum(!is.na(MORPH)),
    branching = sum(MORPH %in% c("dendroid", "phaceloid", "ramose","fasciculate"), na.rm = TRUE),
    massive = sum(MORPH %in% c("massive","submassive"), na.rm = TRUE),
  )
print(morp)

### data sheet
pbdb_sheet <- subset(stages, select=c("stg", "series", "stage", "mid"))
pbdb_sheet <- pbdb_sheet[c(54:95),]

two_group <- merge(pbdb_sheet, morp,by.x="stg",by.y="stg" )
names(two_group) <- c("Bin","Series","Stage","Age at middle (ma)","Total","Branching","Massive")
write.xlsx(two_group,file = "growth_form_stages.xlsx" ,sheetName="growth_form_stages", append=TRUE )
?write.xlsx
# raw data
#morph <- as.matrix(morp[c(-1, -44),3:4])
morph <- as.matrix(morp[,3:4])

# proportional data
p.morph <- prop.table(morph, margin=1) 
p.morph
nrow(p.morph)
# error (for error bar)
err.morph <- sqrt(p.morph*(1-p.morph)/morph)
err.morph


## create 2 groups by adding branching and massive into cleanmorph column
for ( i in 1:length(morphology$MORPH)){
  if(morphology$MORPH[i] %in% massive == T){
    morphology$cleanmorph[i] <- "massive"
  }else if(morphology$MORPH[i] %in% branching == T){
    morphology$cleanmorph[i] <- "branching"
  } else{morphology$cleanmorph[i] <- "error"}
}

## subset data
bra_morph <- subset(morphology, morphology$cleanmorph =="branching")
mas_morph <- subset(morphology, morphology$cleanmorph =="massive")

#calculate origination & extinction using divDyn
dmc_br <- divDyn(bra_morph, tax="genus", bin="stg")[54:95,]
dmc_ma <- divDyn(mas_morph, tax="genus", bin="stg")[54:95,]
coral <- divDyn(morphology, tax="genus", bin="stg")[54:95,]


## merge stage data to use mid
dmc_br <- merge(dmc_br, stages, by.x="stg", by.y="stg", all.x=TRUE)
dmc_ma <- merge(dmc_ma, stages, by.x="stg", by.y="stg", all.x=TRUE)
coral <- merge(coral, stages, by.x="stg", by.y="stg", all.x=TRUE)

###### diversity plots ########
#error bar
dmc_ma$err_bar <- sd(dmc_ma$divSIB)/sqrt(dmc_ma$divSIB)
dmc_br$err_bar <- sd(dmc_br$divSIB)/sqrt(dmc_br$divSIB)
##plot
mycols <- c("orange", "brown")
tsplot(stages, boxes="sys", shading="sys", xlim=52:95, ylim = c(0,100),ylab = "Sampled in bin diversity",
       plot.args=list(axes=FALSE, main="Coral Diversity of Massive and Branching Growth Form "),boxes.col="systemCol")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)
legend("topright",legend = c("Massive","Branching"),
       col= mycols, pch = 15)
lines(dmc_br$mid, dmc_br$divSIB, col="brown", lwd=2) 
#segments(dmc_br$mid, dmc_br$divCSIB-dmc_br$err_bar,dmc_br$mid, dmc_br$divSIB+dmc_br$err_bar)
lines(dmc_ma$mid, dmc_ma$divSIB, col="orange", lwd=2) 
#segments(dmc_ma$mid, dmc_ma$divCSIB-dmc_ma$err_bar,dmc_ma$mid, dmc_ma$divSIB+dmc_ma$err_bar)


##### classical rarefaction subsampling
table(morphology$stg)
cr_morphology <- subsample(morphology,
                           bin = "stg",        # time bin column
                           tax = "genus",      # taxon column
                           coll = "collection_no", # optional: ID of sampling units
                           method = "cr",      # classical rarefaction
                           q = 25,            # target subsample size
                           iter = 500          # number of iterations
)
# cr subsampling
cr_mas_morph <- subsample(mas_morph,
                          bin = "stg",        # time bin column
                          tax = "genus",      # taxon column
                          coll = "collection_no", # optional: ID of sampling units
                          method = "cr",      # classical rarefaction
                          q = 2,            # target subsample size
                          iter = 1000          # number of iterations
)
## cr subsampling
cr_bra_morph <- subsample(bra_morph,
                          bin = "stg",        # time bin column
                          tax = "genus",      # taxon column
                          coll = "collection_no", # optional: ID of sampling units
                          method = "cr",      # classical rarefaction
                          q = 2,            # target subsample size
                          iter = 1000          # number of iterations
)


## merge stage data to use mid
cr_mas_morph <- merge(cr_mas_morph, stages, by.x="stg", by.y="stg", all.x=TRUE)
cr_bra_morph <- merge(cr_bra_morph, stages, by.x="stg", by.y="stg", all.x=TRUE)

#### rarefaction
# origination and extinction rate for branching
mycols <- c("orange", "brown")
tsplot(stages, boxes="sys", shading="sys", xlim=52:95, ylim=c(0, 2),
       plot.args=list(axes=FALSE, main="classical rarefaction subsampling")
       ,boxes.col="systemCol", ylab="Corrected sampled in bin richness", xlab="Age (Ma)",)
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)
legend("topright",legend = c("Massive","Branching"),
       col= mycols, pch = 15)
lines(cr_mas_morph$mid,cr_mas_morph$divCSIB, type="l", col="orange",lwd=2)
lines(cr_bra_morph$mid,cr_bra_morph$divCSIB, type="l", col="brown",lwd=2)


##############################
#### 3. Correlation of temp and coral ######
################ Temperature analysis ###########
# Mean global temperature data from Song et al. 2019
T.song <- fetch(src="REF-song2019temperature", ser="temperature")
names(T.song) <- c("age", "T", "n", "conf")

# plot temperature
tsplot(stages, boxes="sys", shading="sys", ylim=c(0,55), xlim=c(500,0), 
       plot.args=list(main="Mean Global Temperature"))
lines(T.song$age, T.song$T, lwd=2, col="blue")  

# plot temperature after Triassic
tsplot(stages, boxes="sys", shading="sys", ylim=c(0,40), xlim=c(250,0), 
       plot.args=list(main="Mean Global Temperature"),boxes.col="systemCol"
       , ylab = "Temperature")
lines(T.song$age, T.song$T, lwd=2, col="blue")  

# calculate mean of each stage (Assign bins) 
s.bin <- numeric()
for (i in 1:(nrow(stages))) {
  ix  <- which(T.song$age <= stages$bottom[i] &  T.song$age >= stages$top[i])
  s.bin[ix] <- i
}
song.b <- cbind(T.song, s.bin)
names(song.b) <- c("age", "T", "n", "conf","stg")

# compute average temperature per bin
T.s <- tapply(song.b$T,s.bin, mean, na.rm=T)
T.s <- T.s[4:84] # delete Cambrian
T.s
# bridge missing bin 16 (Dapingian)
T.s16 <- mean(T.s[2:3])
T.s <- c(T.s[1:2], T.s16, T.s[3:81])

lines(stages$mid[14:95], T.s,lwd=2, col="red")

## check normal distribution
hist(p.morph[,1])
plot(density(p.morph[,1]))
plot(density(p.morph[,2]))
plot(density(T.s[c(41:82)]))
hist(T.s[c(41:82)])
ccf(p.morph[,1] ,T.s[c(41:82)])
hist(dmc_br$divCSIB)
hist(dmc_ma$divCSIB)


### linear regression between temperature and branching
temp_mod_bra <- lm(p.morph[,1] ~ T.s[c(41:82)]) ## bin 54:95
summary(temp_mod_bra)
## combine data for using visreg
combined_data <- data.frame(branching_prop = p.morph[,1],T.s = T.s[41:82])
# Step 2: Fit the linear model
temp_mod_bra <- lm(branching_prop ~ T.s, data = combined_data)
# Step 3: Summarize the model
summary(temp_mod_bra)
# Step 4: Visualize the regression
library(visreg)
visreg(temp_mod_bra)

### linear regression between temperature and massive
temp_mod_mas <- lm(p.morph[,2] ~ T.s[c(41:82)]) 
summary(temp_mod_mas)


#### Generalized differences for temperature ###
acf(T.s[c(41:82)])
temperature <- numeric()
t <- acf(T.s[c(41:82)])
for (i in 1:length(T.s[c(41:82)])-1) temperature[i] <- T.s[c(41:82)][i+1]-t$acf[2]*T.s[c(41:82)][i]
acf(temperature)
temperature

## generalized difference for branching proportion
acf(p.morph[,1]) # autocorrelation
branch <- numeric()
br <- acf(p.morph[,1])
for (i in 1:length(p.morph[,1])-1) branch[i] <- p.morph[,1][i+1]-br$acf[2]*p.morph[,1][i]
acf(branch)
branch

## generalized difference for massive proportion
acf(p.morph[,2]) # autocorrelation
massive <- numeric()
mas <- acf(p.morph[,2])
for (i in 1:length(p.morph[,2])-1) massive[i] <- p.morph[,2][i+1]-mas$acf[2]*p.morph[,2][i]
acf(massive)
massive

# generalized difference branching diversity
acf(dmc_br$divSIB)
bra_div <- numeric()
DivBra <- acf(dmc_br$divSIB)
for (i in 1:length(dmc_br$divSIB)-1) bra_div[i] <- dmc_br$divSIB[i+1]-DivBra$acf[2]*dmc_br$divSIB[i]
acf(bra_div)
bra_div
hist(bra_div)
plot(density(bra_div))

# generalized difference massive diversity
acf(dmc_ma$divSIB)
mas_div <- numeric()
DivMas <- acf(dmc_ma$divSIB)
for (i in 1:length(dmc_ma$divSIB)-1) mas_div[i] <- dmc_ma$divSIB[i+1]-DivMas$acf[2]*dmc_ma$divSIB[i]
acf(mas_div)
hist(mas_div)
plot(density(mas_div))


# lm after generalized difference between massive and temp
require(visreg)
cor.test(temperature, massive)
temp_mas_mod <- lm(massive ~ temperature)
summary(temp_mas_mod)
visreg(temp_mas_mod, xlab="Temperature", ylab="Massive Growth Form")
ccf(temperature, massive)
plot(temperature, massive)
abline(temp_mas_mod, col="blue")


### lm after generalized difference between branching and temp ###
cor.test(temperature, branch)
temp_bra_mod <- lm(branch ~ temperature)
summary(temp_bra_mod)
visreg(temp_bra_mod, xlab="Temperature", ylab="Branching Growth Form")
ccf(temperature, branch)

# linear model for temperature and massive diversity
mas_div_temp_lm <- lm(mas_div ~ temperature)
summary(mas_div_temp_lm)
visreg(mas_div_temp_lm,xlab="Temperature", ylab="Massive Growth Form Diversity")


# linear model for temperature and branching diversity
bra_div_temp_lm <- lm(bra_div ~ temperature)
summary(bra_div_temp_lm)
visreg(bra_div_temp_lm,xlab="Temperature", ylab="Branching Growth Form Diversity")

# normal distribution check
hist(temperature)
hist(massive)
hist(branch)
hist(sea_level)
plot(density(temperature))
plot(density(massive))
plot(density(branch))
plot(density(sea_level))
?lm

#### 4 correlation of sea level change and coral ########### 
### Sea level change vanMeer2017
sea_lev_van <- read_excel("vanmeer2017_modi.xlsx")
sea_lev_van$stg <- as.numeric(sea_lev_van$stg)
sea_lev_van$avg.lev <- as.numeric(sea_lev_van$avg.lev)

sea_lev <- merge(sea_lev_van, stages, by.x="stg", by.y="stg", all.x=TRUE)

# plot sea level change
plot(sea_lev$mid, sea_lev_van$avg.lev, type='l', main="sea level change"
     ,xlab=" Age (Ma)", ylab="Sea level", col="blue")

tsplot(stages, boxes="sys", shading="sys", ylim=c(0,170), xlim=c(250,0), 
       plot.args=list(main="Global Sea level Change"),boxes.col="systemCol",
       ylab = "Sea level")
lines(sea_lev$mid, sea_lev_van$avg.lev, lwd=2, col="blue")  

### linear regression for sea level change and growth form branching
sea_lev_bra <- glm(sea_lev$avg.lev ~ p.morph[,1])
summary(sea_lev_bra)
## significant due to auto correlation
# cross correlation
ccf(p.morph[,1], sea_lev$avg.lev, main = "cross correlation between branching and sea level change")
acf(sea_lev$avg.lev)

# linear regression for sea level change and growth form massive
sea_lev_mas <- glm(sea_lev$avg.lev ~ p.morph[,2])
summary(sea_lev_mas)
## significant due to auto correlation
# cross correlation 
ccf(p.morph[,1], sea_lev$avg.lev, main = "cross correlation between massive and sea level change")

## generalized difference sea level change
acf(sea_lev$avg.lev)
sea_level <- numeric()
sea_level_change <- acf(sea_lev$avg.lev)
for (i in 1:length(sea_lev$avg.lev)-1) sea_level[i] <- sea_lev$avg.lev[i+1]-sea_level_change$acf[2]*sea_lev$avg.lev[i]
acf(sea_level)
sea_level

hist(sea_level)

### after generalized differences // sea level change
## branching
ccf(sea_level, branch, main = "cross correlation between branching and sea level change")
sea_lev_bra <- lm(branch ~ sea_level)
sea_lev_bra_glm <- glm(branch ~ sea_level)
summary(sea_lev_bra)
visreg(sea_lev_bra, xlab="Sea Level Change", ylab="Branching Growth Form")
## massive
ccf(sea_level, massive, main = "cross correlation between massive and sea level change")
sea_lev_mas <- lm(massive ~ sea_level)
sea_lev_mas_glm <- glm(massive ~ sea_level)
summary(sea_lev_mas)
visreg(sea_lev_mas, xlab="Sea Level Change", ylab="Massive Growth Form")

## massive diversity and sea level
sea_lev_mas_div <- lm(mas_div ~ sea_level)
summary(sea_lev_mas_div)
visreg(sea_lev_mas_div, xlab="Sea Level Change", ylab="Massive Growth Form Diversity")

## branching diversity and sea level
sea_lev_bra_div <- lm(bra_div ~ sea_level)
summary(sea_lev_bra_div)
visreg(sea_lev_bra_div, xlab="Sea Level Change", ylab="Branching Growth Form Diversity")


#### 5 Multiple Regression Analysis. #####
#load car package
library(car)
## massive Multiple
multi_mas <- lm(massive ~ temperature + sea_level)
summary(multi_mas)
avPlots(multi_mas, ylab = "Massive Growth Form")

par(mfrow = c(1, 2))  # To keep two plots side by side
avPlot(multi_mas, "temperature", ylab = "Massive Growth Form", xlab = "Temperature")
avPlot(multi_mas, "sea_level", ylab = "Massive Growth Form", xlab = "Sea Level")

## branching Multiple
multi_bra <- lm(branch ~ temperature + sea_level)
summary(multi_bra)
avPlots(multi_bra, ylab = "Branching Growth Form")

par(mfrow = c(1, 2))  # To keep two plots side by side
avPlot(multi_bra, "temperature", ylab = "Branching Growth Form", xlab = "Temperature")
avPlot(multi_bra, "sea_level", ylab = "Branching Growth Form", xlab = "Sea Level")



#av.plots## branching
multi_bra <- lm(branch ~ temperature + sea_level)
summary(multi_bra)
avPlots(multi_bra)

acf(sea_level)
acf(temperature)

#####################
######### 6 dynamics and extinction in coral community #########
### extinction selectivity ####
?ratesplit
rs <- ratesplit(rbind(bra_morph,mas_morph),sel= "cleanmorph", tax="genus", bin="stg")
rs

bra.durat <- fadlad(bra_morph, age="mid", tax="genus")
mas.durat <- fadlad(mas_morph, age="mid", tax="genus")

boxplot(bra.durat$duration , mas.durat$duration)
wilcox.test(bra.durat$duration , mas.durat$duration)

# origination and extinction rate for branching
ori_ext <- c("darkgreen", "red")
tsplot(stages, boxes="sys", shading="sys", xlim=52:95,
       plot.args=list(axes=FALSE, main="Origination and Extinction rate of Branching")
       ,boxes.col="systemCol", ylab="Rate")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)
legend("topright",legend = c("Origination","Extinction"),
       col= ori_ext, pch = 15)
lines(dmc_br$mid,dmc_br$oriProp, type="l", col="darkgreen",lwd=2)
lines(dmc_br$mid,dmc_br$extProp, type="l", col="red",lwd=2)


# origination and extinction rate for massive
ori_ext <- c("darkgreen", "red")
tsplot(stages, boxes="sys", shading="sys", xlim=52:95,
       plot.args=list(axes=FALSE, main="Origination and Extinction rate of Massive")
       ,boxes.col="systemCol", ylab="Rate")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)
legend("topright",legend = c("Origination","Extinction"),
       col= ori_ext, pch = 15)
lines(dmc_ma$mid,dmc_ma$oriProp, type="l", col="darkgreen",lwd=2)
lines(dmc_ma$mid,dmc_ma$extProp, type="l", col="red",lwd=2)



### extinction rate between branching and massive
mycols <- c("orange", "brown")
tsplot(stages, boxes="sys", shading="sys", xlim=52:95,
       plot.args=list(axes=FALSE, main="Extinction rate between branching and massive")
       ,boxes.col="systemCol", ylab="Extinction Rate")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)
legend("topright",legend = c("Massive","Branching"),
       col= mycols, pch = 15)
lines(dmc_ma$mid,dmc_ma$extProp, type="l", col="orange",lwd=2)
lines(dmc_br$mid,dmc_br$extProp, type="l", col="brown",lwd=2)


### comparing extinction rate
## boxplot extinction
quartz()
mycols_box <- c("brown","orange")
boxplot(dmc_br$extProp, dmc_ma$extProp, main="Coral Morphology Extinction Rate",
        xlab="Morphology", ylab="Extinction Rate",col = mycols_box,
        names = c("Branching","Massive"))
legend("topright",legend = c("branching","massive"),
       col= mycols_box, pch = 15)
# create new data for origination rate
ext_bra <- dmc_br$extProp
ext_mas <- dmc_ma$extProp
ext_morp <- data.frame(ext_bra,ext_mas)
# data are not normally distributed, Wilcoxon rank-sum test (non-parametric alternative)
wilcox.test(ext_bra,ext_mas, data = ext_morp)

mean(dmc_br$extProp)
mean(dmc_ma$extProp)
median(dmc_br$extProp)
median(dmc_ma$extProp)

## turnover rate
dmc_br$turnover <- dmc_br$extProp + dmc_br$oriProp
dmc_ma$turnover <- dmc_ma$extProp + dmc_ma$oriProp

##plot turnover rate
tsplot(stages, boxes="sys", shading="sys", xlim=52:95,
       plot.args=list(axes=FALSE, main="Turnover Rate of Coral Morphology")
       ,boxes.col="systemCol", ylab="Turnover Rate")
axis(1, at=seq(250, 0, -25), labels=seq(250, 0, -25))
axis(2)
legend("topright",legend = c("Massive","Branching"),
       col= mycols, pch = 15)
lines(dmc_br$mid,dmc_br$turnover, type="l", col="brown",lwd=2)
lines(dmc_ma$mid,dmc_ma$turnover, type="l", col="orange",lwd=2)

## Boxplot Turnover rate
quartz()
mycols_box <- c("brown","orange")
boxplot(dmc_br$turnover, dmc_ma$turnover, main="Coral Morphology Turnover Rate",
        xlab="Morphology", ylab="Turnover Rate",col = mycols_box,
        names = c("Branching","Massive"))
legend("topright",legend = c("branching","massive"),
       col= mycols_box, pch = 15)

# create new data for turnover rate
turnover_branching <- dmc_br$turnover
turnover_massive <- dmc_ma$turnover
turnover_morp <- data.frame(turnover_branching,turnover_massive)
# data are not normally distributed, Wilcoxon rank-sum test (non-parametric alternative)
wilcox.test(turnover_branching,turnover_massive, data = turnover_morp)
# not significant

sum(dmc_br$turnover)
sum(dmc_ma$turnover)
mean(dmc_br$turnover)
mean(dmc_ma$turnover)
median(dmc_br$turnover)
median(dmc_ma$turnover)

##### Cross correlation between extinction rate and proportional coral growth forms 
## generalized difference of overall coral extinction
cor_morp <- numeric()
cor <- acf(coral$extProp)
for (i in 1:length(coral$extProp)-1) cor_morp[i] <- coral$extProp[i+1]-cor$acf[2]*coral$extProp[i]
acf(cor_morp)
cor_morp
hist(cor_morp)
plot(density(cor_morp))
plot(density(branch))
plot(density(massive))

## generalized difference for branching proportion
acf(p.morph[,1]) # autocorrelation
branch <- numeric()
br <- acf(p.morph[,1])
for (i in 1:length(p.morph[,1])-1) branch[i] <- p.morph[,1][i+1]-br$acf[2]*p.morph[,1][i]
acf(branch)
branch

## generalized difference for massive proportion
acf(p.morph[,2]) # autocorrelation
massive <- numeric()
mas <- acf(p.morph[,2])
for (i in 1:length(p.morph[,2])-1) massive[i] <- p.morph[,2][i+1]-mas$acf[2]*p.morph[,2][i]
acf(massive)
massive


### cross correlation overall extinction
## branching before generalized differences
ccf(coral$extProp,p.morph[,1])
## after generalized differences
ccf(cor_morp,branch, main = "Overall extinction rate and branching morphology")
## massive before generalized differences
ccf(coral$extProp,p.morph[,2])
## massive after generalized differences
ccf(cor_morp,massive, main = "Overall extinction rate and massive morphology")

## cor_morp is non-normal distributed (positive skew) that's why I used glm
### after difference generalized
## glm coral extinction against branching community
ext_bra_mod <- glm(branch ~ cor_morp)
summary(ext_bra_mod)
visreg(ext_bra_mod, xlab= "Coral Extinction", ylab= "Branching Growth Form")

## glm extinction against massive community
ext_mas_mod <- glm(massive ~ cor_morp)
summary(ext_mas_mod)
visreg(ext_mas_mod, xlab= "Coral Extinction", ylab= "Massive Growth Form")

?lm

## glm extinction against branching diversity
ext_bra_div_mod <- glm(bra_div ~ cor_morp)
summary(ext_bra_div_mod)
visreg(ext_bra_div_mod)

## glm extinction against branching diversity
ext_mas_div_mod <- glm(mas_div ~ cor_morp)
summary(ext_mas_div_mod)
visreg(ext_mas_div_mod)

#### 7 Genera Duration
## Boxplot Diversity
mycols_box <- c("brown","orange")
boxplot(dmc_br$divCSIB, dmc_ma$divCSIB, main="Coral Growth Form Diversity",
        xlab="Morphology", ylab="Corrected subsampled in bin",col = mycols_box,
        names = c("Branching","Massive"))
legend("topright",legend = c("branching","massive"),
       col= mycols_box, pch = 15)

wilcox.test(dmc_br$divSIB, dmc_ma$divSIB)

summary(dmc_br$divSIB)
summary(dmc_ma$divSIB)


#############
######## 7 Genera duration ########
bra.durat <- fadlad(bra_morph, age="mid", tax="genus")
mas.durat <- fadlad(mas_morph, age="mid", tax="genus")


mycols_box <- c("brown","orange")
boxplot(bra.durat$duration,  mas.durat$duration, main="Coral Growth Form Duration",
        xlab="Morphology", ylab="Age (Ma)",col = mycols_box,
        names = c("Branching","Massive"))
legend("topright",legend = c("branching","massive"),
       col= mycols_box, pch = 15)
wilcox.test(bra.durat$duration , mas.durat$duration)


