source("R/00_paths.R"); setwd(paths$fits)


library(INLA)
library(Matrix)
library(tidyverse)




completeDataPollinators<- readRDS(paths$pollinator_data)




ggplot(completeDataPollinators, aes(x = Year, y = Number, color = Datasource_ID))+
  geom_line()+
  geom_point()+
  stat_smooth(method = 'lm', col = 'black')+ 
  scale_y_continuous(trans='log10')+
  facet_wrap(.~ Datasource_ID, scales = 'free')


threads = 4

# define prior for RE
#sd.res <- 3 * sd(log(completeDataPollinators$NumberRounded[is.finite(log(completeDataPollinators$NumberRounded))]), na.rm = T) 
sd.res <- 0.3
sd.res <- 0.1 # try out 15.11.2025 - this gives almost exactly the same estimates for slope and intercept random effects

prior.prec <- list(prec = list(prior = "pc.prec", param = c(sd.res, 0.01))) #1% prob bigger than 0.3

completeDataPollinators$E <- exp(8)
completeDataPollinators$iYear.scale <- scale(completeDataPollinators$iYear)
val <- range(completeDataPollinators$iYear)

plot.id.values <- unique(sort(completeDataPollinators$Plot_ID))
plot.id.inverse <- rep(NA, max(plot.id.values))
plot.id.inverse[plot.id.values] <- 1:length(plot.id.values)
completeDataPollinators$Plot_ID_rep <- plot.id.inverse[completeDataPollinators$Plot_ID]



# for later weighted analysis 
# make predictor matrix based on Anne's weights: 
# bee: 1
# butterfly: 0.44
# syrphids: 0.43
# moth: 0.3

#then the weights become: 
beeW <-  1/1
butterflyW <- 1/0.44
hoverflyW <- 1/0.43
mothW <- 1/0.3

completeDataPollinators$weight<- 1
completeDataPollinators$weight[completeDataPollinators$pollinatorGroup == "Butterflies"] <- butterflyW
completeDataPollinators$weight[completeDataPollinators$pollinatorGroup == "Hoverflies"] <- hoverflyW
completeDataPollinators$weight[completeDataPollinators$pollinatorGroup == "Moths"] <- mothW

# make predictor matrix

matr <- Diagonal(n = nrow(completeDataPollinators), x = completeDataPollinators$weight)



#Poisson global model no weighting #####
# inlaPolglobalModel1 <-
#     inla(NumberRounded ~ cYear +
#              f(Period_4INLA,                             model='iid', hyper = prior.prec)+
#              f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
#              f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
#              f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
#             f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
#              f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
#              f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
#              f(iYear, model='ar1', ##constr = TRUE,
#                values = seq(val[1], val[2]),
#                hyper = list(prec = list(prior = "pc.prec",
#                                         param = c(sd.res, 0.01)),
#                             rho = list(prior = "pc.cor1",
#                                        param = c(0.95, 0.5))),
#                replicate=Plot_ID_rep), # auto regression at plot level
#          family = 'Poisson',
#          offset = log(E),
#          control.compute = list(
#              config = TRUE,
#              dic=TRUE,
#              waic=TRUE,
#              cpo = TRUE ),
#          control.predictor = list(link = 1) ,
#          verbose = F,
#          quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,
#          num.threads = threads,
#          control.fixed = list(prec = 1, prec.intercept = 1),
#          data=completeDataPollinators)
# 
# fixedPois<- inlaPolglobalModel1$summary.fixed
# perc <- (exp(fixedPois$mean[2] )  *100) - 100 ; perc


# neg binom model 

inlaPolglobalModel2 <-
  inla(NumberRounded ~ cYear + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1) , 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDataPollinators) 

# models with no prior gives almost exact same slope estimate 
summary(inlaPolglobalModel2)
fixed<- inlaPolglobalModel2$summary.fixed

perc <- (exp(fixed$mean[2] )  *100) - 100 ; perc


inlaPolglobalModel2SUMMARY<- inlaPolglobalModel2$summary.fixed
saveRDS(inlaPolglobalModel2SUMMARY, "inlaPolglobalModel2SUMMARY.rds")

model<- inlaPolglobalModel2


########### I stopped here...
#stop("XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX")


table(inlaPolglobalModel2$cpo$failure)
cpo = inlaPolglobalModel2$cpo$cpo
ind <- 1:length(cpo)
df = data.frame(ind,cpo,
                realm=completeDataPollinators$Realm,
                unit=completeDataPollinators$Unit,
                dataset=completeDataPollinators$Datasource_ID)

ggplot(aes(x= ind,y=cpo),
       data=subset(df,cpo<0.05))+
  geom_point(aes(colour=factor(dataset))) # I have no idea what this should tell me

pit <- inlaPolglobalModel2$cpo$pit
n = length(sort(pit))
samples <- (1:n)/(n+1)
plot(samples, sort(pit), xlab="uniform quantiles", ylab="Sorted PIT values")
abline(0,1)


# observed vs predicted
completeDataPollinators$preds <- inlaPolglobalModel2$summary.fitted.values$mean  #need to have control.predictor = list(link = 1) in model
ggplot(completeDataPollinators,aes(x=log(preds),y=log(Number)))+
  geom_point ()+ #aes(color = Realm), size =sz
  geom_abline(slope=1,intercept=0)
# not great
  # scale_color_manual(values = col.scheme.realm, guide = FALSE)+
  # xlab ("Predicted values") + ylab ("Observed values")+
  # facet_wrap(Continent~Realm, scales = "free")+
  # theme_clean + 
  # theme( strip.background = element_blank())




# Table S3 NOT WORKING YET #####

# #pull out variance
# 
# inla1<-inlaRealm
# tauPlot <-inla1$marginals.hyperpar$`Precision for Plot_ID_4INLA`
# tauDatasource <-inla1$marginals.hyperpar$`Precision for Datasource_ID_4INLA`
# tauPeriod <-inla1$marginals.hyperpar$`Precision for Period_4INLA`
# tauLocation <-inla1$marginals.hyperpar$`Precision for Location_4INLA`
# tauPlotR <-inla1$marginals.hyperpar$`Precision for Plot_ID_4INLAR`
# tauLocationR<-inla1$marginals.hyperpar$`Precision for Location_4INLAR`
# tauDatasourceR <-inla1$marginals.hyperpar$`Precision for Datasource_ID_4INLAR`
# 
# #convert to standard deviations
# myfun <- function(x){1/sqrt(x)}
# sigmaPlot <- inla.emarginal(myfun,tauPlot)
# sigmaDatasource <- inla.emarginal(myfun,tauDatasource)
# sigmaPeriod <- inla.emarginal(myfun,tauPeriod)
# sigmaLocation <- inla.emarginal(myfun,tauLocation)
# sigmaPlotR <- inla.emarginal(myfun,tauPlotR)
# sigmaLocationR <- inla.emarginal(myfun,tauLocationR)
# sigmaDatasourceR <- inla.emarginal(myfun,tauDatasourceR)
# 
# data.frame(Plot_intercept = sigmaPlot, 
#            Dataset_intercept = sigmaDatasource,
#            Location_intercept = sigmaLocation,
#            Period_intercept = sigmaPeriod,
#            Plot_slope = sigmaPlotR,
#            Location_slope = sigmaLocationR,
#            Dataset_slope = sigmaDatasourceR)
# 
# 
# 




#assign(as.character(parameters$model_name[i]), model)
fixedNb = inlaPolglobalModel2$summary.fixed




#saveRDS (model, file =  "model_outputs/inlaPolglobalModel1_TEST.rds")
#saveRDS (fixed, file =  "model_outputs/inlaPolglobalModel1SUMMARY.rds")



# extract posterior marginals and sample posteriors
# m <-  data.frame(Metric = metric, 
# 		 Realm = "Freshwater",
# 		 inla.smarginal(model$marginals.fixed$`RealmFreshwater:cYear`, factor = 50))
n <-  data.frame(Realm = "Pollinators",
                 inla.smarginal(inlaPolglobalModel1$marginals.fixed$`cYear`, factor = 50))
marg<- n#rbind(m,n)

marg$y80<- marg$y
#marg$y80  [ marg$Realm == "Freshwater"  & marg$x< fixed["RealmFreshwater:cYear", "0.1quant"] ]<- NA # allocate 0 to evrything below the 80% quantile 
#marg$y80  [ marg$Realm == "Freshwater"  & marg$x> fixed["RealmFreshwater:cYear", "0.9quant"] ]<- NA
marg$y80  [  marg$x< fixed["cYear", "0.1quant"] ]<- NA # allocate 0 to everything below the 80% quantile 
marg$y80  [  marg$x> fixed["cYear", "0.9quant"] ]<- NA
marg$y90<- marg$y
#marg$y90  [ marg$Realm == "Freshwater"  & marg$x< fixed["RealmFreshwater:cYear", "0.05quant"] ]<- NA # allocate 0 to evrything below the 90% quantile 
#marg$y90  [ marg$Realm == "Freshwater"  & marg$x> fixed["RealmFreshwater:cYear", "0.95quant"] ]<- NA
marg$y90  [  marg$x< fixed["cYear", "0.05quant"] ]<- NA # allocate 0 to everything below the 90% quantile 
marg$y90  [  marg$x> fixed["cYear", "0.95quant"] ]<- NA
marg$y95<- marg$y
#marg$y95  [ marg$Realm == "Freshwater"  & marg$x< fixed["RealmFreshwater:cYear", "0.025quant"] ]<- NA # allocate 0 to evrything below the 95% quantile 
#marg$y95  [ marg$Realm == "Freshwater"  & marg$x> fixed["RealmFreshwater:cYear", "0.975quant"] ]<- NA
marg$y95  [  marg$x< fixed["cYear", "0.025quant"] ]<- NA # allocate 0 to everything below the 95% quantile 
marg$y95  [  marg$x> fixed["cYear", "0.975quant"] ]<- NA


#marg_file <- file.path(output_dir, )

saveRDS (marg, file =  "inlaPolglobalModelNB_Marginal.rds")


RandEfDataset <- 	unique(completeDataPollinators[,c("Datasource_ID", "Datasource_name", "Datasource_4INLA", "Datasource_4INLAslope", "Realm")])
#pull out random intercepts and slopes:

model<- inlaPolglobalModel2
#data source ID
intercepts     <- model$summary.random$Datasource_4INLA
slopes         <- model$summary.random$Datasource_4INLAslope
slopes_Location<-model$summary.random$DatasourceLoc_4INLAslope
slopes_plot    <-model$summary.random$DatasourceLocPlot_4INLAslope
names(intercepts)[2:ncol(intercepts)]      <- paste("Datasource_Intercept_", names(intercepts)[2:ncol(intercepts)]) # names for dataset intercepts
names(slopes)[2:ncol(intercepts)]          <- paste("Datasource_Slope_", names(slopes)[2:ncol(intercepts)])             # names for dataset slopes
names(slopes_Location)[2:ncol(intercepts)] <- paste("Loc_slp_", names(slopes_Location)[2:ncol(intercepts)]) # names for Location slopes
names(slopes_plot)[2:ncol(intercepts)]     <- paste("Plot_slp_", names(slopes_plot)[2:ncol(intercepts)])        # names for plot slopes

# datasource level slopes for Fig 1
RandEfDataset <- merge(RandEfDataset, intercepts, by.x="Datasource_ID", by.y="ID")
RandEfDataset <- merge(RandEfDataset, slopes, by.x="Datasource_ID", by.y="ID")

# add up fixed slope and random slopes

fx<-data.frame(Realm =  "Pollinators", #
               fixedSlp = model$summary.fixed$mean[2], 
               fixedIntercept = (model$summary.fixed$mean[1]  ) )
RandEfDataset <- cbind(RandEfDataset, fx)
RandEfDataset$slope <- RandEfDataset$'Datasource_Slope_ mean'+ RandEfDataset$fixedSlp # sum of fixed and random slopes  
RandEfDataset$intercept <- RandEfDataset$'Datasource_Intercept_ mean'+ RandEfDataset$fixedIntercept # sum of fixed and random slopes  

randEffects<- data.frame(Datasource_ID = RandEfDataset$Datasource_ID, 
                         Datasource_name =  RandEfDataset$Datasource_name, 
                        randomSlopeNB0.1 = RandEfDataset$slope, 
                        randomInterceptNB0.1 = RandEfDataset$intercept)

#randEffects2<- merge(randEffects, randEffectsNB0.3)

# how are the random effects correlated among priors?
# cor(randEffects2$randomSlopeNB0.3, randEffects2$randomSlopeNB0.1) # almost perfectly
# 
# ggplot(randEffects2, aes(x = randomSlopeNB0.1, y = randomSlopeNB0.3))+
#   geom_point()+
#   geom_vline(xintercept =  0)+ geom_hline(yintercept = 0)+
#   geom_abline(intercept = 0, slope = 1)+
#   xlim(-0.6, 0.6)+ ylim(-0.6,0.6)+
#   ggtitle("prior 0.3 on both")
# 
# 
# saveRDS (RandEfDataset, file =  "inlaPolglobalModel1_randomSlopes.rds")

#+
#			 f(iYear, model='ou', replicate=as.numeric(TaxonPlot_4INLA), 
#			hyper = list(theta1 = list(prior='pc.prec')))

#+
#			 f(iYear, model='ou', 
#			hyper = list(theta1 = list(prior='pc.prec')))





# all random slopes NOT SURE WHY I NEED THIS
allRandEf <- 	unique(completeDataPollinators[,c("Datasource_ID", "Datasource_name", "Datasource_4INLA", 
                                            "Datasource_4INLAslope", "Realm", 'DatasourceLocPlot_4INLAslope', "DatasourceLoc_4INLAslope" )])




slopes_study         <- inlaPolglobalModel2$summary.random$Datasource_4INLAs
names(slopes_study)[2:ncol(slopes_study)] <- paste0("Study_Slope_", names(slopes_study)[2:ncol(slopes_study)])             # names for dataset slopes
allRandEf<- merge(allRandEf, slopes_study, by.x="Datasource_4INLAslope", by.y="ID", all = T )

slopes_Location<-inlaPolglobalModel2$summary.random$DatasourceLoc_4INLAslope
names(slopes_Location)[2:ncol(slopes_Location)] <- paste0("Loc_slp_", names(slopes_Location)[2:ncol(slopes_Location)]) # names for Location slopes
allRandEf<- merge(allRandEf, slopes_Location, by.x="Location_4INLAslope", by.y="ID", all = T )

slopes_plot    <-inlaPolglobalModel2$summary.random$DatasourceLocPlot_4INLAslope
names(slopes_plot)[2:ncol(slopes_plot)]     <- paste0("Plot_slp_", names(slopes_plot)[2:ncol(slopes_plot)])        # names for plot slopes
allRandEf<- merge(allRandEf, slopes_plot, by.x="Plot_ID_4INLAslope", by.y="ID", all = T )

# slopes_polGroup <- inlaPolglobalModel1$summary.random$TaxonPlot_4INLAs
# names(slopes_spec)[2:ncol(slopes_spec)] <- paste0("Spec_Slope_", names(slopes_spec)[2:ncol(slopes_spec)])             # names for dataset slopes
# allRandEf<- merge(allRandEf, slopes_spec, by.x="TaxonPlot_4INLAs", by.y="ID", all = T )
# 

#All_rand_file <- file.path(output_dir, "allRandomSlopes.rds")


saveRDS (allRandEf, file =  "inlaPolglobalModel2_rand_.rds")










#############################################
# continent model, no weighting  #####

# how many datasets per continent? 
conts<- unique( cbind(completeDataPollinators$Datasource_ID, completeDataPollinators$Continent, as.character(completeDataPollinators$pollinatorGroup)))
table(conts[,2], conts[,3])
# merge all of latin america, remove Aftica and Oceania 

completeDataPollinators$Continent2<- completeDataPollinators$Continent
completeDataPollinators$Continent2[completeDataPollinators$Continent2 == "Central America"]<- 'Latin America'
completeDataPollinators$Continent2[completeDataPollinators$Continent2 == "South America"]<- 'Latin America'

#separate east and west Europe along iron curtain 
completeDataPollinators$Continent2[completeDataPollinators$Continent == "Europe" &
                                     completeDataPollinators$Country %in% c("Czech republic", "Slovakia", "Hungary","Russia" )]<- 'Europe East'
completeDataPollinators$Continent2[ completeDataPollinators$Country %in% c("Denmark", "United Kingdom",   "Spain"   ,
                                                                           "Germany"  ,"Ireland" , "Netherlands"   ,"Finland","Norway"    )]<- 'Europe West'
conts2<-as.data.frame(unique(cbind(completeDataPollinators$Datasource_name, 
                                   completeDataPollinators$Continent2, 
                                   as.character(completeDataPollinators$pollinatorGroup))))
arrange(conts2, V2)
#Table S1
table(conts2[,2], conts2[,3]) # no bees in eastern Europe! 

completeDataPollinatorsSel<- subset(completeDataPollinators, Continent != 'Africa' & Continent != "Oceania")
dim(completeDataPollinatorsSel)

# inlaPolcontinentModel1 <-
#   inla(NumberRounded ~ Continent2 + cYear : Continent2 + 
#          f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
#          f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
#          f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
#          f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
#          f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
#          f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
#          f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
#          f(iYear, model='ar1', ##constr = TRUE, 
#            values = seq(val[1], val[2]),
#            hyper = list(prec = list(prior = "pc.prec",
#                                     param = c(sd.res, 0.01)),
#                         rho = list(prior = "pc.cor1",
#                                    param = c(0.95, 0.5))), 
#            replicate=Plot_ID_rep), # auto regression at plot level
#        family = 'Poisson',
#        offset = log(E), 
#        control.compute = list( 
#          config = TRUE, 
#          dic=TRUE,
#          waic=TRUE, 
#          cpo = TRUE ), 
#        control.predictor = list(link = 1) , 
#        verbose = F, 
#        quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
#        num.threads = threads, 
#        control.fixed = list(prec = 1, prec.intercept = 1), 
#        data=completeDataPollinatorsSel) 
# 



#neg binom 
inlaPolcontinentModel2 <-
  inla(NumberRounded ~ Continent2 + cYear : Continent2 + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1) , 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDataPollinatorsSel) 

fixedContNb<- (inlaPolcontinentModel2$summary.fixed)[6:10,]
summary(inlaPolcontinentModel2)


perc <- (exp(fixedContNb$mean )  *100) - 100 ; perc

inlaPolcontinentModel2$summary.fixed

inlaPolcontinentModel2SUMMARY<- inlaPolcontinentModel2$summary.fixed
saveRDS(inlaPolcontinentModel2SUMMARY, "inlaPolcontinentModel2SUMMARY.rds")


# compare poisson and Nb models
library(inlatools)

hist(residuals(inlaPolcontinentModel1))
hist(residuals(inlaPolcontinentModel2))
min(residuals(inlaPolcontinentModel1), na.rm = T)
max(residuals(inlaPolcontinentModel1), na.rm = T)
min(residuals(inlaPolcontinentModel2), na.rm = T)
max(residuals(inlaPolcontinentModel2), na.rm = T)
# nega biom is much better


completeDataPollinatorsSel$resCont<- residuals(inlaPolcontinentModel2)
completeDataPollinatorsSel$predsCont <- inlaPolcontinentModel2$summary.fitted.values$mean  #need to have control.predictor = list(link = 1) in model
ggplot(completeDataPollinatorsSel,aes(x=log(predsCont),y=log(Number), col = Datasource_name))+
  geom_point ()+ #aes(color = Realm), size =sz
  geom_abline(slope=1,intercept=0)+
#  scale_color_manual(values = col.scheme.realm, guide = FALSE)+
  xlab ("Predicted values") + ylab ("Observed values")+
  facet_wrap(.~Continent2, scales = "free")#+
  theme_clean + 
  theme( strip.background = element_blank())

  
  
  # residuals vs 
  ggplot()+
    geom_point (aes(log(completeDataPollinatorsSel$predsCont), y=residuals(inlaPolcontinentModel2)))

  ggplot(completeDataPollinatorsSel, aes(y=resCont, x =log(predsCont)))+
    geom_point()
  

# quite a few outliers
  
worstResiduals<-   subset(completeDataPollinatorsSel, resCont< -2)
select(worstResiduals, c(Datasource_ID, Datasource_name, Period, Plot_name, Year, Number, predsCont,  resCont))# %>% 
  mutate(logN = log(Number), logPred = log(predsCont))

completeDataPollinatorsSel %>% 
  subset(Datasource_ID == "1543") %>%
  select( c(Datasource_ID,   Plot_name, Year, Period, Number, predsCont,  resCont)) 


unique(completeDataPollinatorsSel[, c("Datasource_name", "PollinatorGroup") ])

#############################################################################################
#sensitivity analysis with grouped dataset level random effects  ######
# groupings by Datasource_ID from dataset_groupings.csv (adds Datasource2/3 and their _4INLA indices)
source(file.path(paths$repo, "Scripts", "dataset groupings.R"))
completeDataPollinators <- add_dataset_groupings(completeDataPollinators)


length(unique(completeDataPollinatorsSel$Datasource2_4INLAslope))
inlaPolglobalModel2sens <-
  inla(NumberRounded ~ cYear + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource2_4INLA,                         model='iid', hyper = prior.prec)+
         f(Datasource2Loc_4INLA,                      model='iid', hyper = prior.prec)+
         f(Datasource2LocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource2_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(Datasource2Loc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(Datasource2LocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1) , 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
      # control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDataPollinators) 

(summary(inlaPolglobalModel2sens))

inlaPolglobalModel2sens$summary.fixed

inlaPolglobalModel2sensSUMMARY<- inlaPolglobalModel2sens$s
saveRDS(inlaPolglobalModel2sensSUMMARY, "inlaPolglobalModel2sensSUMMARY.rds")



# continent model sensitivity 
completeDataPollinatorsSel<- subset(completeDataPollinators, Continent != 'Africa' & Continent != "Oceania")


inlaPolcontinentModel2sens <-
  inla(NumberRounded ~ Continent2 + cYear : Continent2 + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource2_4INLA,                         model='iid', hyper = prior.prec)+
         f(Datasource2Loc_4INLA,                      model='iid', hyper = prior.prec)+
         f(Datasource2LocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource2_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(Datasource2Loc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(Datasource2LocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1) , 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDataPollinatorsSel) 


fixedCont<- inlaPolcontinentModel2sens$summary.fixed[6:10, ]

(exp(fixedCont$mean )  *100) - 100



inlaPolcontinentModel2sensSUMMARY<- summary(inlaPolcontinentModel2sens)
saveRDS(inlaPolcontinentModel2sensSUMMARY, "inlaPolcontinentModel2sensSUMMARY.rds")





inlaPolglobalModel3sens <-
  inla(NumberRounded ~ cYear + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource3_4INLA,                         model='iid', hyper = prior.prec)+
         f(Datasource3Loc_4INLA,                      model='iid', hyper = prior.prec)+
         f(Datasource3LocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource3_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(Datasource3Loc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(Datasource3LocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1) , 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       # control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDataPollinators) 


inlaPolglobalModel3sens$summary.fixed

(exp(inlaPolglobalModel3sens$summary.fixed$mean )  *100) - 100

inlaPolglobalModel3sensSUMMARY<- summary(inlaPolglobalModel3sens)
saveRDS(inlaPolglobalModel3sensSUMMARY, "inlaPolglobalModel3sensSUMMARY.rds")

  
  # continent model sensitivity 

inlaPolcontinentModel3sens <-
  inla(NumberRounded ~ Continent2 + cYear : Continent2 + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource3_4INLA,                         model='iid', hyper = prior.prec)+
         f(Datasource3Loc_4INLA,                      model='iid', hyper = prior.prec)+
         f(Datasource3LocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource3_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(Datasource3Loc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(Datasource3LocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1) , 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDataPollinatorsSel) 


inlaPolcontinentModel3sens$summary.fixed

(exp(inlaPolcontinentModel3sens$summary.fixed$mean )  *100) - 100


inlaPolcontinentModel3sens<- summary(inlaPolglobalModel3sens)
saveRDS(inlaPolcontinentModel3sens, "inlaPolcontinentModel3sensSUMMARY.rds")

  


##############################################################################################################
# Weighted analysis #####






inlaPolglobalModelWeighted2 <-
  inla(NumberRounded ~ cYear + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1, A = matr), 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDataPollinators) 

inlaPolglobalModelWeighted2SUMMARY<- inlaPolglobalModelWeighted2$summary.fixed


saveRDS(inlaPolglobalModelWeighted2SUMMARY, "inlaPolglobalModelWeightedSUMMARY.rds")

# compare: 
inlaPolglobalModel1SUMMARY <- readRDS("inlaPolglobalModel1SUMMARY.rds")
inlaPolglobalModel1SUMMARY$fixed # new estimates are LESS STEEP! 


# weighted continent model: 

inlaPolcontinentModelWeighed2 <-
  inla(NumberRounded ~ Continent2 + cYear : Continent2 + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1, A = matr), 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDataPollinatorsSel) 

# not working because some combinations continent and taxon are missing



conts2<-as.data.frame(unique(cbind(completeDataPollinators$Datasource_name, 
                                   completeDataPollinators$Continent2, 
                                   as.character(completeDataPollinators$pollinatorGroup))))
arrange(conts2, V2)
table(conts2[,2], conts2[,3]) # no bees in eastern Europe!, also others missing 
# can we impute this? 

names(completeDataPollinators)



dummy<- data.frame(Continent2  = rep(c("Europe East", "Latin America" ,"North America"), each = 40),
           Country_State =  rep(c("Russia", "Colombia" ,"Canada"), each = 40),
           pollinatorGroup =   rep(c("Bees", "Hoverflies", "Moths", "Hoverflies", "Moths", "Hoverflies" ), each = 20),
           Year      = rep(1:20, 6), 
           Number   = NA,
           NumberRounded = NA,
           Period  = 1,   
           Plot_ID    = rep(100000:100005, each = 20) ,
           Datasource_ID = rep(100000:100005, each = 20) ,
           Location = rep(100000:100005, each = 20) ,
           Datasource2 = rep(100000:100005, each = 20) ,
           Datasource3 = rep(100000:100005, each = 20) ,
           Sample_ID = rep(100000:100005, each = 20) ,
           E = exp(8))
           
polWeights<- data.frame(
  pollinatorGroup = c("Bees", "Butterflies", "Hoverflies", "Moths"  ),
  weight = c(1/1, 1/0.44, 1/0.43, 1/0.3) )

dummy<- merge(dummy, polWeights); dim(dummy)

# add variables by added by Harvard




           
 # add index values for Inla          
dummy2<- addIndiciesPol(dummy); dim(dummy2)
completeDatawDummy<- merge(completeDataPollinators, dummy2, all = T);   dim(completeDatawDummy)

dummy$iYear.scale <- scale(dummy$iYear)




plot.id.values <- unique(sort(completeDatawDummy$Plot_ID))
plot.id.inverse <- rep(NA, max(plot.id.values))
plot.id.inverse[plot.id.values] <-length(plot.id.values):1
completeDatawDummy$Plot_ID_rep <- plot.id.inverse[completeDatawDummy$Plot_ID]



                    
  
  
  
completeDatawDummySel<- subset(completeDatawDummy, Continent2 != 'Africa' & Continent2 != "Oceania")
dim(completeDatawDummySel)


conts3<-as.data.frame(unique(cbind(completeDatawDummySel$Datasource_ID, 
                                   completeDatawDummySel$Continent2, 
                                   as.character(completeDatawDummySel$pollinatorGroup))))

table(conts3[,2], conts3[,3]) # all combinations present now. 

# make new matrix
matr2 <- Diagonal(n = nrow(completeDatawDummySel), x = completeDatawDummySel$weight)



inlaPolcontinentModelWeighed2 <-
  inla(NumberRounded ~ Continent2 + cYear : Continent2 + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1, A = matr2), 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDatawDummySel) 
# takes a while
inlaPolcontinentModelWeighed2SUMMARY<- inlaPolcontinentModelWeighed2$summary.fixed
saveRDS(inlaPolcontinentModelWeighed2$summary.fixed, "inlaPolcontinentModelWeighed2SUMMARY.rds")

summary(inlaPolcontinentModelWeighed2)
weighted<- inlaPolcontinentModelWeighed2$summary.fixed

# compare to not weighted
inlaPolcontinentModel2SUMMARY <- readRDS( "inlaPolcontinentModel1SUMMARY.rds")
unweighted<- inlaPolcontinentModel2SUMMARY$fixed
# all slopes are much less steep, and not significantly declining, except Europe west and North america


c(weighted[1,1], (weighted[2:5, 1]+weighted[1,1]))

#plot this 
slopes<- data.frame(model = rep(c("weighted", "unweighted"), each = 5), 
           Continent = rep(c("Asia", "Europe East", "Europe West", "Latin America", "North America"), 2), 
           intcpt = 1,
           slp = c(weighted[ 6:10, 1], unweighted[ 6:10, 1]),
           x = 1:10,
           y = 1:10)
slopes$perc <- (exp(slopes$slp)  *100) - 100

ggplot(slopes, aes(x=x,y=y ))+
  ylim(0, 1)+ xlim(0,20) +
  geom_abline(data = slopes, aes(intercept =intcpt, slope = slp,color = Continent))+
  facet_grid(cols = vars(model))
  


# make final dataframe for Arndt #####

# load unweighted models
inlaPolglobalModel2SUMMARY<- readRDS("inlaPolglobalModel2SUMMARY.rds")
inlaPolcontinentModel2SUMMARY <- saveRDS("inlaPolcontinentModel2SUMMARY.rds")



results4models<- as.data.frame(rbind(inlaPolglobalModel2SUMMARY[2,], 
                                      inlaPolcontinentModel2SUMMARY[6:10,], 
                                     inlaPolglobalModelWeighted2SUMMARY[2,],
                                     inlaPolcontinentModelWeighed2SUMMARY[6:10,]) )




finalResults<- data.frame(model = rep(c("global", rep("continental", 5)),2), 
                          weighting = rep(c("not weighted", "weighted"), each = 6),
                          Region = c("Global", "Asia", "Europe East", "Europe West", "Latin America", "North America"),
                          logMean = results4models$mean, 
                          logsd = results4models$sd
)

finalResults<- cbind(finalResults, results4models[c("0.025quant", "0.05quant" ,"0.1quant", "0.9quant", "0.95quant", "0.975quant" )])
rownames(finalResults)<- NULL

# calculate yearly % of change
percChange<- as.data.frame(apply(finalResults[, c(4, 6:11)], 2, function(x) (exp(x)  *100) - 100))
colnames(percChange) <- paste0(colnames(percChange), "%")
colnames(percChange)[colnames(percChange) == "logMean%"] <- "mean%"

finalResults<- cbind(finalResults, percChange)

write.csv(finalResults, "final model estimates negBino 20250121.csv")


# make a graph of this

finalResults1<- finalResults
finalResults1$x <- 1: 12
finalResults1$y <- 1: 12

ggplot(finalResults1, aes(x=x,y=y ))+
   xlim(0,20) + #ylim(0, 1)+
  geom_abline(data = finalResults1, aes(intercept =1, slope = logMean, color = Region))+
  facet_grid(model~ weighting)




# sensitivity of weighted model ####

inlaPolcontinentModelwDummy <-
  inla(NumberRounded ~ Continent2 + cYear : Continent2 + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1),#, A = matr2), 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=completeDatawDummySel) 
# takes a while
summary(inlaPolcontinentModelwDummy)
inlaPolcontinentModelwDummy$summary.fixed




# do model for taxa to see if this explains the weaker slopes

# taxonmodel #####
inlaPolGroupModel <-
  inla(NumberRounded ~ pollinatorGroup + cYear : pollinatorGroup + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1), 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data= completeDataPollinators) #subset(completeDataPollinators, Datasource_name != "Panama bees")) 
# 
inlaPolGroupModelSUMMARY<- summary(inlaPolGroupModel)
summary(inlaPolGroupModel)$fixed
saveRDS(inlaPolGroupModelSUMMARY, "inlaPolgroupModelWeighed1SUMMARY.rds")

# how is it possible that bees are increasing? 

bees<- subset(completeDataPollinators, pollinatorGroup == "Bees" )
dim(bees)
unique(bees$Datasource_name)




RandEfDataset <- 	unique(completeDataPollinators[,c("Datasource_ID", "Datasource_name", "Datasource_4INLA", "Datasource_4INLAslope", "Realm")])
#pull out random intercepts and slopes:

model<- inlaPolGroupModel
#data source ID
intercepts     <- model$summary.random$Datasource_4INLA
slopes         <- model$summary.random$Datasource_4INLAslope
slopes_Location<-model$summary.random$DatasourceLoc_4INLAslope
slopes_plot    <-model$summary.random$DatasourceLocPlot_4INLAslope
names(intercepts)[2:ncol(intercepts)]      <- paste("Datasource_Intercept_", names(intercepts)[2:ncol(intercepts)]) # names for dataset intercepts
names(slopes)[2:ncol(intercepts)]          <- paste("Datasource_Slope_", names(slopes)[2:ncol(intercepts)])             # names for dataset slopes
names(slopes_Location)[2:ncol(intercepts)] <- paste("Loc_slp_", names(slopes_Location)[2:ncol(intercepts)]) # names for Location slopes
names(slopes_plot)[2:ncol(intercepts)]     <- paste("Plot_slp_", names(slopes_plot)[2:ncol(intercepts)])        # names for plot slopes

# datasource level slopes for Fig 1
RandEfDataset <- merge(RandEfDataset, intercepts, by.x="Datasource_4INLA", by.y="ID")
RandEfDataset <- merge(RandEfDataset, slopes, by.x="Datasource_4INLAslope", by.y="ID")

# add up fixed slope and random slopes

fx<-data.frame(Realm =  "Pollinators", #
               fixedSlp = model$summary.fixed$mean[2], 
               fixedIntercept = (model$summary.fixed$mean[1]  ) )
RandEfDataset <- cbind(RandEfDataset, fx)
RandEfDataset$slope <- RandEfDataset$'Datasource_Slope_ mean'+ RandEfDataset$fixedSlp # sum of fixed and random slopes  



saveRDS (RandEfDataset, file =  "inlaPolglobalModel1_randomSlopes.rds")







# calculate slope for individual datasets 

inlaTestModel2 <-
  inla(NumberRounded ~ cYear + 
       #  f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
     #    f(Datasource_4INLA,                         model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
      #   f(Datasource_4INLAslope,       iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1) , 
       verbose = F, 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=subset(completeDataPollinators, Datasource_ID == 1541)) 


inlaTestModel2$summary.fixed

# ecn moths: 'real' slope = 0.0015      random slope in global model = 0.16
# ECN butterflies: real = 0.0166                                      0.30
# Uk butterflies:          0.0486                                       0.54
# costa rica bf           -0.009                                      - 0.003 but looks positive in graph! 
# malaysia moths          -0.002                                      0.10
# ohio bf                 -.005                                       0.11
# UK moths                -0.01                                       0.11
# swengel bf grassland    -0.05                                       -0.43
# krefeld hovers          -0.085                                       -0.51
# panama bf               0.066                                       0.08





ggplot(subset(completeDataPollinators, Datasource_ID == 1378) , aes(x = Year, y = Number, color = Plot_ID))+
  geom_line()+
  geom_point()+
  stat_smooth(method = 'lm', col = 'black')+ 
  scale_y_continuous(trans='log10')+
  facet_wrap(.~ Period, scales = 'free')


# ok ok , lets make a loop running a model for each dataset 
studylist<- sort(unique(completeDataPollinators$Datasource_ID))

# place to put the data: 
randEffects$realSlope<- NA
randEffects$realIntercept<- NA
#row.names(randEffects)<- randEffects$Datasource_ID


#LOOP START

for (i in 36:length(studylist)){ 
x <- studylist[i]
print(i)

dat<- subset(completeDataPollinators, Datasource_ID == x)
print(unique(dat$Datasource_name))

if (length(unique(dat$Period)) >1){


mod1 <-
  inla(NumberRounded ~ cYear + 
         f(Period_4INLA,                             model='iid', hyper = prior.prec)+ 
         f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
         f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
         f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
         f(iYear, model='ar1', ##constr = TRUE, 
           values = seq(val[1], val[2]),
           hyper = list(prec = list(prior = "pc.prec",
                                    param = c(sd.res, 0.01)),
                        rho = list(prior = "pc.cor1",
                                   param = c(0.95, 0.5))), 
           replicate=Plot_ID_rep), # auto regression at plot level
       family = 'nbinomial',
       offset = log(E), 
       control.compute = list( 
         config = TRUE, 
         dic=TRUE,
         waic=TRUE, 
         cpo = TRUE ), 
       control.predictor = list(link = 1) , 
       quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
       num.threads = threads, 
       control.fixed = list(prec = 1, prec.intercept = 1), 
       data=dat) 
} else {
  mod1 <-
    inla(NumberRounded ~ cYear + 
            f(DatasourceLoc_4INLA,                      model='iid', hyper = prior.prec)+
           f(DatasourceLocPlot_4INLA,                  model='iid', hyper = prior.prec)+
           f(DatasourceLoc_4INLAslope,    iYear.scale, model='iid', hyper = prior.prec)+
           f(DatasourceLocPlot_4INLAslope,iYear.scale, model='iid', hyper = prior.prec)+
           f(iYear, model='ar1', ##constr = TRUE, 
             values = seq(val[1], val[2]),
             hyper = list(prec = list(prior = "pc.prec",
                                      param = c(sd.res, 0.01)),
                          rho = list(prior = "pc.cor1",
                                     param = c(0.95, 0.5))), 
             replicate=Plot_ID_rep), # auto regression at plot level
         family = 'nbinomial',
         offset = log(E), 
         control.compute = list( 
           config = TRUE, 
           dic=TRUE,
           waic=TRUE, 
           cpo = TRUE ), 
         control.predictor = list(link = 1) , 
         quantiles=c(0.001, 0.01, 0.025, 0.05, 0.1, 0.9, 0.95, 0.975, 0.99, 0.999)  ,    
         num.threads = threads, 
         control.fixed = list(prec = 1, prec.intercept = 1), 
         data=dat) 
  
}

sum<- mod1$summary.fixed

randEffects[i, 5] <- sum$mean[2] # store slope
randEffects[i, 6] <- sum$mean[1] # store intercept
}

#create variable to see which datasets have a sign flip
randEffects$flip<- ifelse((randEffects$randomSlope<0 & randEffects$realSlope>0) |
                      (randEffects$randomSlope>0 & randEffects$realSlope<0), TRUE,FALSE)
subset(randEffects, flip == TRUE)

names(randEffects)[names(randEffects) == "randomSlope"]<- "randomSlopeNB0.3"
names(randEffects)[names(randEffects) == "randomIntercept"]<- "randomInterceptNB0.3"
names(randEffects)[names(randEffects) == "realSlope"]<- "realSlopeNB0.3"
names(randEffects)[names(randEffects) == "realIntercept"]<- "realInterceptNB0.3"
head(randEffects)
write.csv(randEffects, "random vs real  NegBin prior 0.3 both.csv")


cor.test(randEffects$randomSlope, randEffects$realSlope)
# of course correlated
mean(randEffects$randomSlope, na.rm = T)
mean(randEffects$realSlope, na.rm = T)

ggplot(randEffects, aes(x = realSlope, y = randomSlope))+
  geom_point()+
  geom_vline(xintercept =  0)+ geom_hline(yintercept = 0)+
  geom_abline(intercept = 0, slope = 1)+
#  xlim(-0.6, 0.6)+ ylim(-0.6,0.6)+
  ggtitle("prior 0.3 on both")
# so weird


ggplot(randEffects, aes(x = realIntercept, y = randomIntercept))+
  geom_point()+
  geom_vline(xintercept =  0)+ geom_hline(yintercept = 0)+
  geom_abline(intercept = 0, slope = 1)
  
