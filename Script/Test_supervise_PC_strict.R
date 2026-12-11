library(data.table)
library(ggplot2)
library(rsample)
library(tidyverse)
library(MammalMethylClock)
library(superpc)
source("./Script/Fit_epiClocks.R")
source("./Script/Fit_dropUncert_epiClocks.R")


#### Prelim data prep ####
# using the R package subset of the data. >300 samples are available from Lu et al paper (data in 'mydata_GitHub.Rds')
# This dataset is probably a more realistic rapresentation of what available for wildlife
load("./Data/TutorialData/methdatConsortium_subset.rda")
datAllSamp <- methdatConsortium_subset
load("./Data/TutorialData/infoConsortium.rda")
infoAllSamp <- infoConsortium
anAge <- getAnAgeTable() %>%
  dplyr::filter(profiled == T) %>%
  dplyr::mutate(gestationYears = Gestation.Incubation..days. / 365) %>%
  dplyr::select(SpeciesLatinName, averagedMaturity.yrs, maxAgeCaesar, gestationYears)
infoAllSamp <- base::merge(infoAllSamp, anAge, by = "SpeciesLatinName", all.x = T, sort = F)

yxs.list <- alignDatToInfo(infoAllSamp, datAllSamp, "SID", "SID")
ys <- yxs.list[[1]]
xs <- yxs.list[[2]]
ys$Tissue <- factor(ys$Tissue)
ys$SpeciesLatinName <- factor(ys$SpeciesLatinName)
hist(ys$Age)
ys$AgeLL <- fun_llin3.trans(ys$Age, ys$averagedMaturity.yrs)
hist(ys$AgeLL)

# Note keeping the label 'AgeYrs' to get the functions to work, but this is LL transformed
meta <- data.table(RNR=seq_along(ys$AgeLL), AgeYrs=ys$AgeLL, 
                   AgeClass=cut(ys$Age, breaks=0:ceiling(max(ys$Age)))) 
nFolds <- 8

txs <- t(xs)
train_data <- list(
  x = txs,
  y = ys$AgeLL,
  featurenames = rownames(txs)
)

spc_fit <- superpc.train(
  data = train_data,
  type = "regression"
)

set.seed(456)

spc_cv <- superpc.cv(
  fit = spc_fit,
  data = train_data,
  n.threshold = 50,
  n.fold = nFolds,
  n.components = 3,
  min.features = 1,
  max.features = nrow(txs),
  compute.fullcv = TRUE,
  compute.preval = TRUE
)

# Inspect the CV curve
superpc.plotcv(
  spc_cv
)

# Pick the position of the top score
# take the first if there multiple identical values
maxscore <- which(spc_cv$scor == max(spc_cv$scor, na.rm = TRUE), arr.ind = TRUE)[1, ] 
best_threshold <- spc_cv$thresholds[maxscore[2]]

# Apply that threshold to the FULL data scores
predictorsInd <- which(abs(spc_fit$feature.scores) >= best_threshold)

# Subset xs safely (drop = FALSE prevents R from turning 1 column into a vector)
subxs <- xs[, predictorsInd, drop = FALSE]

set.seed(13)
kfolds <- rsample::vfold_cv(data=cbind(meta, subxs), v=nFolds, strata="AgeClass")

#### informative Narrow ####
ls_fit_informativeNarrow_subStrict <- fit_clocks(nFolds, kfolds, ageTrans=TRUE,
                                       maturity=ys$averagedMaturity.yrs[1], 
                                       lnstd="narrow", glmnet_alpha=0.5, glmnet_lambda="1se",
                                       qInterval = 4, cert=TRUE, PCvar = 0.99999,
                                       #niter_cert=c(250, 500), nburnin_cert=c(50, 200), # testing
                                       #niter_uncert=c(100, 100), nburnin_uncert=c(50, 50), 
                                       niter_cert=c(50000, 60000), nburnin_cert=c(25000, 30000),
                                       niter_uncert=c(120000, 120000), nburnin_uncert=c(75000, 75000), 
                                       propUncert=c(0.3, 0.4, 0.5), y_min="informative",
                                       pathResults="./BaboonResultsInformativeNarrow_subStrictsetX", 
                                       pathConvergence="./BaboonConvergenceInformativeNarrow_subStrictsetX")
save(list=c("kfolds", "ls_fit_informativeNarrow_subStrict"), 
     file = file.path("./BaboonResultsInformativeNarrow_subStrictsetX", "list_informativeNarrow_subStrict.rda"))


#### Raw predictors ####
ls_fitInfoNarrow_subRawStrict <- fit_clocks(nFolds, kfolds, ageTrans=TRUE, 
                                maturity=ys$averagedMaturity.yrs[1],
                           lnstd="narrow", glmnet_alpha=0.5, glmnet_lambda="1se", 
                           PCR = FALSE, qInterval = 4,
                           # niter_cert=c(250, 50), nburnin_cert=c(50, 20), # testing
                           # niter_uncert=c(100, 100), nburnin_uncert=c(50, 50),
                           niter_cert=c(50000, 60000), nburnin_cert=c(25000, 30000),
                           niter_uncert=c(120000, 120000), nburnin_uncert=c(75000, 75000),
                           propUncert=c(0.3, 0.4, 0.5), y_min="informative", HS=FALSE,
                           pathResults="./BaboonResultsInfoNarrow_subRawStrict",
                           pathConvergence="./BaboonConvergenceInfoNarrow_subRawStrict")
save(list=c("kfolds", "ls_fitInfoNarrow_subRawStrict"),
     file = file.path("./BaboonResultsInfoNarrow_subRawStrict", "list_fitInfoNarrow_subRawStrict.rda"))

# HS
ls_fitInfoNarrow_subRawStrict_HS <- fit_clocks(nFolds, kfolds, ageTrans=TRUE, 
                                      maturity=ys$averagedMaturity.yrs[1],
                                      lnstd="narrow", glmnet_alpha=0.5, glmnet_lambda="1se", 
                                      PCR = FALSE, qInterval = 4,
                                      # niter_cert=c(250, 50), nburnin_cert=c(50, 20), # testing
                                      # niter_uncert=c(100, 100), nburnin_uncert=c(50, 50),
                                      niter_cert=c(50000, 60000), nburnin_cert=c(25000, 30000),
                                      niter_uncert=c(120000, 120000), nburnin_uncert=c(75000, 75000),
                                      propUncert=c(0.3, 0.4, 0.5), y_min="informative", SSL=FALSE,
                                      pathResults="./BaboonResultsInfoNarrow_subRawStrict_HS",
                                      pathConvergence="./BaboonConvergenceInfoNarrow_subRawStrict_HS")
save(list=c("kfolds", "ls_fitInfoNarrow_subRawStrict_HS"),
     file = file.path("./BaboonResultsInfoNarrow_subRawStrict_HS", "list_fitInfoNarrow_subRawStrict_HS.rda"))
