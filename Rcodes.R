library(survival)
library(tidyverse)
library(doParallel)
library(foreach)
library(doRNG)
library(mice)

#################################
##### Data Generation ###########
#################################

expit <- function(x) exp(x) / (1 + exp(x))
# true parameters
theta1 <- c(3.91203, 0.15, 0.2, 0.48, -0.3) 
theta2 <- c(0.4054651, 0.5, 0.45, 0.3, -0.7) 
theta3 <- c(1, 2.5, -2) 

scen_2 <- function(n, theta1, theta2, cr, rt){
  n_200 <- list()
  for ( i in 1:2000) {
    
    A <- rbinom(n, 1, 0.5)
    X11 <- rbinom(n, 1, 0.4)
    X12 <- runif(n, 1, 2)
    X13 <- rnorm(n, 0, 1)
    X14 <- rnorm(n, 0.5, 1)
    
    eta <- rbinom(n, 1, 0.8)
    X21 <- rep(2,n)
    X21[eta==1] <- rbinom(sum(eta), 1, 0.6)
    B <- rep(NA, n)
    ##### 2nd stage treatment assignment mechanism
    B[eta==1] <- rbinom(sum(eta), 1, expit(theta3[1]+theta3[2]*X13[eta==1]+theta3[3]*X14[eta==1]))
    X22 <- runif(n, 0.5,1.5)
    p_data <- cbind(X11, X12, A, eta, X21, B, X22)
    
    t_gen <- function(x){
      rweibull(1, 2, exp(theta2[1]+theta2[2]*x[1]+theta2[3]*x[7]+theta2[4]*x[6]+theta2[5]*x[6]*x[1]))
    }
    T2 <- apply(p_data, 1, t_gen) # T2 is the generated for all subjects who entered 2nd stage, for censored need to be changed to C
    Bopt <- rep(NA, n)
    Bopt[eta==1] <- ifelse(theta2[4]+theta2[5]*X11[eta==1]>0, 1, 0)
    
    T2opt <- rep(NA, n)
    T2opt[eta==1] <- T2[eta==1]*exp((Bopt[eta==1]-B[eta==1])*(theta2[4]+theta2[5]*X11[eta==1]))
    
    t_gen_2 <- function(x){
      rweibull(1, 4, exp(theta1[1]+theta1[2]*x[1]+theta1[3]*x[2]+theta1[4]*x[3]+theta1[5]*x[2]*x[3]))
    }
    
    T_star <- apply(p_data, 1, t_gen_2)
    T1 <- ifelse(is.na(T2), T_star, T_star-T2opt)
    
    if(min(T1)<=0){
      next
    }
    
    Ttotal <- ifelse(is.na(T2), T1, T1+T2)
    
    p_data <- cbind(p_data, T2, Bopt, T2opt, T_star, T1, Ttotal)
    
    # censoring
    if (cr!=1) {
      C <- rexp(n, rt)
      delta <- ifelse(C<Ttotal, 0, 1)
      
      eta_observed <- ifelse(eta==1 & C<T1, 0, eta)
      
      B_2 <- ifelse(eta==1 & C<T1, NA, B)
      
      B_miss <- rep(NA, n)
      B_miss[eta_observed==1] <- rbinom(sum(eta_observed), 1, expit(theta4[1]+theta4[2]*X12[eta_observed==1]))
      B_observed <- rep(NA, n)
      B_observed[eta_observed==1] <- ifelse(B_miss[eta_observed==1]==1, NA, B_2[eta_observed==1])
      
      # observed time
      T_observed <- Ttotal
      T_observed[eta_observed==1 & delta==0] <- C[eta_observed==1 & delta==0]
      T_observed[eta_observed==0 & delta==0] <- C[eta_observed==0 & delta==0]
      
      T1_observed <- T1
      T1_observed[eta_observed==0 & delta==0] <- C[eta_observed==0 & delta==0]
      
      T2_observed <- T2
      T2_observed[eta_observed==1 & delta==0] <- T_observed[eta_observed==1 & delta==0]-T1_observed[eta_observed==1 & delta==0]
    }
    else {
      C <- NA
      delta <- 1
      eta_observed <- eta
      B_2 <- B
      
      B_miss <- rep(NA, n)
      B_miss[eta_observed==1] <- rbinom(sum(eta_observed), 1, expit(theta4[1]+theta4[2]*X12[eta_observed==1]))
      B_observed <- rep(NA, n)
      B_observed[eta_observed==1] <- ifelse(B_miss[eta_observed==1]==1, NA, B_2[eta_observed==1])
      
      # observed time
      T_observed <- Ttotal
      
      T1_observed <- T1
      
      T2_observed <- T2
    }
    
    p_data <- cbind(p_data,C, delta, eta_observed, B_2, B_miss, B_observed, T2_observed, T_observed, T1_observed, X13, X14)
    
    n_200[[i]] <- data.frame(p_data)
  }
  com_n_200 <- n_200[!sapply(n_200, is.null)]
  sce_n_200 <- com_n_200[1:1000]
  return(sce_n_200)
}

##########  missing 10%
theta4 <- c(-3.71805,0.991399) #10% B treatment missing rate

set.seed(41267)
sce_2_n500_c50_m10 <- scen_2(500, theta1, theta2, 0.5, 1/90)

set.seed(23657)
sce_2_n1000_c50_m10 <- scen_2(1000, theta1, theta2, 0.5, 1/90)

##########  missing 20%
theta4 <- c(-2.70805,0.868399) #20% B treatment missing rate

set.seed(41267)
sce_2_n500_c50_m20 <- scen_2(500, theta1, theta2, 0.5, 1/90)

set.seed(23657)
sce_2_n1000_c50_m20 <- scen_2(1000, theta1, theta2, 0.5, 1/90)

##########  missing 30%
theta4 <- c(-2.70805,1.223399) #30% B treatment missing rate

set.seed(41267)
sce_2_n500_c50_m30 <- scen_2(500, theta1, theta2, 0.5, 1/90)

set.seed(23657)
sce_2_n1000_c50_m30 <- scen_2(1000, theta1, theta2, 0.5, 1/90)

data_gen <- list(n500_c50_m10=sce_2_n500_c50_m10, n1000_c50_m10=sce_2_n1000_c50_m10,
                 
                 n500_c50_m20=sce_2_n500_c50_m20, n1000_c50_m20=sce_2_n1000_c50_m20,
                 
                 n500_c50_m30=sce_2_n500_c50_m30, n1000_c50_m30=sce_2_n1000_c50_m30
                 
)
saveRDS(data_gen, file = "paper_data_0.3_0.7_exp_B_mecha_c50.rds")


##################################################
##################################################
##########         Analysis              #########
##################################################
##################################################


##################################################
################### 2nd stage with IPW method
##################################################

mydata <- readRDS('paper_data_0.3_0.7_exp_B_mecha_c50.rds') #scenario 1 censoring 50%

nm <- names(mydata)
num <- length(mydata)

#subset patients enter 2nd stage
s_sub <- function(x) {
  x[x$eta_observed==1,]
}

#True parameters:
# 2nd stage:
beta2 <- c(-1, -0.9, -0.6, 1.4) #scenario 1
# 1st stage:
beta1 <- c(-0.6, -0.8, -1.92, 1.2) #scenario 1

stage_2_est <- matrix(NA, nrow = num, ncol = 9)

stage_2_correct_rule <- list()
for (s in 1:num) {
  cat("processing", s, "out of", num, "...", "\n")
  salvage <- lapply(mydata[[s]], s_sub)
  path_txt <- paste0(nm[s],".txt")
  
  cl <- makeCluster(3, outfile=path_txt)
  registerDoParallel(cl)
  registerDoRNG(seed = 2688*s)
  
  start_time <- Sys.time()
  r_n200_c10_miss10 <- foreach(k= 1:1000, .combine=rbind, .packages = c("survival", "dplyr", "tidyr")) %dopar% {
    dt <- salvage[[k]]
    # missing treatment
    ps_model <- glm(B_miss~X12, family = binomial, data=dt )
    pscore_miss <- ps_model$fitted.values
    dt$weight <- ifelse(dt$B_miss==1, 1/pscore_miss, 1/(1-pscore_miss))
    
    # treatmetn assignment probability
    dt_full <- dt %>% filter(B_miss==0)
    ps_trt <- glm(B_observed~X13+X14, family = binomial, data=dt_full)
    dt_full <- mutate(dt_full,
                      weight_trt=1/ps_trt$fitted.values)
    
    inter <- coxph(Surv(T2_observed, delta)~ X11+X22+B_observed+B_observed:X11+weight_trt,weights = weight, data=dt_full)
    coeff_B  <- inter$coefficients[[3]]
    coeff_B_X11  <- inter$coefficients[[5]]
    se <- sqrt(diag(inter$var))
    asy_SE_B  <- se[[3]]
    asy_SE_B_X11  <- se[[5]]
    B_low <- inter$coefficients[[3]]-1.96*se[[3]]
    B_up <- inter$coefficients[[3]]+1.96*se[[3]]
    B_X11_low <- inter$coefficients[[5]]-1.96*se[[5]]
    B_X11_up <- inter$coefficients[[5]]+1.96*se[[5]]
    cp_B  <- ifelse(B_low<=beta2[3] & beta2[3]<=B_up, 1, 0)
    cp_B_X11  <- ifelse(B_X11_low<=beta2[4] & beta2[4]<=B_X11_up, 1, 0)
    
    correct_rule_2nd <- ifelse(inter$coefficients[[3]]+inter$coefficients[[5]]>0 & inter$coefficients[[3]]<0, 1, 0)
    
    return(list(rule_2nd=correct_rule_2nd, B_est=coeff_B, B_X11_est=coeff_B_X11,
                B_CP=cp_B, B_X11_CP=cp_B_X11, asy_B=asy_SE_B, asy_B_X11=asy_SE_B_X11
    )
    
    )
  }
  end_time <- Sys.time()
  end_time-start_time
  stopCluster(cl)
  
  temp <- as.data.frame(r_n200_c10_miss10[,])
  second_stage_rule <- as.data.frame(apply(temp, 2, unlist))
  
  correct_rate_2nd <- sum(second_stage_rule[,1])/1000   
  mean_coeff_B <- sum(second_stage_rule[,2])/1000   
  mean_coeff_B_X11 <- sum(second_stage_rule[,3])/1000   
  CP_B <- sum(second_stage_rule[,4])/1000 
  CP_B_X11 <- sum(second_stage_rule[,5])/1000  
  mean_asy_SE_B <- sum(second_stage_rule[,6])/1000
  mean_asy_SE_B_X11 <- sum(second_stage_rule[,7])/1000
  SE_B <- sqrt(var(second_stage_rule[,2]))  
  SE_B_X11 <- sqrt(var(second_stage_rule[,3])) 
  
  stage_2_est[s,] <- c(correct_rate_2nd, mean_coeff_B, mean_coeff_B_X11, SE_B, SE_B_X11, mean_asy_SE_B, mean_asy_SE_B_X11, CP_B, CP_B_X11)
  
  stage_2_correct_rule[[s]] <- data.frame(second_stage_rule[,1], second_stage_rule[,2],second_stage_rule[,3]) 
}

colnames(stage_2_est) <- c("rule_correct_2nd", "B_est", "B_X11_est", "B_SE_emp", "B_X11_SE_emp",
                           "B_SE_asy", "B_X11_SE_asy", "B_cp", "B_X11_cp")

rownames(stage_2_est) <- nm
ipw_2nd_stage <- as.data.frame(stage_2_est)

#sce 1
write.csv(ipw_2nd_stage, file = "ipw_2nd_sce1_ruleup_trt_B_mecha_exp_c50.csv")
saveRDS(stage_2_correct_rule, file = "ipw_stage2_rule_sce1_ruleup_trt_B_mecha_exp_c50.rds")


##################################################
################### 2nd stage with MICE method
##################################################

#subset patients enter 2nd stage
s_sub <- function(x) {
  x[x$eta_observed==1,]            
}

stage_2_est <- matrix(NA, nrow = num, ncol = 9)
stage_2_correct_rule <- list()
for (s in 1:num){
  
  cat("processing", s, "out of 18...", "\n")
  salvage <- lapply(mydata[[s]], s_sub)
  
  ### imputation 
  
  cl <- makeCluster(14)
  registerDoParallel(cl)
  registerDoRNG(seed = 58431)
  start_time <- Sys.time()
  salvage_impute <- foreach(i=1:1000, .combine = rbind, .packages = c("mice", "dplyr")) %dopar% {
    #use logT as outcome form 
    salvage[[i]] <- salvage[[i]] %>% mutate(logT2_obs=log(T2_observed))
    dat <- salvage[[i]] %>% select(B_observed, X13, X14, X21, X11, X22, A, delta, logT2_obs)
    
    dat$B_observed <- as.factor(dat$B_observed)
    dat$X21 <- as.factor(dat$X21)
    dat$X11 <- as.factor(dat$X11)
    dat$A <- as.factor(dat$A)
    dat$delta <- as.factor(dat$delta)
    
    B_impute <- mice(dat,m=10, method = "logreg")
    
    impute_replace <- function(sal, impu){
      y <- list()
      for (j in 1: 10){
        sal$B_observed <- as.numeric(as.character(complete(impu,j)$B_observed))
        y[[j]] <- sal
      }
      return(y)
    }
    salvage_imputed_complete<- impute_replace(salvage[[i]], B_impute)
    return(salvage_imputed_complete)
  }
  end_time <- Sys.time()
  end_time-start_time
  stopCluster(cl)
  
  # fit COX PH model to identify treatment regimes
  
  #True parameters:
  # 2nd stage:
  beta2 <- c(-1, -0.9, -0.6, 1.4) #scenario 1
  # 1st stage:
  beta1 <- c(-0.6, -0.8, -1.92, 1.2) #scenario 1
  
  # use Rubin's rule to make inference
  
  cl <- makeCluster(14)
  registerDoParallel(cl)
  
  start_time <- Sys.time()
  r_n200_c10_miss30 <- foreach(k= 1:1000, .combine=rbind, .packages = c("survival", "dplyr")) %dopar% {
    dt <- salvage_impute[k,]
    interact_B_X11 <- function(X){
      coeff <- list()
      var_diag <- list()
      for(i in 1:10){
        # treatment assignment probability
        ps_trt <- glm(B_observed~X13+X14, family = binomial, data=X[[i]])
        X[[i]] <- mutate(X[[i]],
                         weight_trt=1/ps_trt$fitted.values)
        
        
        inter <- coxph(Surv(T2_observed,delta)~X11+X22+B_observed+B_observed:X11+weight_trt, data=X[[i]])
        coeff[[i]] <- inter$coefficients
        var_diag[[i]] <- diag(inter$var)
      }
      return(list(coeff, var_diag))
    }
    
    par_est <- interact_B_X11(dt)
    
    coef_est <-matrix(unlist(par_est[[1]]), nrow = 10, byrow = T) #one row corresponding to one complete dataset
    var_est <- matrix(unlist(par_est[[2]]), nrow =10, byrow = T) #one row corresponding to one complete dataset
    
    ## multiple imputation combined estimate
    coef_est_combined <- apply(coef_est, 2, mean)
    
    var_combined_part1 <- apply(var_est, 2, mean)
    square_diff <- (sweep(coef_est, 2, colMeans(coef_est), FUN = "-"))^2
    var_combined_part2 <- (11/10)*(1/9)*apply(square_diff, 2, sum)
    var_est_combined <- var_combined_part1+var_combined_part2
    
    coeff_B <- coef_est_combined[3]
    coeff_B_X11 <- coef_est_combined[5]
    
    B_low <- coef_est_combined[3]-1.96*sqrt(var_est_combined[3])
    B_up <- coef_est_combined[3]+1.96*sqrt(var_est_combined[3])
    B_X11_low <- coef_est_combined[5]-1.96*sqrt(var_est_combined[5])
    B_X11_up <- coef_est_combined[5]+1.96*sqrt(var_est_combined[5])
    cp_B <- ifelse(B_low<=beta2[3] & beta2[3]<=B_up, 1, 0)
    cp_B_X11 <- ifelse(B_X11_low<=beta2[4] & beta2[4]<=B_X11_up, 1, 0)
    
    correct_rule_2nd <- ifelse(coef_est_combined[3]+coef_est_combined[5]>0 & coef_est_combined[3]<0, 1, 0)
    
    return(list(
      rule_2nd=correct_rule_2nd, B_est=coeff_B, B_X11_est=coeff_B_X11,
      B_CP=cp_B, B_X11_CP=cp_B_X11, asy_B=var_est_combined[3], asy_B_X11=var_est_combined[5]
    ))
  }
  end_time <- Sys.time()
  end_time-start_time
  stopCluster(cl)
  
  temp <- as.data.frame(r_n200_c10_miss30[,])
  second_stage_rule <- as.data.frame(apply(temp, 2, unlist))
  
  correct_rate_2nd <- mean(second_stage_rule[,1], na.rm = T)  
  mean_coeff_B <- mean(second_stage_rule[,2], na.rm = T) 
  mean_coeff_B_X11 <- mean(second_stage_rule[,3], na.rm=T)   
  CP_B <- mean(second_stage_rule[,4], na.rm = T)
  CP_B_X11 <- mean(second_stage_rule[,5], na.rm=T)
  mean_asy_SE_B <- mean(sqrt(second_stage_rule[,6]), na.rm = T)
  mean_asy_SE_B_X11 <- mean(sqrt(second_stage_rule[,7]), na.rm = T)
  
  SE_B <- sqrt(var(second_stage_rule[,2]))  
  SE_B_X11 <- sqrt(var(second_stage_rule[,3])) 
  
  stage_2_est[s,] <- c(correct_rate_2nd, mean_coeff_B, mean_coeff_B_X11, 
                       mean_asy_SE_B, mean_asy_SE_B_X11, 
                       SE_B, SE_B_X11, CP_B, CP_B_X11)
  stage_2_correct_rule[[s]] <- second_stage_rule[,1]
}
colnames(stage_2_est) <- c("rule_correct_2nd", "B_est", "B_X11_est", 
                           "B_SE_asy", "B_X11_SE_asy", 
                           "B_SE_emp", "B_X11_SE_emp", "B_cp", "B_X11_cp")
rownames(stage_2_est) <- names(mydata)

mi_2nd_stage <- as.data.frame(stage_2_est)

#sce 1
write.csv(ipw_2nd_stage, file = "mi_2nd_stage_0.3_0.7_ruleup_trt_B_mecha_exp_c50.csv")
saveRDS(stage_2_correct_rule, file = "mi_stage2_rule_0.3_0.7_ruleup_trt_B_mecha_exp_c50.rds")


##################################################
###### Estimate 2nd stage optimal treatment 
##################################################

mydata <- readRDS('paper_data_0.3_0.7_exp_B_mecha_c50.rds') #scenario 1 censoring 50%
ipw_stage2_rule <- readRDS('ipw_stage2_rule_sce1_ruleup_trt_B_mecha_exp_c50.rds')

nm <- names(mydata)
num <- length(mydata)

mydata_2 <- list()
for (i in 1:num) {
  sub_d <- list()
  for (j in 1:1000){
    d <- mydata[[i]][[j]]
    
    #estimated stage 2 optimal treatment for each patient
    coef_set <- ipw_stage2_rule[[i]][j,]
    d$estBopt <- ifelse(coef_set[1,2]+coef_set[1,3]*d$X11>0, 0, 1)
    sub_d[[j]] <- d
  }
  mydata_2[[i]] <- sub_d
}
names(mydata_2) <- nm

saveRDS(mydata_2, file="ipw_mydata_estBopt_0.3_0.7_exp_c50.rds") #scenario 1 censoring 50%

##################################################
################### 1st stage using WHD method
##################################################

mydata <- readRDS('ipw_mydata_estBopt_0.3_0.7_exp_c50.rds') #scenario 1 censoring 50%

nm <- names(mydata)
num <- length(mydata)

start_time <- Sys.time()

s_sub <- function(x) {
  x[x$eta_observed==1,]   ###################### if uniform subset eta, exponential subset eat_observed 
}

#True parameters:
# 2nd stage:
beta2 <- c(-1, -0.9, -0.6, 1.4) #scenario 1 
# 1st stage:
beta1 <- c(-0.6, -0.8, -1.92, 1.2) #scenario 1 

cl <- makeCluster(15)
registerDoParallel(cl)

r_1st_stage <- foreach(z=1:num, .combine=rbind, .packages=c("survival", "dplyr", "tidyr"))%dopar% {
  salvage <- lapply(mydata[[z]], s_sub)
  
  ############
  ### IPCW #
  ############
  
  for(i in 1:1000){
    salvage[[i]] <- mutate(salvage[[i]], cen_delta=1-delta)  
  }
  
  weight_hotdeck <- function(X){
    y <- list()
    for (j in 1:1000){
      d_temp <- X[[j]]
      prop_observed <- survfit(Surv(T2_observed,cen_delta)~1, data=d_temp, conf.type="log-log")
      surv_prop <- summary(prop_observed,times = c(d_temp$T2_observed))  #estimate observed event probability for each patient.
      Z <- d_temp[order(d_temp$T2_observed),]
      Z <- mutate(Z, Prop_CgtX=surv_prop$surv, ipcw_weight=1/Prop_CgtX)
      y[[j]] <- Z
    }
    return(y)
  }
  
  order_S <- weight_hotdeck(salvage)  

  #### subset patients who only had 1st stage treatment
  indc_sub <- function(x) {
    x[x$eta_observed==0,]  
  }
  induction_only <- lapply(mydata[[z]], indc_sub)
  
  re_name <- function(x){
    x %>% rename(delta_complete=delta,
                 T_observed_complete=T_observed)
  }
  
  induction_stage1 <- lapply(induction_only, re_name) #2.051204 secs
  
  ### multiple imputation
  
  # optimal groups
  sub_01 <- function(x){
    x %>% filter(B_miss==0) %>% 
      filter(X11==0 & B_observed==estBopt) %>% 
      mutate(delta_complete=delta,
             T_observed_complete=T_observed,
             sample_prop=ifelse(delta==1,ipcw_weight/sum(filter(., delta==1)$ipcw_weight), 0)) #6.276102 secs
  }
  X_01_opt_complete <- lapply(order_S, sub_01)
  
  sub_10 <- function(x){
    x %>% filter(B_miss==0) %>% 
      filter(X11==1 & B_observed==estBopt) %>% 
      mutate(delta_complete=delta,
             T_observed_complete=T_observed,
             sample_prop=ifelse(delta==1,ipcw_weight/sum(filter(., delta==1)$ipcw_weight), 0))
  }
  X_10_opt_complete <- lapply(order_S, sub_10)
  
  #non-optimal groups
  sub_00 <- function(x){
    x %>% filter(X11==0 & (B_observed!=estBopt | B_miss==1))
  }
  X_00_nonopt <- lapply(order_S, sub_00)
  
  sub_11 <- function(x){
    x %>% filter(X11==1 & (B_observed!=estBopt | B_miss==1))
  }
  X_11_nonopt <- lapply(order_S, sub_11)
  
  multiple_imput <- function(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt){
    X_00_imputed <- vector("list", length = 1000)
    X_11_imputed <- vector("list", length = 1000)
    D_complete <- vector("list", length = 1000)
    for(s in 1:1000){
      X_00_impute_S <- sample(c(X_01_opt_complete[[s]]$T2_observed), size = dim(X_00_nonopt[[s]])[1], prob = c(X_01_opt_complete[[s]]$sample_prop), replace = T)
      T_observed_complete <- X_00_nonopt[[s]]$T1_observed + X_00_impute_S
      delta_complete <- rep(1, dim(X_00_nonopt[[s]])[1])
      X_00_imputed[[s]] <- bind_cols(X_00_nonopt[[s]], data.frame(X_00_impute_S, T_observed_complete, delta_complete))
      
      X_11_impute_S <- sample(c(X_10_opt_complete[[s]]$T2_observed), size = dim(X_11_nonopt[[s]])[1], prob = c(X_10_opt_complete[[s]]$sample_prop), replace = T)
      T_observed_complete <- X_11_nonopt[[s]]$T1_observed+X_11_impute_S
      delta_complete <- rep(1, dim(X_11_nonopt[[s]])[1])
      X_11_imputed[[s]] <- bind_cols(X_11_nonopt[[s]], data.frame(X_11_impute_S, T_observed_complete, delta_complete))
      
      D_complete[[s]] <- bind_rows(X_01_opt_complete[[s]], X_10_opt_complete[[s]],
                                   X_00_imputed[[s]], X_11_imputed[[s]])
    }
    return(D_complete)
  }
  
  # hot deck imputation repeat 10 times for each dataset
  set.seed(17893)
  D_complete_1 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)  #3.994631
  
  set.seed(28943)
  D_complete_2 <-multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(56971)
  D_complete_3 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(36974)
  D_complete_4 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(42369)
  D_complete_5 <-multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(12793)
  D_complete_6 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(61475)
  D_complete_7 <-multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(35478)
  D_complete_8 <-multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(75126)
  D_complete_9 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(94128)
  D_complete_10 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  ### combine the 1st stage only and imputed second stage
  variab_select <- function(x){
    x %>% select(X11, X12, A, T_star, T, delta_complete, T_observed_complete, eta)
  }
  
  induction_part <- lapply(induction_stage1, variab_select)
  D_1_part <- lapply(D_complete_1, variab_select)
  D_2_part <- lapply(D_complete_2, variab_select)
  D_3_part <- lapply(D_complete_3, variab_select)
  D_4_part <- lapply(D_complete_4, variab_select)
  D_5_part <- lapply(D_complete_5, variab_select)
  D_6_part <- lapply(D_complete_6, variab_select)
  D_7_part <- lapply(D_complete_7, variab_select)
  D_8_part <- lapply(D_complete_8, variab_select)
  D_9_part <- lapply(D_complete_9, variab_select)
  D_10_part <- lapply(D_complete_10, variab_select)  
  
  D_combine <- function(d_impu, d_induct){
    d_com <- vector("list", length=1000)
    for ( m in 1:1000){
      d_com[[m]] <- rbind(data.frame(d_induct[[m]]), data.frame(d_impu[[m]]))
    }
    return(d_com)
  }
  
  D_com_1 <- D_combine(D_1_part,induction_part)
  D_com_2 <- D_combine(D_2_part,induction_part)
  D_com_3 <- D_combine(D_3_part,induction_part)
  D_com_4 <- D_combine(D_4_part,induction_part) 
  D_com_5 <- D_combine(D_5_part,induction_part) 
  
  D_com_6 <- D_combine(D_6_part,induction_part)
  D_com_7 <- D_combine(D_7_part,induction_part)
  D_com_8 <- D_combine(D_8_part,induction_part)
  D_com_9 <- D_combine(D_9_part,induction_part) 
  D_com_10 <- D_combine(D_10_part,induction_part) 
  
  L_com <- vector("list", length = 1000)
  for(d in 1:1000){
    L_1 <- D_com_1[[d]]
    L_2 <- D_com_2[[d]]
    L_3 <- D_com_3[[d]]
    L_4 <- D_com_4[[d]]
    L_5 <- D_com_5[[d]]
    L_6 <- D_com_6[[d]]
    L_7 <- D_com_7[[d]]
    L_8 <- D_com_8[[d]]
    L_9 <- D_com_9[[d]]
    L_10 <- D_com_10[[d]]
    L_com[[d]] <- list(L_1, L_2, L_3, L_4, L_5, L_6, L_7, L_8, L_9, L_10)
  }
  
  D_final <- L_com
  
  # First stage treatment rule identification
  
  #######################################################################################################
  # use Rubin's rule to make inference
  first_stage_rule <- function(dt, beta1){
    correct_rule_1st <- c()
    coeff_A <- c()
    coeff_A_X12 <- c()
    cp_A <- c()
    cp_A_X12 <- c()
    asy_SE_A <- c()
    asy_SE_A_X12 <- c()
    
    for(k in 1:1000){
      # cat('Processing', k, 'of', 1000, '\n')
      model_stage_1 <- function(X){
        coeff <- list()
        var_diag <- list()
        for(f in 1:10){
          inter <- coxph(Surv(T_observed_complete,delta_complete)~X11+X12+A+A:X12, data=X[[f]])
          coeff[[f]] <- inter$coefficients
          var_diag[[f]] <- diag(inter$var)
        }
        return(list(coeff, var_diag))
      }
      
      par_est <- model_stage_1(dt[[k]])
      
      coef_est <-matrix(unlist(par_est[[1]]), nrow = 10, byrow = T) #one row corresponding to one complete dataset
      var_est <- matrix(unlist(par_est[[2]]), nrow =10, byrow = T) #one row corresponding to one complete dataset
      
      ## multiple imputation combined estimate
      coef_est_combined <- apply(coef_est, 2, mean)
      
      var_combined_part1 <- apply(var_est, 2, mean)
      square_diff <- (sweep(coef_est, 2, colMeans(coef_est), FUN = "-"))^2
      var_combined_part2 <- (11/10)*(1/9)*apply(square_diff, 2, sum)
      var_est_combined <- var_combined_part1+var_combined_part2
      
      coeff_A[k] <- coef_est_combined[3]
      coeff_A_X12[k] <- coef_est_combined[4]
      asy_SE_A[k] <- sqrt(var_est_combined[3])
      asy_SE_A_X12[k] <- sqrt(var_est_combined[4])
      
      A_low <- coef_est_combined[3]-1.96*sqrt(var_est_combined[3])
      A_up <- coef_est_combined[3]+1.96*sqrt(var_est_combined[3])
      A_X12_low <- coef_est_combined[4]-1.96*sqrt(var_est_combined[4])
      A_X12_up <- coef_est_combined[4]+1.96*sqrt(var_est_combined[4])
      cp_A[k] <- ifelse(A_low<=beta1[3] & beta1[3]<=A_up, 1, 0)
      cp_A_X12[k] <- ifelse(A_X12_low<=beta1[4] & beta1[4]<=A_X12_up, 1, 0)
      
      trueAopt <- ifelse(beta1[3]+beta1[4]*dt[[k]][[1]]$X12>0, 0, 1)
      estAopt <- ifelse(coef_est_combined[3]+coef_est_combined[4]*dt[[k]][[1]]$X12>0,0,1)
      correct_rule_1st[k] <- sum(trueAopt==estAopt)/nrow(dt[[k]][[1]])
      
    }
    return(list(correct_rule_1st, coeff_A, coeff_A_X12, cp_A, cp_A_X12, asy_SE_A, asy_SE_A_X12))
  }
  
  first_stage_est <- first_stage_rule(D_final, beta1)
  
  correct_rate_1st <- sum(first_stage_est[[1]])/1000
  correct_rate_1st_lower <- quantile(first_stage_est[[1]], 0.025)
  correct_rate_1st_upper <- quantile(first_stage_est[[1]], 0.975)
  
  mean_coeff_A <- sum(first_stage_est[[2]])/1000   
  mean_coeff_A_X12 <- sum(first_stage_est[[3]])/1000   
  CP_A <- sum(first_stage_est[[4]])/1000  
  CP_A_X12 <- sum(first_stage_est[[5]])/1000  
  mean_asy_SE_A <- sum(first_stage_est[[6]])/1000
  mean_asy_SE_A_X12 <- sum(first_stage_est[[7]])/1000
  SE_A <- sqrt(var(first_stage_est[[2]]))  
  SE_A_X12 <- sqrt(var(first_stage_est[[3]]))  
  
  return(list(list(rule_correct_1st=correct_rate_1st, rule_correct_lower=correct_rate_1st_lower, rule_correct_upper=correct_rate_1st_upper, 
                   A_est=mean_coeff_A, A_X12_est=mean_coeff_A_X12, A_SE_emp=SE_A, A_X12_SE_emp=SE_A_X12, A_SE_asy=mean_asy_SE_A,
                   A_X12_SE_asy=mean_asy_SE_A_X12, A_CP=CP_A, A_X12_CP=CP_A_X12
                   
  ), list(A_coef=first_stage_est[[2]], A_X12_coef=first_stage_est[[3]])))
}

end_time <- Sys.time()
end_time-start_time
stopCluster(cl)

temp <- as.data.frame(r_1st_stage[,])
first_stage_result <- as.data.frame(t(sapply(temp[,1], unlist)))
rownames(first_stage_result) <- nm

coef_result <- lapply(temp[,2], as.data.frame)

write.csv(first_stage_result, file = "hot_deck_1st_stage_0.3_0.7_exp_ruleup_Bprob_c50.csv")
saveRDS(coef_result, file = "1st_stage_coef_0.3_0.7_exp_ruleup_Bprob_c50.rds")



##################################################
################### 1st stage using DHD method
##################################################

mydata <- readRDS('ipw_mydata_estBopt_0.3_0.7_exp_c50.rds') #scenario 1 censoring 50%

nm <- names(mydata)
num <- length(mydata)

start_time <- Sys.time()

s_sub <- function(x) {
  x[x$eta_observed==1,]
}

#True parameters:
# 1st stage:
beta1 <- c(-0.6, -0.8, -1.92, 1.2) #scenario 1 

cl <- makeCluster(15)
registerDoParallel(cl)

r_1st_stage <- foreach(z=1:num, .combine=rbind, .packages=c("survival", "dplyr", "tidyr"))%dopar% {
  order_S <- lapply(mydata[[z]], s_sub)
  
  ###############################################################################################
  #### subset patients who only had 1st stage treatment
  indc_sub <- function(x) {
    x[x$eta_observed==0,]
  }
  induction_only <- lapply(mydata[[z]], indc_sub)
  
  # change delta and T_observed names for later conveniently rbind with imputed 2nd stage data
  re_name <- function(x){
    x %>% rename(delta_complete=delta,
                 T_observed_complete=T_observed)
  }
  
  induction_stage1 <- lapply(induction_only, re_name)
  
  ###################################################################################################
  # multiple imputation
  
  # optimal groups
  sub_01 <- function(x){
    x %>% filter(B_miss==0) %>% 
      filter(X11==0 & B_observed==estBopt) %>% 
      mutate(delta_complete=delta,
             T_observed_complete=T_observed
      )
  }
  X_01_opt_complete <- lapply(order_S, sub_01)
  
  sub_10 <- function(x){
    x %>% filter(B_miss==0) %>% 
      filter(X11==1 & B_observed==estBopt) %>% 
      mutate(delta_complete=delta,
             T_observed_complete=T_observed
      )
  }
  X_10_opt_complete <- lapply(order_S, sub_10)
  
  #non-optimal groups
  sub_00 <- function(x){
    x %>% filter(X11==0 & (B_observed!=estBopt | B_miss==1))
  }
  X_00_nonopt <- lapply(order_S, sub_00)
  
  sub_11 <- function(x){
    x %>% filter(X11==1 & (B_observed!=estBopt | B_miss==1))
  }
  X_11_nonopt <- lapply(order_S, sub_11)
  
  multiple_imput <- function(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt){
    X_00_imputed <- vector("list", length = 1000)
    X_11_imputed <- vector("list", length = 1000)
    D_complete <- vector("list", length = 1000)
    for(s in 1:1000){
      # cat(cat('Processing', i, 'of', 1000, '\n'))
      row_index_01 <- c(1:nrow(X_01_opt_complete[[s]]))
      row_select_01 <- sample(row_index_01, size = dim(X_00_nonopt[[s]])[1], replace = T)
      X_00_imp <- X_01_opt_complete[[s]][row_select_01,]
      X_00_impute_S <- X_00_imp$T2_observed
      T_observed_complete <- X_00_nonopt[[s]]$T1_observed + X_00_imp$T2_observed
      delta_complete <- X_00_imp$delta
      X_00_imputed[[s]] <- bind_cols(X_00_nonopt[[s]], data.frame(X_00_impute_S, T_observed_complete, delta_complete))
      
      row_index_10 <- c(1:nrow(X_10_opt_complete[[s]]))
      row_select_10 <- sample(row_index_10, size = dim(X_11_nonopt[[s]])[1], replace = T)
      X_11_imp <- X_10_opt_complete[[s]][row_select_10,]
      X_11_impute_S <- X_11_imp$T2_observed
      T_observed_complete <- X_11_nonopt[[s]]$T1_observed+X_11_imp$T2_observed
      delta_complete <- X_11_imp$delta
      X_11_imputed[[s]] <- bind_cols(X_11_nonopt[[s]], data.frame(X_11_impute_S, T_observed_complete, delta_complete))
      
      D_complete[[s]] <- bind_rows(X_01_opt_complete[[s]], X_10_opt_complete[[s]],
                                   X_00_imputed[[s]], X_11_imputed[[s]])
    }
    return(D_complete)
  }
  
  # hot deck imputation repeat 10 times for each dataset
  set.seed(17893)
  D_complete_1 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)  #3.994631
  
  set.seed(28943)
  D_complete_2 <-multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(56971)
  D_complete_3 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(36974)
  D_complete_4 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(42369)
  D_complete_5 <-multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(12793)
  D_complete_6 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(61475)
  D_complete_7 <-multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(35478)
  D_complete_8 <-multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(75126)
  D_complete_9 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  set.seed(94128)
  D_complete_10 <- multiple_imput(X_01_opt_complete, X_10_opt_complete, X_00_nonopt, X_11_nonopt)
  
  ### combine the 1st stage only and imputed second stage
  variab_select <- function(x){
    x %>% select(X11, X12, A, T_star, T, delta_complete, T_observed_complete, eta)
  }
  
  induction_part <- lapply(induction_stage1, variab_select)
  D_1_part <- lapply(D_complete_1, variab_select)
  D_2_part <- lapply(D_complete_2, variab_select)
  D_3_part <- lapply(D_complete_3, variab_select)
  D_4_part <- lapply(D_complete_4, variab_select)
  D_5_part <- lapply(D_complete_5, variab_select)
  D_6_part <- lapply(D_complete_6, variab_select)
  D_7_part <- lapply(D_complete_7, variab_select)
  D_8_part <- lapply(D_complete_8, variab_select)
  D_9_part <- lapply(D_complete_9, variab_select)
  D_10_part <- lapply(D_complete_10, variab_select)  
  
  D_combine <- function(d_impu, d_induct){
    d_com <- vector("list", length=1000)
    for ( m in 1:1000){
      # cat('Processing', i, 'of', 1000, '\n')
      d_com[[m]] <- rbind(data.frame(d_induct[[m]]), data.frame(d_impu[[m]]))
    }
    return(d_com)
  }
  
  D_com_1 <- D_combine(D_1_part,induction_part)
  D_com_2 <- D_combine(D_2_part,induction_part)
  D_com_3 <- D_combine(D_3_part,induction_part)
  D_com_4 <- D_combine(D_4_part,induction_part) 
  D_com_5 <- D_combine(D_5_part,induction_part) 
  
  D_com_6 <- D_combine(D_6_part,induction_part)
  D_com_7 <- D_combine(D_7_part,induction_part)
  D_com_8 <- D_combine(D_8_part,induction_part)
  D_com_9 <- D_combine(D_9_part,induction_part) 
  D_com_10 <- D_combine(D_10_part,induction_part) 
  
  L_com <- vector("list", length = 1000)
  for(d in 1:1000){
    L_1 <- D_com_1[[d]]
    L_2 <- D_com_2[[d]]
    L_3 <- D_com_3[[d]]
    L_4 <- D_com_4[[d]]
    L_5 <- D_com_5[[d]]
    L_6 <- D_com_6[[d]]
    L_7 <- D_com_7[[d]]
    L_8 <- D_com_8[[d]]
    L_9 <- D_com_9[[d]]
    L_10 <- D_com_10[[d]]
    L_com[[d]] <- list(L_1, L_2, L_3, L_4, L_5, L_6, L_7, L_8, L_9, L_10)
  }
  
  D_final <- L_com
  
  # First stage treatment rule identification
  
  #######################################################################################################
  # use Rubin's rule to make inference
  first_stage_rule <- function(dt, beta1){
    correct_rule_1st <- c()
    coeff_A <- c()
    coeff_A_X12 <- c()
    cp_A <- c()
    cp_A_X12 <- c()
    asy_SE_A <- c()
    asy_SE_A_X12 <- c()
    
    for(k in 1:1000){
      #cat('Processing', k, 'of', 1000, '\n')
      model_stage_1 <- function(X){
        coeff <- list()
        var_diag <- list()
        for(f in 1:10){
          inter <- coxph(Surv(T_observed_complete,delta_complete)~X11+X12+A+A:X12, data=X[[f]])
          coeff[[f]] <- inter$coefficients
          var_diag[[f]] <- diag(inter$var)
        }
        return(list(coeff, var_diag))
      }
      
      par_est <- model_stage_1(dt[[k]])
      
      coef_est <-matrix(unlist(par_est[[1]]), nrow = 10, byrow = T) 
      var_est <- matrix(unlist(par_est[[2]]), nrow =10, byrow = T) 
      
      ## multiple imputation combined estimate
      coef_est_combined <- apply(coef_est, 2, mean)
      
      var_combined_part1 <- apply(var_est, 2, mean)
      square_diff <- (sweep(coef_est, 2, colMeans(coef_est), FUN = "-"))^2
      var_combined_part2 <- (11/10)*(1/9)*apply(square_diff, 2, sum)
      var_est_combined <- var_combined_part1+var_combined_part2
      
      coeff_A[k] <- coef_est_combined[3]
      coeff_A_X12[k] <- coef_est_combined[4]
      asy_SE_A[k] <- sqrt(var_est_combined[3])
      asy_SE_A_X12[k] <- sqrt(var_est_combined[4])
      
      A_low <- coef_est_combined[3]-1.96*sqrt(var_est_combined[3])
      A_up <- coef_est_combined[3]+1.96*sqrt(var_est_combined[3])
      A_X12_low <- coef_est_combined[4]-1.96*sqrt(var_est_combined[4])
      A_X12_up <- coef_est_combined[4]+1.96*sqrt(var_est_combined[4])
      cp_A[k] <- ifelse(A_low<=beta1[3] & beta1[3]<=A_up, 1, 0)
      cp_A_X12[k] <- ifelse(A_X12_low<=beta1[4] & beta1[4]<=A_X12_up, 1, 0)
      
      trueAopt <- ifelse(beta1[3]+beta1[4]*dt[[k]][[1]]$X12>0, 0, 1)
      estAopt <- ifelse(coef_est_combined[3]+coef_est_combined[4]*dt[[k]][[1]]$X12>0,0,1)
      correct_rule_1st[k] <- sum(trueAopt==estAopt)/nrow(dt[[k]][[1]])
      
    }
    return(list(correct_rule_1st, coeff_A, coeff_A_X12, cp_A, cp_A_X12, asy_SE_A, asy_SE_A_X12))
  }
  
  first_stage_est <- first_stage_rule(D_final, beta1)
  
  correct_rate_1st <- sum(first_stage_est[[1]])/1000
  correct_rate_1st_lower <- quantile(first_stage_est[[1]], 0.025)
  correct_rate_1st_upper <- quantile(first_stage_est[[1]], 0.975)
  
  mean_coeff_A <- sum(first_stage_est[[2]])/1000  
  mean_coeff_A_X12 <- sum(first_stage_est[[3]])/1000   
  CP_A <- sum(first_stage_est[[4]])/1000  
  CP_A_X12 <- sum(first_stage_est[[5]])/1000  
  mean_asy_SE_A <- sum(first_stage_est[[6]])/1000
  mean_asy_SE_A_X12 <- sum(first_stage_est[[7]])/1000
  SE_A <- sqrt(var(first_stage_est[[2]]))  
  SE_A_X12 <- sqrt(var(first_stage_est[[3]]))  
  
  return(list(list(rule_correct_1st=correct_rate_1st, rule_correct_lower=correct_rate_1st_lower, rule_correct_upper=correct_rate_1st_upper, 
                   A_est=mean_coeff_A, A_X12_est=mean_coeff_A_X12, A_SE_emp=SE_A, A_X12_SE_emp=SE_A_X12, A_SE_asy=mean_asy_SE_A,
                   A_X12_SE_asy=mean_asy_SE_A_X12, A_CP=CP_A, A_X12_CP=CP_A_X12
                   
  ), list(A_coef=first_stage_est[[2]], A_X12_coef=first_stage_est[[3]])))
}

end_time <- Sys.time()
end_time-start_time
stopCluster(cl)

temp <- as.data.frame(r_1st_stage[,])
first_stage_result <- as.data.frame(t(sapply(temp[,1], unlist)))
rownames(first_stage_result) <- nm

coef_result <- lapply(temp[,2], as.data.frame)

write.csv(first_stage_result, file = "non_weight_hot_deck_1st_stage_0.3_0.7_ruleup_Bprob_c50.csv")
saveRDS(coef_result, file = "non_weight_1st_stage_coef_0.3_0.7_ruleup_Bprob_c50.rds")


##################################################
########## calculate overall correct rate
##################################################

mydata <- readRDS('paper_data_0.3_0.7_exp_B_mecha_c50.rds') #scenario 1 censoring 50%
stage_2_correct_rule <- readRDS("ipw_stage2_rule_sce1_ruleup_trt_B_mecha_exp_c50.rds") #sce 1 censoring 50%

# Weighted hot deck 
# coef_result <- readRDS("1st_stage_coef_0.3_0.7_exp_ruleup_Bprob_c50.rds") #uncomment this line for WHD method

# Direct Draw
# coef_result <- readRDS("non_weight_1st_stage_coef_0.3_0.7_ruleup_Bprob_c50.rds") #uncomment this line for DHD method

nm <- names(mydata)
num <- length(mydata)

optimal_rule_mean <- c()
optimal_rule_lower <- c()
optimal_rule_upper <- c()
optimal_rule_sd <- c()
optimal_rule_ci_lower <- c()
optimal_rule_ci_upper <- c()

#True parameters:
# 2nd stage:
beta2 <- c(-1, -0.9, -0.6, 1.4) #scenario 1
# 1st stage:
beta1 <- c(-0.6, -0.8, -1.92, 1.2) #scenario 1

for (i in 1:num) {
  correct_overall <- c()
  for (j in 1:1000){
    d <- mydata[[i]][[j]]
    
    value <- stage_2_correct_rule[[i]][j,1] #use boots_rule
    
    #stage 2 rule correct or not, if correct, =1, else =0
    d$stage_2_rule <- rep(value,nrow(d))
    
    #stage 1 rule correct or not, for each patient
    coef_set <- coef_result[[i]][j,]
    trueAopt <- ifelse(beta1[3]+beta1[4]*d$X12>0, 0, 1)
    estAopt <- ifelse(coef_set$A_coef+coef_set$A_X12_coef*d$X12>0, 0, 1)
    d$stage_1_rule <- ifelse(trueAopt==estAopt, 1, 0)
    
    #overall correct or not
    d$overall_rule <- ifelse(d$stage_2_rule==1 & d$stage_1_rule==1, 1, 0)
    
    correct_overall[j] <- sum(d$overall_rule)/nrow(d)
    
  }
  optimal_rule_mean[i] <- mean(correct_overall)
  optimal_rule_lower[i] <-  quantile(correct_overall, 0.025)
  optimal_rule_upper[i] <-  quantile(correct_overall, 0.975)
  optimal_rule_sd[i] <- sd(correct_overall)
  optimal_rule_ci_lower[i] <- mean(correct_overall)-1.96*sd(correct_overall)
  optimal_rule_ci_upper[i] <- mean(correct_overall)+1.96*sd(correct_overall)
}

overal_optimal_rule_correct <- data.frame(optimal_rule_mean, optimal_rule_lower, optimal_rule_upper, optimal_rule_sd,
                                          optimal_rule_ci_lower, optimal_rule_ci_upper)

# write.csv(overal_optimal_rule_correct, file = "ipw_overal_rule_correct_0.3_0.7_Bprob_c50.csv") #uncomment this line for WHD method

# write.csv(overal_optimal_rule_correct, file = "nonipcw_ipw_overal_rule_correct_0.3_0.7_Bprob_c50.csv") #uncomment this line for DHD method







