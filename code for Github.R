  

                                  ########################  
                                  ##                    ##                              
                                  ##  SIMULATIONS STUDY ##
                                  ##                    ##
                                  ######################## 
                                  
                                  
            ###################################################################
            ## Open-cohort CRT design when facing with informative censoring ##
            ###################################################################
                                  
                                  
  ########################################################################################
  ##                                                                                    ##
  ##  FUN_MNAR_OC_CE : function to generate cluster randomized trial data with a nested ##
  ##                   exchangeable correlation structure of an open cohort CRT with a  ##
  ##                   no duration dose effect intervention                             ##
  ##                                                                                    ##
  ##  Parameters of FUN_MNAR_OC_CE                                                       ##
  ##                                                                                    ##
  ##  N = number of clusters                                                            ##
  ##  m = mean size of clusters                                                         ##
  ##  CV = coefficient of variation                                                     ##
  ##  total_var = total variance                                                        ##
  ##  within_indiv_ICC = within-individual ICC                                          ##
  ##  within_measure_ICC = within cluster within measurement time ICC                   ##
  ##  CAC = cluster autocorrelation                                                     ##
  ##  mu = intercept                                                                    ##
  ##  time_effect = effect of time measured at each time of measurement                 ##
  ##  time_x_treat = time-treatment interaction                                         ##
  ##  prob_mnar = weight by quantile of the overall probability of being missing        ##
  ##              at a given time of measurement                                        ##
  ##  miss = rate of survivor at the end of the trial                                   ##
  ##                                                                                    ##
  ########################################################################################
  
  
  FUN_MNAR_OC_CE <- function(N, 
                             m, 
                             CV, 
                             total_var, 
                             within_indiv_ICC, 
                             within_measure_ICC, 
                             CAC,
                             mu, 
                             times_of_measure,
                             time_effect, 
                             time_x_treat,
                             prob_mnar,
                             miss) {
  
  
  ## Generation of N clusters with a mean size m and a coefficient of variation CV. 
  
  
  clust_size = rnbinom(n = N, size = m^2/((m*CV)^2 - m), mu = m)
  
  while(is.element(0, clust_size)) {clust_size <- rnbinom(n = N, size = m^2/((m*CV)^2-m), mu = m)}
  
  
  ##  Data generation
  
  
  measure = length(times_of_measure)
  
  sample_size = sum(clust_size)
  
  between_measure_ICC = within_measure_ICC * CAC
  
  sd_clust = sqrt(between_measure_ICC * total_var)
  
  sd_subj = sqrt((within_indiv_ICC * total_var - sd_clust^2))
  
  sd_measure = sqrt((within_measure_ICC * total_var - sd_clust^2))
  
  sd_error = sqrt((total_var - (sd_clust^2 + sd_subj^2 + sd_measure^2)))
  
  data = data.frame(clust_ID = rep(x = rep(x = 1 : N, times = clust_size), each = measure),
                    subj_ID = rep(x = 1 : sample_size, each = measure),
                    intercept = rep(x = mu, times = (sample_size * measure)),
                    measure = rep(x = 1 : measure, times = sample_size),
                    time_effect = rep(x = time_effect, times = sample_size),
                    rand_clust_effect = rep(x = rep(x = rnorm(n = N, mean = 0, sd = sd_clust),
                                                    times = clust_size), each = measure),
                    rand_subj_effect = rep(x = rnorm(n = sample_size, mean = 0, sd = sd_subj), 
                                           each = measure),
                    error = rnorm(n = sample_size * measure, mean = 0, sd = sd_error))
  
  
  ## Allocation
  
  
  random <- sample(x = 1 : N, size = round(x = N/2, digits = 0), replace = FALSE)
  
  data[, "X"] <- ifelse(data[, "clust_ID"] %in% random, 1, 0)
  
  
  ## time-group interaction
  
  
  data[, "time_x_treat"] = rep(x = time_x_treat, times = sample_size)
  
  
  ## rand_measure_effect: random cluster-by-measure interaction term
  
  
  a <- rnorm(n = N * measure, mean = 0, sd = sd_measure)
  
  matrix_1 <- matrix(data = a, nrow = N, ncol = measure, byrow = T)
  
  for (i in 1 : nrow(data)) {
    data[i, "rand_measure_effect"] <- matrix_1[data[i, "clust_ID"], data[i, "measure"]] 
  }
  
  
  ## Y = outcome generation
  
  
  data[, "Y"] <- data[, "intercept"] + data[, "time_effect"] + data[, "time_x_treat"] * data[, "X"] +
    data[, "rand_clust_effect"] + data[, "rand_measure_effect"] +  data[, "rand_subj_effect"] + data[, "error"]
  
  assign("data", data, envir = .GlobalEnv)
  
  
  ## Informative censoring generation    
  
  
  lambda = -log(x = (1 - miss))/times_of_measure[measure]
  df_probmnar = data.frame()
  prob_mnar = prob_mnar * length(prob_mnar)
  
  for (i in 1 : (length(times_of_measure) - 1)) {
    for (j in 1 : length(prob_mnar)) {
      df_probmnar[j, i] = prob_mnar[j] * (1 - exp(- lambda * (times_of_measure[i + 1] - times_of_measure[i]))) 
    }  
  }
  
  assign("lambda", lambda, envir = .GlobalEnv)
  assign("df_probmnar", df_probmnar, envir = .GlobalEnv)
  
  prob = c(1 : (length(prob_mnar) - 1))/length(prob_mnar)
  
  df_boundaries = data.frame()
  
  for (i in 2 : measure) {
    
    df = NULL
    df = data[which(is.na(data$Y) == F & data$measure == i), c("subj_ID", "Y")]
    
    boundaries = NULL
    boundaries = c(as.numeric(x = quantile(x = df$Y, probs = prob)), max(df$Y))
    
    for (p in 1 : length(boundaries)) {
      df_boundaries[p, i - 1] = boundaries[p] 
    }
    
    j = 1
    k = 1
    
    while (j <= nrow(df)) {
      if(df[j, "Y"] <= boundaries[k]){df[j, "quantile"] = k ; k = 1 ; j = j + 1}else{k = k + 1}
    }
    
    for (j in 1 : nrow(df)) {
      df[j, "missing"] = rbinom(n = 1, size = 1, prob = df_probmnar[df[j, "quantile"], i - 1])  
    }  
    
    liste = NULL
    liste = df[which(df$missing == 1), "subj_ID"]
    
    for (l in i : measure) {
      data$Y[which(data$measure == l)] <- replace(x = data[which(data$measure == l), "Y"],
                                                  list =  which(data[which(data$measure == l), 
                                                                     "subj_ID"] %in% liste),
                                                  values = NA)   
    }
  }
  
  assign("data_cc", data, envir = .GlobalEnv)  
  
  
  ## Newly admitted participants   
  
  
  i = 1
  
  n_row = nrow(data)
  
  while (i <= n_row) {
    
    if(is.na(data[i, "Y"]) & data[i, "measure"] < measure) {
      
      a = data[nrow(data), "subj_ID"] + 1 
      b = rnorm(n = 1, mean = 0, sd = sd_subj)
      j = i 
      
      while (data[j, "measure"] != 1) {
        
        c = nrow(data) + 1
        
        data[c, "subj_ID"] = a  
        data[c, "clust_ID"] = data[j, "clust_ID"]  
        data[c, "measure"] = data[j, "measure"] 
        data[c, "time_effect"] =  data[j, "time_effect"]
        data[c, "time_x_treat"] = data[j, "time_x_treat"]
        data[c, "intercept"] = data[j, "intercept"]
        data[c, "error"] <- rnorm(n = 1, mean = 0, sd = sd_error)  
        data[c, "rand_subj_effect"] = b 
        data[c, "rand_clust_effect"] = data[j, "rand_clust_effect"] 
        data[c, "rand_measure_effect"] = data[j, "rand_measure_effect"]
        data[c, "X"] = data[j, "X"]  
        
        data[c, "Y"] = data[c, "intercept"] + data[c, "time_effect"] + data[c, "time_x_treat"] *  data[c, "X"] +
          data[c, "rand_clust_effect"] + data[c, "rand_measure_effect"] + data[c, "rand_subj_effect"] + 
          data[c, "error"]
        
        j = j + 1
        
        if(j == n_row + 1){break}
        
      }
      
      i = j 
      
    } else if(is.na(data[i, "Y"]) & data[i, "measure"] == measure) {
      
      a = data[nrow(data), "subj_ID"] + 1
      c = nrow(data) + 1
      
      data[c, "subj_ID"] = a  
      data[c, "clust_ID"] = data[i, "clust_ID"]  
      data[c, "measure"] = data[i, "measure"] 
      data[c, "time_effect"] =  data[i, "time_effect"]
      data[c, "time_x_treat"] = data[i, "time_x_treat"]
      data[c, "intercept"] <- data[i, "intercept"]
      data[c, "error"] <- rnorm(n = 1, mean = 0, sd = sd_error)  
      data[c, "rand_subj_effect"] = rnorm(n = 1, mean = 0, sd = sd_subj) 
      data[c, "rand_clust_effect"] = data[i, "rand_clust_effect"] 
      data[c, "rand_measure_effect"] = data[i, "rand_measure_effect"]
      data[c, "X"] = data[i, "X"]  
      
      data[c, "Y"] = data[c, "intercept"] + data[c, "time_effect"] + data[c, "time_x_treat"] *  data[c, "X"] +
        data[c, "rand_clust_effect"] + data[c, "rand_measure_effect"] + data[c, "rand_subj_effect"] + 
        data[c, "error"]        
      
      i <- i + 1
      
    } else {i <- i + 1}
  }    
  
  
  ## Informative censoring for newly admitted residents
  
  
  for (i in 3 : measure) {
    
    df = NULL
    df = data[which(is.na(data$Y) == F & data$subj_ID > data[n_row, "subj_ID"] &
                      data$measure == i), c("subj_ID", "Y")]
    
    df_boundaries[nrow(df_boundaries), i - 2] = max(df$Y)
    
    j = 1
    k = 1
    
    while (j <= nrow(df)) {
      if(df[j, "Y"] <= df_boundaries[k, i - 2]){df[j, "quantile"] = k ; k = 1 ; j = j + 1}else{k = k + 1}
    }
    
    for (j in 1 : nrow(df)) {
      df[j, "missing"] = rbinom(n = 1, size = 1, prob = df_probmnar[df[j, "quantile"], i - 2]) 
    }  
    
    liste = NULL
    liste = df[which(df$missing == 1), "subj_ID"]
    
    for (l in i : measure) {
      data$Y[which(data$measure == l)] = replace(x = data[which(data$measure == l), "Y"],
                                                 list =  which(data[which(data$measure == l), 
                                                                    "subj_ID"] %in% liste), values = NA)   
    }
  }
  
  
  ## Newly admitted participants    
  
  
  n_row2 = nrow(data)
  
  i = n_row + 1
  
  while (i <= n_row2) {
    
    if(is.na(data[i, "Y"]) & data[i, "measure"] < measure) {
      
      a = data[nrow(data), "subj_ID"] + 1 
      b = rnorm(n = 1, mean = 0, sd = sd_subj)
      j = i 
      
      lim = data[i, "measure"]
      
      while (lim < (measure + 1 )) {
        
        c = nrow(data) + 1
        
        data[c, "subj_ID"] = a  
        data[c, "clust_ID"] = data[j, "clust_ID"]  
        data[c, "measure"] = data[j, "measure"] 
        data[c, "time_effect"] =  data[j, "time_effect"]
        data[c, "time_x_treat"] = data[j, "time_x_treat"]
        data[c, "intercept"] = data[j, "intercept"]
        data[c, "error"] <- rnorm(n = 1, mean = 0, sd = sd_error)  
        data[c, "rand_subj_effect"] = b 
        data[c, "rand_clust_effect"] = data[j, "rand_clust_effect"] 
        data[c, "rand_measure_effect"] = data[j, "rand_measure_effect"]
        data[c, "X"] = data[j, "X"]  
        
        data[c, "Y"] = data[c, "intercept"] + data[c, "time_effect"] + data[c, "time_x_treat"] *  data[c, "X"] +
          data[c, "rand_clust_effect"] + data[c, "rand_measure_effect"] + data[c, "rand_subj_effect"] +
          data[c, "error"] 
        
        j = j + 1 
        
        lim = lim + 1 
        
        if(j == n_row2 + 1){break}
        
      }
      
      i = j 
      
    } else if(is.na(data[i, "Y"]) & data[i, "measure"] == measure) {
      
      a = data[nrow(data), "subj_ID"] + 1
      c = nrow(data) + 1
      
      data[c, "subj_ID"] = a  
      data[c, "clust_ID"] = data[i, "clust_ID"]  
      data[c, "measure"] = data[i, "measure"] 
      data[c, "time_effect"] =  data[i, "time_effect"]
      data[c, "time_x_treat"] = data[i, "time_x_treat"]
      data[c, "intercept"] <- data[i, "intercept"]
      data[c, "error"] <- rnorm(n = 1, mean = 0, sd = sd_error)  
      data[c, "rand_subj_effect"] = rnorm(n = 1, mean = 0, sd = sd_subj) 
      data[c, "rand_clust_effect"] = data[i, "rand_clust_effect"] 
      data[c, "rand_measure_effect"] = data[i, "rand_measure_effect"]
      data[c, "X"] = data[i, "X"]  
      
      data[c, "Y"] = data[c, "intercept"] + data[c, "time_effect"] + data[c, "time_x_treat"] *  data[c, "X"] +
        data[c, "rand_clust_effect"] + data[c, "rand_measure_effect"] + data[c, "rand_subj_effect"] +  
        data[c, "error"]
      
      i <- i + 1
      
    } else {i <- i + 1}
  }  
  
  assign("data_oc", data, envir = .GlobalEnv)
  
  }
  
  
  #######################################################
  ## Data generating using the FUN_MNAR_OC_CE function ##
  #######################################################
  
  
  N_clust = c(10, 20, 40)
  m_size = c(15, 30)
  CCI_wi = c(0.4, 0.6, 0.8)
  CCI_wm = c(0.01, 0.05, 0.1, 0.3)
  ttt_effect = -10
  iter = 1000

  
  set.seed(100)
  
  
  for (i in 1 : length(N_clust)) {
    for (j in 1 : length(m_size))  {
      for (k in 1 : length(CCI_wi))  {
        for (l in 1 : length(CCI_wm))  {
          
          name = paste("/N", N_clust[i], "_m", m_size[j], "_CCIwi", CCI_wi[k], "_CCIwm", CCI_wm[l], 
                       sep = "")
          
          dir.create(path = paste("C:/Users/ppoupin/Temp/Simul_20250727/H1", name, sep = ""))
          
          for (n in 1 : iter) {
            
          FUN_MNAR_OC_CE(N = N_clust[i], 
                         m = m_size[j], 
                         CV = 0.3, 
                         total_var = 390, 
                         within_indiv_ICC = CCI_wi[k], 
                         within_measure_ICC = CCI_wm[l], 
                         CAC = 0.5,
                         mu = 40, 
                         times_of_measure = c(0, 3, 6, 9),
                         time_effect = c(0, -3, -6, -9), 
                         time_x_treat = c(0, -3.3, -6.6, -10),
                         prob_mnar = c(0.1, 0.15, 0.25, 0.5),
                         miss = 0.3)   
          
          write.csv2(data_oc, file = paste("C:/Users/ppoupin/Temp/Simul_20250727/H1", name, name, 
                                           "_data_oc_iter", n, ".csv", sep = ""), row.names = FALSE)
          
          } 
        }
      }
    }
  }
  
  
  ################################################ 
  ##  Analysis of the previously generated data ##
  ################################################ 
  
  
  library(lme4)
  library(lmerTest)
  
  
  N_clust = c(10, 20, 40)
  m_size = c(15, 30)
  CCI_wi = c(0.4, 0.6, 0.8)
  CCI_wm = c(0.01, 0.05, 0.1, 0.3)
  ttt_effect = -10
  iter = 1000
  estimates = data.frame()
  
  
  setwd("C:/")
  
  
  for (i in 1 : length(N_clust)) {
    for (j in 1 : length(m_size))  {
      for (k in 1 : length(CCI_wi))  {
        for (l in 1 : length(CCI_wm))  {
          
          name = paste("/N", N_clust[i], "_m", m_size[j], "_CCIwi", CCI_wi[k], "_CCIwm", CCI_wm[l], sep = "")
          
          for (n in 1 : iter) {
            
            
  ##  Analysis of open-cohorts using an ANCOVA model and based on cluster-level summaries ## 
            
            
  data_oc = read.csv2(paste("C:/Users/ppoupin/Temp/Simul_20250727/H1", name, name, "_data_oc_iter", 
                            n, ".csv", sep = "")) 
  

  data_oc_2 = data.frame(clust_ID = rep(1 : length(unique(data_oc$clust_ID)), 
                                        each = length(unique(data_oc$time_effect))),
                         measure = rep(1 : length(unique(data_oc$time_effect)), 
                                       times = length(unique(data_oc$clust_ID)))) 
  
  for (p in 1 : nrow(data_oc_2)) {
    data_oc_2[p, "X"] = ifelse(sum(data_oc[which(data_oc$clust_ID == data_oc_2[p, "clust_ID"]), "X"]) == 0, 0, 1)
    data_oc_2[p, "Y"] = mean(x = data_oc[which(data_oc$clust_ID == data_oc_2[p, "clust_ID"] & 
                                                 data_oc$measure == data_oc_2[p, "measure"]), "Y"], na.rm = T)
  }
  
  
  for (q in 1 : nrow(data_oc_2)) {
    data_oc_2[q, "Baseline"] =  data_oc_2$Y[data_oc_2$measure == 1 & 
                                              data_oc_2$clust_ID == data_oc_2[q, "clust_ID"]]  
  }
  
  
  data_oc_2$measure = as.factor(data_oc_2$measure)
  relevel(data_oc_2$measure, ref = "1")
  
  
  data_oc_3 = data_oc_2[which(data_oc_2$measure == "4"), ]
  mod_1 = lm(Y ~ X + Baseline, data = data_oc_3)
  sum_1 = summary(mod_1)
            

  ##  Analysis of open-cohorts using an constrained longitudinal model and based on cluster-level summaries ##
            
            
  X_1 = model.matrix(~ X * measure, data = data_oc_2)
  X_2 = X_1[, colnames(X_1)[ - c(1, 2)]]
  mod_2 = lmer(Y ~ X_2 + (1|clust_ID), data = data_oc_2)
  sum_2 = summary(mod_2)
            
            
  ##  Analysis of open-cohorts using a simple regression model based on cluster-level summaries
            
            
  data_oc_3 = data_oc_2[which(data_oc_2$measure == 4), ]
  mod_3 = lm(Y ~ X, data = data_oc_3)
  sum_3 = summary(mod_3)          
    
          
  ## "OC_SCS_interv_effect" : intervention effect for the ANCOVA model
  ## "SE_SCS" : model based standard error for the ANCOVA model
  ## "OC_RCS_interv_effect" : intervention effect for the constrained longitudinal model
  ## "SE_RCS": model based standard error for the constrained longitudinal model
  ## "OC_SCS_interv_effect_2" : intervention effect for the simple regression model
  ## "SE_SCS_2": model based standard error for simple regression model
            
            
    estimates[n, "death_rate"] = length(which(is.na(data_cc[which(data_cc$measure == 4), "Y"]) == T))/
                                 length(unique(data_cc$subj_ID))
    
    estimates[n, "OC_SCS_interv_effect"] = sum_1$coefficients[2, 1]
    estimates[n, "SE_SCS"] = sum_1$coefficients[2, 2]
    
    estimates[n, "OC_RCS_interv_effect"] = sum_2$coefficients[7, 1] 
    estimates[n, "SE_RCS"] = sum_2$coefficients[7, 2]
    
    estimates[n, "OC_SCS_interv_effect_2"] = sum_3$coefficients[2, 1]
    estimates[n, "SE_SCS_2"] = sum_3$coefficients[2, 2]
    
  }
  
  write.csv2(estimates, file = paste("C:/Users/ppoupin/Temp/Simul_20250727/H1", name, name, 
                                     "_estimates_3", ".csv", sep = ""), row.names = FALSE) 
          
        }
      }
    }
  }
  