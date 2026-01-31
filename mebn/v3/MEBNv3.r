#
# Functions for constructing
# Mixed Effects Bayesian Network
#
# Jari Turkia
#

mebn.get_mode <- function(v) {
  d <- density(v)
  m <- d$x[which.max(d$y)]
  
  return(m)
}

##################################################

mebn.get_personal_sysdimet_guidelines <- function(personal_info)
{
  # fshdl:
  # fP-HDL
  
  # https://diagnostiikka.hus.fi/tutkimus?id=4516
  # 18 v täyttäneillä käytetään kuitenkin Lääkäriseura Duodecimin ja Suomen Sisätautilääkärien Yhdistys ry:n Käypä hoito -suosituksen 
  # Dyslipidemiat (2013) mukaisia tavoitearvoja, jotka ovat: miehet yli 1.0 mmol/l ja naiset yli 1.2 mmol/l.
  # Ylärajat NORIP-mukaiset. 
  
  # gender: female = 1, male = 0
  if (personal_info[["sukupuoli"]] == 1)
  {
    lower_limits <- c(1.2)
    upper_limits <- c(2.5)
  } else {
    lower_limits <- c(1.0)
    upper_limits <- c(2.5)
  }
  
  # fsldl:
  # fP-LDL   
  # https://diagnostiikka.hus.fi/tutkimus?id=4599
  
  lower_limits <- cbind(lower_limits, 0.0)
  
  # Pitäisi päästä 3.0:aan
  upper_limits <- cbind(upper_limits, 3.50)
  
  # fsins:
  # S-Insu      2.0 - 20 mU/l, kaikki

  lower_limits <- cbind(lower_limits, 2.0)
  upper_limits <- cbind(upper_limits, 25)
  
  # fskol:
  
  # Ylärajatavoite Käypä hoito-suosituksen mukaan https://diagnostiikka.hus.fi/tutkimus?id=4515
  # fP-Kol (mmol/l)

  lower_limits <- cbind(lower_limits, 1.0)
  upper_limits <- cbind(upper_limits, 5.5)
  
  # fpgluk:
  # fP-Gluk
  #   4 - 6 mmol/l, kaikki

  lower_limits <- cbind(lower_limits, 4)
  upper_limits <- cbind(upper_limits, 6)
  
  personal_limits <- within(list(), {
    lower_limits <- lower_limits
    upper_limits <- upper_limits
  })
  
  return(personal_limits)
}

mebn.get_personal_sysdimet_guidelines_norip <- function(personal_info)
{
  # Yhteispohjoismaisen viitearvoprojektin (NORIP) mukaan aikuisten viitearvot ovat:  
  # https://pubmed.ncbi.nlm.nih.gov/15223705/
  
  # fshdl:
  # fP-HDL  
  #   Miehet 0.8 - 2.1 mmol/l
  #   Naiset 1.0 - 2.7 mmol/l
  
  # gender: female = 1, male = 0
  if (personal_info[["sukupuoli"]] == 1)
  {
    lower_limits <- c(1.0)
    upper_limits <- c(2.7)
  } else {
    lower_limits <- c(0.8)
    upper_limits <- c(2.1)
  }
  
  # fsldl:
  # fP-LDL   
  #   18-29v    1.2 - 4.3 mmol/l
  #   30-49v    1.4 - 4.7 mmol/l
  #   yli 50    2.0 - 5.3 mmol/l
  
  if (personal_info[["ika"]] < 30)
  {
    lower_limits <- cbind(lower_limits, 1.2)
    upper_limits <- cbind(upper_limits, 4.3)
  } else if (personal_info[["ika"]] < 50) {
    lower_limits <- cbind(lower_limits, 1.4)
    upper_limits <- cbind(upper_limits, 4.7)
  } else {
    # yli 50 V
    lower_limits <- cbind(lower_limits, 2.0)
    upper_limits <- cbind(upper_limits, 5.3)
  }
  
  # fsins:
  # S-Insu      2.6 - 25 mU/l, kaikki
  
  lower_limits <- cbind(lower_limits, 2.6)
  upper_limits <- cbind(upper_limits, 25)
  
  # fskol:
  # fP-Kol (mmol/l)
  #   18-29v  2.9 - 6.1 
  #   30-49v  3.3 - 6.9 
  #   yli 50v 3.9 - 7.8
  
  if (personal_info[["ika"]] < 30)
  {
    lower_limits <- cbind(lower_limits, 2.9)
    upper_limits <- cbind(upper_limits, 6.1)
  } else if (personal_info[["ika"]] < 50) {
    lower_limits <- cbind(lower_limits, 3.3)
    upper_limits <- cbind(upper_limits, 6.9)
  } else {
    # yli 50 V
    lower_limits <- cbind(lower_limits, 3.9)
    upper_limits <- cbind(upper_limits, 7.8)
  }
  
  # fpgluk:
  # fP-Gluk
  
  # Tämä on Käypä hoito-suosituksen mukainen
  #   4 - 6 mmol/l, kaikki
  
  lower_limits <- cbind(lower_limits, 4)
  upper_limits <- cbind(upper_limits, 6)
  
  personal_limits <- within(list(), {
    lower_limits <- lower_limits
    upper_limits <- upper_limits
  })
  
  return(personal_limits)
}

mebn.get_personal_dialysis_guidelines <- function(personal_info,patient_in_dialysis)
{
    #personal_info <- as.data.frame(personal_info)
    #print(personal_info)
  
    # http://webohjekirja.mylabservices.fi/ISLAB/index.php?test=1999
    # P-K, kaikki 3.4 - 4.7
    
    lower_limits <- c(3.4)
    upper_limits <- c(4.7)
    
    if (patient_in_dialysis == FALSE) {
      
      # http://webohjekirja.mylabservices.fi/ISLAB/index.php?test=1431
      
      # 0-5 pv:                   1.55 - 2.65 mmol/l
      # 12-15 V:                  0.95 - 1.75 mmol/l
      # 16 - 17 V:                0.9 - 1.5 mmol/l
      # 4-11 V:                   1.2 - 1.8 mmol/l
      # 6 PV-3 V:                 1.25 - 2.1 mmol/l
      # M 18-49 V:                0.71 - 1.53 mmol/l
      # M yli 50 V:               0.71 - 1.23 mmol/l
      # Naiset yli 18 v:          0.76 - 1.41 mmol/l
      
      # Restricted to adults
      # summary(dialysis$ika)
      #   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
      # 26.00   54.00   63.00   61.84   70.00   81.00 
      
      # # gender: female = 1, male = 0
      if (personal_info[["sukupuoli"]] == 1)
      {
        lower_limits <- cbind(lower_limits, 0.76)
        upper_limits <- cbind(upper_limits, 1.41)
      } else {
        if (personal_info[["ika"]] < 50)
        {
          lower_limits <- cbind(lower_limits, 0.71)
          upper_limits <- cbind(upper_limits, 1.53)
        } else {
          lower_limits <- cbind(lower_limits, 0.71)
          upper_limits <- cbind(upper_limits, 1.23)
        }
      }
    } else {

      # Dialysis (phase 5)
      # According to https://www.muma.fi/files/512/munuaisten_vajaatoiminta_ja_kliininen_ravitsemushoito.pdf
      
      lower_limits <- cbind(lower_limits, 0.9)
      upper_limits <- cbind(upper_limits, 1.78)
      
    }
    
    # P-Alb
    # http://webohjekirja.mylabservices.fi/ISLAB/index.php?test=4586
    
    # alle 5 vrk:               28 - 44 g/l
    # 5 vrk-39 V:               36 - 48 g/l
    # 40 - 69 V:                36 - 45 g/l
    # yli 70 V:                 34 - 45 g/l
    
    if (personal_info[["ika"]] < 40)
    {
      lower_limits <- cbind(lower_limits, 36)
      upper_limits <- cbind(upper_limits, 48)
    } else if (personal_info[["ika"]] < 70) {
      lower_limits <- cbind(lower_limits, 36)
      upper_limits <- cbind(upper_limits, 45)
    } else {
      # yli 70 V
      lower_limits <- cbind(lower_limits, 34)
      upper_limits <- cbind(upper_limits, 45)
    }
    
    personal_limits <- within(list(), {
      lower_limits <- lower_limits
      upper_limits <- upper_limits
    })
    
  return(personal_limits)
}

##################################################

# Normalized root mean squared error
mebn.NRMSE <- function(pred_value, true_value, mean_value)
{
  sqrt((pred_value-true_value)^2)/mean_value
}  
  
##################################################

mebn.new_graph_with_randomvariables <- function(datadesc)
{
  library(igraph)  

  # Initialize graph structure
  reaction_graph <- make_empty_graph() 
  
  predictor_columns <- datadesc[datadesc$Order==100,]
  assumed_targets <- datadesc[datadesc$Order==200,]

  # Add nodes to reaction graph for all the random variables  
  reaction_graph <- reaction_graph + vertices(as.vector(assumed_targets$Name), 
                                              label=as.vector(assumed_targets$Name), 
                                              type=200,
                                              color = "#74aaf2", 
                                              size = 1,
                                              shape = "circle")
                                              
                                              # shape = "distbox",
                                              # mean=50,
                                              # l95CI=30,
                                              # u95CI=70,
                                              # scalemin=0,
                                              # scalemax=100)
  
  reaction_graph <- reaction_graph + vertices(as.vector(predictor_columns$Name), 
                                              label=as.vector(predictor_columns$Name), 
                                              type=100,
                                              color = "#3cd164", 
                                              size = 1, 
                                              shape = "circle")
  
                                              # shape = "distbox",
                                              # mean=50,
                                              # l95CI=30,
                                              # u95CI=70,
                                              # scalemin=0,
                                              # scalemax=100)
  

  return(reaction_graph)
}

##################################################

mebn.fully_connected_bipartite_graph <- function(datadesc)
{
  library(igraph)  
  
  # Initialize graph structure
  reaction_graph <- make_empty_graph() 
  
  predictor_columns <- datadesc[datadesc$Order==100,]
  assumed_targets <- datadesc[datadesc$Order==200,]
  
  # Add nodes to reaction graph for all the random variables  
  reaction_graph <- reaction_graph + vertices(as.vector(assumed_targets$Name), 
                                              label=as.vector(assumed_targets$Name), 
                                              description=as.vector(assumed_targets$ShortDescription),
                                              type=200,
                                              color = "#74aaf2", 
                                              size = 1,
                                              shape = "circle")
  
  reaction_graph <- reaction_graph + vertices(as.vector(predictor_columns$Name), 
                                              label=as.vector(predictor_columns$Name), 
                                              description=as.vector(predictor_columns$ShortDescription),
                                              type=100,
                                              color = "#3cd164", 
                                              size = 1, 
                                              shape = "circle")
  
    
  for (t in as.vector(assumed_targets$Name))
    for (p in as.vector(predictor_columns$Name))
      reaction_graph <- reaction_graph + edge(c(p, t))
  
  return(reaction_graph)
}

##################################################

mebn.posterior <- function(igraph_node)
{

}

##################################################
  
mebn.add_priornodes <- function(datadesc, reaction_graph)
{
  require(igraph)  
  
  # Add prior information from datadesc for random variables
  # - filter prior information for the nutrition predictors
  
  predictor_columns <- datadesc[datadesc$Order==100,]
  
  predictor_names <- as.vector(predictor_columns$Name)
  predprior <- datadesc[(!is.na(datadesc$Lowerbound) | !is.na(datadesc$Upperbound)) & datadesc$Order == 100,]
  predprior$PriorName <- paste0(predprior$Name, "_prior")
  
  # - add prior nodes
  reaction_graph <- reaction_graph + vertices(as.vector(predprior$PriorName), 
                                              label=as.vector(predprior$PriorName), 
                                              color = "#92d3a5", 
                                              size = 1, 
                                              shape = "distbox",
                                              mean=as.vector(predprior$Lowerbound+(predprior$Upperbound-predprior$Lowerbound)/2),
                                              l95CI=as.vector(predprior$Lowerbound),
                                              u95CI=as.vector(predprior$Upperbound),
                                              scalemin=as.vector(predprior$ScaleMin),
                                              scalemax=as.vector(predprior$ScaleMax))
  
  # Connect priors to predictors
  for (p in 1:nrow(predprior))
  {
    print(paste0(predprior[p,]$PriorName, " -> ", predprior[p,]$Name))
    reaction_graph <- reaction_graph + edges(as.vector(predprior[p,]$PriorName), as.vector(predprior[p,]$Name), shape = "arrow", weight = 1)
  }
  
  return(reaction_graph)
}

##################################################

mebn.normalize <- function(x, org_min, org_max) { return ((x - org_min) / (org_max - org_min)) }

##################################################

mebn.renormalize <- function(x, org_min, org_max) { return ((x + org_min) * (org_max - org_min)) }

##################################################

mebn.standardize <- function(x, org_mean, org_sd) 
{ 
  n_scaled <- x / org_sd
  return(n_scaled)
}

##################################################

mebn.rescale <- function(x, org_sd) 
{ 
  #n_rescaled <- ((x * org_sd) + org_mean)
  n_rescaled <- x * org_sd
  return(n_rescaled)
}

##################################################

mebn.scale_gaussians <- function(r, data, datadesc, log_transform_ln = FALSE) 
{ 
  # data parameters contains whole dataset 
  # - subset only field(s) in datadesc so that index r matches
  
  data <- data[as.vector(datadesc$Name)]
  s <- data[,r] # data from column r
  
  if (datadesc[r,]$Distribution == "Gaussian")
  {
    if (sum(s) != 0)
    {
      # TODO: Scale also returns the scaling factor. Store it to restore the original scale.
      s <- mebn.standardize(s, mean(s), sd(s))
      #s <- mebn.normalize(s, min(s), max(s))
    }
  } 
  else if (datadesc[r,]$Distribution == "LogNormal") 
  {
    if (sum(s) != 0)
    {
      # Log-transformation before standardization
      if (log_transform_ln == TRUE)
      {
        s <- log(s)
      }
      
      s <- mebn.standardize(s, mean(s), sd(s))
      #s <- mebn.normalize(s, min(s), max(s))
    }
  }
  
  # If column is a factor this will give numeric value instead of factor level
  if (is.factor(s))
  {
    s <- as.numeric(levels(s))[s]
  }
  
  return (s) 
}

##################################################

mebn.set_mv_model_parameters <- function(predictor_columns, target_columns, group_column, inputdata, targetdata = NULL, normalize_values, reg_params = NULL, mu_floor, mu_soft)
{
  ident <- function(x) { return (x) }
  predictors <- inputdata[as.vector(predictor_columns$Name)]
  targets <- inputdata[as.vector(target_columns$Name)]
  
  # Scale if the predictor is Gaussian
  N <- nrow(inputdata)
  Y <- t(targets)
  
  if (normalize_values == TRUE)
  {
    X <- sapply(1:nrow(predictor_columns), mebn.scale_gaussians, data = inputdata, datadesc = predictor_columns)
    
    # append intercept 
    X <- cbind(rep(1,N), X)
  }
  else
  {
    X <- cbind(rep(1,N), apply(predictors, 2, ident))
  }
  
  NH <- 0 
  if (!is.null(targetdata))
  {
    NH <- sum(targetdata[targetdata == 1])
  }
  
  #mu_floor[m] = 0.25 × min_m
  #mu_soft = 0.05 × min(min_m) (or just 0.02)
  
  params <- within(list(),
                   {
                     N <- N
                     X <- X
                     v <- ncol(targets)
                     p <- k <- ncol(X)               # all predictors may have random effects
                     vk <- ncol(targets)*ncol(X);
                     Y <- Y
                     Z <- X     
                     n_s <- length(levels(inputdata[[group_column]]))
                     subject <- as.integer(inputdata[[group_column]])
                     mu_floor = mu_floor
                     mu_soft = mu_soft
                   })
    
  params <- c(params, reg_params)
  
  return(params)
}

##################################################

mebn.set_mv_two_level_model_parameters <- function(predictor_columns, target_columns, group_column, subject_column, inputdata, targetdata = NULL, normalize_values, reg_params = NULL, mu_floor, mu_soft)
{
  ident <- function(x) { return (x) }
  predictors <- inputdata[as.vector(predictor_columns$Name)]
  targets <- inputdata[as.vector(target_columns$Name)]
  
  # Scale if the predictor is Gaussian
  N <- nrow(inputdata)
  Y <- t(targets)
  
  if (normalize_values == TRUE)
  {
    X <- sapply(1:nrow(predictor_columns), mebn.scale_gaussians, data = inputdata, datadesc = predictor_columns)
    
    # append intercept 
    X <- cbind(rep(1,N), X)
  }
  else
  {
    X <- cbind(rep(1,N), apply(predictors, 2, ident))
  }
  
  NH <- 0 
  if (!is.null(targetdata))
  {
    NH <- sum(targetdata[targetdata == 1])
  }
  
  # lookup table for hierarchical grouping
  
  df.grouping <- inputdata[c(group_column,subject_column)]
  df.grouping$level1 <- as.integer(inputdata[[group_column]])
  df.grouping$level2 <- as.integer(inputdata[[subject_column]])
  df.grouping <- df.grouping[order(df.grouping$level2),]
  df.grouping <- unique(df.grouping)
  
  group_lookup <- df.grouping$level1 
  
  params <- within(list(),
                   {
                     N <- N
                     NH <- NH
                     X <- X
                     v <- ncol(targets)
                     p <- k <- ncol(X)               # all predictors may have random effects
                     Y <- Y
                     Z <- X     
                     n_g <- length(levels(inputdata[[group_column]]))
                     group <- as.integer(inputdata[[group_column]])
                     n_s <- length(levels(inputdata[[subject_column]]))
                     subject <- as.integer(inputdata[[subject_column]])
                     group_for_subject <- group_lookup 
                     holdout <- targetdata
                     offset <- 0
                     mu_floor = mu_floor
                     mu_soft = mu_soft
                    })

  params <- c(params, reg_params)
  
  return(params)
}

##################################################

mebn.set_mv_csr_parameters <- function(predictor_columns, target_columns, group_column, inputdata, targetdata = NULL, normalize_values, reg_params = NULL)
{
  ident <- function(x) { return (x) }
  predictors <- inputdata[as.vector(predictor_columns$Name)]
  targets <- inputdata[as.vector(target_columns$Name)]
  
  N <- nrow(inputdata)
  Y <- t(targets)
  v <- ncol(targets)
  J <- length(levels(inputdata[[group_column]]))
  group <- as.integer(inputdata[[group_column]])
  
  # Normalize Gaussians to unit scale
  if (normalize_values == TRUE)
  {
    X <- sapply(1:nrow(predictor_columns), mebn.scale_gaussians, data = inputdata, datadesc = predictor_columns)
  } else
  {
    X <- sapply(1:nrow(predictor_columns), mebn.ident, data = inputdata, datadesc = predictor_columns)
  }
  
  # append intercept 
  Z <- cbind(rep(1,N), X)
  
  p <- ncol(X)
  k <- ncol(Z)
  
  # block diagonal X 
  XM <- kronecker(diag(1, v), X)
  
  # extract parameters for CSR sparse matrix
  #XM_csr <- rstan::extract_sparse_parts(XM)
  
  # personal input for one response, block-diagonal regarding to patients
  ZJ <- matrix(0,N,J*k)
  
  for (n in 1:N)
  {   
    a <- (group[n]-1)*k+1
    b <- group[n]*k
    ZJ[n,a:b] = Z[n,1:k];
  }
  
  # block diagonal Z, regarding to responses 
  ZM <- kronecker(diag(1, v), ZJ)
  
  # extract parameters for CSR sparse matrix
  ZM_csr <- rstan::extract_sparse_parts(ZM)
  
  # stacked Y
  Y <- c(targets[,1], targets[,2], targets[,3])
  
  params <- within(list(),
                   {
                     N <- N
                     v <- ncol(targets)
                     p <- k <- ncol(X)               # all predictors may have random effects
                     J <- J
                     Y <- Y
                     X <- XM
                     Z_w_size <- length(ZM_csr$w)
                     Z_u_size <- length(ZM_csr$u)
                     Z_v_size <- length(ZM_csr$v)
                     Z_w <- ZM_csr$w     
                     Z_v <- ZM_csr$v
                     Z_u <- ZM_csr$u
                     offset <- 100
                   })
  params <- c(params, reg_params)
  
  return(params)
}

##################################################

mebn.set_model_parameters <- function(predictor_columns, target_column, group_column, inputdata, targetdata = NULL, normalize_values, reg_params = NULL)
{
  ident <- function(x) { return (x) }
  predictors <- inputdata[as.vector(predictor_columns$Name)]
  
  target_name <- as.vector(target_column$Name)
  
  # Scale if the predictor is Gaussian
  N <- nrow(inputdata)
  
  if (normalize_values == TRUE)
  {
    X <- sapply(1:nrow(predictor_columns), mebn.scale_gaussians, data = inputdata, datadesc = predictor_columns)
    
    # append intercept 
    X <- cbind(rep(1,N), X)
    
    #Y <- scale(inputdata[target_name][,], center = FALSE, scale = TRUE)[,1]
    #Y <- mebn.scale(inputdata[target_name], sd(inputdata[target_name][,]))[,]  
    #Y <- mebn.normalize(inputdata[target_name], min(inputdata[target_name][,]), max(inputdata[target_name][,]))[,]  
    Y <- inputdata[target_name][,]
  }
  else
  {
    X <- cbind(rep(1,N), apply(predictors, 2, ident))
    Y <- inputdata[target_name][,]
  }
  
  NH <- 0 
  if (!is.null(targetdata))
  {
    NH <- sum(holdout_index[holdout_index == 1])
  }
  
  params <- within(list(),
                   {
                     N <- N
                     NH <- NH
                     X <- X
                     p <- k <- ncol(X)               # all predictors may have random effects
                     Y <- Y
                     Z <- X     
                     J <- length(levels(inputdata[[group_column]]))
                     group <- as.integer(inputdata[[group_column]])
                     holdout <- targetdata
                     offset <- 100
                   })
  
  params <- c(params, reg_params)
  
  return(params)
}

##################################################

mebn.set_prediction_parameters <- function(predictor_columns, target_column, inputdata, normalize_values, model_params = NULL)
{
  ident <- function(x) { return (x) }
  
  predictors <- inputdata[as.vector(predictor_columns$Name)]
  target_name <- as.vector(target_column$Name)
  
  # Scale if the predictor is Gaussian
  N <- nrow(inputdata)
  
  if (normalize_values == TRUE)
  {
    X <- sapply(1:nrow(assumedpredictors), mebn.scale_gaussians, data = inputdata, datadesc = assumedpredictors)
    Y <- inputdata[target_name][,]
  }
  else
  {
    X <- cbind(rep(1,N), apply(predictors, 2, ident))
    Y <- inputdata[target_name][,]
  }
  
  # append intercept 
  Z <- cbind(rep(1,N), X)
  
  params <- within(list(),
                   {
                     N <- N
                     X <- X
                     p <- k <- ncol(X)              # all predictors may have random effects, intercept not included
                     Y <- Y
                     Z <- Z     
                   })
  
  params <- c(params, model_params)
  
  return(params)
}

##################################################

mebn.set_model_parameters2 <- function(predictor_columns, target_column, group_column, inputdata, targetdata = NULL, normalize_values, reg_params = NULL)
{
  ident <- function(x) { return (x) }
  predictors <- inputdata[as.vector(predictor_columns$Name)]
  
  target_name <- as.vector(target_column$Name)
  
  prior_sigma <- rep(-1, nrow(predictor_columns))
  dim(prior_sigma) <- nrow(predictor_columns)
  prior_mean <- rep(0, nrow(predictor_columns))
  dim(prior_mean) <- nrow(predictor_columns)
  
  # Set informative priors 
  if (!is.na(predictor_columns$Lowerbound) && !is.na(predictor_columns$Upperbound))
  {  
    prior_sigma <- c(predictor_columns$Upperbound - predictor_columns$Lowerbound)
    prior_mean <- c(predictor_columns$Lowerbound + prior_sigma / 2)
    
    dim(prior_sigma) <- length(prior_sigma)
    dim(prior_mean) <- length(prior_mean)
  }
  
  use_holdout_data <- 0
  N_new <- 0
  X_new <- matrix(NA, nrow=0, ncol=ncol(assumedpredictors))
  Y_new <- c()
  J_new <- 0
  Z_new <- 0
  
  if (!is.null(targetdata))
  {
    use_holdout_data <- 1
    N_new <- nrow(targetdata)
    J_new <- length(levels(targetdata[[group_column]]))
  }
  
  # Scale if the predictor is Gaussian
  N <- nrow(inputdata)
  
  if (normalize_values == TRUE)
  {
    X <- sapply(1:nrow(assumedpredictors), mebn.scale_gaussians, data = inputdata, datadesc = assumedpredictors)
    
    # append intercept 
    X <- cbind(rep(1,N), X)
    
    #Y <- scale(inputdata[target_name][,], center = FALSE, scale = TRUE)[,1]
    #Y <- mebn.scale(inputdata[target_name], sd(inputdata[target_name][,]))[,]  
    #Y <- mebn.normalize(inputdata[target_name], min(inputdata[target_name][,]), max(inputdata[target_name][,]))[,]  
    Y <- inputdata[target_name][,]
    
    # Prepare training data also
    if (use_holdout_data == 1)
    {
      # note: X_new does not need intercept column
      X_new <- sapply(1:nrow(assumedpredictors), mebn.scale_gaussians, data = targetdata, datadesc = assumedpredictors)
      Y_new <- targetdata[target_name][,]
      
      # but Z_new does
      Z_new <- cbind(rep(1,N_new), X_new)
    }
  }
  else
  {
    X <- cbind(rep(1,N), apply(predictors, 2, ident))
    Y <- inputdata[target_name][,]
    
    if (use_holdout_data == 1)
    {
      # note: X_new does not need intercept column
      X_new <- apply(predictors, 2, ident)
      Y_new <- targetdata[target_name][,]
      
      # but Z_new does
      Z_new <- cbind(rep(1,N_new), X_new)
    }    
  }

  params <- within(list(),
                   {
                     N <- N
                     X <- X
                     p <- k <- ncol(X)               # all predictors may have random effects
                     # Mean and variance of Gaussian prior predictors
                     X_prior_sigma <- prior_sigma    # no prior for the intercept 
                     X_prior_mean <- prior_mean      # sigma < 0 means noninformative prior
                     Y <- Y
                     Z <- X     
                     N_new <- N_new
                     X_new <- X_new
                     Z_new <- Z_new
                     Y_new <- Y_new
                     predict_with_holdout <- use_holdout_data
                     J <- length(levels(inputdata[[group_column]]))
                     J_new <- J_new
                     group <- as.integer(inputdata[[group_column]])
                     group_new <- as.integer(targetdata[[group_column]])
                     offset <- 15
                   })
  
  params <- c(params, reg_params)
  
  return(params)
}

##################################################

mebn.localsummary <- function(fit)
{
  #draws <- extract(fit)
  
  #  mean      se_mean         sd          10%         90%     n_eff      Rhat
  ms <- summary(fit, pars=c("beta_Intercept", "beta", "sigma_b", "sigma_e"), probs=c(0.10, 0.90), na.rm = TRUE)

  ModelSummary <- within(list(),
    {
      intmean       <- round(ms$summary[rownames(ms$summary) %in% "beta_Intercept",],5)[1]
      intmean_lCI   <- round(ms$summary[rownames(ms$summary) %in% "beta_Intercept",],5)[4]
      intmean_uCI   <- round(ms$summary[rownames(ms$summary) %in% "beta_Intercept",],5)[5]
      fixef         <- round(ms$summary[startsWith(rownames(ms$summary), "beta["),],5)[,1]
      fixef_lCI     <- round(ms$summary[startsWith(rownames(ms$summary), "beta["),],5)[,4]
      fixef_uCI     <- round(ms$summary[startsWith(rownames(ms$summary), "beta["),],5)[,5]
      ranef_sd      <- round(ms$summary[startsWith(rownames(ms$summary), "sigma_b["),],5)[,1]
      ranef_sd_lCI  <- round(ms$summary[startsWith(rownames(ms$summary), "sigma_b["),],5)[,4]
      ranef_sd_uCI  <- round(ms$summary[startsWith(rownames(ms$summary), "sigma_b["),],5)[,5]
      std_error     <- round(ms$summary[rownames(ms$summary) %in% "sigma_e",],5)[1]
      std_error_lCI <- round(ms$summary[rownames(ms$summary) %in% "sigma_e",],5)[4]
      std_error_uCI <- round(ms$summary[rownames(ms$summary) %in% "sigma_e",],5)[5]
    })
  
  # Create matrix D
  #sdM <- diag(ModelSummary$ranef_sd)
  #ModelSummary$D <- sdM %*% ModelSummary$C %*% t(sdM)
  
  return(ModelSummary)
}

##################################################

mebn.localsummary_from_multivariate <- function(fit, targetindex)
{
  #draws <- extract(fit)
  
  #  mean      se_mean         sd          10%         90%     n_eff      Rhat
  ms <- summary(fit, pars=c(paste0("beta_Intercept"), paste0("beta"), paste0("sigma_b_s")), probs=c(0.10, 0.90), na.rm = TRUE)
  #ms <- summary(fit, pars=c(paste0("beta_Intercept"), paste0("beta"), paste0("sigma_b"), paste0("sigma_e")), probs=c(0.10, 0.90), na.rm = TRUE)
  
  ModelSummary <- within(list(),
                         {
                           intmean       <- round(ms$summary[rownames(ms$summary) %in% paste0("beta_Intercept[",targetindex,"]"),],5)[1]
                           intmean_lCI   <- round(ms$summary[rownames(ms$summary) %in% paste0("beta_Intercept[",targetindex,"]"),],5)[4]
                           intmean_uCI   <- round(ms$summary[rownames(ms$summary) %in% paste0("beta_Intercept[",targetindex,"]"),],5)[5]
                           fixef         <- round(ms$summary[startsWith(rownames(ms$summary), paste0("beta[",targetindex,",")),],5)[,1]
                           fixef_lCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("beta[",targetindex,",")),],5)[,4]
                           fixef_uCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("beta[",targetindex,",")),],5)[,5]
                           ranef_sd      <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_s[",targetindex,",")),],5)[,1]
                           ranef_sd_lCI  <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_s[",targetindex,",")),],5)[,4]
                           ranef_sd_uCI  <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_s[",targetindex,",")),],5)[,5]
                         })

  # This is missing from the cross-correlation model
  
  #std_error     <- round(ms$summary[rownames(ms$summary) %in% paste0("sigma_e[",targetindex,"]"),],5)[1]
  #std_error_lCI <- round(ms$summary[rownames(ms$summary) %in% paste0("sigma_e[",targetindex,"]"),],5)[4]
  #std_error_uCI <- round(ms$summary[rownames(ms$summary) %in% paste0("sigma_e[",targetindex,"]"),],5)[5]
  
  # Create matrix D
  #sdM <- diag(ModelSummary$ranef_sd)
  #ModelSummary$D <- sdM %*% ModelSummary$C %*% t(sdM)
  
  return(ModelSummary)
}

##################################################

mebn.localsummary_from_two_level_multivariate <- function(fit, targetindex)
{
  #  mean      se_mean         sd          10%         90%     n_eff      Rhat
  ms <- summary(fit, pars=c(paste0("beta_Intercept"), paste0("beta"), paste0("sigma_b_g"), paste0("sigma_b_s")), probs=c(0.5, 0.95), na.rm = TRUE)
  
  # for mode
  int_parname <- paste0("beta_Intercept[",targetindex,"]")
  int_draws <- rstan::extract(fit, pars = int_parname)
  fixef_params <- grep(paste0("beta\\[",targetindex,","), rownames(ms$summary), value = TRUE)
  fixef_draws <- rstan::extract(fit, pars = fixef_params)
  
  ModelSummary <- within(list(),
                         {
                           intmean       <- round(ms$summary[rownames(ms$summary) %in% paste0("beta_Intercept[",targetindex,"]"),],5)[1]
                           intmode       <- round(mebn.get_mode(int_draws[[int_parname]]), 5)
                           intmean_lCI   <- round(ms$summary[rownames(ms$summary) %in% paste0("beta_Intercept[",targetindex,"]"),],5)[4]
                           intmean_uCI   <- round(ms$summary[rownames(ms$summary) %in% paste0("beta_Intercept[",targetindex,"]"),],5)[5]
                           fixef         <- round(ms$summary[startsWith(rownames(ms$summary), paste0("beta[",targetindex,",")),],5)[,1]
                           fixef_mode    <- round(unlist(lapply(fixef_draws, mebn.get_mode)), 5)
                           fixef_lCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("beta[",targetindex,",")),],5)[,4]
                           fixef_uCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("beta[",targetindex,",")),],5)[,5]
                           ranef1_sd      <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_g[",targetindex,",")),],5)[,1]
                           ranef1_sd_lCI  <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_g[",targetindex,",")),],5)[,4]
                           ranef1_sd_uCI  <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_g[",targetindex,",")),],5)[,5]
                           ranef2_sd      <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_s[",targetindex,",")),],5)[,1]
                           ranef2_sd_lCI  <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_s[",targetindex,",")),],5)[,4]
                           ranef2_sd_uCI  <- round(ms$summary[startsWith(rownames(ms$summary), paste0("sigma_b_s[",targetindex,",")),],5)[,5]
                         })
  
  # This is missing from the cross-correlation model
  
  #std_error     <- round(ms$summary[rownames(ms$summary) %in% paste0("sigma_e[",targetindex,"]"),],5)[1]
  #std_error_lCI <- round(ms$summary[rownames(ms$summary) %in% paste0("sigma_e[",targetindex,"]"),],5)[4]
  #std_error_uCI <- round(ms$summary[rownames(ms$summary) %in% paste0("sigma_e[",targetindex,"]"),],5)[5]
  
  # Create matrix D
  #sdM <- diag(ModelSummary$ranef_sd)
  #ModelSummary$D <- sdM %*% ModelSummary$C %*% t(sdM)
  
  return(ModelSummary)
}

##################################################

mebn.personal_effects <- function(fit, person_id)
{
  #  mean      se_mean         sd          10%         90%     n_eff      Rhat
  ms <- rstan::summary(fit, pars=c("b", "personal_effect"), probs=c(0.10, 0.90), na.rm = TRUE)
  
  ModelSummary <- within(list(),
                         {
                           b       <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[", person_id, ",")),1], 5)
                           b_lCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[", person_id, ",")),4], 5)
                           b_uCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[", person_id, ",")),5], 5)
                           personal_effect         <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[", person_id, ",")),1], 5)
                           personal_effect_lCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[", person_id, ",")),4], 5)
                           personal_effect_uCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[", person_id, ",")),5], 5)
                         })
  
  return(ModelSummary)
}

##################################################

mebn.personal_effects_from_multivariate <- function(fit, targetindex, person_id)
{
  #  mean      se_mean         sd          10%         90%     n_eff      Rhat
  ms <- rstan::summary(fit, pars=c(paste0("b"), paste0("personal_effect")), probs=c(0.10, 0.90), na.rm = TRUE)
  
  ModelSummary <- within(list(),
                         {
                           b       <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[",person_id,",", targetindex, ",")),1], 5)
                           b_lCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[",person_id,",", targetindex, ",")),4], 5)
                           b_uCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[",person_id,",", targetindex, ",")),5], 5)
                           personal_effect         <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[",person_id,",", targetindex, ",")),1], 5)
                           personal_effect_lCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[",person_id,",", targetindex, ",")),4], 5)
                           personal_effect_uCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[",person_id,",", targetindex, ",")),5], 5)
                         })
  
  return(ModelSummary)
}

##################################################

mebn.adjusted_effects_from_multivariate <- function(fit, targetindex, person_id, group_id)
{
  # Get full hierarchy of effects until the given level
  
  #  mean      se_mean         sd          10%         90%     n_eff      Rhat
  ms <- rstan::summary(fit, pars=c(paste0("g"), paste0("group_effect")), probs=c(0.05, 0.95), na.rm = TRUE)

  # for mode
  g_params <- grep(paste0("g\\[",group_id,",", targetindex, ","), rownames(ms$summary), value = TRUE)
  g_draws <- rstan::extract(fit, pars = g_params)
  group_effect_params <- grep(paste0("group_effect\\[",group_id,",", targetindex, ","), rownames(ms$summary), value = TRUE)
  group_effect_draws <- rstan::extract(fit, pars = group_effect_params)
  
  ModelSummary1 <- within(list(),
                          {
                            g       <- round(ms$summary[startsWith(rownames(ms$summary),paste0("g[",group_id,",", targetindex, ",")),1], 5)
                            g_mode  <- round(unlist(lapply(g_draws, mebn.get_mode)),5)
                            g_lCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("g[",group_id,",", targetindex, ",")),4], 5)
                            g_uCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("g[",group_id,",", targetindex, ",")),5], 5)
                            group_effect         <- round(ms$summary[startsWith(rownames(ms$summary), paste0("group_effect[",group_id,",", targetindex, ",")),1], 5)
                            group_effect_mode    <- round(unlist(lapply(group_effect_draws, mebn.get_mode)), 5)
                            group_effect_lCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("group_effect[",group_id,",", targetindex, ",")),4], 5)
                            group_effect_uCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("group_effect[",group_id,",", targetindex, ",")),5], 5)
                          })
  
  #  mean      se_mean         sd          10%         90%     n_eff      Rhat
  ms <- rstan::summary(fit, pars=c(paste0("b"), paste0("personal_effect")), probs=c(0.05, 0.95), na.rm = TRUE)

  # for mode
  b_params <- grep(paste0("b\\[",person_id,",", targetindex, ","), rownames(ms$summary), value = TRUE)
  b_draws <- rstan::extract(fit, pars = b_params)
  personal_effect_params <- grep(paste0("personal_effect\\[",person_id,",", targetindex, ","), rownames(ms$summary), value = TRUE)
  personal_effect_draws <- rstan::extract(fit, pars = personal_effect_params)
  
  ModelSummary2 <- within(list(),
                          {
                            b       <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[",person_id,",", targetindex, ",")),1], 5)
                            b_mode  <- round(unlist(lapply(b_draws, mebn.get_mode)), 5)
                            b_lCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[",person_id,",", targetindex, ",")),4], 5)
                            b_uCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b[",person_id,",", targetindex, ",")),5], 5)
                            personal_effect         <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[",person_id,",", targetindex, ",")),1], 5)
                            personal_effect_mode    <- round(unlist(lapply(personal_effect_draws, mebn.get_mode)), 5)
                            personal_effect_lCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[",person_id,",", targetindex, ",")),4], 5)
                            personal_effect_uCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect[",person_id,",", targetindex, ",")),5], 5)
                          })
  
  ModelSummary <- append(ModelSummary1,ModelSummary2)  
  
  return(ModelSummary)
}

##################################################

mebn.personal_effects_from_multivariate_namedtargets <- function(fit, targetname, person_id)
{
  #  mean      se_mean         sd          10%         90%     n_eff      Rhat
  ms <- summary(fit, pars=c(paste0("b_",targetname), paste0("personal_effect_",targetname)), probs=c(0.10, 0.90), na.rm = TRUE)
  
  ModelSummary <- within(list(),
                         {
                           b       <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b_",targetname,"[", person_id, ",")),1], 5)
                           b_lCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b_",targetname,"[", person_id, ",")),4], 5)
                           b_uCI   <- round(ms$summary[startsWith(rownames(ms$summary),paste0("b_",targetname,"[", person_id, ",")),5], 5)
                           personal_effect         <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect_",targetname,"[", person_id, ",")),1], 5)
                           personal_effect_lCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect_",targetname,"[", person_id, ",")),4], 5)
                           personal_effect_uCI     <- round(ms$summary[startsWith(rownames(ms$summary), paste0("personal_effect_",targetname,"[", person_id, ",")),5], 5)
                         })
  
  return(ModelSummary)
}

##################################################

mebn.get_localfit <- function(target_name, local_model_cache = "models", mem_cache = FALSE)
{
  modelcache <- paste0(local_model_cache, "/", target_name, "_blmm", ".rds")
  localfit <- NULL
  
  memcache <- gsub("/", "_", modelcache)  
  memcache <- gsub(".rds", "", memcache)  
  
  if (mem_cache == TRUE & exists(memcache))
  {
    localfit <- get(memcache)
    #print(paste0("Using cached ", memcache))
  }
  else if (file.exists(modelcache))
  {
    localfit <- readRDS(modelcache)
    #print(paste0("Loading file ", modelcache))
    
    # Set memcache to Global Environment
    if (mem_cache == TRUE) assign(memcache, localfit, 1)

    #print(paste0("Setting memory cache: ", memcache))
  }
  
  return(localfit)
}

##################################################

mebn.get_parents <- function(g, nodename)
{
  vindex <- as.numeric(V(g)[nodename])
  parents <- neighbors(g, vindex, mode = c("in"))
  
  return(parents)
}

##################################################

mebn.get_parents_with_type <- function(g, nodename, type)
{
  vindex <- as.numeric(V(g)[nodename])
  parents <- neighbors(g, vindex, mode = c("in"))
  
  # filter by type
  parents <- parents[parents$type==type]
  
  return(parents)
}

##################################################

mebn.target_dens_overlays <- function(localfit_directory, target_variables, dataset)
{
  library(rstan)
  library(bayesplot)
  library(ggplot2)
  
  # TODO: Check if dir exists (localfit_directory)
  
  color_scheme_set("purple")
  bayesplot_theme_set(theme_default())
  
  dens_plots <- list()
  i <- 1
  
  for (targetname in target_variables$Name)
  {
    target_blmm <- mebn.get_localfit(paste0(localfit_directory,targetname))
    true_value <- as.vector(dataset[,targetname])
    
    posterior <- rstan::extract(target_blmm, pars = c("Y_rep"))
    posterior_y_50 <- posterior$Y_rep[1:100,]
    
    scalemin <- as.numeric(as.character(target_variables[target_variables$Name == targetname,]$ScaleMin))
    scalemax <- as.numeric(as.character(target_variables[target_variables$Name == targetname,]$ScaleMax))
    
    dens_plots[[i]] <- ppc_dens_overlay(true_value, posterior_y_50) + 
      coord_cartesian(xlim = c(scalemin,scalemax)) +
      ggtitle(targetname)
    
    i <- i + 1
  }
  
  bayesplot_grid(plots = dens_plots, legends = FALSE)
}

##################################################

mebn.multivariate_dens_overlays <- function(modelfile_path, target_variables, dataset)
{
  library(rstan)
  library(bayesplot)
  library(ggplot2)
  
  # TODO: Check if dir exists (localfit_directory)
  
  color_scheme_set("purple")
  bayesplot_theme_set(theme_default())
  
  multivariate_model_name <- paste0(target_variables$Name, collapse = "_")
  
  target_blmm <- mebn.get_localfit(multivariate_model_name, modelfile_path)
  
  dens_plots <- list()
  i <- 1

  for (targetname in target_variables$Name)
  {
    print(targetname)
    true_value <- as.vector(dataset[,targetname])
    
    posterior <- rstan::extract(target_blmm, pars = c("Y_rep"))
    #posterior_y_50 <- posterior$Y_rep[1:100,i,]
    posterior_y_50 <- posterior$Y_rep[7860:7900,i,]
    #posterior_y_50 <- posterior$Y_rep[800:900,i,]
    #posterior_y_50 <- posterior$Y_rep[,i,]
    
    scalemin <- as.numeric(as.character(target_variables[target_variables$Name == targetname,]$ScaleMin))
    scalemax <- as.numeric(as.character(target_variables[target_variables$Name == targetname,]$ScaleMax))
    
    dens_plots[[i]] <- ppc_dens_overlay(true_value, posterior_y_50) + 
      coord_cartesian(xlim = c(scalemin,scalemax)) +
      ggtitle(targetname)
    
    i <- i + 1
  }
  
  bayesplot_grid(plots = dens_plots, legends = FALSE)
}


##################################################

mebn.evaluate_predictions <- function(localfit_directory, target_variables, dataset)
{
  library(rstan)
  library(bayesplot)
  library(ggplot2)
  
  color_scheme_set("purple")

  rec_plots <- list()
  i <- 1
  
  for (targetname in target_variables$Name)
  {
    target_blmm <- mebn.get_localfit(paste0(localfit_directory,targetname))
    true_value <- as.vector(dataset[,targetname])
    
    draws <- as.matrix(target_blmm)
    
    obs <- length(true_value)
    
    p1 <- match("Y_pred[1]",colnames(draws))
    p2 <- match(paste0("Y_pred[", obs, "]"),colnames(draws))
    
    # https://mc-stan.org/bayesplot/reference/MCMC-recover.html
    rec_plots[[i]] <- mcmc_recover_hist(draws[, p1:p2], true_value[1:obs])
    i <- i + 1
  }
  
  bayesplot_grid(plots = rec_plots, legends = FALSE)
}

##################################################

mebn.sampling <- function(inputdata, targetdata, predictor_columns, target_column, group_column, local_model_cache = "models", stan_mode_file = "BLMM.stan", normalize_values = TRUE, reg_params = NULL)
{
  require(rstan)
  
  # Run Stan parallel on multiple cores
  rstan_options (auto_write=TRUE)
  options (mc.cores=parallel::detectCores ()) 
  
  target_name <- as.vector(target_column$Name)

  localfit <- mebn.get_localfit(target_name, local_model_cache)
  
  # Use cached model if it exists
  if (is.null(localfit))
  {
    stanDat <- mebn.set_model_parameters(predictor_columns, target_column, group_column, inputdata, targetdata, normalize_values, reg_params)

    localfit <- stan(file=stan_mode_file, data=stanDat, warmup = 1000, iter=2000, chains=1, init=0, control = list(adapt_delta = 0.80, max_treedepth = 12))
    
    print("Sampling done. Saving..")
    
    modelcache <- paste0(local_model_cache, "/", target_name, "_blmm", ".rds")
    
    saveRDS(localfit, file=modelcache)
    print("Done.")
  }
  
  return(localfit)
}  

##################################################

mebn.multivariate_sampling <- function(inputdata, targetdata, predictor_columns, target_columns, group_column, local_model_cache = "models", stan_mode_file = "BLMM.stan", normalize_values = TRUE, reg_params = NULL, mu_floor, mu_soft)
{
  require(rstan)
  
  # Run Stan parallel on multiple cores
  rstan_options (auto_write=TRUE)
  options (mc.cores=parallel::detectCores ()) 
  
  target_name <- paste0(target_columns$Name, collapse = "_")
  
  localfit <- mebn.get_localfit(target_name, local_model_cache)
  
  # Use cached model if it exists
  if (is.null(localfit))
  {
    stanDat <- mebn.set_mv_model_parameters(predictor_columns, target_columns, group_column, inputdata, targetdata, normalize_values, reg_params, mu_floor, mu_soft)
    saveRDS(stanDat, "stanDat.rds")
    
    run_tag <- format(Sys.time(), "%Y%m%d-%H%M%S")
    outdir  <- file.path(local_model_cache, "csv", paste0(target_name, "_", run_tag))
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    
    # compile the model
    sm <- rstan::stan_model(file = stan_mode_file)
    
    sample_prefix     <- file.path(outdir, "chain")
    diagnostic_prefix <- file.path(outdir, "diag")
    
    localfit <- rstan::sampling(
      object  = sm,
      data    = stanDat,
      cores   = 4,
      chains  = 4,          # boosts ESS nearly linearly; OK to run in two waves if 4 cores
      #iter    = 4000,      # 3000 → 4000 lifts ESS ~33% without being heavy
      #warmup  = 1200,      # a little extra adaptation helps at higher delta
      iter    = 2000,       # half iter (50% of 4000)
      warmup  = 600,        # half iter (30% of 2000)
      thin    = 1,
      init_r  = 0.2,
      seed    = 12345,
      control = list(adapt_delta = 0.985,   # or 0.99 if you still see any divergences
                     max_treedepth = 12,
                     stepsize_jitter = 0.05),
      refresh = 100,
      save_warmup = FALSE,
      sample_file     = sample_prefix,      
      diagnostic_file = diagnostic_prefix    
    )
    
    message("Sampling done. Saving RDS..")
    modelcache <- file.path(local_model_cache, paste0(target_name, "_blmm.rds"))
    saveRDS(localfit, file = modelcache)
    message("Done. RDS: ", modelcache, " | CSV dir: ", outdir)
    
  }
  
  return(localfit)
}  

##################################################

mebn.two_level_multivariate_sampling <- function(
    inputdata, targetdata, predictor_columns, target_columns,
    group_column, subject_column,
    local_model_cache = "models",
    stan_mode_file = "BLMM.stan",
    normalize_values = TRUE,
    reg_params = NULL, mu_floor, mu_soft
) {
  require(rstan)
  
  rstan_options(auto_write = TRUE)
  options(mc.cores = parallel::detectCores())
  
  target_name <- paste0(target_columns$Name, collapse = "_")
  localfit <- mebn.get_localfit(target_name, local_model_cache)
  
  if (is.null(localfit)) {
    stanDat <- mebn.set_mv_two_level_model_parameters(
      predictor_columns, target_columns, group_column, subject_column,
      inputdata, targetdata, normalize_values, reg_params, mu_floor, mu_soft
    )
    
    saveRDS(stanDat, "stanDat.rds")
    
    run_tag <- format(Sys.time(), "%Y%m%d-%H%M%S")
    outdir  <- file.path(local_model_cache, "csv", paste0(target_name, "_", run_tag))
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    
    # compile the model
    sm <- rstan::stan_model(file = stan_mode_file)
    
    sample_prefix     <- file.path(outdir, "chain")
    diagnostic_prefix <- file.path(outdir, "diag")
    
    chains  <- 6
    localfit <- rstan::sampling(
      object  = sm,
      data    = stanDat,
      cores   = 6,
      chains  = 6,          # boosts ESS nearly linearly; OK to run in two waves if 4 cores
      iter    = 4000,       # 3000 → 4000 lifts ESS ~33% without being heavy
      warmup  = 1200,       # a little extra adaptation helps at higher delta
      thin    = 1,
      init_r  = 0.2,
      seed    = 12345,
      control = list(adapt_delta = 0.985,   
                     max_treedepth = 15,
                     stepsize_jitter = 0),
      refresh = 100,
      save_warmup = FALSE,
      chain_id = 1:chains,
      sample_file     = sample_prefix,      
      diagnostic_file = diagnostic_prefix    
    )
    
    message("Sampling done. Saving RDS..")
    modelcache <- file.path(local_model_cache, paste0(target_name, "_blmm.rds"))
    saveRDS(localfit, file = modelcache)
    message("Done. RDS: ", modelcache, " | CSV dir: ", outdir)
  }
  
  return(localfit)
}

##################################################

mebn.get_model_from_csvs <- function() {

  outdir <- "models/csv/<target>_<timestamp>"  # <-- change me
  
  csvs <- list.files(outdir, pattern = "^chain[-_][0-9]+\\.csv$", full.names = TRUE)
  stopifnot(length(csvs) > 0)
  
  # rebuild stanfit from CSVs
  library(rstan)
  fit_csv <- rstan::read_stan_csv(csvs)
  
  # quick numeric summary (mean, sd, n_eff, Rhat)
  smry <- rstan::summary(fit_csv)$summary
  head(smry[, c("mean","sd","n_eff","Rhat")])
  
  # sampler diagnostics: divergences & treedepth
  sp <- rstan::get_sampler_params(fit_csv, inc_warmup = FALSE)  # list per chain
  divergences <- sum(vapply(sp, function(x) if ("divergent__" %in% colnames(x)) sum(x[,"divergent__"]>0) else 0, 0L))
  
  # try to detect max_treedepth from args; fallback to 10/15 if missing
  max_td <- NA_integer_
  if (!is.null(fit_csv@stan_args) && length(fit_csv@stan_args) > 0) {
    mt <- unique(vapply(fit_csv@stan_args, function(a) {
      if (!is.null(a$control$max_treedepth)) a$control$max_treedepth else NA_integer_
    }, 0L))
    max_td <- mt[!is.na(mt)][1]
  }
  if (is.na(max_td)) max_td <- 15L  # your earlier control used 15
  
  treedepth_hits <- sum(vapply(sp, function(x) {
    if ("treedepth__" %in% colnames(x)) sum(x[,"treedepth__"] >= max_td) else 0
  }, 0L))
  
  cat(sprintf("\nChains: %d | Divergences: %d | Treedepth (>= %d) hits: %d\n",
              length(sp), divergences, max_td, treedepth_hits))

}

########################################################################


mebn.variational_inference <- function(inputdata, targetdata, predictor_columns, target_column, group_column, local_model_cache = "models", stan_mode_file = "BLMM.stan", normalize_values = TRUE, reg_params = NULL)
{
  require(rstan)
  
  # Run Stan parallel on multiple cores
  rstan_options (auto_write=TRUE)
  options (mc.cores=parallel::detectCores ()) 
  
  target_name <- as.vector(target_column$Name)
  
  localfit <- mebn.get_localfit(target_name, local_model_cache)
  
  # Use cached model if it exists
  if (is.null(localfit))
  {
    stanDat <- mebn.set_model_parameters(predictor_columns, target_column, group_column, inputdata, targetdata, normalize_values, reg_params)
    localmodel <- stan_model(file = stan_mode_file)
    localfit <- vb(localmodel, data=stanDat, output_samples=2500, iter=10000)
    
    modelcache <- paste0(local_model_cache, "/", target_name, "_blmm", ".rds")
    saveRDS(localfit, file=modelcache)
  }
  
  return(localfit)
}  

##################################################

mebn.get_rootnodes <- function(g)
{
  which(sapply(sapply(V(g), function(x) neighbors(g,x, mode="in")), length) == 0)
}

##################################################

mebn.write_gexf <- function(reaction_graph, gexf_path)
{
  require(rgexf)

  MakeRGBA <- function(RGBstring, alpha)
  {
    strtodec <- function(rgb, b, e) { strtoi(paste0("0x", substr(rgb, b, e))) }
    
    RGBA <- data.frame(strtodec(RGBstring, 2, 3), strtodec(RGBstring, 4, 5), strtodec(RGBstring, 6, 7), alpha)  
    colnames(RGBA) <- c("r", "g", "b", "alpha")  
    
    return(RGBA)
  }
  
  graphdata <- get.data.frame(reaction_graph)
  
  nodeviz <- list(color = MakeRGBA(V(reaction_graph)$color, 1.0), size = V(reaction_graph)$size, shape = V(reaction_graph)$shape)
  edgeviz <- list(shape = E(reaction_graph)$shape)
  
  edgesatt <- data.frame(E(reaction_graph)$value, E(reaction_graph)$value_lCI, E(reaction_graph)$value_uCI, E(reaction_graph)$b_sigma, E(reaction_graph)$b_sigma_lCI, E(reaction_graph)$b_sigma_uCI)
  
  if (length(edgesatt) == 6)
  {
    colnames(edgesatt) <- c("value", "value_lCI", "value_uCI", "b_sigma", "b_sigma_lCI", "b_sigma_uCI")
  }
  
  nodesatt <- data.frame(V(reaction_graph)$value, V(reaction_graph)$value_lCI, V(reaction_graph)$value_uCI,V(reaction_graph)$type)
  if (length(nodesatt) == 4)  
  {
    colnames(nodesatt) <- c("value", "value_lCI", "value_uCI", "type")
  }
  
  #edgelabels <- data.frame(paste0("beta = ", round(E(reaction_graph)$mean, 3), ", b_sigma = ", round(2*(E(reaction_graph)$uCI - E(reaction_graph)$mean), 3)))
  
  write.gexf(
    defaultedgetype = "directed",
    nodes = data.frame(V(reaction_graph)$name, V(reaction_graph)$label),
    edges = get.edgelist(reaction_graph),
    edgesWeight = graphdata[,3],
    #edgesLabel = edgelabels,
    nodesVizAtt = nodeviz,
    edgesVizAtt = edgeviz,
    edgesAtt = edgesatt,
    nodesAtt = nodesatt,
    output = gexf_path
  )
}

###################################

mebn.read_gexf <- function(gefx_path)
{
  gexf_graph <- read.gexf(gefx_path)
  ig <- rgexf::gexf.to.igraph(gexf_graph)
  
  return(ig)
}

###################################

mebn.BetaLevelTest <- function(LocalModelSummary, PredictorId)
{
  abs(LocalModelSummary$fixef[PredictorId]) > 0.001
}

###################################

mebn.RanefTest <- function(localsummary, PredictorId)
{
  abs(localsummary$fixef[PredictorId]) > 0.001 ||
    abs(localsummary$ranef_sd[PredictorId]) > 0.001
}

###################################

mebn.PersonalSignificanceTest <- function(personal_coef)
{
  abs(personal_coef) > 0.001
}

##################################################

mebn.bipartite_model <- function(reaction_graph, inputdata, targetdata = NULL, predictor_columns, assumed_targets, group_column, local_model_cache, stan_model_file, local_estimation, normalize_values = TRUE, reg_params = NULL)
{
  for (c in 1:dim(assumed_targets)[1])
  {
    target_column <- assumed_targets[c,]
    target_name <- as.vector(target_column$Name)
    
    print(target_name)
    
    localfit <- local_estimation(inputdata, targetdata, predictor_columns, target_column, group_column, local_model_cache, stan_model_file, normalize_values, reg_params)
    
    # Extract model summary
    localsummary <- mebn.localsummary(localfit)

    # - Loop through betas for current target
    predictor_names <- as.vector(predictor_columns$Name)
    
    for (p in 1:length(predictor_names))
    {
      predictor_name <- predictor_names[p]
      
      # Attach the random variable
      reaction_graph <- reaction_graph + edge(c(predictor_name, target_name), 
                                              weight = localsummary$fixef[p], 
                                              value = localsummary$fixef[p], 
                                              value_lCI = localsummary$fixef_lCI[p],
                                              value_uCI = localsummary$fixef_uCI[p],
                                              b_sigma = localsummary$ranef_sd[p],
                                              b_sigma_lCI = localsummary$ranef_sd_lCI[p],
                                              b_sigma_uCI = localsummary$ranef_sd_uCI[p],
                                              shape   = "confband")

      # Fixed-effect
      reaction_graph <- reaction_graph + vertex(paste0("beta_", predictor_name, "_", target_name), 
                                                label=paste0("beta_", predictor_name), 
                                                type="beta", 
                                                value = localsummary$fixef[p], 
                                                value_lCI = localsummary$fixef_lCI[p],
                                                value_uCI = localsummary$fixef_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("beta_", predictor_name, "_", target_name), paste0("beta_", predictor_name, "_", target_name), shape = "arrow", weight = 1, type = "beta") 
      
      # Add random-effect for significant predictors
      reaction_graph <- reaction_graph + vertex(paste0("b_", predictor_name, "_", target_name), 
                                                label=paste0("b_", predictor_name), 
                                                type="b", 
                                                value = 0, 
                                                value_lCI = 0,
                                                value_uCI = 0,
                                                size = 0.5, 
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + vertex(paste0("b_sigma_", predictor_name, "_", target_name), 
                                                label="b_sigma", 
                                                type="b_sigma", 
                                                value = localsummary$ranef_sd[p],
                                                value_lCI = localsummary$ranef_sd_lCI[p],
                                                value_uCI = localsummary$ranef_sd_uCI[p],
                                                size = localsummary$ranef_sd[p], 
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("b_sigma_", predictor_name, "_", target_name), 
                                              paste0("b_", predictor_name, "_", target_name), 
                                              shape = "arrow", 
                                              weight = localsummary$ranef_sd[p], 
                                              type = "b_sigma")
      
      reaction_graph <- reaction_graph + edge(paste0("b_", predictor_name, "_", target_name), 
                                              target_name, shape = "arrow", 
                                              weight=1, 
                                              type = "b")
    }
    
  } # loop targets
  
  return(reaction_graph)
}

##################################################

mebn.bipartite_multivariate <- function(reaction_graph, inputdata, targetdata = NULL, predictor_columns, assumed_targets, group_column, local_model_cache, stan_model_file, local_estimation, normalize_values = TRUE, reg_params = NULL, mu_floor, mu_soft)
{
  # In this version, targets are not looped, but estimated together
  
  localfit <- local_estimation(inputdata, targetdata, predictor_columns, assumed_targets, group_column, local_model_cache, stan_model_file, normalize_values, reg_params, mu_floor, mu_soft)
  
  #return(localfit);
  
  for (c in 1:dim(assumed_targets)[1])
  {
    target_column <- assumed_targets[c,]
    target_name <- as.vector(target_column$Name)
    
    print(paste0(target_name, " - ", c))
    
    # Extract local model summary from a multivariate model
    localsummary <- mebn.localsummary_from_multivariate(localfit, c)
    
    # - Loop through betas for current target
    predictor_names <- as.vector(predictor_columns$Name)
    
    for (p in 1:length(predictor_names))
    {
      predictor_name <- predictor_names[p]
      
      # Attach the random variable
      reaction_graph <- reaction_graph + edge(c(predictor_name, target_name), 
                                              weight = localsummary$fixef[p], 
                                              value = localsummary$fixef[p], 
                                              value_lCI = localsummary$fixef_lCI[p],
                                              value_uCI = localsummary$fixef_uCI[p],
                                              b_sigma = localsummary$ranef_sd[p],
                                              b_sigma_lCI = localsummary$ranef_sd_lCI[p],
                                              b_sigma_uCI = localsummary$ranef_sd_uCI[p],
                                              shape   = "confband")
      
      # Fixed-effect
      reaction_graph <- reaction_graph + vertex(paste0("beta_", predictor_name, "_", target_name), 
                                                label=paste0("beta_", predictor_name), 
                                                type="beta", 
                                                value = localsummary$fixef[p], 
                                                value_lCI = localsummary$fixef_lCI[p],
                                                value_uCI = localsummary$fixef_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("beta_", predictor_name, "_", target_name), paste0("beta_", predictor_name, "_", target_name), shape = "arrow", weight = 1, type = "beta") 
      
      # Add random-effect for significant predictors
      reaction_graph <- reaction_graph + vertex(paste0("b_", predictor_name, "_", target_name), 
                                                label=paste0("b_", predictor_name), 
                                                type="b", 
                                                value = 0, 
                                                value_lCI = 0,
                                                value_uCI = 0,
                                                size = 0.5, 
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + vertex(paste0("b_sigma_", predictor_name, "_", target_name), 
                                                label="b_sigma", 
                                                type="b_sigma", 
                                                value = localsummary$ranef_sd[p],
                                                value_lCI = localsummary$ranef_sd_lCI[p],
                                                value_uCI = localsummary$ranef_sd_uCI[p],
                                                size = localsummary$ranef_sd[p], 
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("b_sigma_", predictor_name, "_", target_name), 
                                              paste0("b_", predictor_name, "_", target_name), 
                                              shape = "arrow", 
                                              weight = localsummary$ranef_sd[p], 
                                              type = "b_sigma")
      
      reaction_graph <- reaction_graph + edge(paste0("b_", predictor_name, "_", target_name), 
                                              target_name, shape = "arrow", 
                                              weight=1, 
                                              type = "b")
    }
    
  } # loop targets
  
  return(reaction_graph)
}

##################################################

mebn.bipartite_two_level_multivariate <- function(reaction_graph, inputdata, targetdata = NULL, predictor_columns, assumed_targets, subject_column, group_column, local_model_cache, stan_model_file, local_estimation, normalize_values = TRUE, reg_params = NULL, mu_floor, mu_soft)
{
  # In this version, targets are not looped, but estimated together
  
  localfit <- local_estimation(inputdata, targetdata, predictor_columns, assumed_targets, group_column, subject_column, local_model_cache, stan_model_file, normalize_values, reg_params, mu_floor, mu_soft)
  
  #return(localfit);
  
  for (c in 1:dim(assumed_targets)[1])
  {
    target_column <- assumed_targets[c,]
    target_name <- as.vector(target_column$Name)
    
    print(paste0(target_name, " - ", c))
    
    # Extract local model summary from a multivariate model
    localsummary <- mebn.localsummary_from_two_level_multivariate(localfit, c)
    
    # - Loop through betas for current target
    predictor_names <- as.vector(predictor_columns$Name)
    
    for (p in 1:length(predictor_names))
    {
      predictor_name <- predictor_names[p]
      
      # Attach the random variable
      reaction_graph <- reaction_graph + edge(c(predictor_name, target_name), 
                                              weight = localsummary$fixef[p], 
                                              value = localsummary$fixef[p], 
                                              value_lCI = localsummary$fixef_lCI[p],
                                              value_uCI = localsummary$fixef_uCI[p],
                                              b1_sigma = localsummary$ranef1_sd[p],
                                              b1_sigma_lCI = localsummary$ranef1_sd_lCI[p],
                                              b1_sigma_uCI = localsummary$ranef1_sd_uCI[p],
                                              b2_sigma = localsummary$ranef2_sd[p],
                                              b2_sigma_lCI = localsummary$ranef2_sd_lCI[p],
                                              b2_sigma_uCI = localsummary$ranef2_sd_uCI[p],
                                              shape   = "confband")
      
      # Fixed-effect
      reaction_graph <- reaction_graph + vertex(paste0("beta_", predictor_name, "_", target_name), 
                                                label=paste0("beta_", predictor_name), 
                                                type="beta", 
                                                value = localsummary$fixef[p], 
                                                value_lCI = localsummary$fixef_lCI[p],
                                                value_uCI = localsummary$fixef_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("beta_", predictor_name, "_", target_name), paste0("beta_", predictor_name, "_", target_name), shape = "arrow", weight = 1, type = "beta") 
      
      # Add random-effect for significant predictors
      reaction_graph <- reaction_graph + vertex(paste0("b1_", predictor_name, "_", target_name), 
                                                label=paste0("b1_", predictor_name), 
                                                type="b1", 
                                                value = 0, 
                                                value_lCI = 0,
                                                value_uCI = 0,
                                                size = 0.5, 
                                                shape = "circle")

      reaction_graph <- reaction_graph + vertex(paste0("b2_", predictor_name, "_", target_name), 
                                                label=paste0("b2_", predictor_name), 
                                                type="b2", 
                                                value = 0, 
                                                value_lCI = 0,
                                                value_uCI = 0,
                                                size = 0.5, 
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + vertex(paste0("b1_sigma_", predictor_name, "_", target_name), 
                                                label="b1_sigma", 
                                                type="b1_sigma", 
                                                value = localsummary$ranef1_sd[p],
                                                value_lCI = localsummary$ranef1_sd_lCI[p],
                                                value_uCI = localsummary$ranef1_sd_uCI[p],
                                                size = localsummary$ranef1_sd[p], 
                                                shape = "circle")

      reaction_graph <- reaction_graph + vertex(paste0("b2_sigma_", predictor_name, "_", target_name), 
                                                label="b2_sigma", 
                                                type="b2_sigma", 
                                                value = localsummary$ranef2_sd[p],
                                                value_lCI = localsummary$ranef2_sd_lCI[p],
                                                value_uCI = localsummary$ranef2_sd_uCI[p],
                                                size = localsummary$ranef2_sd[p], 
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("b1_sigma_", predictor_name, "_", target_name), 
                                              paste0("b1_", predictor_name, "_", target_name), 
                                              shape = "arrow", 
                                              weight = localsummary$ranef1_sd[p], 
                                              type = "b1_sigma")

      reaction_graph <- reaction_graph + edge(paste0("b2_sigma_", predictor_name, "_", target_name), 
                                              paste0("b2_", predictor_name, "_", target_name), 
                                              shape = "arrow", 
                                              weight = localsummary$ranef2_sd[p], 
                                              type = "b2_sigma")
      
      reaction_graph <- reaction_graph + edge(paste0("b1_", predictor_name, "_", target_name), 
                                              target_name, shape = "arrow", 
                                              weight=1, 
                                              type = "b1")

      reaction_graph <- reaction_graph + edge(paste0("b2_", predictor_name, "_", target_name), 
                                              target_name, shape = "arrow", 
                                              weight=1, 
                                              type = "b2")
    }
    
  } # loop targets
  
  return(reaction_graph)
}


##################################################

mebn.extract_personal_graph <- function(person_id, reaction_graph, personal_model_dir, predictor_columns, assumed_targets, local_distributions, normalized_personal_data, original_personal_data)
{
  library(igraph)
  library(rstan)
  
  # Personal graph and sampled distributions are stored in this directory
  dir.create(personal_model_dir, showWarnings = FALSE)
  
  for (c in 1:dim(assumed_targets)[1])
  {
    target_column <- assumed_targets[c,]
    target_name <- as.vector(target_column$Name)
    #print(target_name)
    
    localfit_directory <- local_distributions
    localfit <- mebn.get_localfit(target_name, localfit_directory)

    # Add parameters to target distribution
    target_vertex <- V(reaction_graph)[target_name]
    
    # - shape of gamma distribution, common for all the persons
    localfit_gamma_shape <- extract(localfit, pars = c("g_alpha"))
    g_alpha_file <- paste0(target_name, "_g_alpha.rds")
    saveRDS(localfit_gamma_shape, paste0(personal_model_dir, "/", g_alpha_file))
    target_vertex$g_alpha <- g_alpha_file
    
    reaction_graph <- set_vertex_attr(reaction_graph, "g_alpha", target_vertex, g_alpha_file)
    #V(g)["pk"]$g_alpha
    
    # - personal intercept
    localfit_p_intercept <- extract(localfit, pars = c(paste0("personal_intercept[",person_id,"]")))
    int_samples_file <- paste0(target_name, "_personal_intercept.rds")
    saveRDS(localfit_p_intercept, paste0(personal_model_dir, "/", int_samples_file))
    
    reaction_graph <- set_vertex_attr(reaction_graph, "personal_intercept", target_vertex, int_samples_file)
    
    # extract personal effects from the local distribution
    pe <- mebn.personal_effects(localfit, person_id)
    
    # - Loop through betas for current target
    predictor_names <- as.vector(predictor_columns$Name)
    
    for (p in 1:length(predictor_names))
    {
      predictor_name <- predictor_names[p]
      pred_column <- predictor_columns[p,]
      
      # Set personally estimated predictor distribution
      pred_vertex <- V(reaction_graph)[predictor_name]
      
      dist_string <- "error: distribution not implemented"
      norm_dist_string <- "error: distribution not implemented"
      
      if (pred_column$Distribution == "Bernoulli")
      {
        dist_string <- paste0("B(", toString(original_personal_data[1,p]), ")")
        norm_dist_string <- dist_string
      }
      else if (pred_column$Distribution == "Gaussian")
      {
        dist_string <- paste0("N(", toString(mean(original_personal_data[,p])),",",toString(sd(original_personal_data[,p])),")")
        norm_dist_string <- paste0("N(", toString(mean(normalized_personal_data[,p])),",",toString(sd(normalized_personal_data[,p])),")")
      }
      
      reaction_graph <- set_vertex_attr(reaction_graph, "distribution", pred_vertex, dist_string)
      reaction_graph <- set_vertex_attr(reaction_graph, "normdist", pred_vertex, norm_dist_string)
      
      # Attach the random variable
      # Data values are also stored in edge attributes for easier visualization
      # and where to find the full sampled distribution
      effect_property <- paste0("personal_effect[", person_id, ",", p ,"]")
      personal_beta <- extract(localfit, pars = effect_property)
      personal_beta <- unlist(personal_beta, use.names=FALSE) # convert from one item list to vector
      effect_name <- paste0(predictor_name,"_",target_name,"_beta")
      saveRDS(personal_beta, paste0(personal_model_dir, "/", effect_name, ".rds"))
      
      reaction_graph <- reaction_graph + edge(c(predictor_name, target_name),
                                              weight = pe$personal_effect[p], 
                                              value = pe$personal_effect[p], 
                                              value_lCI = pe$personal_effect_lCI[p],
                                              value_uCI = pe$personal_effect_uCI[p],
                                              distribution = paste0(effect_name,".rds"),
                                              b = pe$b[p], 
                                              b_lCI = pe$b_lCI[p],
                                              b_uCI = pe$b_uCI[p])
      
      # Personal effect (beta + b) vertex
      
      reaction_graph <- reaction_graph + vertex(paste0("personal_", predictor_name, "_", target_name), 
                                                label=paste0("personal_", predictor_name), 
                                                type="personal", color="#AAAAAA", 
                                                value = pe$personal_effect[p], 
                                                value_lCI = pe$personal_effect_lCI[p],
                                                value_uCI = pe$personal_effect_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("personal_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "personal") 
      
      # Personal variation (b)
      reaction_graph <- reaction_graph + vertex(paste0("b_", predictor_name, "_", target_name), 
                                                label=paste0("b_", predictor_name), 
                                                type="b", color="#AAAAAA", 
                                                value = pe$b[p], 
                                                value_lCI = pe$b_lCI[p],
                                                value_uCI = pe$b_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("b_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "b") 
    }
    
  } # loop targets
  
  write.graph(reaction_graph, paste0(personal_model_dir,"/personal_graph.graphml"), "graphml")
  
  return(reaction_graph)
}

##################################################

mebn.extract_personal_graph_from_mv <- function(person_id, reaction_graph, personal_model_dir, predictor_columns, target_variables, multivariate_modeldir, normalized_personal_data, original_personal_data, original_personal_concentrations, datadesc)
{
  library(igraph)
  library(rstan)
  
  # Personal graph and sampled distributions are stored in this directory
  dir.create(personal_model_dir, showWarnings = FALSE)

  multivariate_model_name <- paste0(target_variables$Name, collapse = "_")
  localfit <- mebn.get_localfit(multivariate_model_name, multivariate_modeldir)
  
  for (c in 1:dim(target_variables)[1])
  {
    target_column <- target_variables[c,]
    target_name <- as.vector(target_column$Name)

    # Add parameters to target distribution
    target_vertex <- V(reaction_graph)[target_name]
    
    # Add observed concentration distribution parameters
    reaction_graph <- set_vertex_attr(reaction_graph, "value_mean", target_vertex, mean(original_personal_concentrations[,c]))
    reaction_graph <- set_vertex_attr(reaction_graph, "value_sd", target_vertex, sd(original_personal_concentrations[,c]))
    
    # - shape of gamma distribution, common for all the persons
    localfit_gamma_shape <- extract(localfit, pars = c(paste0("g_alpha[",c,"]")))
    g_alpha_file <- paste0(target_name, "_g_alpha.rds")
    saveRDS(localfit_gamma_shape, paste0(personal_model_dir, "/", g_alpha_file))
    target_vertex$g_alpha <- g_alpha_file
    
    reaction_graph <- set_vertex_attr(reaction_graph, "g_alpha", target_vertex, g_alpha_file)

    # - expected value of gamma distribution for all the persons
    localfit_gamma_rep <- extract(localfit, pars = c("Y_rep"))
    reaction_graph <- set_vertex_attr(reaction_graph, "expected_value", target_vertex, mean(localfit_gamma_rep$Y_rep[,c,]))
    
    # - personal intercept

    localfit_p_intercept <- extract(localfit, pars = c(paste0("personal_intercept[",person_id,",",c,"]")))
    int_samples_file <- paste0(target_name, "_personal_intercept.rds")
    saveRDS(localfit_p_intercept, paste0(personal_model_dir, "/", int_samples_file))
    
    reaction_graph <- set_vertex_attr(reaction_graph, "personal_intercept", target_vertex, int_samples_file)
    
    # extract personal effects from the local distribution
    pe <- mebn.personal_effects_from_multivariate(localfit, c, person_id)
    
    # - Loop through betas for current target
    predictor_names <- as.vector(predictor_columns$Name)
    
    for (p in 1:length(predictor_names))
    {
      predictor_name <- predictor_names[p]
      pred_column <- predictor_columns[p,]
      
      # Set personally estimated predictor distribution
      pred_vertex <- V(reaction_graph)[predictor_name]
      
      dist_string <- "error: distribution not implemented"
      norm_dist_string <- "error: distribution not implemented"
      
      if (pred_column$Distribution == "Bernoulli")
      {
        dist_string <- paste0("B(", toString(original_personal_data[1,p]), ")")
        norm_dist_string <- dist_string
      }
      else if (pred_column$Distribution == "Gaussian")
      {
        # TODO: Bayesian modeling
        
        org_mean <- mean(original_personal_data[,p])
        org_sd <- sd(original_personal_data[,p])
        norm_mean <- mean(normalized_personal_data[,p])
        norm_sd <- sd(normalized_personal_data[,p])
        
        # Standard deviation can be zero is all observations are same. This will break rest of the analysis, so we add very small sd that is there anyway.
        if (org_sd == 0)
        {
          org_sd <- 0.0001
        }
        if (norm_sd == 0)
        {
          norm_sd <- 0.0001
        }
        
        dist_string <- paste0("N(", toString(org_mean),",",toString(org_sd),")")
        norm_dist_string <- paste0("N(", toString(norm_mean),",",toString(norm_sd),")")

        reaction_graph <- set_vertex_attr(reaction_graph, "value_mean", pred_vertex, org_mean)
        
        # We cannot generate values from this distribution
        #if (is.na(org_sd))
        #{  
        #  reaction_graph$generable <- TRUE
        #}
      }
      
      reaction_graph <- set_vertex_attr(reaction_graph, "distribution", pred_vertex, dist_string)
      reaction_graph <- set_vertex_attr(reaction_graph, "normdist", pred_vertex, norm_dist_string)
      
      # Attach the random variable
      # Data values are also stored in edge attributes for easier visualization
      # and where to find the full sampled distribution
      effect_property <- paste0("personal_effect[",person_id,",",c,",",p,"]")
      personal_beta <- extract(localfit, pars = effect_property)
      personal_beta <- unlist(personal_beta, use.names=FALSE) # convert from one item list to vector
      effect_name <- paste0(predictor_name,"_",target_name,"_beta")
      saveRDS(personal_beta, paste0(personal_model_dir, "/", effect_name, ".rds"))
      
      reaction_graph <- reaction_graph + edge(c(predictor_name, target_name),
                                              weight = pe$personal_effect[p], 
                                              value = pe$personal_effect[p], 
                                              value_lCI = pe$personal_effect_lCI[p],
                                              value_uCI = pe$personal_effect_uCI[p],
                                              distribution = paste0(effect_name,".rds"),
                                              b = pe$b[p], 
                                              b_lCI = pe$b_lCI[p],
                                              b_uCI = pe$b_uCI[p])
      
      # Personal effect (beta + b) vertex
      
      reaction_graph <- reaction_graph + vertex(paste0("personal_", predictor_name, "_", target_name), 
                                                label=paste0("personal_", predictor_name), 
                                                type="personal", color="#AAAAAA", 
                                                distribution = paste0(effect_name,".rds"),
                                                value = pe$personal_effect[p], 
                                                value_lCI = pe$personal_effect_lCI[p],
                                                value_uCI = pe$personal_effect_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("personal_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "personal") 
      
      # Personal variation (b)
      reaction_graph <- reaction_graph + vertex(paste0("b_", predictor_name, "_", target_name), 
                                                label=paste0("b_", predictor_name), 
                                                type="b", color="#AAAAAA", 
                                                value = pe$b[p], 
                                                value_lCI = pe$b_lCI[p],
                                                value_uCI = pe$b_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("b_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "b") 
    }
    
  } # loop targets
  
  print(paste0("Writing personal graph '", personal_model_dir,"/personal_graph.graphml'"))
  
  write.graph(reaction_graph, paste0(personal_model_dir,"/personal_graph.graphml"), "graphml")
  
  return(reaction_graph)
}

##################################################

mebn.extract_multilevel_graph <- function(person_id, group_id, reaction_graph, adjusted_model_dir, predictor_columns, target_variables, multivariate_modeldir, normalized_personal_data, original_personal_data, original_personal_concentrations, datadesc)
{
  library(igraph)
  library(rstan)
  
  # Personal graph and sampled distributions are stored in this directory
  dir.create(adjusted_model_dir, showWarnings = FALSE)
  
  multivariate_model_name <- paste0(target_variables$Name, collapse = "_")
  localfit <- mebn.get_localfit(multivariate_model_name, multivariate_modeldir)
  
  for (c in 1:dim(target_variables)[1])
  {
    target_column <- target_variables[c,]
    target_name <- as.vector(target_column$Name)
    
    # Add parameters to target distribution
    target_vertex <- V(reaction_graph)[target_name]
    
    # Add observed concentration distribution parameters
    reaction_graph <- set_vertex_attr(reaction_graph, "value_mean", target_vertex, mean(original_personal_concentrations[,c]))
    reaction_graph <- set_vertex_attr(reaction_graph, "value_sd", target_vertex, sd(original_personal_concentrations[,c]))
    
    # - shape of gamma distribution, common for all the persons
    localfit_gamma_shape <- rstan::extract(localfit, pars = c(paste0("g_alpha[",c,"]")))
    g_alpha_file <- paste0(target_name, "_g_alpha.rds")
    saveRDS(localfit_gamma_shape, paste0(personal_model_dir, "/", g_alpha_file))
    target_vertex$g_alpha <- g_alpha_file
    
    reaction_graph <- set_vertex_attr(reaction_graph, "g_alpha", target_vertex, g_alpha_file)
    
    # - expected value of gamma distribution for all the persons
    localfit_gamma_rep <- extract(localfit, pars = c("Y_rep"))
    reaction_graph <- set_vertex_attr(reaction_graph, "expected_value", target_vertex, mean(localfit_gamma_rep$Y_rep[,c,]))
    
    # - adjusted intercept
    
    localfit_p_intercept <- rstan::extract(localfit, pars = c(paste0("personal_intercept[",person_id,",",c,"]")))
    int_samples_file <- paste0(target_name, "_personal_intercept.rds")
    saveRDS(localfit_p_intercept, paste0(personal_model_dir, "/", int_samples_file))
    
    reaction_graph <- set_vertex_attr(reaction_graph, "personal_intercept", target_vertex, int_samples_file)

    # extract adjusted effects from the local distribution
    pe <- mebn.adjusted_effects_from_multivariate(localfit, c, person_id, group_id)
    
    # - Loop through betas for current target
    predictor_names <- as.vector(predictor_columns$Name)
    
    for (p in 1:length(predictor_names))
    {
      predictor_name <- predictor_names[p]
      pred_column <- predictor_columns[p,]

      # - amounts of variations at different levels. these are general effects.
      localsummary <- mebn.localsummary_from_two_level_multivariate(localfit, c)
      
      # add general effect
      reaction_graph <- reaction_graph + vertex(paste0(predictor_name, "_", target_name), 
                                                label=paste0(predictor_name, "_", target_name), 
                                                type="general_effect", color="#AAAAAA", 
                                                value = localsummary$fixef[p],
                                                mode = localsummary$fixef_mode[p],
                                                value_lCI = localsummary$fixef_lCI[p],
                                                value_uCI = localsummary$fixef_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0(predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "general_effect") 
      #

      reaction_graph <- reaction_graph + vertex(paste0("sigma_g_", predictor_name, "_", target_name), 
                                                label=paste0("sigma_g_", predictor_name, "_", target_name), 
                                                type="sigma_g_sd", color="#AAAAAA", 
                                                value = localsummary$ranef1_sd[p], 
                                                value_lCI = localsummary$ranef1_sd_lCI[p],
                                                value_uCI = localsummary$ranef1_sd_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("sigma_g_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "sigma_g") 
      
      reaction_graph <- reaction_graph + vertex(paste0("sigma_b_", predictor_name, "_", target_name),
                                                label=paste0("sigma_b_", predictor_name, "_", target_name),
                                                type="sigma_b", color="#AAAAAA",
                                                value = localsummary$ranef2_sd[p],
                                                value_lCI = localsummary$ranef2_sd_lCI[p],
                                                value_uCI = localsummary$ranef2_sd_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("sigma_b_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "sigma_b")
      
      # Set personally estimated predictor distribution
      pred_vertex <- V(reaction_graph)[predictor_name]
      
      dist_string <- "error: distribution not implemented"
      norm_dist_string <- "error: distribution not implemented"
      
      if (pred_column$Distribution == "Bernoulli")
      {
        dist_string <- paste0("B(", toString(original_personal_data[1,p]), ")")
        norm_dist_string <- dist_string
      }
      else if (pred_column$Distribution == "Gaussian")
      {
        org_mean <- mean(original_personal_data[,p])
        org_sd <- sd(original_personal_data[,p])
        norm_mean <- mean(normalized_personal_data[,p])
        norm_sd <- sd(normalized_personal_data[,p])
        
        # Standard deviation can be zero is all observations are same. This will break rest of the analysis, so we add very small sd that is there anyway.
        if (org_sd == 0)
        {
          org_sd <- 0.0001
        }
        if (norm_sd == 0)
        {
          norm_sd <- 0.0001
        }
        
        dist_string <- paste0("N(", toString(org_mean),",",toString(org_sd),")")
        norm_dist_string <- paste0("N(", toString(norm_mean),",",toString(norm_sd),")")
        
        reaction_graph <- set_vertex_attr(reaction_graph, "value_mean", pred_vertex, org_mean)
      }
      else if (pred_column$Distribution == "LogNormal")
      {
        org_mean <- mean(original_personal_data[,p])
        org_sd <- sd(original_personal_data[,p])
        norm_mean <- mean(normalized_personal_data[,p])
        norm_sd <- sd(normalized_personal_data[,p])
        
        # Standard deviation can be zero is all observations are same. This will break rest of the analysis, so we add very small sd that is there anyway.
        if (org_sd == 0)
        {
          org_sd <- 0.0001
        }
        if (norm_sd == 0)
        {
          norm_sd <- 0.0001
        }
        
        dist_string <- paste0("LN(", toString(org_mean),",",toString(org_sd),")")
        norm_dist_string <- paste0("LN(", toString(norm_mean),",",toString(norm_sd),")")
        
        reaction_graph <- set_vertex_attr(reaction_graph, "value_mean", pred_vertex, mean(original_personal_data[,p]))
      }
      
      reaction_graph <- set_vertex_attr(reaction_graph, "distribution", pred_vertex, dist_string)
      reaction_graph <- set_vertex_attr(reaction_graph, "normdist", pred_vertex, norm_dist_string)
      
      # Attach the random variable
      # Data values are also stored in edge attributes for easier visualization
      # and where to find the full sampled distribution
      personal_effect_property <- paste0("personal_effect[",person_id,",",c,",",p,"]")
      personal_beta <- rstan::extract(localfit, pars = personal_effect_property)
      personal_beta <- unlist(personal_beta, use.names=FALSE) # convert from one item list to vector
      effect_name <- paste0(predictor_name,"_",target_name,"_beta")
      saveRDS(personal_beta, paste0(personal_model_dir, "/", effect_name, ".rds"))
      
      reaction_graph <- reaction_graph + edge(c(predictor_name, target_name),
                                              weight = pe$personal_effect[p], 
                                              value = pe$personal_effect[p],
                                              value_lCI = pe$personal_effect_lCI[p],
                                              value_uCI = pe$personal_effect_uCI[p],
                                              group = pe$group_effect[p],
                                              group_lCI = pe$group_effect_lCI[p],
                                              group_uCI = pe$group_effect_uCI[p],
                                              distribution = paste0(effect_name,".rds"),
                                              b = pe$b[p], 
                                              b_lCI = pe$b_lCI[p],
                                              b_uCI = pe$b_uCI[p])
      
      # Personal effect (beta + g + b) vertex
      
      reaction_graph <- reaction_graph + vertex(paste0("personal_", predictor_name, "_", target_name), 
                                                label=paste0("personal_", predictor_name), 
                                                type="personal", color="#AAAAAA", 
                                                distribution = paste0(effect_name,".rds"),
                                                value = pe$personal_effect[p], 
                                                mode = pe$personal_effect_mode[p],
                                                value_lCI = pe$personal_effect_lCI[p],
                                                value_uCI = pe$personal_effect_uCI[p],
                                                group = pe$group_effect[p],
                                                group_mode = pe$group_effect_mode[p],
                                                group_lCI = pe$group_effect_lCI[p],
                                                group_uCI = pe$group_effect_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("personal_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "personal") 
      
      # Personal variation (b)
      reaction_graph <- reaction_graph + vertex(paste0("b_", predictor_name, "_", target_name), 
                                                label=paste0("b_", predictor_name), 
                                                type="b", color="#AAAAAA", 
                                                value = pe$b[p],
                                                mode = pe$b_mode[p],
                                                value_lCI = pe$b_lCI[p],
                                                value_uCI = pe$b_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("b_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "b") 

    }
    
  } # loop targets
  
  print(paste0("Writing personal graph '", personal_model_dir,"/personal_graph.graphml'"))
  
  write.graph(reaction_graph, paste0(personal_model_dir,"/personal_graph.graphml"), "graphml")
  
  return(reaction_graph)
}

##################################################

mebn.personal_graph <- function(person_id, reaction_graph, predictor_columns, assumed_targets, local_distributions)
{
  library(igraph)
  library(rstan)
  
  for (c in 1:dim(assumed_targets)[1])
  {
    target_column <- assumed_targets[c,]
    target_name <- as.vector(target_column$Name)
    
    localfit_directory <- local_distributions[local_distributions$Name==target_name,]$modelcache
    
    localfit <- mebn.get_localfit(target_name, localfit_directory)

    # extract personal effects from the local distribution
    pe <- mebn.personal_effects(localfit, person_id)
    
    # - Loop through betas for current target
    predictor_names <- as.vector(predictor_columns$Name)
    
    for (p in 1:length(predictor_names))
    {
      predictor_name <- predictor_names[p]
      
      # Attach the random variable
      # Data values are also stored in edge attributes for easier visualization
      reaction_graph <- reaction_graph + edge(c(predictor_name, target_name),
                                              weight = pe$personal_effect[p], 
                                              value = pe$personal_effect[p], 
                                              value_lCI = pe$personal_effect_lCI[p],
                                              value_uCI = pe$personal_effect_uCI[p],
                                              b = pe$b[p], 
                                              b_lCI = pe$b_lCI[p],
                                              b_uCI = pe$b_uCI[p])

      # Personal effect (beta + b)
      reaction_graph <- reaction_graph + vertex(paste0("personal_", predictor_name, "_", target_name), 
                                                label=paste0("personal_", predictor_name), 
                                                type="personal", color="#AAAAAA", 
                                                value = pe$personal_effect[p], 
                                                value_lCI = pe$personal_effect_lCI[p],
                                                value_uCI = pe$personal_effect_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("personal_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "personal") 

      # Personal variation (b)
      reaction_graph <- reaction_graph + vertex(paste0("b_", predictor_name, "_", target_name), 
                                                label=paste0("b_", predictor_name), 
                                                type="b", color="#AAAAAA", 
                                                value = pe$b[p], 
                                                value_lCI = pe$b_lCI[p],
                                                value_uCI = pe$b_uCI[p],
                                                shape = "circle")
      
      reaction_graph <- reaction_graph + edge(paste0("b_", predictor_name, "_", target_name), target_name, shape = "arrow", weight = 1, type = "b") 
    }
    
  } # loop targets
  
  return(reaction_graph)
}

##################################################

mebn.plot_typical_effects <- function(reaction_graph, top_effects, graph_layout = NULL)
{
  library(igraph)
  
  # Parameter and hyperparameter nodes are removed and visualized otherwise
  visual_graph <- reaction_graph
  
  # Remove edges to latent variables
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="beta"))
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="b_sigma"))
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="b"))
  
  # Remove nodes of latent variable
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="beta"))
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="b_sigma"))
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="b"))
  
  # Filter only the most significant edges having large typical effect or large personal variance
  alledges <- E(visual_graph)
  top_neg_edges <- head(alledges[order(alledges$weight)], top_effects)
  top_pos_edges <- head(alledges[order(-alledges$weight)], top_effects)
  #top_pers_edges <- head(alledges[order(-alledges$b_sigma)], top_effects)
  
  # Comment out this row to see all the connections at the model
  #visual_graph <- delete.edges(visual_graph, alledges[-c(top_neg_edges, top_pos_edges, top_pers_edges)])
  visual_graph <- delete.edges(visual_graph, alledges[-c(top_neg_edges, top_pos_edges)])
  
  # Graph layout
  V(visual_graph)$size = 3 
  
  #E(visual_graph)$weight <- E(visual_graph)$weight * 2
  
  if (is.null(graph_layout))
    graph_layout <- mebn.layout_bipartite_horizontal(visual_graph, V(visual_graph)$type == "100") 
  
  # Align vertex labels according to graph level
  V(visual_graph)[V(visual_graph)$type == "100"]$label.degree = pi # left side
  V(visual_graph)[V(visual_graph)$type == "200"]$label.degree = 0 # right side
  
  # Color and size encoding for edges according to beta coefficient
  E(visual_graph)[E(visual_graph)$weight > 0]$color="#D01C1F"
  E(visual_graph)[E(visual_graph)$weight > 0]$lty=1
  E(visual_graph)[E(visual_graph)$weight < 0]$color="#4B878B"
  E(visual_graph)[E(visual_graph)$weight < 0]$lty=1

  # Black and white
  
  #E(visual_graph)[E(visual_graph)$weight > 0]$color="#444444"
  #E(visual_graph)[E(visual_graph)$weight < 0]$color="#AAAAAA"

  E(visual_graph)$width = log(abs(E(visual_graph)$weight)*5)

  plot(visual_graph, 
       layout=graph_layout, 
       rescale=TRUE,
       vertex.label.color="black",
       vertex.label.cex=0.7,
       vertex.label.dist=3.8,
       edge.arrow.size=0.5,
       edge.arrow.width=1,
       axes=FALSE,
       margin=0,
       layout.par = par(mar=c(3.0,0,0,0)))

  axis(1, at = -1:1, labels=c("Nutrients", "General effects", "Concentrations"), cex.axis=0.7)
  #axis(1, at = 1:3)
  
  return(graph_layout)
}

##################################################

mebn.layout_bipartite_horizontal <- function(layout_graph, rank_condition)
{
  require(igraph)
  
  layout <- layout_as_bipartite(layout_graph, rank_condition)

  # - flip layout sideways, from left to right
  gap <- 6
  layout <- cbind(layout[,2]*gap, layout[,1])
  
  return(layout)
}

##################################################
  
mebn.plot_personal_effects <- function(personal_graph, top_effects, vextex_labels, graph_layout = NULL, plot_title="")
{
  library(igraph)
  
  # Parameter and hyperparameter nodes are removed and visualized otherwise
  visual_graph <- personal_graph
  
  # Remove edges to latent variables
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="beta"))
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="b_sigma"))
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="b"))
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="personal"))
  
  # Remove nodes of latent variable
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="beta"))
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="b_sigma"))
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="b"))
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="personal"))
  
  # Filter only the most significant edges having large typical effect
  alledges <- E(visual_graph)
  #top_neg_edges <- head(alledges[order(alledges$weight)], top_effects)
  #top_pos_edges <- head(alledges[order(-alledges$weight)], top_effects)

  top_neg_edges <- head(alledges[order(alledges$weight)], top_effects)
  top_pos_edges <- head(alledges[order(-alledges$weight)], top_effects)
  
  # Comment out this row to see all the connections at the model
  visual_graph <- delete.edges(visual_graph, alledges[-c(top_neg_edges, top_pos_edges)])
  
  # Graph layout
  V(visual_graph)$size = 5

  # - put all blood test values in own rank

  if (is.null(graph_layout))
    graph_layout <- mebn.layout_bipartite_horizontal(visual_graph, V(visual_graph)$type == "100") 
  
  # Align vertex labels according to graph level
  V(visual_graph)[V(visual_graph)$type == "100"]$label.degree = pi # left side
  V(visual_graph)[V(visual_graph)$type == "200"]$label.degree = 0 # right side
  
  # Color and size encoding for edges according to beta + b coefficients
  E(visual_graph)[E(visual_graph)$weight > 0]$color="#F8766D"
#  E(visual_graph)[E(visual_graph)$weight > 0]$lty=1
  E(visual_graph)[E(visual_graph)$weight < 0]$color="#619CFF"
#  E(visual_graph)[E(visual_graph)$weight < 0]$lty=5
  E(visual_graph)$width = abs(E(visual_graph)$weight) * 1
  
  plot(visual_graph, 
       layout=graph_layout, 
       rescale=TRUE,
       vertex.label = vextex_labels,
       vertex.label.color="black",
       vertex.label.cex=0.6,
       vertex.label.dist=3.5,
       edge.arrow.size=0.5,
       edge.arrow.width=1,
       curved = 0,
       margin=0,
       layout.par = par(mar=c(0.8,0,0.3,0)))       
    
  return(graph_layout)
}

##################################################

mebn.plot_personal_variations <- function(reaction_graph, top_effects)
{
  library(igraph)
  
  # Parameter and hyperparameter nodes are removed and visualized otherwise
  visual_graph <- reaction_graph
  
  # Remove edges to latent variables
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="beta"))
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="b_sigma"))
  visual_graph <- delete.edges(visual_graph, which(E(visual_graph)$type=="b"))
  
  # Remove nodes of latent variable
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="beta"))
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="b_sigma"))
  visual_graph <- delete.vertices(visual_graph, which(V(visual_graph)$type=="b"))
  
  # Filter only the most significant edges having large typical effect or large personal variance
  alledges <- E(visual_graph)
  top_neg_edges <- head(alledges[order(alledges$weight)], top_effects)
  top_pos_edges <- head(alledges[order(-alledges$weight)], top_effects)
  top_pers_edges <- head(alledges[order(-alledges$b_sigma)], top_effects)
  
  # Comment out this row to see all the connections at the model
  visual_graph <- delete.edges(visual_graph, alledges[-c(top_neg_edges, top_pos_edges, top_pers_edges)])
  
  # Graph layout
  V(visual_graph)$size = 5
  # - put all blood test values in own rank
  bipa_layout <- layout_as_bipartite(visual_graph, types = V(visual_graph)$type == "100")
  # - flip layout sideways, from left to right
  gap <- 4
  bipa_layout <- cbind(bipa_layout[,2]*gap, bipa_layout[,1])
  
  # Align vertex labels according to graph level
  V(visual_graph)[V(visual_graph)$type == "100"]$label.degree = pi # left side
  V(visual_graph)[V(visual_graph)$type == "200"]$label.degree = 0 # right side  
  
  # Color and size encoding for edges according to beta coefficient
  E(visual_graph)$color="gray"
  E(visual_graph)$width = abs(E(visual_graph)$b_sigma) * 10
  
  plot(visual_graph, 
       layout=bipa_layout, 
       rescale=TRUE,
       vertex.label.color="black",
       vertex.label.cex=0.7,
       vertex.label.dist=3.8,
       edge.arrow.size=0.5,
       edge.arrow.width=1,
       axes=FALSE,
       margin=0,
       layout.par = par(mar=c(0,0,0,0)))
}

##################################################

mebn.plot_clusters <- function(cluster_data, cluster_spread, clusters_index, assumedpredictors, assumedtargets, keep_only_effects, feature_index, sort_by_amount = FALSE)
{
  # Number of items in all clusters
  all_items <- sum(cluster_spread$Freq)
  
  # Build effect names
  cluster_data$predictor <- rep(assumedpredictors[feature_index,]$Description,nrow(assumedtargets))
  cl <- rep(1,length(feature_index)) # number of predictors
  t <- nrow(assumedtargets) # number of targets
  t_idx <- c()              # predictors x targets
  for (i in seq(0,t-1))
  {
    t_idx <- c(t_idx, cl+i)      
  }
  cluster_data$response <- assumedtargets$Description[t_idx]
  effect_levels <- paste0(cluster_data$predictor," -> ", cluster_data$response)
  cluster_data$effect <- factor(effect_levels, levels=effect_levels)
  
  # Plot only those effects that showed previously personal variance 
  cluster_data.filtered <- cluster_data
  
  if (!is.null(keep_only_effects)) cluster_data.filtered <- cluster_data[cluster_data$effect %in% keep_only_effects$effect,]
  
  # Prepare data from plotting 
  plot_data <- cluster_data.filtered[c("effect")]

  i <- cluster_index[1]
  plot_data$amount <- cluster_data.filtered[as.character(i)][,]
  #plot_data$amount <- cluster_data.filtered$'1'
  plot_data$cluster <- i
  
  cluster_labels <- c()
  
  # Items in cluster
  cluster_items <- cluster_spread[cluster_spread[1]== i,]$Freq
  cluster_items_perc <- round((cluster_items / all_items)*100, 1)
  
  cluster_labels <- c(cluster_labels, paste0("cluster ", i, " (", cluster_items, "/", all_items, ", ", cluster_items_perc, "%)"))
  
  for (i in cluster_index[-c(1)])
  {
    temp_data <- cluster_data.filtered[c("effect")]
    temp_data$amount <- cluster_data.filtered[as.character(i)][,]
    temp_data$cluster <- i
    
    cluster_items <- cluster_spread[cluster_spread[1]== i,]$Freq
    cluster_items_perc <- round((cluster_items / all_items)*100, 1)
    
    cluster_labels <- c(cluster_labels, paste0("cluster ", i, " (", cluster_items, "/", all_items, ", ", cluster_items_perc, "%)"))
    
    plot_data <- rbind(plot_data, temp_data)
  }
  
  names(cluster_labels) <- cluster_index

  plot_data$below_above <- ifelse(plot_data$amount < 0, "below", "above")
  
  if (sort_by_amount == TRUE) {
    ggplot(plot_data, aes(x=reorder(effect, amount), y=amount)) + 
      geom_bar(stat='identity', aes(fill=below_above), width=.5, show.legend = FALSE) +
      scale_fill_manual(values = c("#333333", "#999999")) +
      coord_flip() +
      facet_wrap(~cluster, labeller = labeller(cluster = cluster_labels)) +
      theme_bw() +
      theme(axis.title.x = element_blank(), axis.title.y = element_blank(), text=element_text(size=9)) 
  } else {  
    ggplot(plot_data, aes(x=reorder(effect, amount), y=amount)) + 
      geom_bar(stat='identity', aes(fill=below_above), width=.5, show.legend = FALSE) +
      scale_fill_manual(values = c("#333333", "#999999")) +
      coord_flip() +
      facet_wrap(~cluster, labeller = labeller(cluster = cluster_labels)) +
      theme_bw() +
      theme(axis.title.x = element_blank(), axis.title.y = element_blank(), text=element_text(size=9)) 
  }  
}

##################################################

mebn.compare_typicals <- function(bn1, bn2)
{
  library(igraph)
  
  # - find beta nodes of both normal and gamma distributions 
  model1_nodes <- V(bn1)
  m1_beta <- model1_nodes[model1_nodes$type=="beta"]
  
  model2_nodes <- V(bn2)
  m2_beta <- model2_nodes[model2_nodes$type=="beta"]
  
  # - construct a table for comparing the estimates
  typical_effects<-data.frame(matrix(NA, nrow=length(m1_beta), ncol=0))
  
  typical_effects$effect <- unlist(lapply(strsplit(gsub("beta_","", m1_beta$name), "_"), function(x) paste0(toString(datadesc[datadesc$Name==x[1],]$Description)," -> ", toString(datadesc[datadesc$Name==x[2],]$Description))))
  
  typical_effects$model1 <- round(m1_beta$value,6)
  typical_effects$model1_lCI <- round(m1_beta$value_lCI,6)
  typical_effects$model1_hCI <- round(m1_beta$value_uCI,6)
  typical_effects$model2 <- round(m2_beta$value,6)
  typical_effects$model2_lCI <- round(m2_beta$value_lCI,6)
  typical_effects$model2_hCI <- round(m2_beta$value_uCI,6)
  
  return(typical_effects)
}

##########################################################

mebn.GetEvidence <- function(reaction_graph, queried_nodes, point_est = "mean")
{
  library(igraph)
  library(stringr)
  
  nodes <- V(reaction_graph)[type == 100]
  predictors <- length(nodes)
  
  evidence <- array(-1, dim = c(predictors, 2))
  cond_index <- c()
  
  for (p in 1:predictors) {
    
    # Get soft evidence from predictor random variables
    if (startsWith(nodes[p]$distribution, "N"))
    {
      # Use normalized distribution values 
      evidence[p, 1] <- as.numeric(str_extract(nodes[p]$normdist,"(?<=N\\().+(?=,)")) # N(*,
      evidence[p, 2] <- as.numeric(str_extract(nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
    } 
    else if (startsWith(nodes[p]$distribution, "LN")) {
      evidence[p, 1] <- as.numeric(str_extract(nodes[p]$normdist,"(?<=LN\\().+(?=,)")) # LN(*,
      evidence[p, 2] <- as.numeric(str_extract(nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
      
      if (is.na(evidence[p, 1]) || is.na(evidence))
      {
        print("Nutrient evidence contains NA")
      }
    } 
    else if (startsWith(nodes[p]$distribution, "B")) {
      evidence[p, 1] <- as.numeric(str_extract(nodes[p]$distribution,"(?<=B\\().+(?=\\))")) # B(*)
      evidence[p, 2] <- -1
    }
    
    # Collect indexes of queried nodes (withing prior_stats)
    if (nodes[p]$name %in% queried_nodes) 
    {
      #print(paste0(nodes[p]$name," is node[",p,"]"));
      cond_index <- c(cond_index,p)
    }
    
    if (point_est == "CI5")
    {
      evidence_point <- apply(evidence, 1, function(x) if (x[2] == -1) {x[1]} else {qnorm(p = 0.05, mean = x[1], sd = x[2], lower.tail = TRUE, log.p = FALSE)})
    }
    else if (point_est == "CI95")
    {
      evidence_point <- apply(evidence, 1, function(x) if (x[2] == -1) {x[1]} else {qnorm(p = 0.95, mean = x[1], sd = x[2], lower.tail = TRUE, log.p = FALSE)})    
    }
    else
    {
      evidence_point <- evidence[,1]    
    }

  }
  
  result <- within(list(),
                   {
                     evidence <- evidence
                     evidence_point <- evidence_point
                     cond_index <- cond_index
                   })
  
  return(result)
}

mebn.gamma_adjustments <- function(c, shape, expected_value) {
  
  # Gets alpha/shape-parameter that is estimated at given expected value
  # Returns distances from expected value to lower and upper c-quantile values
  # from gamma distribution of this shape
  
  rate <- shape / expected_value  # Rate parameter (β) for the gamma distribution
  
  lower_quantile_value <- qgamma(1-c/2, shape = shape, rate = rate)
  upper_quantile_value <- qgamma(c/2, shape = shape, rate = rate)
  
  mu_lower_adjustment <- expected_value - lower_quantile_value 
  mu_upper_adjustment <- upper_quantile_value - expected_value 
  
  result <- within(list(),
                   {
                     mu_lower_adjustment <- mu_lower_adjustment
                     mu_upper_adjustment <- mu_upper_adjustment
                   })
  
  return(result)
}


mebn.compute_mu_bounds_closed <- function(Y_lower, Y_upper, alpha, conf = 0.90) {
  
  pl <- (1 - conf) / 2
  pu <- 1 - pl
  ql <- qgamma(pl, shape = alpha, rate = 1)
  qu <- qgamma(pu, shape = alpha, rate = 1)

  list(
    mu_lower = alpha * Y_lower / ql,
    mu_upper = alpha * Y_upper / qu
  )
}

build_constraints <- function(Q_beta_point, intercept_point, X_evidence_point, X_beta_point,
                              mu_lower, mu_upper, Q_lower, Q_upper) {
  # A: responses x nutrients (rows = responses m, cols = nutrients i)
  A <- if (is.list(Q_beta_point)) do.call(rbind, lapply(Q_beta_point, as.numeric))
  else as.matrix(Q_beta_point)
  
  # baseline mu_q0 = intercept + X_evidence • X_beta
  mu_q0 <- vapply(seq_len(nrow(A)), function(m)
    intercept_point[m] + sum(X_evidence_point * X_beta_point[m, ]),
    numeric(1))
  
  list(
    A     = A,
    b_lo  = as.numeric(mu_lower - mu_q0),
    b_up  = as.numeric(mu_upper - mu_q0),
    Q_lo  = as.numeric(Q_lower),
    Q_up  = as.numeric(Q_upper),
    mu_q0 = as.numeric(mu_q0)
  )
}

solve_Q_init <- function(A, b_lo, b_up, Q_lo, Q_up, RI, general_recommendation_prior,
                         strict_interior_eps = 1e-3) {
  
  library(Matrix)
  library(osqp)
  
  r <- length(Q_lo)
  pref_sigma <- (Q_up - Q_lo) / general_recommendation_prior
  w <- 1 / (pref_sigma^2)
  
  # Quadratic objective: (Q-RI)' diag(w) (Q-RI)
  P <- Diagonal(r, x = 2*(w + 1e-8))         # slight ridge for numerical stability
  q <- -2 * (w * RI)
  
  # Constraints:  b_lo <= A Q <= b_up  and  Q_lo <= Q <= Q_up
  Acon <- rbind(Matrix(A, sparse = TRUE), Diagonal(r))
  l    <- c(b_lo, Q_lo)
  u    <- c(b_up, Q_up)
  
  fit <- osqp(P = P, q = q, A = Acon, l = l, u = u,
              pars = list(verbose = FALSE, eps_abs = 1e-7, eps_rel = 1e-7))
  res <- fit$Solve()
  
  status_ok <- res$info$status_val %in% c(1L, 2L)  # 1=solved, 2=solved inaccurate
  
  Q_init <- if (status_ok) {
    as.numeric(res$x)
  } else {
    # Try pure feasibility (no objective): solve min 0 s.t. constraints
    P0 <- Diagonal(r, x = 0)
    q0 <- rep(0, r)
    fit0 <- osqp(P = P0, q = q0, A = Acon, l = l, u = u,
                 pars = list(verbose = FALSE, eps_abs = 1e-7, eps_rel = 1e-7))
    res0 <- fit0$Solve()
    if (res0$info$status_val %in% c(1L, 2L)) as.numeric(res0$x) else rep(NA_real_, r)
  }
  
  feasible <- all(is.finite(Q_init))
  if (feasible) {
    # push strictly inside the box to avoid boundary kinks at init
    Q_init <- pmin(pmax(Q_init, Q_lo + strict_interior_eps*(Q_up - Q_lo)),
                   Q_up - strict_interior_eps*(Q_up - Q_lo))
  }
  
  list(
    feasible   = feasible,
    Q_init     = Q_init,
    status     = res$info$status,
    status_val = res$info$status_val
  )
}



mebn.extract_parameters_from_graph <- function(reaction_graph, beta_point_est, param_point_est, X_point_est, queried_nodes) {
  
  predictor_nodes <- V(reaction_graph)[type == 100]
  target_nodes <- V(reaction_graph)[type == 200]
  
  #print(predictor_nodes)
  
  predictors <- length(predictor_nodes)
  targets <- length(target_nodes)
  
  # Collect model parameters from the graph
  chains <- 4
  density_chain_samples <- 1000
  density_samples <- density_chain_samples * chains  # sampling stored in RDS for all the chains (4*1000)
  
  beta_samples <- array(-1, dim = c(targets, predictors, density_samples))
  intercept_samples <- array(-1, dim = c(targets, density_samples))
  alpha_samples <- array(-1, dim = c(targets, density_samples))
  
  beta_point <- array(-1, dim = c(targets, predictors))
  intercept_point <- array(-1, dim = c(targets))
  alpha_point <- array(-1, dim = c(targets))
  
  predictor_evidence <- array(-1, dim = c(predictors, 2))
  cond_index <- c()
  
  for (t in 1:targets) {
    
    # intercept and alpha parameters are response specific
    target_node <- target_nodes[t]
    
    if (endsWith(target_node$personal_intercept, ".rds")) {
      #print(paste0("Loading ", graph_dir, "/", target_node$personal_intercept))
      target_intercept <- unlist(readRDS(paste0(graph_dir, "/", target_node$personal_intercept)), use.names=FALSE) # vector(full_sample_size)
      intercept_samples[t,] <- target_intercept
    } else {
      print("Expected rds-file of density samples. Aborting.")
      return()
    }
    
    if (endsWith(target_node$g_alpha, ".rds")) {
      #print(paste0("Loading ", graph_dir, "/", target_node$g_alpha))
      target_alpha <- unlist(readRDS(paste0(graph_dir, "/", target_node$g_alpha)), use.names=FALSE) # vector(full_sample_size)
      alpha_samples[t,] <- target_alpha
    } else {
      print("Expected rds-file of density samples. Aborting.")
      return()
    }
    
    # beta is collected from target/predictor
    for (p in 1:predictors) {
      
      # get edge connection from predictor to target
      beta_edge_id <- reaction_graph[from = predictor_nodes[p], to = target_nodes[t], edges=TRUE]
      
      #print(paste0("Edge from ", predictor_nodes[p], " to ", target_nodes[t]))
      
      # get distribution samples related to this edge
      # - distribution-attribute stores the name of the RDS-file that has the sample matrix
      #print(paste0("Loading ", graph_dir, "/", E(reaction_graph)[beta_edge_id]$distribution, " in edge ", beta_edge_id))
      edge_beta_distribution <- readRDS(paste0(graph_dir, "/", E(reaction_graph)[beta_edge_id]$distribution))
      
      # combine betas in one matrix for Stan
      beta_samples[t,p,] <- edge_beta_distribution
      
      # point estimates
      if (beta_point_est == "median")
      {
        beta_point[t,p] <- median(beta_samples[t,p,])   
      } 
      else if (beta_point_est == "mean")
      {
        beta_point[t,p] <- mean(beta_samples[t,p,])   
      } 
      else if (beta_point_est == "mode")
      {
        beta_point[t,p] <- mebn.get_mode(beta_samples[t,p,])   
      } 
      else if (beta_point_est == "CI5")
      {
        beta_point[t,p] <- quantile(beta_samples[t,p,], probs=0.05)   
        print("beta_point_est: CI5")
      } 
      else if (beta_point_est == "CI95")
      {
        beta_point[t,p] <- quantile(beta_samples[t,p,], probs=0.95)   
        print("beta_point_est: CI95")
      } 
    }
    
    # point estimates
    if (param_point_est == "median")
    {
      intercept_point[t] <- median(intercept_samples[t,])   
      alpha_point[t] <- median(alpha_samples[t,]) 
    } else
      if (param_point_est == "mean")
      {
        intercept_point[t] <- mean(intercept_samples[t,])   
        alpha_point[t] <- mean(alpha_samples[t,]) 
      }
  }
  
  # evidence is collected from predictors 
  for (p in 1:predictors) {
    
    # Get soft evidence from predictor random variables
    if (startsWith(predictor_nodes[p]$distribution, "N"))
    {
      # Use normalized distribution values 
      predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=N\\().+(?=,)")) # N(*,
      predictor_evidence[p, 2] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
    } 
    else if (startsWith(predictor_nodes[p]$distribution, "LN")) {
      predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=LN\\().+(?=,)")) # LN(*,
      predictor_evidence[p, 2] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
      
      if (is.na(predictor_evidence[p, 1]) || is.na(predictor_evidence))
      {
        print("Nutrient evidence contains NA")
      }
    } 
    else if (startsWith(predictor_nodes[p]$distribution, "B")) {
      predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$distribution,"(?<=B\\().+(?=\\))")) # B(*)
      predictor_evidence[p, 2] <- -1
    }
    
    # Collect indexes of queried nodes 
    if (predictor_nodes[p]$name %in% queried_nodes) 
    {
      #print(paste0(predictor_nodes[p]$name," is conditional_nutrients[",p,"]"));
      
      cond_index <- c(cond_index,p)
    }
  }
  
  repeat_only <- 0
  if (length(cond_index) == 0) {repeat_only <- 1}
  
  if (repeat_only != 1) {
    X_beta_point <- beta_point[,-cond_index]
    Q_beta_point <- beta_point[,cond_index]
    X_evidence <- predictor_evidence[-cond_index,]
    
    p <- predictors - length(cond_index)
  } else  {
    X_beta_point <- beta_point
    Q_beta_point <- beta_point[,cond_index] # is not used
    X_evidence <- predictor_evidence
    
    p <- predictors 
  }
  
  if (X_point_est == "mean")
  {
    X_evidence_point <- X_evidence[,1]    
    print("X_point_est: mean")
    
  } else if (X_point_est == "CI5")
  {
    X_evidence_point <- apply(X_evidence, 1, function(x) if (x[2] == -1) {x[1]} else {qnorm(p = 0.05, mean = x[1], sd = x[2], lower.tail = TRUE, log.p = FALSE)})
    print("X_point_est: CI5")
  } else if (X_point_est == "CI95")
  {
    X_evidence_point <- apply(X_evidence, 1, function(x) if (x[2] == -1) {x[1]} else {qnorm(p = 0.95, mean = x[1], sd = x[2], lower.tail = TRUE, log.p = FALSE)})    
    print("X_point_est: CI95")
  }
  
  params <- within(list(),
                   {
                     responses <- targets
                     p <- p
                     r <- length(cond_index)
                     
                     X_evidence <- X_evidence
                     X_evidence_point <- X_evidence_point
                     
                     intercept_point <- intercept_point
                     alpha_point <- alpha_point
                     X_beta_point <- X_beta_point
                     Q_beta_point <- Q_beta_point
                   })
  
  return(params)
}

# mebn.Query <- function(reaction_graph, graph_dir, query, queried_nodes, proposal_lowerlimits, proposal_upperlimits, general_RI, conc_lower_limits, conc_upper_limits, stan_model_file, X_point_est = "mean", beta_point_est = "mean", param_point_est = "mean", posterior_samples = 100, repeat_only = 0, l1 = 10, l2 = 100, l3 = 1, l4 = 0.3, l5 = 1, l6 = 1, verbose = 0)
# {
#   library(rstan)
#   library(igraph)
#   library(stringr)
#   
#   predictor_nodes <- V(reaction_graph)[type == 100]
#   target_nodes <- V(reaction_graph)[type == 200]
#   
#   #print(predictor_nodes)
#   
#   predictors <- length(predictor_nodes)
#   targets <- length(target_nodes)
#   
#   # Collect model parameters from the graph
#   chains <- 6
#   density_chain_samples <- 2800
# 
#   density_samples <- density_chain_samples * chains  # sampling stored in RDS for all the chains (4*1000)
#   
#   beta_samples <- array(-1, dim = c(targets, predictors, density_samples))
#   alpha_samples <- array(-1, dim = c(targets, density_samples))
#   
#   # Previous alphas and ints
#   #chains <- 4
#   #density_chain_samples <- 2000
#   #density_samples <- density_chain_samples * chains
#   
#   intercept_samples <- array(-1, dim = c(targets, density_samples))
# 
#   beta_point <- array(-1, dim = c(targets, predictors))
#   intercept_point <- array(-1, dim = c(targets))
#   alpha_point <- array(-1, dim = c(targets))
#   expected_values <- array(-1, dim = c(targets))
#   
#   predictor_evidence <- array(-1, dim = c(predictors, 2))
#   cond_index <- c()
#   
#   for (t in 1:targets) {
#     
#     # intercept and alpha parameters are response specific
#     target_node <- target_nodes[t]
#     
#     if (endsWith(target_node$personal_intercept, ".rds")) {
#       print(paste0("Loading ", graph_dir, "/", target_node$personal_intercept))
#       
#       #temp_dir <- gsub("graphs/","graphs_v1/", graph_dir)
#       
#       target_intercept <- unlist(readRDS(paste0(graph_dir, "/", target_node$personal_intercept)), use.names=FALSE) # vector(full_sample_size)
#       intercept_samples[t,] <- target_intercept
#     } else {
#       print("Expected rds-file of density samples. Aborting.")
#       return()
#     }
#     
#     if (endsWith(target_node$g_alpha, ".rds")) {
#       #print(paste0("Loading ", graph_dir, "/", target_node$g_alpha))
#       
#       #temp_dir <- gsub("graphs/","graphs_v1/", graph_dir)
#       
#       target_alpha <- unlist(readRDS(paste0(graph_dir, "/", target_node$g_alpha)), use.names=FALSE) # vector(full_sample_size)
#       alpha_samples[t,] <- target_alpha
#     } else {
#       print("Expected rds-file of density samples. Aborting.")
#       return()
#     }
#     
#     # get pre-estimated expected value for all subjects
#     expected_values[t] <- target_node$expected_value
# 
#     # beta is collected from target/predictor
#     for (p in 1:predictors) {
#       
#       # get edge connection from predictor to target
#       beta_edge_id <- reaction_graph[from = predictor_nodes[p], to = target_nodes[t], edges=TRUE]
#       
#       #print(paste0("Edge from ", predictor_nodes[p], " to ", target_nodes[t]))
#       
#       # get distribution samples related to this edge
#       # - distribution-attribute stores the name of the RDS-file that has the sample matrix
#       #print(paste0("Loading ", graph_dir, "/", E(reaction_graph)[beta_edge_id]$distribution, " in edge ", beta_edge_id))
#       edge_beta_distribution <- readRDS(paste0(graph_dir, "/", E(reaction_graph)[beta_edge_id]$distribution))
#       
#       # combine betas in one matrix for Stan
#       beta_samples[t,p,] <- edge_beta_distribution
#       
#       # point estimates
#       if (beta_point_est == "median")
#       {
#         beta_point[t,p] <- median(beta_samples[t,p,])   
#       } 
#       else if (beta_point_est == "mean")
#       {
#         beta_point[t,p] <- mean(beta_samples[t,p,])   
#       } 
#       else if (beta_point_est == "mode")
#       {
#         beta_point[t,p] <- mebn.get_mode(beta_samples[t,p,])   
#       } 
#       else if (beta_point_est == "CI5")
#       {
#         beta_point[t,p] <- quantile(beta_samples[t,p,], probs=0.05)   
#         print("beta_point_est: CI5")
#       } 
#       else if (beta_point_est == "CI95")
#       {
#         beta_point[t,p] <- quantile(beta_samples[t,p,], probs=0.95)   
#         print("beta_point_est: CI95")
#       } 
#     }
#     
#     # point estimates
#     if (param_point_est == "median")
#     {
#       intercept_point[t] <- median(intercept_samples[t,])   
#       alpha_point[t] <- median(alpha_samples[t,]) 
#     } else
#     if (param_point_est == "mean")
#     {
#       intercept_point[t] <- mean(intercept_samples[t,])   
#       alpha_point[t] <- mean(alpha_samples[t,]) 
#     }
#     
#   }
#   
#   # evidence is collected from predictors 
#   for (p in 1:predictors) {
#     
#     # Get soft evidence from predictor random variables
#     if (startsWith(predictor_nodes[p]$distribution, "N"))
#     {
#       # Use normalized distribution values 
#       predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=N\\().+(?=,)")) # N(*,
#       predictor_evidence[p, 2] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
#     } 
#     else if (startsWith(predictor_nodes[p]$distribution, "LN")) {
#       predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=LN\\().+(?=,)")) # LN(*,
#       predictor_evidence[p, 2] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
#       
#       if (is.na(predictor_evidence[p, 1]) || is.na(predictor_evidence))
#       {
#         print("Nutrient evidence contains NA")
#       }
#     } 
#     else if (startsWith(predictor_nodes[p]$distribution, "B")) {
#       predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$distribution,"(?<=B\\().+(?=\\))")) # B(*)
#       predictor_evidence[p, 2] <- -1
#     }
#     
#     # Collect indexes of queried nodes 
#     if (predictor_nodes[p]$name %in% queried_nodes) 
#     {
#       #print(paste0(predictor_nodes[p]$name," is conditional_nutrients[",p,"]"));
#       
#       cond_index <- c(cond_index,p)
#     }
#     
#   }
#   
#   offset_value <- 1000
#   
#   if (repeat_only != 1) {
#     X_beta_point <- beta_point[,-cond_index]
#     Q_beta_point <- beta_point[,cond_index]
#     X_evidence <- predictor_evidence[-cond_index,]
#     Q_evidence <- predictor_evidence[cond_index,]
#     
#     p <- predictors - length(cond_index)
#   }
#   else
#   {
#     X_beta_point <- beta_point
#     Q_beta_point <- beta_point[,cond_index] # is not used
#     X_evidence <- predictor_evidence
#     
#     p <- predictors 
#   }
#   
#   # low EPA-simulation
#   #Q_beta_point[,14] <- Q_beta_point[,14] * 0.1
#   #Q_beta_point[,14] <- 0
# 
#   # low cvit-simulation
#   #Q_beta_point[,13] <- Q_beta_point[,13] * 0.5
#   #Q_beta_point[,14] <- 0
#   
#   if (X_point_est == "mean")
#   {
#     X_evidence_point <- X_evidence[,1]    
#     print("X_point_est: mean")
#   }
#   else
#   if (X_point_est == "CI5")
#   {
#     X_evidence_point <- apply(X_evidence, 1, function(x) if (x[2] == -1) {x[1]} else {qnorm(p = 0.05, mean = x[1], sd = x[2], lower.tail = TRUE, log.p = FALSE)})
#     print("X_point_est: CI5")
#   }
#   else
#   if (X_point_est == "CI95")
#   {
#     X_evidence_point <- apply(X_evidence, 1, function(x) if (x[2] == -1) {x[1]} else {qnorm(p = 0.95, mean = x[1], sd = x[2], lower.tail = TRUE, log.p = FALSE)})    
#     print("X_point_est: CI95")
#   }
#   
#   print(paste0("alpha_point " ,alpha_point))
#   print(paste0("expected_values " ,expected_values))
#   
#   #adjusments <- mebn.gamma_adjustments(quant_limit, alpha_point, expected_values)
#   
#   adjustments <- mebn.compute_mu_bounds_closed(conc_lower_limits, conc_upper_limits, alpha_point, conf = 0.1)
#   
#   quantile_adjusted_conc_lower_limits <- adjustments$mu_lower
#   quantile_adjusted_conc_upper_limits <- adjustments$mu_upper
# 
#   print(conc_lower_limits)
#   print(conc_upper_limits)
#   
#   print(quantile_adjusted_conc_lower_limits)
#   print(quantile_adjusted_conc_upper_limits)
#   
#   params <- within(list(),
#                    {
#                      responses <- targets
#                      p <- p
#                      r <- length(cond_index)
#                      
#                      proposal_lowerlimits <- proposal_lowerlimits
#                      proposal_upperlimits <- proposal_upperlimits
#                      Y_lower_limits <- quantile_adjusted_conc_lower_limits
#                      Y_upper_limits <- quantile_adjusted_conc_upper_limits
#                      general_RI <- general_RI
#                      current_Q <- Q_evidence[,1]
#                      #X_evidence <- X_evidence
#                      X_evidence_point <- X_evidence_point
#                      
#                      intercept_point <- intercept_point
#                      alpha_point <- alpha_point
#                      X_beta_point <- X_beta_point
#                      Q_beta_point <- Q_beta_point
#                      linear_transformation <- offset_value
#                      
#                      limit_steepness <- l1
#                      limit_requirement <- l2
#                      preference_strength <- l3
#                      transition_steepness <- l4
#                      penalty_rate <- l5
#                      general_recommendation_prior <- l6
#                      
#                      posterior_samples <- posterior_samples
#                      verbose = verbose
#                    })
#   
#   rstan_options (auto_write=TRUE)
#   options (mc.cores=parallel::detectCores ())
#   
#   query_result <- stan(file=stan_model_file, warmup = 1500, iter=2500, init_r = 0.2, chains=4, chain_id=1L, algorithm="NUTS", control = list(adapt_delta = 0.95, max_treedepth = 15), data=params, seed=483892929)
# 
#   return(query_result)
# }

# mebn.Query <- function(reaction_graph, graph_dir, query, queried_nodes, proposal_lowerlimits, proposal_upperlimits, general_RI, conc_lower_limits, conc_upper_limits, stan_model_file, X_point_est = "mean", beta_point_est = "mean", param_point_est = "mean", posterior_samples = 100, repeat_only = 0, l1 = 10, l2 = 100, l3 = 1, l4 = 0.3, l5 = 1, l6 = 1, verbose = 0)
# {
#   library(rstan)
#   library(igraph)
#   library(stringr)
#   
#   predictor_nodes <- V(reaction_graph)[type == 100]
#   target_nodes <- V(reaction_graph)[type == 200]
#   
#   #print(predictor_nodes)
#   
#   predictors <- length(predictor_nodes)
#   targets <- length(target_nodes)
#   
#   # Collect model parameters from the graph
#   chains <- 6
#   density_chain_samples <- 2800
#   
#   density_samples <- density_chain_samples * chains  # sampling stored in RDS for all the chains (4*1000)
#   
#   beta_samples <- array(-1, dim = c(targets, predictors, density_samples))
#   alpha_samples <- array(-1, dim = c(targets, density_samples))
#   
#   # Previous alphas and ints
#   #chains <- 4
#   #density_chain_samples <- 2000
#   #density_samples <- density_chain_samples * chains
#   
#   intercept_samples <- array(-1, dim = c(targets, density_samples))
#   
#   beta_point <- array(-1, dim = c(targets, predictors))
#   intercept_point <- array(-1, dim = c(targets))
#   alpha_point <- array(-1, dim = c(targets))
#   expected_values <- array(-1, dim = c(targets))
#   
#   predictor_evidence <- array(-1, dim = c(predictors, 2))
#   cond_index <- c()
#   
#   for (t in 1:targets) {
#     
#     # intercept and alpha parameters are response specific
#     target_node <- target_nodes[t]
#     
#     if (endsWith(target_node$personal_intercept, ".rds")) {
#       print(paste0("Loading ", graph_dir, "/", target_node$personal_intercept))
#       
#       temp_dir <- gsub("graphs/","graphs_v1/", graph_dir)
#       target_intercept <- unlist(readRDS(paste0(graph_dir, "/", target_node$personal_intercept)), use.names=FALSE) # vector(full_sample_size)
# 
#       intercept_samples[t,] <- target_intercept
#     } else {
#       print("Expected rds-file of density samples. Aborting.")
#       return()
#     }
#     
#     if (endsWith(target_node$g_alpha, ".rds")) {
#       #print(paste0("Loading ", graph_dir, "/", target_node$g_alpha))
#       
#       #temp_dir <- gsub("graphs/","graphs_v1/", graph_dir)
#       
#       target_alpha <- unlist(readRDS(paste0(graph_dir, "/", target_node$g_alpha)), use.names=FALSE) # vector(full_sample_size)
#       alpha_samples[t,] <- target_alpha
#     } else {
#       print("Expected rds-file of density samples. Aborting.")
#       return()
#     }
#     
#     # get pre-estimated expected value for all subjects
#     expected_values[t] <- target_node$expected_value
#     
#     # beta is collected from target/predictor
#     for (p in 1:predictors) {
#       
#       # get edge connection from predictor to target
#       beta_edge_id <- reaction_graph[from = predictor_nodes[p], to = target_nodes[t], edges=TRUE]
#       
#       #print(paste0("Edge from ", predictor_nodes[p], " to ", target_nodes[t]))
#       
#       # get distribution samples related to this edge
#       # - distribution-attribute stores the name of the RDS-file that has the sample matrix
#       #print(paste0("Loading ", graph_dir, "/", E(reaction_graph)[beta_edge_id]$distribution, " in edge ", beta_edge_id))
#       edge_beta_distribution <- readRDS(paste0(graph_dir, "/", E(reaction_graph)[beta_edge_id]$distribution))
#       
#       # combine betas in one matrix for Stan
#       beta_samples[t,p,] <- edge_beta_distribution
#       
#       # point estimates
#       if (beta_point_est == "median")
#       {
#         beta_point[t,p] <- median(beta_samples[t,p,])   
#       } 
#       else if (beta_point_est == "mean")
#       {
#         beta_point[t,p] <- mean(beta_samples[t,p,])   
#       } 
#       else if (beta_point_est == "mode")
#       {
#         beta_point[t,p] <- mebn.get_mode(beta_samples[t,p,])   
#       } 
#       else if (beta_point_est == "CI5")
#       {
#         beta_point[t,p] <- quantile(beta_samples[t,p,], probs=0.05)   
#         print("beta_point_est: CI5")
#       } 
#       else if (beta_point_est == "CI95")
#       {
#         beta_point[t,p] <- quantile(beta_samples[t,p,], probs=0.95)   
#         print("beta_point_est: CI95")
#       } 
#     }
#     
#     # point estimates
#     if (param_point_est == "median")
#     {
#       intercept_point[t] <- median(intercept_samples[t,])   
#       alpha_point[t] <- median(alpha_samples[t,]) 
#     } else
#       if (param_point_est == "mean")
#       {
#         intercept_point[t] <- mean(intercept_samples[t,])   
#         alpha_point[t] <- mean(alpha_samples[t,]) 
#       }
#     
#   }
#   
#   # evidence is collected from predictors 
#   for (p in 1:predictors) {
#     
#     # Get soft evidence from predictor random variables
#     if (startsWith(predictor_nodes[p]$distribution, "N"))
#     {
#       # Use normalized distribution values 
#       predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=N\\().+(?=,)")) # N(*,
#       predictor_evidence[p, 2] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
#     } 
#     else if (startsWith(predictor_nodes[p]$distribution, "LN")) {
#       predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=LN\\().+(?=,)")) # LN(*,
#       predictor_evidence[p, 2] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
#       
#       if (is.na(predictor_evidence[p, 1]) || is.na(predictor_evidence))
#       {
#         print("Nutrient evidence contains NA")
#       }
#     } 
#     else if (startsWith(predictor_nodes[p]$distribution, "B")) {
#       predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$distribution,"(?<=B\\().+(?=\\))")) # B(*)
#       predictor_evidence[p, 2] <- -1
#     }
#     
#     # Collect indexes of queried nodes 
#     if (predictor_nodes[p]$name %in% queried_nodes) 
#     {
#       #print(paste0(predictor_nodes[p]$name," is conditional_nutrients[",p,"]"));
#       
#       cond_index <- c(cond_index,p)
#     }
#     
#   }
#   
#   offset_value <- 1000
#   
#   if (repeat_only != 1) {
#     X_beta_point <- beta_point[,-cond_index]
#     Q_beta_point <- beta_point[,cond_index]
#     X_evidence <- predictor_evidence[-cond_index,]
#     Q_evidence <- predictor_evidence[cond_index,]
#     
#     p <- predictors - length(cond_index)
#   }
#   else
#   {
#     X_beta_point <- beta_point
#     Q_beta_point <- beta_point[,cond_index] # is not used
#     X_evidence <- predictor_evidence
#     
#     p <- predictors 
#   }
#   
#   # low EPA-simulation
#   #Q_beta_point[,14] <- Q_beta_point[,14] * 0.1
#   #Q_beta_point[,14] <- 0
#   
#   # low cvit-simulation
#   #Q_beta_point[,13] <- Q_beta_point[,13] * 0.5
#   #Q_beta_point[,14] <- 0
#   
#   if (X_point_est == "mean")
#   {
#     X_evidence_point <- X_evidence[,1]    
#     print("X_point_est: mean")
#   }
#   else
#     if (X_point_est == "CI5")
#     {
#       X_evidence_point <- apply(X_evidence, 1, function(x) if (x[2] == -1) {x[1]} else {qnorm(p = 0.05, mean = x[1], sd = x[2], lower.tail = TRUE, log.p = FALSE)})
#       print("X_point_est: CI5")
#     }
#   else
#     if (X_point_est == "CI95")
#     {
#       X_evidence_point <- apply(X_evidence, 1, function(x) if (x[2] == -1) {x[1]} else {qnorm(p = 0.95, mean = x[1], sd = x[2], lower.tail = TRUE, log.p = FALSE)})    
#       print("X_point_est: CI95")
#     }
#   
#   print(paste0("alpha_point " ,alpha_point))
#   print(paste0("int_point " ,intercept_point))
#   print(paste0("expected_values " ,expected_values))
#   
#   #adjusments <- mebn.gamma_adjustments(quant_limit, alpha_point, expected_values)
#   
#   adjustments <- mebn.compute_mu_bounds_closed(conc_lower_limits, conc_upper_limits, alpha_point, conf = 0.1)
#   
#   quantile_adjusted_conc_lower_limits <- adjustments$mu_lower
#   quantile_adjusted_conc_upper_limits <- adjustments$mu_upper
#   
#   # Calculate initial values for Q
#   
#   cons <- build_constraints(Q_beta_point, intercept_point, X_evidence_point, X_beta_point,
#                             adjustments$mu_lower, adjustments$mu_upper,
#                             proposal_lowerlimits, proposal_upperlimits)
#   
#   sol <- solve_Q_init(cons$A, cons$b_lo, cons$b_up, cons$Q_lo, cons$Q_up,
#                       as.numeric(general_RI), l6)
#   
#   make_init <- function(Q0, Q_lo, Q_up, jitter_sd = 0.02) {
#     width <- (Q_up - Q_lo)
#     function(...) {
#       Q_jit <- Q0 + rnorm(length(Q0), 0, jitter_sd * width)
#       Q_jit <- pmin(pmax(Q_jit, Q_lo + 1e-3*width), Q_up - 1e-3*width)
#       list(Q = Q_jit)  # if your Stan has 'parameters { row_vector<lower=...> Q; }'
#     }
#   }
#   
#   init_fun <- if (sol$feasible) make_init(sol$Q_init, cons$Q_lo, cons$Q_up) else "random"
#   
#   #quantile_adjusted_conc_lower_limits <- conc_lower_limits + adjusments$mu_lower_adjustment
#   #quantile_adjusted_conc_upper_limits <- conc_upper_limits - adjusments$mu_upper_adjustment
#   
#   print(sol$feasible)
#   
#   print(conc_lower_limits)
#   print(conc_upper_limits)
#   
#   print(quantile_adjusted_conc_lower_limits)
#   print(quantile_adjusted_conc_upper_limits)
#   
#   # Adjusting intercept allows safe init, but does not capture my intent
#   
#   t_mu <- 0.5 * (quantile_adjusted_conc_lower_limits + quantile_adjusted_conc_upper_limits)  # target μ midpoints
#   fixed_contrib <- vapply(seq_along(t_mu),
#                           function(m) sum(X_evidence_point * X_beta_point[m, ]),
#                           numeric(1))
#   intercept_point <- as.numeric(t_mu - fixed_contrib)  # ensures mu_q0 = t_mu
#   
#   print(paste0("adj. intercept_point " ,intercept_point))
#   
#   params <- within(list(),
#                    {
#                      responses <- targets
#                      p <- p
#                      r <- length(cond_index)
#                      
#                      proposal_lowerlimits <- proposal_lowerlimits
#                      proposal_upperlimits <- proposal_upperlimits
#                      Y_lower_limits <- quantile_adjusted_conc_lower_limits
#                      Y_upper_limits <- quantile_adjusted_conc_upper_limits
#                      general_RI <- general_RI
#                      current_Q <- Q_evidence[,1]
#                      #X_evidence <- X_evidence
#                      X_evidence_point <- X_evidence_point
#                      
#                      intercept_point <- intercept_point
#                      alpha_point <- alpha_point
#                      X_beta_point <- X_beta_point
#                      Q_beta_point <- Q_beta_point
#                      linear_transformation <- offset_value
#                      
#                      limit_steepness <- l1
#                      limit_requirement <- l2
#                      preference_strength <- l3
#                      transition_steepness <- l4
#                      penalty_rate <- l5
#                      general_recommendation_prior <- l6
#                      
#                      posterior_samples <- posterior_samples
#                      verbose = verbose
#                    })
#   
#   saveRDS(params, "last_params.rds")
#   
#   rstan_options (auto_write=TRUE)
#   options (mc.cores=parallel::detectCores ())
#   
#   query_result <- stan(file=stan_model_file, warmup = 1500, iter=2500, init = init_fun, chains=4, chain_id=1L, algorithm="NUTS", control = list(adapt_delta = 0.95, max_treedepth = 15), data=params, seed=483892929)
#   
#   return(query_result)
# }

# Prepare data and run the Stan recommendation model for a single query
mebn.Query <- function(
    reaction_graph, graph_dir, query, queried_nodes,
    proposal_lowerlimits, proposal_upperlimits, general_RI,
    conc_lower_limits, conc_upper_limits, stan_model_file,
    X_point_est = "mean", beta_point_est = "mean", param_point_est = "mean",
    posterior_samples = 100, repeat_only = 0,
    l1 = 10, l2 = 100, l3 = 1, l4 = 0.3, l5 = 1, l6 = 1,
    verbose = 0,
    mu_floor,
    mu_soft = 0.03,
    pgm_chains,
    pgm_samples
) {
  library(rstan)
  library(igraph)
  library(stringr)
  
  predictor_nodes <- V(reaction_graph)[type == 100]
  target_nodes <- V(reaction_graph)[type == 200]
  predictors <- length(predictor_nodes)
  targets <- length(target_nodes)
  
  chains <- pgm_chains
  density_chain_samples <- pgm_samples
  density_samples <- density_chain_samples * chains
  
  beta_samples <- array(-1, dim = c(targets, predictors, density_samples))
  alpha_samples <- array(-1, dim = c(targets, density_samples))
  intercept_samples <- array(-1, dim = c(targets, density_samples))
  
  beta_point <- array(-1, dim = c(targets, predictors))
  intercept_point <- array(-1, dim = c(targets))
  alpha_point <- array(-1, dim = c(targets))
  expected_values <- array(-1, dim = c(targets))
  
  predictor_evidence <- array(-1, dim = c(predictors, 2))
  cond_index <- c()
  
  # --- Load samples and compute point estimates ---
  for (t in 1:targets) {

      # intercept and alpha parameters are response specific
      target_node <- target_nodes[t]

      if (endsWith(target_node$personal_intercept, ".rds")) {
        print(paste0("Loading ", graph_dir, "/", target_node$personal_intercept))
        target_intercept <- unlist(readRDS(paste0(graph_dir, "/", target_node$personal_intercept)), use.names=FALSE) # vector(full_sample_size)

        intercept_samples[t,] <- target_intercept
      } else {
        print("Expected rds-file of density samples. Aborting.")
        return()
      }

      if (endsWith(target_node$g_alpha, ".rds")) {

        target_alpha <- unlist(readRDS(paste0(graph_dir, "/", target_node$g_alpha)), use.names=FALSE) # vector(full_sample_size)
        alpha_samples[t,] <- target_alpha
      } else {
        print("Expected rds-file of density samples. Aborting.")
        return()
      }

      # get pre-estimated expected value for all subjects
      expected_values[t] <- target_node$expected_value

      # beta is collected from target/predictor
      for (p in 1:predictors) {

        # get edge connection from predictor to target
        beta_edge_id <- reaction_graph[from = predictor_nodes[p], to = target_nodes[t], edges=TRUE]

        #print(paste0("Edge from ", predictor_nodes[p], " to ", target_nodes[t]))

        # get distribution samples related to this edge
        # - distribution-attribute stores the name of the RDS-file that has the sample matrix
        #print(paste0("Loading ", graph_dir, "/", E(reaction_graph)[beta_edge_id]$distribution, " in edge ", beta_edge_id))
        edge_beta_distribution <- readRDS(paste0(graph_dir, "/", E(reaction_graph)[beta_edge_id]$distribution))

        # combine betas in one matrix for Stan
        beta_samples[t,p,] <- edge_beta_distribution

        # point estimates
        if (beta_point_est == "median")
        {
          beta_point[t,p] <- median(beta_samples[t,p,])
        }
        else if (beta_point_est == "mean")
        {
          beta_point[t,p] <- mean(beta_samples[t,p,])
        }
        else if (beta_point_est == "mode")
        {
          beta_point[t,p] <- mebn.get_mode(beta_samples[t,p,])
        }
        else if (beta_point_est == "CI5")
        {
          beta_point[t,p] <- quantile(beta_samples[t,p,], probs=0.05)
          print("beta_point_est: CI5")
        }
        else if (beta_point_est == "CI95")
        {
          beta_point[t,p] <- quantile(beta_samples[t,p,], probs=0.95)
          print("beta_point_est: CI95")
        }
      }

      # point estimates
      if (param_point_est == "median")
      {
        intercept_point[t] <- median(intercept_samples[t,])
        alpha_point[t] <- median(alpha_samples[t,])
      } else
        if (param_point_est == "mean")
        {
          intercept_point[t] <- mean(intercept_samples[t,])
          alpha_point[t] <- mean(alpha_samples[t,])
        }

    }

    # --- Predictor evidence and conditional index ---
    for (p in 1:predictors) {

      # Get soft evidence from predictor random variables
      if (startsWith(predictor_nodes[p]$distribution, "N"))
      {
        # Use normalized distribution values
        predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=N\\().+(?=,)")) # N(*,
        predictor_evidence[p, 2] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)
      }
      else if (startsWith(predictor_nodes[p]$distribution, "LN")) {
        predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=LN\\().+(?=,)")) # LN(*,
        predictor_evidence[p, 2] <- as.numeric(str_extract(predictor_nodes[p]$normdist,"(?<=,).+(?=\\))")) # ,*)

        if (is.na(predictor_evidence[p, 1]) || is.na(predictor_evidence))
        {
          print("Nutrient evidence contains NA")
        }
      }
      else if (startsWith(predictor_nodes[p]$distribution, "B")) {
        predictor_evidence[p, 1] <- as.numeric(str_extract(predictor_nodes[p]$distribution,"(?<=B\\().+(?=\\))")) # B(*)
        predictor_evidence[p, 2] <- -1
      }

      # Collect indexes of queried nodes
      if (predictor_nodes[p]$name %in% queried_nodes)
      {
        #print(paste0(predictor_nodes[p]$name," is conditional_nutrients[",p,"]"));

        cond_index <- c(cond_index,p)
      }

    }

  offset_value <- 0
  
  if (repeat_only != 1) {
    X_beta_point <- beta_point[, -cond_index, drop = FALSE]
    Q_beta_point <- beta_point[, cond_index, drop = FALSE]
    X_evidence <- predictor_evidence[-cond_index, , drop = FALSE]
    Q_evidence <- predictor_evidence[cond_index, , drop = FALSE]
    p <- predictors - length(cond_index)
  } else {
    X_beta_point <- beta_point
    Q_beta_point <- beta_point[, cond_index, drop = FALSE]
    X_evidence <- predictor_evidence
    p <- predictors
  }
  
  X_evidence_point <- if (X_point_est == "CI5") {
    apply(X_evidence, 1, function(x) if (x[2] == -1) x[1] else qnorm(0.05, x[1], x[2]))
  } else if (X_point_est == "CI95") {
    apply(X_evidence, 1, function(x) if (x[2] == -1) x[1] else qnorm(0.95, x[1], x[2]))
  } else {
    X_evidence[, 1]
  }
  
  # Compute quantile-adjusted concentration bounds
  adjustments <- mebn.compute_mu_bounds_closed(conc_lower_limits, conc_upper_limits, alpha_point, conf = 0.1)
  quantile_adjusted_conc_lower_limits <- adjustments$mu_lower
  quantile_adjusted_conc_upper_limits <- adjustments$mu_upper
  
  # Save original intercepts for Stan data (NOT overwrite this)
  orig_intercept_point <- intercept_point
  
  # - Initialization notes 
  #   * We compute a deterministic, feasible initial Q (Q_init) by solving linear constraints
  #     in the *raw* linear-predictor space. To do this we invert the softplus + floor
  #     transform only for the purpose of building those constraints (solve_intercept_point).
  #   * **We do not** overwrite the original intercept_point passed to Stan; the solver-only
  #     intercept is used solely to produce feasible init values (non-biasing init).
  #   * If solve_Q_init fails, we fall back to random init; small, conservative nudges are
  #     only applied to ensure invertibility (init-only) and are documented below.
  
  # Try to build constraints and solve for an initial Q
  cons <- build_constraints(Q_beta_point, orig_intercept_point, X_evidence_point, X_beta_point,
                            adjustments$mu_lower, adjustments$mu_upper,
                            proposal_lowerlimits, proposal_upperlimits)
  
  sol <- solve_Q_init(cons$A, cons$b_lo, cons$b_up, cons$Q_lo, cons$Q_up,
                      as.numeric(general_RI), l6)
  
  make_init <- function(Q0, Q_lo, Q_up, jitter_sd = 0.02) {
    width <- (Q_up - Q_lo)
    function(...) {
      Q_jit <- Q0 + rnorm(length(Q0), 0, jitter_sd * width)
      Q_jit <- pmin(pmax(Q_jit, Q_lo + 1e-3 * width), Q_up - 1e-3 * width)
      list(Q = Q_jit)
    }
  }

  mu_floor_vec <- mu_floor
  
  # If initial deterministic solve is infeasible, attempt an init-only inverse-softplus transform:
  if (!sol$feasible) {
    # Targets: midpoints of adjusted quantile bounds
    t_mu <- 0.5 * (quantile_adjusted_conc_lower_limits + quantile_adjusted_conc_upper_limits)
    
    # fixed contribution from predictors to the raw linear predictor
    fixed_contrib <- vapply(seq_along(t_mu),
                            function(m) sum(X_evidence_point * X_beta_point[m, ]),
                            numeric(1))
    
    y_for_inv <- t_mu - mu_floor_vec
    
    # If any y_for_inv <= 0, nudge minimally for inversion (init-only)
    too_small_idx <- which(y_for_inv <= 0)
    if (length(too_small_idx) > 0) {
      eps <- pmax(1e-6, 1e-6 * (quantile_adjusted_conc_upper_limits - quantile_adjusted_conc_lower_limits))
      y_for_inv[too_small_idx] <- eps[too_small_idx]
    }
    
    # Inverse softplus (numerically stable)
    inv_softplus <- function(y) log(pmax(expm1(y), 1e-300))
    
    # solve-only raw intercepts (do NOT pass these to Stan)
    solve_intercept_point <- as.numeric(inv_softplus(y_for_inv) - mu_soft - fixed_contrib)
    
    # rebuild constraints and attempt solve again (init-only)
    cons <- build_constraints(Q_beta_point, solve_intercept_point, X_evidence_point, X_beta_point,
                              adjustments$mu_lower, adjustments$mu_upper,
                              proposal_lowerlimits, proposal_upperlimits)
    
    sol <- solve_Q_init(cons$A, cons$b_lo, cons$b_up, cons$Q_lo, cons$Q_up,
                        as.numeric(general_RI), l6)
    
    # small, conservative retries (widen t_mu slightly a few times) if still infeasible
    if (!sol$feasible) {
      tries <- 0; max_tries <- 3
      while (!sol$feasible && tries < max_tries) {
        tries <- tries + 1
        widen_frac <- 1e-3 * (2 ^ tries)
        t_mu_try <- pmin(quantile_adjusted_conc_upper_limits,
                         t_mu + widen_frac * (quantile_adjusted_conc_upper_limits - quantile_adjusted_conc_lower_limits))
        y_try <- pmax(t_mu_try - mu_floor_vec, 1e-12)
        solve_intercept_point <- as.numeric(inv_softplus(y_try) - mu_soft - fixed_contrib)
        
        cons <- build_constraints(Q_beta_point, solve_intercept_point, X_evidence_point, X_beta_point,
                                  adjustments$mu_lower, adjustments$mu_upper,
                                  proposal_lowerlimits, proposal_upperlimits)
        
        sol <- solve_Q_init(cons$A, cons$b_lo, cons$b_up, cons$Q_lo, cons$Q_up,
                            as.numeric(general_RI), l6)
      }
    }
  }
  
  # Final initialization function (deterministic init if feasible; otherwise random)
  init_fun <- if (sol$feasible && !is.null(sol$Q_init)) {
    make_init(sol$Q_init, cons$Q_lo, cons$Q_up)
  } else {
    "random"
  }
  
  # Prepare Stan data: pass original intercept_point (orig_intercept_point), not the solve-only one.
  params <- within(list(), {
    responses <- targets
    p <- p
    r <- length(cond_index)
    
    proposal_lowerlimits <- proposal_lowerlimits
    proposal_upperlimits <- proposal_upperlimits
    Y_lower_limits <- quantile_adjusted_conc_lower_limits
    Y_upper_limits <- quantile_adjusted_conc_upper_limits
    general_RI <- general_RI
    current_Q <- if (exists("Q_evidence")) Q_evidence[, 1] else rep(NA, r)
    X_evidence_point <- X_evidence_point
    
    intercept_point <- orig_intercept_point
    alpha_point <- alpha_point
    X_beta_point <- X_beta_point
    Q_beta_point <- Q_beta_point
    linear_transformation <- offset_value
    
    limit_steepness <- l1
    limit_requirement <- l2
    preference_strength <- l3
    transition_steepness <- l4
    penalty_rate <- l5
    general_recommendation_prior <- l6
    
    posterior_samples <- posterior_samples
    verbose <- verbose
    
    mu_floor <- mu_floor_vec
    mu_soft <- mu_soft
  })
  
  saveRDS(params, "last_params.rds")
  
  rstan_options(auto_write = TRUE)
  options(mc.cores = parallel::detectCores())
  
  query_result <- stan(file = stan_model_file,
                       warmup = 1500, iter = 2500, init = init_fun,
                       chains = 4, chain_id = 1L, algorithm = "NUTS",
                       control = list(adapt_delta = 0.95, max_treedepth = 15),
                       data = params, seed = 483892929)
  
  return(query_result)
}







