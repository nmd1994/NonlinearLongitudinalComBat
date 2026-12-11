
#Non-Linear LongCombat Function 
#Load Libraries as Dependencies (Also Depends on NeuroCombat.R script)

library(invgamma)
library(lme4)
library('pbkrtest')
library('mgcv')
library(gamm4)
library('matrixStats')
library(gridExtra)
library(grid)
library(ggplot2)
library(lattice)


nlongcombat=function(features,knot,ranef,X_nlin,X_lin,batch){

  stand=c()
  subid=as.factor(ranef)

  maxi=matrix(0,nrow=nrow(features),ncol=ncol(features))
  Fitted_site=matrix(0,nrow=nrow(features),ncol=ncol(features))
  Residual=matrix(0,nrow=nrow(features),ncol=ncol(features))

  # Store subject-specific random intercepts
  eta_full=matrix(0,nrow=nrow(features),ncol=ncol(features))

  for(i in 1:ncol(features)){

    y=features[,i]

    Xe=cbind(y,X_nlin,X_lin,batch)
    Xe=as.data.frame(Xe)

    # Construct nonlinear terms
    e=""
    for(j in 1:ncol(X_nlin)){
      e=paste(e,"+","s(",colnames(X_nlin)[j],
              ",bs ='cr'",", k=",knot,")",sep="")
    }
    e=substring(e,2)

    # Construct linear terms
    f=""
    for(z in 1:ncol(X_lin)){
      f=paste(f,"+",colnames(X_lin)[z],sep="")
    }
    f=substring(f,2)

    # Fit nonlinear mixed-effects model
    yur=gamm4(as.formula(paste('y','~',"as.factor(batch)",
                               "+",e,"+",f,"+1",sep='')),
              random=~(1|subid),data=data.frame(Xe))

    # Fixed-effect fitted values
    maxi[,i]=as.matrix(yur$gam$fitted.values)

    # Extract scanner effect
    Fitted_site[,i]=model.matrix(yur$gam)[,2] %*%
      as.matrix(yur$gam$coefficients[2])

    # Extract subject-specific random intercepts
    eta=ranef(yur$mer)$subid[,1]

    # Match random intercepts to individual observations
    eta_obs=eta[as.character(subid)]

    # Store random intercepts
    eta_full[,i]=eta_obs

    # Extract residual standard deviation
    stand[i]=sigma(yur$mer)

    # Standardize residuals after removing:
    # - Nonlinear and linear biological effects
    # - Subject-specific random intercepts
    # Scanner effect is retained for ComBat to harmonize
    Residual[,i]=(y-(maxi[,i]-Fitted_site[,i])-eta_obs)/stand[i]

    print(paste0('Fitting Feature',i,sep=' '))
  }

  # Apply NeuroCombat to standardized residuals
  data.harmonized=neuroCombat(t(Residual),as.factor(batch))

  dat=t(data.harmonized$dat.combat)

  # Restore original residual scale
  for(i in 1:ncol(features)){
    dat[,i]=dat[,i]*stand[i]
  }

  # Reconstruct harmonized data:
  # Restore biological effects and subject random intercepts
  harmonized=dat+(maxi-Fitted_site)+eta_full

  return(list(harmonized=harmonized))
}


#---------------------------------
#Example Input and Function
#---------------------------------

#knot = 45
#ranef = simdata$subid

#X_nlin = as.matrix(simdata$age)
#colnames(X_nlin) = 'age'

#X_lin = as.matrix(simdata$time)
#colnames(X_lin) = 'time'

#batch = simdata$batch

#features = simdata[,6:25]
#colnames(features) = colnames(simdata)[6:25]

#dr = nlongcombat(features,knot,ranef,X_nlin,X_lin,batch)

#harmonized_data = dr$harmonized
