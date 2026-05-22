

rm(list=ls(all=TRUE))
library(tidyverse)
library(janitor)
library(readxl)
require(utils)
require(stats4)
require(survival)
library(msm)
library(survminer)
library(nortest)
library(survstan)
library(flexsurvcure)
library(ggplot2)
library(numDeriv)
library(survRM2)
library(cowplot)
library(nortest)
source("functions.R")

set.seed(10101)


###########################
# load the cancer dataset #
###########################


###########################
### Colorrectal dataset ###
###########################

df <- read_excel("dataset_colorrectal_clean_10-12-23.xlsx") %>% 
  clean_names() 

dim(df)



df2<-df %>% filter(dtdiag < as.Date("2018-01-01 UTC") & time_years>0) %>%
  mutate(
    ecgrup=as.factor(ecgrup),
    cluster=drs,
    delta=status_cancer_specific,
    time=time_years,
    x1=quimio,
    x2=radio,
    x3=idade,
    x4=ifelse( (quimio==1 & radio==1),1,0),
    z=ifelse(x4==1,0,1)
  ) %>% filter(!(status_cancer_specific == 0 & time_years < 0.5)) %>% select(time,delta,x1,x2,x3,x4,z)


#rmst<-rmst2(time = t, status = delta, arm = x4, tau = tau)
#rmst


dim(df2)

attach(df2)

t=df2$time   #time
delta=df2$delta #failure indicator
z=ifelse(df2$x4==1,0,1) #covariate - group indicator (0: chemo+radio vs 1: chemo or radio)




#################################
## Fitting the proposed models ##
#################################

# Cox regression model 

mod1<- coxph(Surv(time,delta) ~ z,data=df2) 
summary(mod1)  
cph=cox.zph(mod1)
cph


#Schoenfeld residuals 

#pdf("Schoenfeld_residuos_application.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
plot(cph,lwd=3,ylab="Standardized Schoenfeld residuals",xlab="Time (years)",cex.main = 1.4,cex.axis=1.4,cex.lab=1.4,bty="n", xaxt="n")
axis(1,cex.axis=1.4)
axis(2,cex.axis=1.4)
#dev.off()




#############
# K-M curve # 
#############

names_eixo_x<-"Time (years)" 
names_eixo_y = "Sobrevida livre de evento MACE não fatal (%)"
name_risco<-"No. at risk"

ymin_value=0.0



km=survfit(Surv(time,delta) ~ z,data=df2)

p<-ggsurvplot(
  fit =km,
  #fun="event",
  palette = c("#2166ac","#b2182b"),
  xlab = "Time (years)", 
  ylab = "Survival function",
  risk.table = TRUE,        # Add risk table
  #surv.scale="percent",
  break.time.by = 2,
  legend.title = "Chemotherapy+Radiotherapy",
  legend.labs = c("Yes", "No"),
  linetype = c(1,2),
  font.legend=list(size=22),
  legend = "top",  ###change here to show the legend
  #conf.int = TRUE,
  pval=F, 
 # font.pval = c(10, "black"),
#  pval.coord = c(2, 0.03),
  xlim=c(0,22),
  ylim=c(ymin_value,1),
  risk.table.height = 0.3, # Useful to change when you have multiple groups
  risk.table.y.text=F,
  risk.table.y.text.col = F,
  censor = FALSE,   fontsize=7,
  ggtheme = theme_bw(base_size = 22),      # Change ggplot2 theme)
  cumevents = F)

#p$plot$layers[[length(p$plot$layers)]]$aes_params$size <- 6
p$plot <- p$plot +
  annotate("text", x = 3.5, y = 0.03, label = "Log-rank: p-value=0.80", size = 6)
p_aux2 <- p$table
p_aux2$labels$title <- ""

p_aux1 = p$plot
p_aux1 <- p$plot + theme(
  axis.title.x = element_text(size = 22),
  axis.title.y = element_text(size = 22),
  axis.text.x  = element_text(size = 22),
  axis.text.y  = element_text(size = 22)
)
p_aux2 <- p$table + theme(axis.text = element_text(size = 22))

p_aux2$labels$title <- ""
p_aux2$labels$title<-name_risco

p_aux2 <- p_aux2 + theme(
  plot.title = element_blank(),
  axis.title.y = element_blank()
)
p_aux3=p$cumevents
p_aux3$labels$title<-"Cumulative event"

#plotp = cowplot::plot_grid(p_aux1,p_aux2,p_aux3,align = "v",ncol =1,rel_heights = c(5,2,2))
#plotp = cowplot::plot_grid(p_aux1,p_aux2,align = "v",ncol =1,rel_heights = c(5,2))
plotp = cowplot::plot_grid(p_aux1,align = "v",ncol =1,rel_heights = c(5))
plotp

#ggsave("Kaplan_Meier_application_with_log_rank.pdf", plot = plotp, width = 10, height = 8, units = "in",dpi = 300)




############################
# Defective Gompertz model #
############################


fit_gomp <- fit_gompertz_regression(t = t, delta = delta, z = z)
res_final <- summarize_gompertz_with_cure(fit_gomp)

res_final$summary
res_final$fit_stats


# Estimates and vcov
est=fit_gomp$coefficients
vcov_mat=fit_gomp$vcov



V_alpha <- vcov_mat[c("alpha0", "alpha1"), c("alpha0", "alpha1")]

est_sum <- sum(res_final$summary$Estimate[
  res_final$summary$Parameter %in% c("alpha0", "alpha1")
])

se_sum <- sqrt(sum(V_alpha))

lower95 <- est_sum - qnorm(0.975) * se_sum
upper95 <- est_sum + qnorm(0.975) * se_sum

data.frame(
  Parameter = "alpha0 + alpha1",
  Estimate = est_sum,
  SE = se_sum,
  Lower95 = lower95,
  Upper95 = upper95
)

#############################
# Estimated survival curves #
#############################

t_grid <- seq(0, max(t), 0.01)

S0 <- surv_gomp(
  t = t_grid, z = rep(0,0,length(t_grid)),
  alpha0 = est["alpha0"],
  alpha1 = est["alpha1"],
  beta0  = est["beta0"],
  beta1  = est["beta1"]
)

S1 <- surv_gomp(
  t = t_grid, z = rep(1,1,length(t_grid)),
  alpha0 = est["alpha0"],
  alpha1 = est["alpha1"],
  beta0  = est["beta0"],
  beta1  = est["beta1"]
)



#RMST (Gompertz )

tau=20

rmst_results <- rmst_summary_gomp(
  tau = tau,
  est = est,
  vcov_mat = vcov_mat,
  labels = c("Yes", "No")
)

rmst_results


#pdf("Kaplan_Meier_with_estimated_Gompertz.pdf",width = 8, height = 6)
par(mar=c(5,4,1,1)+.1)
km<-survfit(Surv(t,delta)~z)
test_log_rank=survdiff(Surv(t, delta) ~ z)
plot(km, col=c(2,1),lty=c(2,1),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=3,col=c(2,1),lty=c(2,1),bty="n")
text(5,0.05, c("log-rank test: p-value=0.8"),cex=1.1)
points(t_grid, S0, type = "l", lwd = 2,col=2, ylim = c(0, 1),
     xlab = "Time", ylab = "Survival")
lines(t_grid, S1, lwd = 2, lty = 2)
#dev.off()




#----------------------------------------------------------
# Kaplan-Meier (ggplot)
#----------------------------------------------------------
km <- survfit(Surv(time, delta) ~ z, data = df2)

#----------------------------------------------------------
# Fitted defective Gompertz curves
#----------------------------------------------------------
t_grid <- seq(0, 21.5, by = 0.01)

S0 <- surv_gomp(
  t = t_grid,
  z = rep(0, length(t_grid)),
  alpha0 = est["alpha0"],
  alpha1 = est["alpha1"],
  beta0  = est["beta0"],
  beta1  = est["beta1"]
)

S1 <- surv_gomp(
  t = t_grid,
  z = rep(1, length(t_grid)),
  alpha0 = est["alpha0"],
  alpha1 = est["alpha1"],
  beta0  = est["beta0"],
  beta1  = est["beta1"]
)

gomp0 <- data.frame(
  time = t_grid,
  survival = S0
)

gomp1 <- data.frame(
  time = t_grid,
  survival = S1
)

#----------------------------------------------------------
# KM plot (ggplot)
#----------------------------------------------------------
p <- ggsurvplot(
  fit = km,
  palette = c("#2166ac", "#b2182b"),
  xlab = "Time (years)",
  ylab = "Survival function",
  risk.table = FALSE,
  break.time.by = 2,
  legend.title = "Chemotherapy+Radiotherapy",
  legend.labs = c("Yes", "No"),
  linetype = c(1, 1),
  font.legend = list(size = 22),
  legend = "top",
  pval = FALSE,
  xlim = c(0, 22),
  ylim = c(ymin_value, 1),
  risk.table.height = 0.3,
  risk.table.y.text = FALSE,
  risk.table.y.text.col = FALSE,
  censor = FALSE,
  fontsize = 7,
  ggtheme = theme_bw(base_size = 22),
  cumevents = FALSE
)

#----------------------------------------------------------
# Add fitted Gompertz curves
#----------------------------------------------------------
p_aux1 <- p$plot +
  geom_line(
    data = gomp0,
    aes(x = time, y = survival),
    color = "#2166ac",
    linewidth = 1.2,
    linetype = 2,
    inherit.aes = FALSE
  ) +
  geom_line(
    data = gomp1,
    aes(x = time, y = survival),
    color = "#b2182b",
    linewidth = 1.2,
    linetype = 2,
    inherit.aes = FALSE
  ) +
  annotate(
    "text",
    x = 3.5,
    y = 0.03,
    label = "Log-rank: p-value = 0.80",
    size = 6
  ) +
  theme(
    axis.title.x = element_text(size = 22),
    axis.title.y = element_text(size = 22),
    axis.text.x  = element_text(size = 22),
    axis.text.y  = element_text(size = 22),
    legend.position = "top"
  )

#----------------------------------------------------------
# Risk table
#----------------------------------------------------------
p_aux2 <- p$table +
  theme(
    axis.text = element_text(size = 22),
    plot.title = element_blank(),
    axis.title.y = element_blank()
  )

p_aux2$labels$title <- ""

#----------------------------------------------------------
# Final plot
#----------------------------------------------------------
plotp <- cowplot::plot_grid(
  p_aux1,
  #p_aux2,
  align = "v",
  ncol = 1,
  rel_heights = c(5, 2)
)

plotp

#ggsave("plot_KM_Gompertz_survival_application.pdf",plotp,width=9,height=7)


#########################################################
## QQ plot - randomized quantile residuals
#########################################################

source("residuals.R")


#########################################################
## Fitted survival probabilities at observed times
#########################################################



Spop <- surv_gomp(
  t = t,
  z = z,
  alpha0 = est["alpha0"],
  alpha1 = est["alpha1"],
  beta0  = est["beta0"],
  beta1  = est["beta1"]
)

rq <- RQ.res(
  Spop = Spop,
  delta = delta,
  seed = 123
)


xy.min <- min(rq, na.rm = TRUE)
xy.max <- max(rq, na.rm = TRUE)

qqnorm(
  rq,
  pch = 20,
  main = "",
  xlab = "Theoretical N(0,1) quantiles",
  ylab = "Normalized randomized quantile residuals",
  cex.lab = 1.4,
  cex.axis = 1.4,
  ylim = c(xy.min-0.5, xy.max+0.5),
  las = 1
)

#abline(0, 1, lty = 2, lwd = 2)

# cairo_pdf("QQplot_randomized_quantile_residuals.pdf", width = 9, height = 7)
# envelopeDS(rq, nsim = 1000, conf = 0.95, seed = 123)
# dev.off()

p_resid <- envelopeDS_ggplot(
  x = rq,
  nsim = 1000,
  conf = 0.95,
  seed = 123,
  axis_limits = c(-4, 4),
)

p_resid

ggsave(
  filename = "QQplot_randomized_quantile_residuals.pdf",
  plot = p_resid,
  width = 9,
  height = 7,
  device = cairo_pdf
)


ks_test  <- ks.test(rq, "pnorm")
ad_test  <- ad.test(rq)
cvm_test <- cvm.test(rq)
ks_test
ad_test
cvm_test


#######################################
# Estimated RMST under Gompertz model #
#######################################

plot_dat <- bind_rows(
  data.frame(t = t_grid, S = S0, Group = "Yes"),
  data.frame(t = t_grid, S = S1, Group = "No")
) %>%
  filter(t <= tau)

rmst_txt <- paste0(
  "RMST (Yes) = ", round(rmst_results$Estimate[1], 3),
  ", RMST (No) = ", round(rmst_results$Estimate[2], 3)
)

p_surv_param <- ggplot(plot_dat, aes(x = t, y = S)) +
  
  geom_area(
    aes(fill = Group),
    alpha = 0.3,
    position = "identity"
  ) +
  
  geom_line(
    aes(color = Group, linetype = Group),
    linewidth = 1
  ) +
  
  geom_vline(
    xintercept = tau,
    linetype = 2
  ) +
  
  scale_color_manual(values = c("Yes" = "#2166ac", "No" = "#b2182b")) +
  scale_fill_manual(values = c("Yes" = "#2166ac", "No" = "#b2182b")) +
  scale_linetype_manual(values = c("Yes" = "dashed", "No" = "solid")) +
  
  coord_cartesian(xlim = c(0, tau), ylim = c(0, 1)) +
  
  labs(
    title = rmst_txt,
    x = "Time (years)",
    y = "Survival function",
    color = "Chemotherapy+Radiotherapy",
    fill = "Chemotherapy+Radiotherapy",
    linetype = "Chemotherapy+Radiotherapy"
  ) +
  
  theme_bw(base_size = 20) +
  
  theme(
    strip.background = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(hjust = 0.5, size = 16)
  )

p_surv_param

#ggsave("plot_RMST_Gompertz_survival_application.pdf", p_surv_param, width = 8, height = 7)



#########
# HR(t) #
#########

HR_results <- time_dependent_HR(
  est = fit_gomp$coefficients,
  vcov_mat = fit_gomp$vcov,
  t_max = max(t),
  plot = FALSE
)

HR_results


p1<-ggplot(HR_results, aes(x = time, y = HR)) +
  geom_ribbon(aes(ymin = Lower95, ymax = Upper95), alpha = 0.2) +
  geom_line(linewidth = 1) +
  xlab("Time (years)")+
  ylab("HR(t)")+
  geom_hline(yintercept = 1, linetype = 2) +
  theme_bw(base_size = 20)
p1


#ggsave(filename="estimated_HR_Gompertz.pdf",plot=p1,  width = 6,height = 5)



########
# RMST #
########

#K-M approach
#(z=0: chemo+radio vs 1: chemo or radio)


tau <- 20
rmst<-rmst2(time = t, status = delta, arm = z, tau = tau)
rmst


#Standard parametric approach

fit_exp<-survreg(Surv(time, delta) ~ z, data = df2,
        dist = "exponential")
AIC(fit_exp)
summary(fit_exp)

rmst_summary_survreg(fit_exp,tau=20,z_coef="z",alpha=0.05)


fit_wei<-survreg(Surv(time, delta) ~ z, data = df2,
                 dist = "weibull")
AIC(fit_wei)
summary(fit_wei)

rmst_summary_survreg(fit_wei,tau=20,z_coef="z",alpha=0.05)


fit_llogistic<-survreg(Surv(time, delta) ~ z, data = df2,
                     dist = "loglogistic")
AIC(fit_llogistic)
summary(fit_llogistic)

rmst_summary_survreg(fit_llogistic,tau=20,z_coef="z",alpha=0.05)


fit_lnormal<-survreg(Surv(time, delta) ~ z, data = df2,
                 dist = "lognormal")
AIC(fit_lnormal)
summary(fit_lnormal)

rmst_summary_survreg(fit_lnormal,tau=20,z_coef="z",alpha=0.05)






#Royston/Parmar spline model 

# If k=0 and scale="hazard" -> Weibull

fit_model_rp_weibull<-fit_rp(t=df2$time,delta=df2$delta,z=df2$z,k=0,scale="hazard")
fit_model_rp_weibull
rmst_summary_rp(tau=20,fit=fit_model_rp_weibull)

# If k=0 and scale="odds" -> log-logistic 

fit_model_rp_llogistic<-fit_rp(t=df2$time,delta=df2$delta,z=df2$z,k=0,scale="odds")
fit_model_rp_llogistic
rmst_summary_rp(tau=20,fit=fit_model_rp_llogistic)

# If k=0 and scale="normal" -> log-normal 

fit_model_rp_lnormal<-fit_rp(t=df2$time,delta=df2$delta,z=df2$z,k=0,scale="normal")
fit_model_rp_lnormal
rmst_summary_rp(tau=20,fit=fit_model_rp_lnormal)


#Royston/Parmar spline model with differen knot numbers


fit_model_rp1<-fit_rp(t=df2$time,delta=df2$delta,z=df2$z,k=1,scale="hazard")
fit_model_rp1
rmst_summary_rp(tau=20,fit=fit_model_rp1)


fit_model_rp2<-fit_rp(t=df2$time,delta=df2$delta,z=df2$z,k=2,scale="hazard")
fit_model_rp2
rmst_summary_rp(tau=20,fit=fit_model_rp2)

fit_model_rp3<-fit_rp(t=df2$time,delta=df2$delta,z=df2$z,k=3,scale="hazard")
fit_model_rp3
rmst_summary_rp(tau=20,fit=fit_model_rp3)

fit_model_rp4<-fit_rp(t=df2$time,delta=df2$delta,z=df2$z,k=4,scale="hazard")
fit_model_rp4
rmst_summary_rp(tau=20,fit=fit_model_rp4)


fit_model_rp5<-fit_rp(t=df2$time,delta=df2$delta,z=df2$z,k=5,scale="hazard")
fit_model_rp5
rmst_summary_rp(tau=20,fit=fit_model_rp5)



###########################
### KM curves with RMST ###
###########################


km <- survfit(Surv(t, delta) ~ z, data = df2)
km_sum <- summary(km, times = unique(c(0, km$time[km$time <= tau], tau)))

plot_dat <- data.frame(
  t = km_sum$time,
  S = km_sum$surv,
  strata = km_sum$strata
) %>%
  mutate(
    Group = dplyr::case_when(
      strata == "z=0" ~ "Yes",
      strata == "z=1" ~ "No"
    )
  ) %>%
  group_by(Group) %>%
  arrange(t, .by_group = TRUE) %>%
  complete(t = sort(unique(c(0, t, tau)))) %>%
  fill(S, .direction = "down") %>%
  mutate(S = ifelse(is.na(S) & t == 0, 1, S)) %>%
  fill(S, .direction = "down") %>%
  filter(t <= tau) %>%
  ungroup() 



RMST_z0<-rmst$RMST.arm0$result[1]  ###RMST obtained from KM
RMST_z1<-rmst$RMST.arm1$result[1]


rmst_txt <- paste0(
  "RMST (Yes) = ", round(RMST_z0, 3),
  ", RMST (No) = ", round(RMST_z1, 3)
)



p_surv_km <- ggplot(plot_dat, aes(x = t, y = S)) +
  
  geom_area(
    aes(fill = Group),
    alpha = 0.3,
    position = "identity"
  ) +
  
  geom_step(
    aes(color = Group, linetype = Group),
    linewidth = 1,
    direction = "hv"
  ) +
  
  geom_vline(
    xintercept = tau,
    linetype = 2
  ) +
  
  scale_color_manual(values = c("Yes" = "#2166ac", "No" = "#b2182b")) +
  scale_fill_manual(values = c("Yes" = "#2166ac", "No" = "#b2182b")) +
  
  #scale_color_manual(values = c("Yes" = "#F8766D", "No" = "#00BFC4")) +
  #scale_fill_manual(values = c("Yes" = "#F8766D", "No" = "#00BFC4")) +
  scale_linetype_manual(values = c("Yes" = "dashed", "No" = "solid")) +
  
  coord_cartesian(xlim = c(0, tau), ylim = c(0, 1)) +
  
  labs(
    title = rmst_txt,
    x = "Time (years)",
    y = "Survival function",
    color = "Chemotherapy+Radiotherapy",
    fill = "Chemotherapy+Radiotherapy",
    linetype = "Chemotherapy+Radiotherapy"
  ) +
  
  theme_bw(base_size = 20) +
  
  theme(
    strip.background = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(hjust = 0.5, size = 16)
  )

p_surv_km


#ggsave("plot_RMST_KM_survival_application.pdf", p_surv, width = 8, height = 7)









###################################################
# Mixure cure rate model - Berkson and Gage, 1952 #
###################################################

# Exponential


fit1 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="exp", mixture=T)
print(fit1)

par(mar=c(5,4,1,1)+.1)

#Estimated survival curves

#pdf("mixture_cure_model_exp.pdf",width = 7, height = 5)
plot(fit1, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", 
     cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),
       lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Mixture cure model: Exponential")
#dev.off()

rmst_summary_flexsurvcure(
  fit = fit1,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)



out_boot <- rmst_summary_flexsurvcure_boot_parallel(
  data = df2,
  formula = Surv(time, delta) ~ as.factor(z),
  tau = 20,
  zvar = "z",
  z_values = c(0, 1),
  z_levels = c(0, 1),
  link = "logistic",
  dist = "exp",
  mixture = TRUE,
  B = 1000,
  n_cores = 20,
  seed = 123,
  n_grid = 5000,
  labels = c("z = 0", "z = 1")
)

out_boot$summary




#Non-mixture model

# Exponential
fit1 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="exp", mixture=FALSE)
print(fit1)



par(mar=c(5,4,1,1)+.1)

#Estimated survival curves

#pdf("mixture_cure_model_exp.pdf",width = 7, height = 5)
plot(fit1, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", 
     cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),
       lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Non-mixture cure model: Exponential")
#dev.off()

rmst_summary_flexsurvcure(
  fit = fit1,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)





## Weibull


#pdf("mixture_cure_model_weibull.pdf",width = 7, height = 5)
fit2 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="weibull", mixture=T,anc=list(scale=~as.factor(z)))
print(fit2)
plot(fit2, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Mixture cure model: Weibull")
#dev.off()


rmst_summary_flexsurvcure(
  fit = fit2,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)



out_boot2 <- rmst_summary_flexsurvcure_boot_parallel(
  data = df2,
  formula = Surv(time, delta) ~ as.factor(z),
  tau = 20,
  zvar = "z",
  z_values = c(0, 1),
  z_levels = c(0, 1),
  link = "logistic",
  dist = "weibull",
  mixture = TRUE,
  B = 1000,
  n_cores = 20,
  seed = 123,
  n_grid = 5000,
  labels = c("z = 0", "z = 1")
)

out_boot2$summary





## Weibull non-mixture


#pdf("mixture_cure_model_weibull.pdf",width = 7, height = 5)
fit2 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="weibull", mixture=F,anc=list(scale=~as.factor(z)))
print(fit2)
plot(fit2, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Non-mixture cure model: Weibull")
#dev.off()


rmst_summary_flexsurvcure(
  fit = fit2,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)



#Log-normal

#pdf("mixture_cure_model_lnorm.pdf",width = 7, height =5)
fit3 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="lnorm", mixture=T)
print(fit3)
plot(fit3, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Mixture cure model: Log-normal")
#dev.off()


rmst_summary_flexsurvcure(
  fit = fit3,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)



out_boot3 <- rmst_summary_flexsurvcure_boot_parallel(
  data = df2,
  formula = Surv(time, delta) ~ as.factor(z),
  tau = 20,
  zvar = "z",
  z_values = c(0, 1),
  z_levels = c(0, 1),
  link = "logistic",
  dist = "lnorm",
  mixture = TRUE,
  B = 1000,
  n_cores = 20,
  seed = 123,
  n_grid = 5000,
  labels = c("z = 0", "z = 1")
)

out_boot3$summary


# Non-mixture Log-normal

#pdf("mixture_cure_model_lnorm.pdf",width = 7, height =5)
fit3 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="lnorm", mixture=F)
print(fit3)
plot(fit3, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Non-mixture cure model: Log-normal")
#dev.off()


rmst_summary_flexsurvcure(
  fit = fit3,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)


# #pdf("survival_colorrectal_mixture_cure_model_llogis.pdf",width = 8, height = 6)
# fit1 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="llogis", mixture=T,anc=list(scale=~as.factor(z)))
# print(fit1)
# plot(fit1, col=c(2,4),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
# axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
# legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(2,4),lty=c(2,5),bty="n")
# title("Mixture cure model: Log-logistic")
# #dev.off()


#pdf("mixture_cure_model_gamma.pdf",width = 7, height = 5)
fit4 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="gamma", mixture=T)
print(fit4)
plot(fit4, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Mixture cure model: Gamma")
#dev.off()


rmst_summary_flexsurvcure(
  fit = fit4,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)



out_boot4 <- rmst_summary_flexsurvcure_boot_parallel(
  data = df2,
  formula = Surv(time, delta) ~ as.factor(z),
  tau = 20,
  zvar = "z",
  z_values = c(0, 1),
  z_levels = c(0, 1),
  link = "logistic",
  dist = "gamma",
  mixture = TRUE,
  B = 1000,
  n_cores = 20,
  seed = 123,
  n_grid = 5000,
  labels = c("z = 0", "z = 1")
)

out_boot4$summary





# Non-mixture Gamma
#pdf("mixture_cure_model_gamma.pdf",width = 7, height = 5)
fit4 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="gamma", mixture=F)
print(fit4)
plot(fit4, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Non-mixture cure model: Gamma")
#dev.off()


rmst_summary_flexsurvcure(
  fit = fit4,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)


# Gen Gamma

pdf("mixture_cure_model_gengamma.pdf",width = 7, height = 5)
fit5 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="gengamma", mixture=T)
print(fit5)
plot(fit5, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Mixture cure model: Gen-Gamma")
dev.off()




rmst_summary_flexsurvcure(
  fit = fit5,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)



out_boot5 <- rmst_summary_flexsurvcure_boot_parallel(
  data = df2,
  formula = Surv(time, delta) ~ as.factor(z),
  tau = 20,
  zvar = "z",
  z_values = c(0, 1),
  z_levels = c(0, 1),
  link = "logistic",
  dist = "gengamma",
  mixture = TRUE,
  B = 1000,
  n_cores = 20,
  seed = 123,
  n_grid = 5000,
  labels = c("z = 0", "z = 1")
)

out_boot5$summary



#Non-mixture Gen. Gamma

#pdf("mixture_cure_model_gengamma.pdf",width = 7, height = 5)
fit5 <- flexsurvcure(Surv(time, delta)~as.factor(z), data=df2, link="logistic", dist="gengamma", mixture=F)
print(fit5)
plot(fit5, col=c(4,2),lty=c(2,5),lwd=c(2),xlim=c(0,22), xaxt="n",conf.int=F,bty="n", cex.lab=1.4, cex.axis=1.4,ylab="Survival Function",xlab="Time (years)")
axis(1, at = seq(0, 22, by = 2), labels = seq(0, 22, by = 2), cex.axis = 1.4)
legend("topright",c("Yes","No"),title=c("Chemotherapy+Radiotherapy"),lwd=2,col=c(4,2),lty=c(2,5),bty="n")
title("Non-mixture cure model: Gen-Gamma")
#dev.off()




rmst_summary_flexsurvcure(
  fit = fit5,
  tau = 20,
  z_values = c(0, 1),
  zvar = "z",
  labels = c("z = 0", "z = 1")
)





#####################################################
# Multivariable defective Gompertz regression model #
#####################################################

source("gompertz_general_marginal_updated.R")

#x3: age at diagnosis (standardized)
w=scale(x3) 

x_cov <- model.matrix(~ w, data = data.frame(w))[ , -1, drop = FALSE]


fit_general <- fit_gompertz_regression_general(
  t = t,
  delta = delta,
  z = z,
  x = x_cov
)

fit_general$summary


# Estimated cure fraction given a fixed W=w

cure_grid <- cure_fraction_gompertz_general_grid(
  fit = fit_general,
  w_values = c(-2,-1.5,-1,-0.5,0, 0.5, 1, 1.5, 2),
  z_values = c(0, 1)
)

cure_grid

#-----------------------------------------
# Prepare labels for groups
#-----------------------------------------
cure_grid$Group <- factor(
  cure_grid$z,
  levels = c(0, 1),
  labels = c("Chemotherapy + radiotherapy", 
             "Chemotherapy or radiotherapy")
)

#-----------------------------------------
# Plot: long-term survivors
#-----------------------------------------
p_cure <- ggplot(
  cure_grid,
  aes(x = w, y = CureFraction, group = Group, linetype = Group, shape = Group)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  geom_errorbar(
    aes(ymin = Lower95, ymax = Upper95),
    width = 0.08,
    linewidth = 0.7
  ) +
  labs(
    x = "Standardized age at diagnosis",
    y = "Estimated long-term event-free fractions",
    linetype = "Group",
    shape = "Group"
  ) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

p_cure

ggsave("plot_long_term_survivor_application.pdf", p_cure, width = 8, height = 6)


##########################################################
## RMST based on multivariable defective Gompertz model ##
##########################################################

######################
# Using delta-method #
######################

# This version is slow due this large number of integration/delta-method and derivatives

# rmst_gompertz_general_marginal_summary(
#   tau = 20,
#   fit = fit_general
# )

###############################
# Via nonparametric Bootstrap #
###############################

# boot_res <- bootstrap_rmst_gompertz_general_marginal(
#   tau = 20,
#   t = t,
#   delta = delta,
#   z = z,
#   x = x_cov,
#   n_boot = 20,
#   seed = 123
# )
# 
# head(boot_res)


#################################
# Fast version of adjusted RMST #
#################################

# rmst_adj_fast <- rmst_gompertz_general_marginal_summary_fast(
#   tau = 20,
#   fit = fit_general,
#   n_grid = 300
# )
# 
# rmst_adj_fast



# In parallel

rmst_adj_parallel <- rmst_gompertz_general_marginal_summary_parallel(
  tau = tau,
  fit = fit_general,
  n_grid = 300,
  n_cores = 20  #number of cores (CPUs) use parallel::detectCores() to find the number of cores
)

rmst_adj_parallel



###########################
# K-M approach - Adjusted #
###########################

#(z=0: chemo+radio vs 1: chemo or radio)
#w: age at diagnosis (standardized)


tau <- 20
rmst<-rmst2(time = t, status = delta, arm = z, tau = tau,covariates=w)
rmst






###############################################################
##pseudo-value approach based on the defective Gompertz model
###############################################################

res_pv_gomp <- pseudo_rmst_gompertz_parallel(
  t = t,
  delta = delta,
  z = z,
  x3 = w,
  tau = 20,
  n_cores = 20
)

x3=w
fit_pv_gomp <- fit_gomp_pv_regression(
  pv_obj = res_pv_gomp,
  formula = pv_rmst ~ z + x3
)

summary(fit_pv_gomp$model)

summary_gomp_pv_adjusted(fit_pv_gomp)
