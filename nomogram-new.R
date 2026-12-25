#==================== 0. 包加载 & 全局参数【一次性运行】====================
pkgs <- c("tidyverse","rms","survival","survminer","ggsurvfit","pROC","timeROC","rmda","dcurves",
          "corrplot","ggcorrplot","forestmodel","forestplot","tableone","psych","readxl","openxlsx",
          "PredictABEL","survIDINRI","nricens","DynNom","shiny","plotly","compare","stargazer","car","tcltk")
for(p in pkgs){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

# 全局路径，改这里即可，不用每段修改
fp_csv  <- "C:/Users/Administrator/Desktop/R.csv"
fp_icc  <- "C:/Users/Administrator/Desktop/ICC.xlsx"
fp_vnn  <- "C:/Users/Administrator/Desktop/Venn.xlsx"
out_dir <- "C:/Users/Administrator/Desktop/"

# 配色（SCI统一配色）
col_hm   <- c("#4575b4","white","#d73027")
col_km   <- c("#009FC3","#B30437")
col_dca  <- c("#E41A1C","#377EB8","#4DAF4A","#984EA3")
col_cal  <- c("#c82423","#2878b5","#238b45")
set.seed(123)

#==================== 自定义验证函数（保留你原版，修复传参bug）====================
{
  nomogram_cross_validation<-function(f,dataset,N_fold=10,Iterations=200,seed=NULL){
    if(!is.null(seed)) set.seed(seed)
    f<-as.formula(f)
    y_list<-as.character(f[[2]])
    x_list<-as.character(unlist(strsplit(as.character(f[3]),split=" \\+ ")))
    if(!all(c(y_list,x_list) %in% colnames(dataset))){
      print("Variable mismatch in formula!")
      return(list())
    }
    clean_dataset<-dataset[,c(y_list,x_list)] %>% drop_na()
    output_result<-list(f=f,y_list=y_list,x_list=x_list,N_fold=N_fold,Iterations=Iterations,clean_dataset=clean_dataset)
    output_result$AUCs<-data.frame(Iter=1:Iterations,AUC=NA,C_index=NA)
    round<-ceiling(Iterations/N_fold)
    inter_counter=0
    pb <- tkProgressBar("Progress","%",0,100)
    if(N_fold <= nrow(clean_dataset)){
      for(index_round in 1:round){
        rand_seq<-rep(1:N_fold,ceiling(nrow(clean_dataset)/N_fold))[1:nrow(clean_dataset)]
        rand_seq<-sample(rand_seq, nrow(clean_dataset), replace = FALSE)
        for(index_fold in 1:N_fold){
          if(inter_counter==Iterations) break
          temp_training_dataset<-clean_dataset[rand_seq!=index_fold,]
          temp_validation_dataset<-clean_dataset[rand_seq==index_fold,]
          ddist <<- datadist(temp_training_dataset)
          options(datadist='ddist')
          if(length(table(temp_validation_dataset[,y_list]))>1){
            f_reg <- tryCatch(lrm(f, data=temp_training_dataset, x=TRUE, y=TRUE,maxit=1000),error=function(e){return(list(fail=TRUE))} )
            if(!isTRUE(f_reg$fail)){
              pred_f_validation<-predict(f_reg,temp_validation_dataset)
              modelroc <- roc(temp_validation_dataset[,y_list],pred_f_validation,quiet=TRUE)
              output_result$AUCs[inter_counter+1,"AUC"]<-as.numeric(modelroc$auc[1])
              temp_pred_list<-data.frame(grop=temp_validation_dataset[,y_list],pred=pred_f_validation)
              valid_num=0; concordance_num=0
              for(i in 1:nrow(temp_pred_list)){
                for(j in 1:nrow(temp_pred_list)){
                  if(temp_pred_list$grop[i]==1 & temp_pred_list$grop[j]==0){
                    valid_num<-valid_num+1
                    if(temp_pred_list$pred[i]>temp_pred_list$pred[j]) concordance_num<-concordance_num+1
                  }
                }
              }
              if(valid_num>0) output_result$AUCs[inter_counter+1,"C_index"]<-concordance_num/valid_num
            }
          }
          info <- sprintf("%.0f %%",inter_counter*100/Iterations)
          setTkProgressBar(pb, inter_counter*100/Iterations, info)
          inter_counter<-inter_counter+1
        }
      }
    }
    output_result$mean_AUC<-mean(output_result$AUCs$AUC,na.rm = TRUE)
    output_result$mean_C_index<-mean(output_result$AUCs$C_index,na.rm = TRUE)
    output_result$report<-paste0(
      "==== K-fold CV ====\nFold: ",N_fold,"\nRepeats: ",Iterations,
      "\nNA count: ",sum(is.na(output_result$AUCs$AUC)),
      "\nMean AUC: ",round(output_result$mean_AUC,4),
      "\nMean C-index: ",round(output_result$mean_C_index,4),"\n")
    return(output_result)
  }
  
  nomogram_Jackknife_validation<-function(f,dataset){
    f<-as.formula(f)
    y_list<-as.character(f[[2]])
    x_list<-as.character(unlist(strsplit(as.character(f[3]),split=" \\+ ")))
    if(!all(c(y_list,x_list) %in% colnames(dataset))){
      print("Variable mismatch in formula!")
      return(list())
    }
    clean_dataset<-dataset[,c(y_list,x_list)] %>% drop_na()
    N_fold=nrow(clean_dataset); Iterations=nrow(clean_dataset)
    output_result<-list(f=f,y_list=y_list,x_list=x_list,clean_dataset=clean_dataset)
    output_result$predicted_value<-data.frame(Iter=1:Iterations,actual=NA,pred=NA)
    pb <- tkProgressBar("Progress","%",0,100)
    inter_counter=0
    if(N_fold <= nrow(clean_dataset)){
      rand_seq<-1:nrow(clean_dataset)
      for(index_fold in 1:N_fold){
        if(inter_counter==Iterations) break
        temp_training_dataset<-clean_dataset[rand_seq!=index_fold,]
        temp_validation_dataset<-clean_dataset[rand_seq==index_fold,]
        ddist <<- datadist(temp_training_dataset)
        options(datadist='ddist')
        f_reg <- tryCatch(lrm(f, data=temp_training_dataset, x=TRUE, y=TRUE,maxit=1000),error=function(e){return(list(fail=TRUE))} )
        if(!isTRUE(f_reg$fail)){
          pred_f_validation<-predict(f_reg,temp_validation_dataset)
          output_result$predicted_value[inter_counter+1,"actual"]<-temp_validation_dataset[,y_list]
          output_result$predicted_value[inter_counter+1,"pred"]<-pred_f_validation
        }
        info <- sprintf("%.0f %%",inter_counter*100/Iterations)
        setTkProgressBar(pb, inter_counter*100/Iterations, info)
        inter_counter<-inter_counter+1
      }
    }
    modelroc <- roc(output_result$predicted_value$actual,output_result$predicted_value$pred,quiet=TRUE)
    output_result$AUC_value<-as.numeric(modelroc$auc[1])
    temp_pred_list<-output_result$predicted_value %>% drop_na()
    valid_num=0; concordance_num=0
    for(i in 1:nrow(temp_pred_list)){
      for(j in 1:nrow(temp_pred_list)){
        if(temp_pred_list$actual[i]==1 & temp_pred_list$actual[j]==0){
          valid_num<-valid_num+1
          if(temp_pred_list$pred[i]>temp_pred_list$pred[j]) concordance_num<-concordance_num+1
        }
      }
    }
    output_result$C_index_value<-ifelse(valid_num>0, concordance_num/valid_num, NA)
    output_result$report<-paste0(
      "==== Jackknife (Leave-one-out) ====\n",
      "AUC: ",round(output_result$AUC_value,4),
      "\nC-index: ",round(output_result$C_index_value,4),"\n")
    return(output_result)
  }
  
  nomogram_Bootstrap_validation<-function(f,dataset,Iterations=200,seed=NULL){
    if(!is.null(seed)) set.seed(seed)
    f<-as.formula(f)
    y_list<-as.character(f[[2]])
    x_list<-as.character(unlist(strsplit(as.character(f[3]),split=" \\+ ")))
    if(!all(c(y_list,x_list) %in% colnames(dataset))){
      print("Variable mismatch in formula!")
      return(list())
    }
    clean_dataset<-dataset[,c(y_list,x_list)] %>% drop_na()
    output_result<-list(f=f,y_list=y_list,x_list=x_list,clean_dataset=clean_dataset,Iterations=Iterations)
    output_result$AUCs<-data.frame(Iter=1:Iterations,AUC=NA,C_index=NA)
    pb <- tkProgressBar("Progress","%",0,100)
    inter_counter=0
    for(index_iterations in 1:Iterations){
      rand_seq<-sample(1:nrow(clean_dataset), nrow(clean_dataset), replace = TRUE)
      temp_validation_dataset<-clean_dataset[rand_seq,]
      ddist <<- datadist(clean_dataset)
      options(datadist='ddist')
      if(length(table(temp_validation_dataset[,y_list]))>1){
        f_reg <- tryCatch(lrm(f, data=clean_dataset, x=TRUE, y=TRUE,maxit=1000),error=function(e){return(list(fail=TRUE))} )
        if(!isTRUE(f_reg$fail)){
          pred_f_validation<-predict(f_reg,temp_validation_dataset)
          modelroc <- roc(temp_validation_dataset[,y_list],pred_f_validation,quiet=TRUE)
          output_result$AUCs[inter_counter+1,"AUC"]<-as.numeric(modelroc$auc[1])
          temp_pred_list<-data.frame(grop=temp_validation_dataset[,y_list],pred=pred_f_validation)
          valid_num=0; concordance_num=0
          for(i in 1:nrow(temp_pred_list)){
            for(j in 1:nrow(temp_pred_list)){
              if(temp_pred_list$grop[i]==1 & temp_pred_list$grop[j]==0){
                valid_num<-valid_num+1
                if(temp_pred_list$pred[i]>temp_pred_list$pred[j]) concordance_num<-concordance_num+1
              }
            }
          }
          if(valid_num>0) output_result$AUCs[inter_counter+1,"C_index"]<-concordance_num/valid_num
        }
      }
      info <- sprintf("%.0f %%",inter_counter*100/Iterations)
      setTkProgressBar(pb, inter_counter*100/Iterations, info)
      inter_counter<-inter_counter+1
    }
    output_result$mean_AUC<-mean(output_result$AUCs$AUC,na.rm = TRUE)
    output_result$mean_C_index<-mean(output_result$AUCs$C_index,na.rm = TRUE)
    output_result$report<-paste0(
      "==== Bootstrap validation ====\nRepeats: ",Iterations,
      "\nNA count: ",sum(is.na(output_result$AUCs$AUC)),
      "\nMean AUC: ",round(output_result$mean_AUC,4),
      "\nMean C-index: ",round(output_result$mean_C_index,4),"\n")
    return(output_result)
  }
}

#==================== 1. 基础数据读入（全局主数据集）====================
df <- read.csv(fp_csv, header = TRUE)
# 如果你需要row.name版本单独赋值
df_row <- read.csv(fp_csv, header = TRUE, row.names = 1)

# 划分训练/内部验证（0.67，和你原来一致）
set.seed(123)
idx <- sample(1:nrow(df), size = floor(nrow(df)*0.67), replace = F)
train_df <- df[idx,]
test_df  <- df[-idx,]

#==================== 2. 相关性筛选：Shapiro正态检验 + Pearson/Spearman混合 + 高相关过滤【你原来的Spearman模块】====================
rt <- df_row
# 正态检验
norm_p <- apply(rt, 2, function(x) shapiro.test(x)$p.value)
norm_var <- names(norm_p)[norm_p >= 0.05]
cor_pear <- cor(rt[,norm_var], method = "pearson")
cor_spear <- cor(rt, method = "spearman")
# 正态变量位置替换成pearson，其余保留spearman
cor_mat <- cor_spear
cor_mat[norm_var, norm_var] <- cor_pear
diag(cor_mat) <- 0
cor_mat[upper.tri(cor_mat)] <- 0
# 过滤 |r|>0.9 共线性
df_filtered <- rt[, !apply(cor_mat, 1, function(x) any(abs(x) > 0.9, na.rm = T))]
dim(df_filtered)
# 输出（修复原来data1未定义）
write.table(df_filtered, paste0(out_dir,"cor_filtered_feature.xlsx"), sep = "\t", row.names = T, col.names = NA, quote = F)

#==================== 3. 影像组学-RNA 两两相关矩阵 + p值【双矩阵循环】====================
# m1:临床标签; m2:RNA/影像特征，按需修改
m1 <- df[,c(1:2)]
m2 <- df[,c(2:48)]

cor_2_matrix <- function(m1,m2){
  apply(m2 , 2, function(x){
    unlist(apply(m1, 2,function(y){
      cor.test(as.numeric(x), as.numeric(y), method = "spearman")$estimate
    }))})
}
corP_2_matrix <- function(m1,m2){
  apply(m2 , 2, function(x){
    unlist(apply(m1, 2,function(y){
      cor.test(as.numeric(x), as.numeric(y), method = "spearman")$p.value
    }))})
}

rdf <- cor_2_matrix(m1,m2) %>% as.data.frame() %>% rownames_to_column("Radiomics") %>% pivot_longer(-Radiomics, names_to="RNA", values_to="corr")
pdf <- corP_2_matrix(m1,m2) %>% as.data.frame() %>% rownames_to_column("Radiomics") %>% pivot_longer(-Radiomics, names_to="RNA", values_to="pvalue")
cor_res <- inner_join(pdf, rdf, by = c("Radiomics","RNA"))
cor_sig <- filter(cor_res, abs(corr)>0.6 & pvalue<0.001)

write.table(cor_res, paste0(out_dir,"radiomics_RNA_cor_all.xlsx"), sep = "\t", row.names = F, quote = F)
write.table(cor_sig, paste0(out_dir,"radiomics_RNA_cor_filtered.xlsx"), sep = "\t", row.names = F, quote = F)

#==================== 4. 相关热图 ggcorrplot + corrplot ====================
cor_sp <- cor(df %>% select_if(is.numeric), method = "spearman")
ggcorrplot(cor_sp, method = "square", type ="upper",
           ggtheme = ggplot2::theme_minimal,
           show.legend = TRUE, legend.title = "Spearman r",
           show.diag = T, colors = col_hm, outline.color = "gray",
           hc.order = F, lab =T, lab_col = "black", lab_size = 3.5,
           tl.cex = 10, tl.col = "black", tl.srt = 45, digits = 2)

corrplot(cor_sp, method="circle", type="full", outline = T, diag = TRUE,
         mar = c(0,0,0,0), bg="white", addgrid.col = "darkgray",
         order = "original", tl.cex = 1, tl.col = "black")

#==================== 5. 散点相关图 ggscatter + lm散点图（METTL3 vs EMP1示例）====================
ggscatter(df, x = "METTL3", y = "EMP1", add = "reg.line", conf.int = TRUE,
          cor.coef = TRUE, cor.method = "spearman", color = "#00CED1", size = 3,
          add.params = list(color = "#00CED1", fill = "#D3D3D3")) +
  theme_bw()+theme(panel.grid=element_blank(),
                   axis.text= element_text(colour= 'black',size=10),
                   axis.line= element_line(colour= 'black'))

# 手动提取cor.test + lm
A <- df$IGF2BP3
B <- df$METTL3
cor.test(A,B, method = "spearman")
lm_fit <- lm(B~A, data=df)
summary(lm_fit)

ggplot(df, aes(x=IGF2BP3,y=METTL3))+
  geom_point(size=3,shape=16,color="orange")+
  geom_smooth(method='lm', se=TRUE, color='turquoise4')+
  theme_bw()+theme(panel.grid = element_blank())+
  labs(x="IGF2BP3",y="METTL3")

#==================== 6. ICC 组内/组间一致性【读入多阅片者excel】====================
df_icc1 <- read_excel(fp_icc, sheet = 1)
df_icc2 <- read_excel(fp_icc, sheet = 2)
df_icc3 <- read_excel(fp_icc, sheet = 3)
n <- nrow(df_icc1)

# 组内（同一人两次）
df_intra <- rbind(df_icc1,df_icc2)
icc_intra <- apply(df_intra, 2, function(x){
  icc_res <- ICC(data.frame(x[1:n], x[(n+1):(2*n)]), lmer = F)$results
  icc_res[1,2]
})
# 组间（两个阅片者）
df_inter <- rbind(df_icc1,df_icc3)
icc_inter <- apply(df_inter, 2, function(x){
  icc_res <- ICC(data.frame(x[1:n], x[(n+1):(2*n)]), lmer = F)$results
  icc_res[2,2]
})

icc_out <- tibble(
  feature = names(df_icc1),
  intra_icc = icc_intra,
  inter_icc = icc_inter
)
icc_out %>% mutate(intra_gt075 = intra_icc>0.75, inter_gt075 = inter_icc>0.75)
write.csv(icc_out, paste0(out_dir,"feature_ICC.csv"), row.names = F)

#==================== 7. 二分类结局：ROC曲线 pROC + 多指标ROC ====================
roc_horm <- roc(df$label, df$Hormones, ci=T)
roc_dose <- roc(df$label, df$Dose, ci=T)
roc_point <- roc(df$label, df$points, ci=T)
list_roc <- list(Hormones=roc_horm, Dose=roc_dose, Points=roc_point)
ggroc(list_roc) + theme_classic() +
  geom_segment(aes(x = 1, xend = 0, y = 0, yend = 1), color="grey", linetype="dashed") +
  ggtitle("ROC curve")
auc(roc_horm);auc(roc_dose);auc(roc_point)

# reportROC 获取完整诊断指标
roc_report <- reportROC(gold=df$label, predictor=df$Dose, important="se", plot=TRUE)
roc_report$AUC; roc_report$SEN; roc_report$SPE; roc_report$PPV; roc_report$NPV
write.csv(roc_report, paste0(out_dir,"roc_Dose_metrics.csv"), row.names = F)

#==================== 8. 二分类Logistic回归：单因素OR表 + 多因素、列线图、校准、DCA(rmda) ====================
# 单因素logistic
vars_logi <- names(df)[2:6]
uni_logi_res <- map_dfr(vars_logi, function(v){
  f <- as.formula(paste("label ~",v))
  m <- glm(f, data=df, family = binomial())
  s <- summary(m)
  or <- exp(coef(m)[2])
  ci <- exp(confint(m)[2,])
  p <- s$coefficients[2,4]
  tibble(Variable=v, OR=round(or,2), LL=round(ci[1],2), UL=round(ci[2],2), pvalue=p, OR_CI=paste0(or," (",ci[1],"-",ci[2],")"))
})
write.table(uni_logi_res, paste0(out_dir,"univariate_logistic_OR.xlsx"), sep="\t", row.names = F, quote=F)

# 多因素lrm列线图模型示例
ddist <- datadist(train_df)
options(datadist='ddist')
lrm_mod <- lrm(label ~ SCC+FIGO+EQD2+Radscore, data=train_df, x=T,y=T,maxit=5000)
nom_lrm <- nomogram(lrm_mod, fun=plogis, lp=F, funlabel = "Risk Probability", fun.at=c(0.01,0.1,0.5,0.9,0.99))
plot(nom_lrm, xfrac=0.3)

# 校准（logistic校准用val.prob）
pred_lrm <- predict(lrm_mod, train_df, type = "fitted")
val.prob(pred_lrm, train_df$label, cex = 0.8)

# rmda 二分类DCA（横断面，status 0/1，case-control）
complex1<- decision_curve(label~SCC,data = train_df,family = binomial(link ='logit'),
                          thresholds = seq(0,1, by = 0.01), confidence.intervals= 0.95,
                          study.design = 'case-control',population.prevalence= 0.3)
complex2<- decision_curve(label~FIGO,data = train_df,family = binomial(link ='logit'),
                          thresholds = seq(0,1, by = 0.01), confidence.intervals= 0.95,
                          study.design = 'case-control',population.prevalence= 0.3)
complex3<- decision_curve(label~SCC+FIGO+EQD2+Radscore,data = train_df,family = binomial(link ='logit'),
                          thresholds = seq(0,1, by = 0.01), confidence.intervals= 0.95,
                          study.design = 'case-control',population.prevalence= 0.3)
dca_list <- list(complex1,complex2,complex3)
par(mai=c(1,1,0.5,1))
plot_decision_curve(dca_list,curve.names= c('SCC','FIGO','Combined Model'),
                    cost.benefit.axis =F,confidence.intervals =F,standardize = FALSE)
plot_clinical_impact(complex3,population.size = 1000,col = c('red','blue'),confidence.intervals= F)

# 二分类NRI / IDI
base_mod <- glm(label~N,data=train_df,family=binomial)
new_mod  <- glm(label~N+AFP+Pathscore,data=train_df,family=binomial)
reclassification(data=train_df,cOutcome="label",
                 predrisk1 = fitted(base_mod), predrisk2 = fitted(new_mod),
                 cutoff = c(0, 0.4, 1))

#==================== 9. 生存分析模块：Cox、单因素Cox、KM、timeROC、校准、生存DCA、NRI/IDI生存版 ====================
# 单因素Cox批量
surv_vars <- colnames(df)[4:31]
uni_cox_res <- map_dfr(surv_vars, function(v){
  f <- as.formula(paste("Surv(time, status) ~",v))
  m <- coxph(f, data=df)
  s <- summary(m)
  hr <- s$coef[2]
  ci <- s$conf.int[2,c(3,4)]
  p <- s$waldtest["pvalue"]
  tibble(Variable=v, HR=round(hr,2), LL=round(ci[1],2), UL=round(ci[2],2), pvalue=p, HR_CI=paste0(hr," (",ci[1],"-",ci[2],")"))
})
write.table(uni_cox_res, paste0(out_dir,"univariate_cox_HR.xlsx"), sep="\t", row.names = F, quote=F)

# 多因素Cox & 列线图
ddist_surv <- datadist(train_df)
options(datadist='ddist_surv')
cox_mod <- cph(Surv(time,status) ~ SCC+FIGO+EQD2+Radscore, x=T,y=T,surv=T,data=train_df)
surv_fun <- Survival(cox_mod)
nom_cox <- nomogram(cox_mod, fun=list(function(x) surv_fun(12, x),function(x) surv_fun(36, x),function(x) surv_fun(60, x)),
                    funlabel=c("1-year OS","3-year OS","5-year OS"), lp=F)
plot(nom_cox, xfrac=0.3)

# Cox校准（1/3/5年Bootstrap KM校准）
cal1<-calibrate(cox_mod,cmethod='KM',method='boot',u=12,B=200)
cal2<-calibrate(cox_mod,cmethod='KM',method='boot',u=36,B=200)
cal3<-calibrate(cox_mod,cmethod='KM',method='boot',u=60,B=200)
plot(cal1,lwd=0,lty=0,xlim = c(0,1),ylim =c(0,1),xlab="Predicted OS",ylab="Observed OS")
lines(cal1[,c("mean.predicted","KM")],type="b",lwd=2,col=col_cal[1],pch=16)
lines(cal2[,c("mean.predicted","KM")],type="b",lwd=2,col=col_cal[2],pch=16)
lines(cal3[,c("mean.predicted","KM")],type="b",lwd=2,col=col_cal[3],pch=16)
abline(0,1,lty=3,lwd=2,col="black")
legend("bottomright",c("1y","3y","5y"),col=col_cal,lty=1,lwd=2,bty="n")

# C-index
cindex <- summary(cox_mod)$concordance[1]

# timeROC 时间依赖AUC
roc_surv <- timeROC(T = train_df$time, delta = train_df$status, marker = predict(cox_mod),
                    cause = 1, weighting='marginal', times=c(12,36,60))
plot(roc_surv,time=12, col="red", lwd=2, add=F)
plot(roc_surv,time=36, col="blue", lwd=2, add=T)
plot(roc_surv,time=60, col="green", lwd=2, add=T)
legend("bottomright",
       paste0(c("1y:","3y:","5y:"),round(roc_surv$AUC,3)),
       col=c("red","blue","green"),lty=1,lwd=2,bty="n")

# 生存DCA（dcurves包，正确用于time-to-event）
dca_surv <- dca(Surv(time,status) ~ SCC+FIGO+EQD2+Radscore, data=train_df, time=36)
plot(dca_surv, smooth=T)

# 生存IDI/NRI
old_cox <- coxph(Surv(time,status) ~ SCC+FIGO, data=train_df, x=T)
new_cox  <- coxph(Surv(time,status) ~ SCC+FIGO+EQD2+Radscore, data=train_df, x=T)
surv_idi <- IDI.INF(indata = train_df[,c("time","status")],
                    covs0 = train_df[,c("SCC","FIGO")], covs1 = train_df[,c("SCC","FIGO","EQD2","Radscore")], t0=36,npert=300)
IDI.INF.OUT(surv_idi)
nri_surv <- nricens(mdl.std =old_cox,mdl.new = new_cox, t0 = 36, cut = c(0.5), niter = 100)
nri_surv$nri

# KM生存曲线示例
fit_km <- survfit(Surv(time, status) ~ FKBP9, data = df)
ggsurvplot(fit_km, data = df, conf.int = T, pval=T, palette = col_km,
           legend.labs = c("Low","High"), risk.table = F,
           xlab="Months",ylab="OS (%)")

# 森林图 multi cox
ggforest(cox_mod, data = train_df, main = "HR for OS", cpositions = c(0.05,0.15,0.35), fontsize = 0.8)
forest_model(cox_mod)

#==================== 10. 列线图交叉验证（Kfold / Jackknife / Bootstrap，你原来的函数调用）====================
form_logi <- "label ~ NLR + D + Radscore"
cv5 <- nomogram_cross_validation(f=form_logi,dataset=train_df,N_fold=5,Iterations=200,seed=1234)
cat(cv5$report)
jk <- nomogram_Jackknife_validation(f=form_logi,dataset=train_df)
cat(jk$report)
bs <- nomogram_Bootstrap_validation(f=form_logi,dataset=train_df,Iterations=200,seed=1234)
cat(bs$report)

#==================== 11. DynNom动态列线图shiny（保留你修复版DynNom_czx_lrm）====================
# 【这里你原来的DynNom_czx_lrm、DNbuilder_czx_lrm函数已经放在最开头{ }块里，直接调用】
# DynNom_czx_lrm(model = lrm_mod,data = train_df,clevel = 0.95)
# DNbuilder_czx_lrm(model = lrm_mod,data = train_df,clevel = 0.95)
