# ====================== 1.包加载 ======================
pkg <- c(
  "VIM","mice","tidyverse","stringr","corrplot","ggcorrplot","vcd","psych","ggrepel",
  "survival","glmnet","pROC","timeROC","rpart","rpart.plot","treeheatr","caret",
  "randomForest","randomForestSRC","e1071","xgboost","gbm","survivalsvm","shapviz",
  "h2o","mlr3verse","mlr3proba","mlr3extralearners","survcomp","Hmisc","fmsb"
)
for(p in pkg){
  if(!require(p,character.only = T)) install.packages(p, dependencies = T)
  library(p,character.only = T)
}

# ====================== 【参数设置区，只改这里！】 ======================
set.seed(123)
file_path <- "C:/Users/Administrator/Desktop/R.csv"
# 列定义，根据你的表修改！
id_col      <- 1
label_col   <- 2       # 二分类标签 0/1
time_col    <- 3       # 生存时间（月）
status_col  <- 4       # 生存结局 0=删失 1=事件
feat_start  <- 5       # 特征起始列（影像组学/基因）
# 划分比例
train_ratio <- 0.7
# 共线性阈值
cor_cutoff  <- 0.9
# 时间依赖ROC时间点
roc_times   <- c(12,36,60)
# 是否叠加minmax归一化（影像组学建议FALSE，只用z-score）
do_minmax   <- FALSE

# ====================== 2.数据读取+缺失处理 ======================
raw <- read.csv(file_path, header = TRUE, check.names = F)
# 缺失可视化
aggr(raw, prop=F, numbers=T)
dat <- raw %>% na.omit()
cat("原始样本：",nrow(raw),"  缺失剔除后：",nrow(dat),"\n")

feat_mat <- dat[,feat_start:ncol(dat)]
# z-score标准化
dat_scale <- scale(feat_mat, center = T, scale = T) %>% as.data.frame()
if(do_minmax){
  f_minmax <- function(x) (x-min(x,na.rm=T))/(max(x,na.rm=T)-min(x,na.rm=T))
  dat_scale <- lapply(dat_scale, f_minmax) %>% as.data.frame()
}
# 合并标签生存信息
dat_clean <- bind_cols(
  dat[,c(id_col,label_col,time_col,status_col)],
  dat_scale
)
colnames(dat_clean)[1:4] <- c("ID","label","time","status")
write.csv(dat_clean, "01_data_scaled.csv", row.names = F)

# ---------- 分层划分：按结局分层抽样（关键！替换简单sample） ----------
# 二分类分层
split_idx <- createDataPartition(factor(dat_clean$label), p = train_ratio, list = F)
train_dat <- dat_clean[split_idx,]
test_dat  <- dat_clean[-split_idx,]
cat("训练集",nrow(train_dat),"测试集",nrow(test_dat),"\n")

# ====================== 3.混合Pearson/Spearman + 去共线性 r>0.9 ======================
feat_only <- dat_clean[,!colnames(dat_clean) %in% c("ID","label","time","status")]
# Shapiro正态检验
norm_p <- apply(feat_only,2,function(x) shapiro.test(x)$p.value)
norm_feat <- names(norm_p)[norm_p >= 0.05]
non_norm_feat <- names(norm_p)[norm_p < 0.05]

cor_pear <- cor(feat_only[,norm_feat], method = "pearson")
cor_spear <- cor(feat_only[,non_norm_feat], method = "spearman")
cor_all <- matrix(0, nrow = ncol(feat_only), ncol = ncol(feat_only),
                  dimnames = list(colnames(feat_only),colnames(feat_only)))
cor_all[norm_feat,norm_feat] <- cor_pear
cor_all[non_norm_feat,non_norm_feat] <- cor_spear
cor_all[upper.tri(cor_all)] <- 0
diag(cor_all) <- 0
# 剔除任意一对r绝对值>0.9的变量
keep_feat <- colnames(feat_only)[!apply(cor_all,1,function(x) any(abs(x) > cor_cutoff))]
dat_reduce <- dat_clean[,c("ID","label","time","status",keep_feat)]
write.csv(dat_reduce, "02_corr_filtered_data.csv", row.names = F)
cat("相关性过滤前特征数：",ncol(feat_only)," 过滤后：",length(keep_feat),"\n")

# ====================== 4.批量：影像组学（m1）-基因（m2）相关性 ======================
# 按需修改m1,m2列范围
m1 <- dat_reduce[,5:14]   #影像组学特征
m2 <- dat_reduce[,15:24]  #基因
cor_2_matrix <- function(m1,m2){
  apply(m2, 2, function(x){
    unlist(apply(m1,2,function(y) cor.test(as.numeric(x),as.numeric(y),method="spearman")$estimate))
  })
}
corP_2_matrix <- function(m1,m2){
  apply(m2, 2, function(x){
    unlist(apply(m1,2,function(y) cor.test(as.numeric(x),as.numeric(y),method="spearman")$p.value))
  })
}
rdf <- cor_2_matrix(m1,m2) %>% as.data.frame() %>% rownames_to_column("Radiomics") %>%
  pivot_longer(-Radiomics, names_to = "RNA", values_to = "r")
pdf <- corP_2_matrix(m1,m2) %>% as.data.frame() %>% rownames_to_column("Radiomics") %>%
  pivot_longer(-Radiomics, names_to = "RNA", values_to = "pvalue")
cor_gene_rad <- inner_join(rdf,pdf, by = c("Radiomics","RNA"))
cor_sig <- filter(cor_gene_rad, abs(r)>0.6 & pvalue <0.001)
write.csv(cor_gene_rad, "03_radiomics_gene_corr_all.csv", row.names=F)
write.csv(cor_sig, "03_radiomics_gene_corr_sig.csv", row.names=F)

# ====================== 5.相关性热图 ======================
cor_mat <- cor(dat_reduce[,keep_feat], method = "spearman")
p_mat <- cor.mtest(dat_reduce[,keep_feat], method = "spearman")$p
p1 <- ggcorrplot(cor_mat, method = "circle", type = "upper",
                 colors = c("#4575b4","white","d73027"),
                 lab = T, lab_size = 2.5, tl.cex = 8, tl.srt = 45,
                 p.mat = p_mat, sig.level = 0.05, insig = "blank") +
  theme_bw()
ggsave("04_corr_heatmap.pdf", p1, width = 10, height = 9)

# ====================== 工具函数（后面复用） ======================
# 画单个时间依赖ROC
plot_timeROC <- function(roc_obj, title_txt = ""){
  plot(roc_obj, time=roc_times[1], col="#e41a1c", lwd=2, main=title_txt)
  plot(roc_obj, time=roc_times[2], col="#377eb8", lwd=2, add=T)
  plot(roc_obj, time=roc_times[3], col="#4daf4a", lwd=2, add=T)
  auc_vec <- round(roc_obj$AUC,3)
  legend("bottomright",
         legend = paste0(c("1y AUC: ","3y AUC: ","5y AUC: "),auc_vec),
         col = c("#e41a1c","#377eb8","#4daf4a"), lwd=2, bty="n")
}
# 普通二分类ROC ggplot
ggroc_plot <- function(roc_obj, name){
  ggroc(roc_obj, legacy.axes = T, lwd=1.5) +
    geom_abline(slope=1, intercept=0, col="grey50", lty=2)+
    annotate("text", x=0.7,y=0.2, label=paste0("AUC=",round(roc_obj$auc,3)))+
    labs(title = name)+theme_bw()
}

# ======================================================
# 模块A：二分类预测模型（label 0/1）
# 输入：train_dat / test_dat，特征keep_feat
# ======================================================
x_train <- train_dat[,keep_feat]
y_train <- factor(train_dat$label, levels = c("0","1"))
x_test  <- test_dat[,keep_feat]
y_test  <- factor(test_dat$label, levels = c("0","1"))

## A1 LASSO二分类
cat("\n==== LASSO Binomial ====\n")
x_mat <- as.matrix(x_train)
cv_lasso <- cv.glmnet(x_mat, y_train, alpha=1, family="binomial", nfolds=10)
coef_min <- coef(cv_lasso, s = cv_lasso$lambda.min)
lasso_vars <- rownames(coef_min)[coef_min[,1] != 0][-1]
cat("Lasso筛选变量：",lasso_vars,"\n")
# 计算risk score
score_train <- predict(cv_lasso, newx = as.matrix(x_train[,lasso_vars,drop=F]), s="lambda.min", type="response")
score_test  <- predict(cv_lasso, newx = as.matrix(x_test[,lasso_vars,drop=F]), s="lambda.min", type="response")
roc_lasso_train <- roc(y_train, as.vector(score_train))
roc_lasso_test  <- roc(y_test, as.vector(score_test))
ggsave("A1_LASSO_train_ROC.pdf", ggroc_plot(roc_lasso_train,"LASSO Train"))
ggsave("A1_LASSO_test_ROC.pdf", ggroc_plot(roc_lasso_test,"LASSO Test"))

## A2 决策树 rpart
cat("\n==== RPART Tree ====\n")
tree_fit <- rpart(label ~ ., data = bind_cols(y_train, x_train), method="class")
prob_train <- predict(tree_fit, x_train, type="prob")[,2]
prob_test  <- predict(tree_fit, x_test, type="prob")[,2]
roc_tree_train <- roc(y_train, prob_train)
roc_tree_test  <- roc(y_test, prob_test)

## A3 随机森林 RF
cat("\n==== Random Forest ====\n")
rf_fit <- randomForest(x = x_train, y = y_train, ntree=500, importance=T)
prob_train_rf <- predict(rf_fit, x_train, type="prob")[,2]
prob_test_rf  <- predict(rf_fit, x_test, type="prob")[,2]
roc_rf_train <- roc(y_train, prob_train_rf)
roc_rf_test  <- roc(y_test, prob_test_rf)
imp_df <- importance(rf_fit) %>% as.data.frame() %>% rownames_to_column("var") %>% arrange(-MeanDecreaseGini)
p_imp <- ggplot(imp_df[1:10,], aes(x=reorder(var,MeanDecreaseGini), y=MeanDecreaseGini))+
  geom_col(fill="#3182bd")+coord_flip()+labs(x="")+theme_bw()
ggsave("A3_RF_top10_importance.pdf",p_imp)

## A4 朴素贝叶斯 naiveBayes
cat("\n==== Naive Bayes ====\n")
nb_fit <- naiveBayes(x_train, y_train)
prob_train_nb <- predict(nb_fit, x_train, type="raw")[,2]
prob_test_nb  <- predict(nb_fit, x_test, type="raw")[,2]
roc_nb_train <- roc(y_train, prob_train_nb)
roc_nb_test  <- roc(y_test, prob_test_nb)

## A5 SVM 高斯核（radial）
cat("\n==== SVM Radial ====\n")
svm_fit <- svm(x_train, y_train, probability = T, kernel="radial")
prob_train_svm <- attr(predict(svm_fit, x_train, probability=T),"probabilities")[,"1"]
prob_test_svm  <- attr(predict(svm_fit, x_test, probability=T),"probabilities")[,"1"]
roc_svm_train <- roc(y_train, prob_train_svm)
roc_svm_test  <- roc(y_test, prob_test_svm)

## A6 XGBoost二分类
cat("\n==== XGBoost Binary ====\n")
dtrain <- xgb.DMatrix(as.matrix(x_train), label = as.numeric(as.character(y_train)))
dtest  <- xgb.DMatrix(as.matrix(x_test),  label = as.numeric(as.character(y_test)))
params_bin <- list(objective="binary:logistic", eval_metric="auc", eta=0.1, max_depth=3)
xgb_bin <- xgb.train(params_bin, dtrain, nrounds=200, watchlist = list(val=dtest), verbose=0, early_stopping_rounds=30)
prob_train_xgb <- predict(xgb_bin, dtrain)
prob_test_xgb  <- predict(xgb_bin, dtest)
roc_xgb_train <- roc(y_train, prob_train_xgb)
roc_xgb_test  <- roc(y_test, prob_test_xgb)

## A7 KNN（caret调参）
cat("\n==== KNN ====\n")
ctrl <- trainControl(method="cv",number=10,summaryFunction=twoClassSummary,classProbs=T)
knn_grid <- expand.grid(k=seq(2,20,by=1))
knn_fit <- train(x=x_train, y=y_train, method="knn", trControl=ctrl, tuneGrid=knn_grid, metric="ROC")
prob_train_knn <- predict(knn_fit, x_train, type="prob")[,2]
prob_test_knn  <- predict(knn_fit, x_test, type="prob")[,2]
roc_knn_train <- roc(y_train, prob_train_knn)
roc_knn_test  <- roc(y_test, prob_test_knn)

# ======================================================
# 模块B：生存预后模型（time + status）
# ======================================================
form_feat <- paste(keep_feat, collapse = "+")
surv_form <- as.formula(paste0("Surv(time,status) ~ ", form_feat))

## B1 Cox-LASSO
cat("\n==== Cox LASSO ====\n")
x_surv_train <- as.matrix(train_dat[,keep_feat])
y_surv_train <- Surv(train_dat$time, train_dat$status)
cv_cox <- cv.glmnet(x_surv_train, y_surv_train, family="cox", nfolds=10, type.measure="deviance")
cox_vars <- rownames(coef(cv_cox, s=cv_cox$lambda.min))[coef(cv_cox, s=cv_cox$lambda.min)[,1]!=0][-1]
score_surv_train <- predict(cv_cox, newx = as.matrix(train_dat[,cox_vars,drop=F]), s="lambda.min")
score_surv_test  <- predict(cv_cox, newx = as.matrix(test_dat[,cox_vars,drop=F]), s="lambda.min")
roc_cox_train <- timeROC(T=train_dat$time, delta=train_dat$status, marker=score_surv_train, cause=1, times=roc_times)
roc_cox_test  <- timeROC(T=test_dat$time,  delta=test_dat$status,  marker=score_surv_test,  cause=1, times=roc_times)
pdf("B1_CoxLasso_timeROC.pdf", width=7, height=6)
plot_timeROC(roc_cox_train, "Cox-Lasso Train")
plot_timeROC(roc_cox_test, "Cox-Lasso Test")
dev.off()

## B2 RSF 随机生存森林
cat("\n==== RSF ====\n")
rsf_fit <- rfsrc(surv_form, data=train_dat, ntree=800, importance=T, seed=123)
rsf_score_train <- rsf_fit$predicted
rsf_score_test  <- predict(rsf_fit, newdata = test_dat)$predicted
roc_rsf_train <- timeROC(T=train_dat$time, delta=train_dat$status, marker=rsf_score_train, cause=1, times=roc_times)
roc_rsf_test  <- timeROC(T=test_dat$time,  delta=test_dat$status,  marker=rsf_score_test,  cause=1, times=roc_times)
imp_rsf <- as.data.frame(rsf_fit$importance) %>% rownames_to_column("var") %>% arrange(-V1)
p_rsf_imp <- ggplot(imp_rsf[1:10,], aes(x=reorder(var,V1),y=V1))+geom_col(fill="#238b45")+coord_flip()+labs(x="")+theme_bw()
ggsave("B2_RSF_importance.pdf",p_rsf_imp)

## B3 GBM-Cox
cat("\n==== GBM Cox ====\n")
gbm_fit <- gbm(surv_form, distribution="coxph", data=train_dat, n.trees=2000, shrinkage=0.005, interaction.depth=2, cv.folds=5)
best_iter <- gbm.perf(gbm_fit, plot.it=F, method="cv")
gbm_score_train <- predict(gbm_fit, train_dat, n.trees = best_iter)
gbm_score_test  <- predict(gbm_fit, test_dat,  n.trees = best_iter)
roc_gbm_train <- timeROC(T=train_dat$time, delta=train_dat$status, marker=gbm_score_train, cause=1, times=roc_times)
roc_gbm_test  <- timeROC(T=test_dat$time,  delta=test_dat$status,  marker=gbm_score_test,  cause=1, times=roc_times)

## B4 Surv-XGBoost
cat("\n==== Surv XGBoost ====\n")
# Cox survival xgboost标签编码：status=1→time，status=0→-time
label_surv_train <- ifelse(train_dat$status==1, train_dat$time, -train_dat$time)
label_surv_test  <- ifelse(test_dat$status==1,  test_dat$status==1, -test_dat$time)
dtrain_surv <- xgb.DMatrix(as.matrix(train_dat[,keep_feat]), label = label_surv_train)
dtest_surv  <- xgb.DMatrix(as.matrix(test_dat[,keep_feat]),  label = label_surv_test)
param_surv <- list(objective="survival:cox", eval_metric="cox-nloglik", eta=0.05, max_depth=3)
xgb_surv <- xgb.train(param_surv, dtrain_surv, nrounds=300, verbose=0, early_stopping_rounds=30, watchlist=list(val=dtest_surv))
xgb_surv_score_train <- predict(xgb_surv, dtrain_surv)
xgb_surv_score_test  <- predict(xgb_surv, dtest_surv)
roc_xgbsurv_train <- timeROC(T=train_dat$time, delta=train_dat$status, marker=xgb_surv_score_train, cause=1, times=roc_times)
roc_xgbsurv_test  <- timeROC(T=test_dat$time,  delta=test_dat$status,  marker=xgb_surv_score_test,  cause=1, times=roc_times)
# SHAP
shp <- shapviz(xgb_surv, X_pred = as.matrix(train_dat[sample(nrow(train_dat), 80), keep_feat]), X = train_dat[sample(nrow(train_dat), 80), keep_feat])
p_shap_bar <- sv_importance(shp, kind="bar")+theme_bw()
p_shap_bee <- sv_importance(shp, kind="beeswarm")+theme_bw()
ggsave("B4_SurvXGB_SHAP_bar.pdf",p_shap_bar)
ggsave("B4_SurvXGB_SHAP_beeswarm.pdf",p_shap_bee)

## B5 survivalSVM
cat("\n==== Survival SVM ====\n")
svm_surv_fit <- survivalsvm(surv_form, data = train_dat, gamma.mu=0.1, type="vanbelle1", kernel="rbf_kernel", diff.meth="makediff1")
svm_surv_score_train <- -predict(svm_surv_fit, train_dat, type="risk")$predicted
svm_surv_score_test  <- -predict(svm_surv_fit, test_dat,  type="risk")$predicted
roc_svmsurv_train <- timeROC(T=train_dat$time, delta=train_dat$status, marker=svm_surv_score_train, cause=1, times=roc_times)
roc_svmsurv_test  <- timeROC(T=test_dat$time,  delta=test_dat$status,  marker=svm_surv_score_test,  cause=1, times=roc_times)

# ======================================================
# 模块C：H2O AutoML & 深度学习
# ======================================================
h2o.init(nthreads = -1)
dat_h2o <- dat_reduce %>% mutate(label = factor(label))
h2o_frame <- as.h2o(dat_h2o)
splits <- h2o.splitFrame(h2o_frame, ratios = train_ratio, seed=123)
train_h2o <- splits[[1]]
test_h2o  <- splits[[2]]
y_h2o <- "label"
x_h2o <- setdiff(colnames(dat_h2o), c("ID","time","status","label"))
aml <- h2o.automl(y=y_h2o, x=x_h2o, training_frame = train_h2o, max_models = 10, seed=123)
leader <- aml@leader
pred_h2o <- h2o.predict(leader, test_h2o)
auc_h2o <- h2o.auc(h2o.performance(leader, newdata = test_h2o))
cat("H2O AutoML leader AUC",auc_h2o,"\n")
h2o.varimp_plot(leader)
h2o.shutdown(prompt=F)

# ======================================================
# 模块D mlr3proba 生存模型基准测试（C-index / RCL / D-calibration）
# ======================================================
task_surv <- as_task_surv(dat_reduce, time="time", event="status", id="rad-gene-surv")
rsmp_cv <- rsmp("cv", folds=5)
# 学习器集
learners <- lrns(c("surv.coxph","surv.rfsrc","surv.gbm","surv.xgboost"))
bm_design <- benchmark_grid(task_surv, learners, rsmp_cv)
bmr <- benchmark(bm_design, store_models = F)
msr_set <- msrs(c("surv.cindex","surv.rcll","surv.dcalib"))
res_bm <- bmr$aggregate(msr_set)
print(res_bm[, .(learner_id, surv.cindex, surv.rcll, surv.dcalib)])
p_cindex <- autoplot(bmr, measure = msr("surv.cindex"))+theme_bw()
ggsave("D_mlr3_cindex_box.pdf",p_cindex)

# ======================================================
# 输出汇总表：所有模型AUC/Cindex汇总（你后续直接放到table）
# ======================================================
res_sum <- tibble(
  model = c("Lasso","RF","SVM","XGBoost","RSF","GBM","SurvXGB","SurvSVM"),
  train_AUC = c(roc_lasso_train$auc, roc_rf_train$auc, roc_svm_train$auc, roc_xgb_train$auc,
                roc_rsf_train$AUC[2], roc_gbm_train$AUC[2], roc_xgbsurv_train$AUC[2], roc_svmsurv_train$AUC[2]),
  test_AUC  = c(roc_lasso_test$auc,  roc_rf_test$auc,  roc_svm_test$auc,  roc_xgb_test$auc,
                roc_rsf_test$AUC[2],  roc_gbm_test$AUC[2],  roc_xgbsurv_test$AUC[2],  roc_svmsurv_test$AUC[2])
)
write.csv(res_sum, "99_model_summary.csv", row.names=F)

cat("\n====全部脚本运行结束，结果输出到当前工作目录====\n")
