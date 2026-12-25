#====================================================================
# 统一配置 【全局参数，只在这里改】
#====================================================================
rm(list = ls())
set.seed(123)
options(scipen = 999)
theme_set(ggplot2::theme_minimal(base_size = 12))

# 路径
PATH_TRAIN = "C:/Users/PC/Desktop/R.csv"
PATH_EXTERNAL = "C:/Users/PC/Desktop/data2.csv"
# 评估时间点（月：1y,3y,5y）
T_EVAL = c(12, 36, 60)
# 是否运行SVM（极易报错，默认F）
RUN_SVM = FALSE
# 并行设置
library(future)
plan(multisession, workers = max(1, availableCores()-2))

# 加载包
pkgs = c(
  "survival","glmnet","timeROC","ggplot2","dplyr","tidyr",
  "mlr3","mlr3proba","mlr3tuning","mlr3learners","mlr3extralearners","mlr3viz",
  "aorsf","dbarts","BART","xgboost","gbm","randomForestSRC","ggRandomForests",
  "survivalsvm","shapviz","caret","DescTools","ggpubr","gridExtra","iml","DALEXtra"
)
for(p in pkgs) if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
invisible(lapply(pkgs, library, character.only = TRUE))

#====================================================================
# 通用工具函数（所有模型共用，保证口径一致）
#====================================================================
#' 数据读入+清洗
read_surv_data = function(path){
  df = read.csv(path, header=T, check.names=F)
  req = c("time","status")
  if(!all(req %in% colnames(df))) stop("必须包含 time, status")
  df = df %>% rename_with(~make.names(.))
  # 中位数填充缺失（连续变量）
  num_cols = setdiff(colnames(df), c("time","status"))
  for(v in num_cols){
    if(any(is.na(df[[v]]))){
      medv = median(df[[v]], na.rm=T)
      df[[v]][is.na(df[[v]])] = medv
    }
  }
  # 剔除零方差特征
  zero_var = num_cols[sapply(df[,num_cols,drop=F], function(x) var(x,na.rm=T)<1e-8)]
  if(length(zero_var)>0) df = df[,!colnames(df) %in% zero_var]
  df
}

#' 分层划分：70%训练，30%内部测试
split_strat = function(df){
  idx_event = which(df$status==1)
  idx_cens = which(df$status==0)
  tr_event = sample(idx_event, size=round(0.7*length(idx_event)))
  tr_cens  = sample(idx_cens,  size=round(0.7*length(idx_cens)))
  tr = c(tr_event, tr_cens)
  list(train = df[tr,], test_internal = df[-tr,])
}

#' 统一评估函数：输入riskscore，输出Cindex + UnoAUC + Brier
eval_surv_metrics = function(risk, time, status, times = T_EVAL){
  s = Surv(time, status)
  ci = concordance(s ~ risk)$concordance
  roc = timeROC(T=time, delta=status, marker=risk, cause=1, times=times, iid=TRUE)
  aucs = roc$AUC
  # Brier (mlr3 uno brier)
  df_ = data.frame(time=time, status=status, risk=risk)
  task_ = as_task_surv(df_, time="time", event="status")
  pred_ = PredictionSurv$new(task_, row_ids = 1:nrow(df_), crank = risk)
  brier = sapply(times, function(t) msr("surv.brier", times=t)$score(pred_))
  tibble(
    Cindex = ci,
    AUC1y = aucs[1],
    AUC3y = aucs[2],
    AUC5y = aucs[3],
    Brier1y = brier[1],
    Brier3y = brier[2],
    Brier5y = brier[3]
  )
}

#' KM分层绘图（中位风险截断）
plot_km = function(risk, time, status, title=""){
  cut = median(risk)
  g = ifelse(risk>cut, "High risk","Low risk")
  km = survfit(Surv(time,status)~g)
  ggsurvplot(km, data=data.frame(time,status,g), pval=T, conf.int=T,
             legend.labs=c("Low risk","High risk"),
             palette=c("#2E9FDF","#FC4E07"),
             title=title, ggtheme=theme_minimal())
}

#' 时间依赖ROC绘图
plot_tdroc = function(roc_obj, title=""){
  df = rbind(
    data.frame(FP=roc_obj$FP[,1], TP=roc_obj$TP[,1], Time="1y"),
    data.frame(FP=roc_obj$FP[,2], TP=roc_obj$TP[,2], Time="3y"),
    data.frame(FP=roc_obj$FP[,3], TP=roc_obj$TP[,3], Time="5y")
  )
  auc_lab = paste0(c("1y:","3y:","5y:"), round(roc_obj$AUC,3))
  ggplot(df, aes(x=FP, y=TP, color=Time)) +
    geom_line(lwd=1) + geom_abline(slope=1, intercept=0, lty=2) +
    labs(x="FPR",y="TPR",title=title, color="AUC") +
    scale_color_manual(values=c("red","blue","green"), labels=auc_lab) +
    theme_minimal()
}

#====================================================================
# 读入数据，一次性划分，所有模型共用同一套划分【关键！可比】
#====================================================================
raw = read_surv_data(PATH_TRAIN)
spl = split_strat(raw)
train_df = spl$train
intest_df = spl$test_internal
ext_df = read_surv_data(PATH_EXTERNAL)

# 统一构造mlr3任务（后面mlr3模型直接复用）
task_tr = as_task_surv(train_df, time="time", event="status", id="Train")
task_int = as_task_surv(intest_df, time="time", event="status", id="InternalTest")
task_ext = as_task_surv(ext_df, time="time", event="status", id="External")

# 指标集（mlr3统一）
ms_set = list(
  msr("surv.cindex", id="Cindex"),
  msr("surv.uno_auc", times=T_EVAL[1], id="AUC1y"),
  msr("surv.uno_auc", times=T_EVAL[2], id="AUC3y"),
  msr("surv.uno_auc", times=T_EVAL[3], id="AUC5y"),
  msr("surv.brier", times=T_EVAL[1], id="Brier1y"),
  msr("surv.brier", times=T_EVAL[2], id="Brier3y"),
  msr("surv.brier", times=T_EVAL[3], id="Brier5y")
)
cv5 = rsmp("cv", folds=5, stratify=TRUE)

# 存放所有模型结果的容器
res_list = list()

#====================================================================
# 1. LASSO-Cox (glmnet)
#====================================================================
cat("\n===== 1. LASSO Cox =====\n")
xtr = as.matrix(train_df[, setdiff(colnames(train_df), c("time","status"))])
ytr = Surv(train_df$time, train_df$status)
cvfit = cv.glmnet(xtr, ytr, family="cox", alpha=1, nfolds=5, type.measure="C")
lam = cvfit$lambda.min
coef_final = coef(cvfit, s=lam)
sel_vars = names(which(coef_final[,1]!=0))
cat("Selected vars: ", sel_vars,"\n")

# 预测风险
risk_tr = predict(cvfit, newx=xtr, s=lam, type="link")
risk_int = predict(cvfit, newx=as.matrix(intest_df[,colnames(xtr)]), s=lam, type="link")
risk_ext = predict(cvfit, newx=as.matrix(ext_df[,colnames(xtr)]), s=lam, type="link")

res_list[["LASSO"]] = bind_rows(
  eval_surv_metrics(risk_tr, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(risk_int, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(risk_ext, ext_df$time, ext_df$status) %>% mutate(Set="External")
)
plot_km(risk_tr, train_df$time, train_df$status, "LASSO Cox KM (Train)")
roc_lasso = timeROC(T=intest_df$time, delta=intest_df$status, marker=risk_int, cause=1, times=T_EVAL, iid=T)
plot_tdroc(roc_lasso, "LASSO Cox Internal Test ROC")

#====================================================================
# 2. ElasticNet (glmnet alpha调优)
#====================================================================
cat("\n===== 2. ElasticNet Cox =====\n")
lrn_enet = lrn("surv.glmnet",
               alpha = to_tune(0,1),
               lambda = to_tune(p_dbl(1e-4, 1, logscale=T)),
               standardize=T, maxit=10000, family="cox")
at_enet = auto_tuner(tnr("mbo"), lrn_enet, cv5, msr("surv.cindex"), term_evals=30, store_models=T)
at_enet$train(task_tr)
best_enet = at_enet$tuning_result$learner_param_vals[[1]]
mod_enet = lrn("surv.glmnet", param_set=best_enet)$train(task_tr)

pred_tr_enet = mod_enet$predict(task_tr)
pred_int_enet = mod_enet$predict(task_int)
pred_ext_enet = mod_enet$predict(task_ext)

res_list[["ElasticNet"]] = bind_rows(
  pred_tr_enet$score() %>% eval_surv_metrics(train_df$time, train_df$status) %>% mutate(Set="Train"),
  pred_int_enet$score() %>% eval_surv_metrics(intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  pred_ext_enet$score() %>% eval_surv_metrics(ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
# 3. AORSF
#====================================================================
cat("\n===== 3. AORSF =====\n")
lrn_aorsf = lrn("surv.aorsf",
                mtry = to_tune(2,20), n_tree=to_tune(100,500),
                leaf_min_obs=to_tune(5,20), split_min_obs=to_tune(10,30),
                sample_fraction=to_tune(0.5,0.8), control_type=to_tune(c("fast","cph")),
                importance="permute", split_rule="logrank", oobag_pred_type="surv")
at_aorsf = auto_tuner(tnr("random_search"), lrn_aorsf, cv5, msr("surv.cindex"), term_evals=30, store_models=T)
at_aorsf$train(task_tr)
mod_aorsf = lrn("surv.aorsf", param_set=at_aorsf$tuning_result$learner_param_vals[[1]])$train(task_tr)

p_tr_a = mod_aorsf$predict(task_tr)
p_in_a = mod_aorsf$predict(task_int)
p_ex_a = mod_aorsf$predict(task_ext)

res_list[["AORSF"]] = bind_rows(
  eval_surv_metrics(p_tr_a$crank, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(p_in_a$crank, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(p_ex_a$crank, ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
# 4. BART surv.bart
#====================================================================
cat("\n===== 4. BART =====\n")
lrn_bart = lrn("surv.bart",
               ntree=to_tune(50,200), k=to_tune(1,3), power=to_tune(1,2), base=to_tune(0.8,0.95),
               ndpost=1000L, nskip=100L, keepevery=1L, printevery=1000L)
at_bart = auto_tuner(tnr("random_search"), lrn_bart, cv5, msr("surv.cindex"), term_evals=20, store_models=T)
at_bart$train(task_tr)
mod_bart = lrn("surv.bart", param_set=at_bart$tuning_result$learner_param_vals[[1]])$train(task_tr)

p_tr_b = mod_bart$predict(task_tr)
p_in_b = mod_bart$predict(task_int)
p_ex_b = mod_bart$predict(task_ext)

res_list[["BART"]] = bind_rows(
  eval_surv_metrics(p_tr_b$crank, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(p_in_b$crank, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(p_ex_b$crank, ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
# 5. DeepSurv
#====================================================================
cat("\n===== 5. DeepSurv =====\n")
pipe_ds = po("scale") %>>% lrn("surv.deepsurv",
                               num_nodes = to_tune(list(c(32),c(64),c(32,32),c(64,32))),
                               dropout=to_tune(0.1,0.5), batch_norm=to_tune(c(T,F)),
                               epochs=to_tune(50,200), batch_size=to_tune(32,128), lr=to_tune(1e-4,1e-2),
                               weight_decay=to_tune(1e-6,1e-3), early_stopping=T, patience=15L, optimizer="adam",
                               device=ifelse(gpu_available(),"cuda","cpu"), verbose=F)
lrn_ds = as_learner(pipe_ds)
at_ds = auto_tuner(tnr("mbo"), lrn_ds, cv5, msr("surv.cindex"), term_evals=30, store_models=T)
at_ds$train(task_tr)
mod_ds = as_learner(pipe_ds)
mod_ds$param_set$values = at_ds$tuning_result$learner_param_vals[[1]]
mod_ds$train(task_tr)

p_tr_ds = mod_ds$predict(task_tr)
p_in_ds = mod_ds$predict(task_int)
p_ex_ds = mod_ds$predict(task_ext)

res_list[["DeepSurv"]] = bind_rows(
  eval_surv_metrics(p_tr_ds$crank, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(p_in_ds$crank, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(p_ex_ds$crank, ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
# 6. DeepHit（修复：不再手动离散time！mlr3 surv.deephit原生支持连续时间）
#====================================================================
cat("\n===== 6. DeepHit =====\n")
lrn_dh = lrn("surv.deephit",
             num_nodes=to_tune(list(c(32,32),c(64,64),c(128,64))),
             dropout=to_tune(0.1,0.5), batch_norm=to_tune(c(T,F)),
             epochs=to_tune(50,150), batch_size=to_tune(32,256), learning_rate=to_tune(1e-4,1e-2),
             alpha=to_tune(0.1,0.5), sigma=to_tune(0.1,0.5),
             early_stopping=T, patience=10L, optimizer="adam", device="cpu", verbose=F)
at_dh = auto_tuner(tnr("mbo"), lrn_dh, cv5, msr("surv.cindex"), term_evals=30, store_models=T)
at_dh$train(task_tr)
mod_dh = lrn("surv.deephit", param_set=at_dh$tuning_result$learner_param_vals[[1]])$train(task_tr)

p_tr_dh = mod_dh$predict(task_tr)
p_in_dh = mod_dh$predict(task_int)
p_ex_dh = mod_dh$predict(task_ext)

res_list[["DeepHit"]] = bind_rows(
  eval_surv_metrics(p_tr_dh$crank, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(p_in_dh$crank, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(p_ex_dh$crank, ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
# 7. DNNSurv
#====================================================================
cat("\n===== 7. DNNSurv =====\n")
pipe_dnn = po("encode",method="treatment") %>>% po("scale") %>>%
  lrn("surv.dnnsurv",
      layers=to_tune(list(c(64,64,32),c(128,64),c(256,128,64),c(32,16))),
      dropout=to_tune(0.1,0.5), activation=to_tune(c("relu","tanh")),
      epochs=to_tune(50,300), batch_size=to_tune(c(16,32,64,128)),
      learning_rate=to_tune(1e-4,1e-2,logscale=T), loss=to_tune(c("cox","mtlr")),
      early_stop=T, patience=20L, optimizer="adam",
      device=ifelse(gpu_available(),"gpu","cpu"), verbose=F, seed=123)
lrn_dnn = as_learner(pipe_dnn)
at_dnn = auto_tuner(tnr("mbo"), lrn_dnn, cv5, msr("surv.cindex"), term_evals=30, store_models=T)
at_dnn$train(task_tr)
mod_dnn = as_learner(pipe_dnn)
mod_dnn$param_set$values = at_dnn$tuning_result$learner_param_vals[[1]]
mod_dnn$train(task_tr)

p_tr_dnn = mod_dnn$predict(task_tr)
p_in_dnn = mod_dnn$predict(task_int)
p_ex_dnn = mod_dnn$predict(task_ext)

res_list[["DNNSurv"]] = bind_rows(
  eval_surv_metrics(p_tr_dnn$crank, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(p_in_dnn$crank, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(p_ex_dnn$crank, ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
# 8. RSF randomForestSRC
#====================================================================
cat("\n===== 8. RSF =====\n")
grid_rsf = expand.grid(ntree=c(500,1000), mtry=c(3,6,9), nodesize=c(3,5,10))
best_rsf = NULL
best_c_rsf = 0
for(i in 1:nrow(grid_rsf)){
  m = rfsrc(Surv(time,status)~., data=train_df,
            ntree=grid_rsf$ntree[i], mtry=grid_rsf$mtry[i], nodesize=grid_rsf$nodesize[i],
            splitrule="logrank", importance=T, seed=123)
  cval = concordance(Surv(train_df$time,train_df$status) ~ m$predicted)$concordance
  if(cval>best_c_rsf){best_c_rsf=cval; best_rsf=grid_rsf[i,]}
}
mod_rsf = rfsrc(Surv(time,status)~., train_df,
                ntree=best_rsf$ntree, mtry=best_rsf$mtry, nodesize=best_rsf$nodesize,
                splitrule="logrank", importance=T, seed=123)
risk_tr_rsf = mod_rsf$predicted
risk_int_rsf = predict(mod_rsf, newdata=intest_df)$predicted
risk_ext_rsf = predict(mod_rsf, newdata=ext_df)$predicted

res_list[["RSF"]] = bind_rows(
  eval_surv_metrics(risk_tr_rsf, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(risk_int_rsf, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(risk_ext_rsf, ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
# 9. GBM Cox (gbm包)
#====================================================================
cat("\n===== 9. GBM Cox =====\n")
grid_gbm = expand.grid(n.trees=c(1000,2000), shrinkage=c(0.005,0.01), interaction.depth=c(2,3), n.minobsinnode=c(5,10))
best_gbm = NULL; best_c_gbm=0
for(i in 1:nrow(grid_gbm)){
  m = gbm(Surv(time,status)~., data=train_df, distribution="coxph",
          n.trees=grid_gbm$n.trees[i], shrinkage=grid_gbm$shrinkage[i],
          interaction.depth=grid_gbm$interaction.depth[i], n.minobsinnode=grid_gbm$n.minobsinnode[i],
          cv.folds=5, verbose=F)
  bestiter = gbm.perf(m, plot.it=F, method="cv")
  pred_g = predict(m, train_df, n.trees=bestiter)
  cval = concordance(Surv(train_df$time,train_df$status) ~ pred_g)$concordance
  if(cval>best_c_gbm){best_c_gbm=cval; best_gbm=grid_gbm[i,]; best_gbm$iter=bestiter}
}
mod_gbm = gbm(Surv(time,status)~., train_df, distribution="coxph",
              n.trees=best_gbm$n.trees, shrinkage=best_gbm$shrinkage,
              interaction.depth=best_gbm$interaction.depth, n.minobsinnode=best_gbm$n.minobsinnode,
              cv.folds=5, verbose=F)
bi_gbm = gbm.perf(mod_gbm, plot.it=F, method="cv")
risk_tr_gbm = predict(mod_gbm, train_df, n.trees=bi_gbm)
risk_int_gbm = predict(mod_gbm, intest_df, n.trees=bi_gbm)
risk_ext_gbm = predict(mod_gbm, ext_df, n.trees=bi_gbm)

res_list[["GBM"]] = bind_rows(
  eval_surv_metrics(risk_tr_gbm, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(risk_int_gbm, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(risk_ext_gbm, ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
#10. XGBoost Cox
#====================================================================
cat("\n=====10. XGBoost Cox =====\n")
xtr_xgb = as.matrix(train_df[, setdiff(colnames(train_df),c("time","status"))])
label_xgb = ifelse(train_df$status==1, train_df$time, -train_df$time)
dtrain = xgb.DMatrix(xtr_xgb, label=label_xgb)
grid_xgb = expand.grid(eta=c(0.01,0.05,0.1), max_depth=c(3,5), subsample=c(0.7,0.8), colsample_bytree=c(0.7,0.8))
best_xgb = NULL; best_nll = Inf
for(i in 1:nrow(grid_xgb)){
  cv = xgb.cv(params = c(list(objective="survival:cox", eval_metric="cox-nloglik"), grid_xgb[i,]),
              data=dtrain, nrounds=200, nfold=5, early_stopping_rounds=10, verbose=0)
  if(min(cv$evaluation_log$test_cox_nloglik_mean) < best_nll){
    best_nll = min(cv$evaluation_log$test_cox_nloglik_mean)
    best_xgb = grid_xgb[i,]
    best_xgb$iter = cv$best_iteration
  }
}
mod_xgb = xgb.train(params=c(list(objective="survival:cox", eval_metric="cox-nloglik"), best_xgb),
                    data=dtrain, nrounds=best_xgb$iter, verbose=0)
risk_tr_xgb = predict(mod_xgb, dtrain)
risk_int_xgb = predict(mod_xgb, xgb.DMatrix(as.matrix(intest_df[,colnames(xtr_xgb)])))
risk_ext_xgb = predict(mod_xgb, xgb.DMatrix(as.matrix(ext_df[,colnames(xtr_xgb)])))

res_list[["XGBoost"]] = bind_rows(
  eval_surv_metrics(risk_tr_xgb, train_df$time, train_df$status) %>% mutate(Set="Train"),
  eval_surv_metrics(risk_int_xgb, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
  eval_surv_metrics(risk_ext_xgb, ext_df$time, ext_df$status) %>% mutate(Set="External")
)

#====================================================================
#11. SVM-surv（开关控制，默认关闭）
#====================================================================
if(RUN_SVM){
  cat("\n=====11. SurvSVM =====\n")
  tune_svm = expand.grid(gamma=c(0.01,0.1,1), mu=c(0.01,0.1,1))
  best_svm=NULL; best_c_svm=0
  for(i in 1:nrow(tune_svm)){
    m = tryCatch(survivalsvm(Surv(time,status)~., data=train_df, gamma.mu=c(tune_svm$gamma[i], tune_svm$mu[i]),
                             type="vanbelle1", kernel="rbf_kernel", diff.meth="makediff1", opt.meth="quadprog"), error=function(e)NULL)
    if(is.null(m)) next
    pred_s = predict(m, train_df)$predicted
    cval = concordance(Surv(train_df$time,train_df$status) ~ pred_s)$concordance
    if(cval>best_c_svm){best_c_svm=cval; best_svm=tune_svm[i,]}
  }
  mod_svm = survivalsvm(Surv(time,status)~., train_df, gamma.mu=c(best_svm$gamma, best_svm$mu),
                        type="vanbelle1", kernel="rbf_kernel", diff.meth="makediff1", opt.meth="quadprog")
  risk_tr_svm = predict(mod_svm, train_df)$predicted
  risk_int_svm = predict(mod_svm, intest_df)$predicted
  risk_ext_svm = predict(mod_svm, ext_df)$predicted
  res_list[["SVM"]] = bind_rows(
    eval_surv_metrics(risk_tr_svm, train_df$time, train_df$status) %>% mutate(Set="Train"),
    eval_surv_metrics(risk_int_svm, intest_df$time, intest_df$status) %>% mutate(Set="InternalTest"),
    eval_surv_metrics(risk_ext_svm, ext_df$time, ext_df$status) %>% mutate(Set="External")
  )
}

#====================================================================
# 汇总所有模型结果【你论文直接用的总表】
#====================================================================
all_res = bind_rows(res_list, .id="Model")
write.csv(all_res, "model_performance_summary.csv", row.names=F)
cat("\n===== 全部模型汇总结果 =====\n")
print(all_res, digits=3)

# 绘图：外部验证集Cindex对比图（附图首选）
p_sum = all_res %>% filter(Set=="External") %>%
  ggplot(aes(x=reorder(Model, Cindex), y=Cindex)) +
  geom_col(fill="#3498db") +
  geom_text(aes(label=sprintf("%.3f",Cindex)), hjust=-0.05) +
  coord_flip() + ylim(0.5,1) +
  labs(x="Model", y="C-index (External Validation)", title="Model comparison") +
  theme_minimal()
print(p_sum)
ggsave("model_cindex_external.png", p_sum, width=8, height=6, dpi=300)
