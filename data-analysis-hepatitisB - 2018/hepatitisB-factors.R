library(openxlsx)
library(ggplot2)
library(dplyr)
library(spdep)
library(geosphere)
library(INLA)
library(methods)
library(car)
library(MatrixModels)
# library(maptools)  # 包含用于读入地图底图的函数
library(forecast)
library(inlatools)
library(lubridate)
library(gridExtra)
library(raster)
library(tmap)
library(sf)
library(mapview)
library(gtools)
library(tidyverse)
library(SpatialEpi)
library(igraph)
library(mgcv) 
###========================STBBIs-factors====================================================================
setwd(Sys.getenv("STBBI_DATA_DIR", unset = "."))
hepatitisB <- read.xlsx("hepatitisB-factors(2010-2018).xlsx", sheet = "Sheet1")

##==========插值（填补缺失值）
summary(hepatitisB$`PTHE/THE`)  #查看Sewage数据结构
ks.test(hepatitisB$`PTHE/THE`,"pnorm")  #p-value < 2.2e-16 < 0.05，不服从正态分布，因此采用中位数插值法
# 中位数填补
hepatitisB$"PTHE/THE"[is.na(hepatitisB$"PTHE/THE")] <- median(hepatitisB$"PTHE/THE", na.rm = TRUE)

nyears <- length(unique(hepatitisB$Year))  # 2010-2020年共11年数据，nyears=11
provineE <- rep(unique(hepatitisB$Region),each = nyears) # 重复每个省的名称nyears=11次
nprovince <- length(unique(hepatitisB$Region)) # 共31个省份，nprovince=31
yearsE <- rep(unique(hepatitisB$Year),times = nprovince) # 记录每个年份，并且重复记录nprovince=31次
dE <- data.frame(Region = provineE, Year = yearsE)
d2 <- merge(hepatitisB,dE,by=c("Region","Year"))
dw <- reshape(d2, timevar = "Year",idvar = "Region",direction = "wide") # 长数据转变为宽数据

E2 <- expected(population = d2$Population,cases = d2$Hepatitis.B,n.strata = 1) # 计算每个地区的病例数的期望值expected.cases；n.strata = 1,定义只有一个层次
d2$idarea <- as.numeric(as.factor(d2$Region))
d2$idarea1 <- d2$idarea
d2$idtime <- 1 + d2$Year - min(d2$Year)
d2$idtime1<-d2$idtime
d2$idtime2<-d2$idtime
d2$idtimeyear<-as.numeric(as.factor(paste(d2$Region, d2$Year, sep = ".")))

###邻接矩阵
# Resolve relative map paths from the working directory selected above.
x = st_read(Sys.getenv("STBBI_MAP_FILE", unset = "bou2_4p.shp"), quiet = TRUE)
# b <- poly2nb(x,queen = TRUE,row.names = x$省)
# nb2INLA("x.adj", nb)
# 
# g <- inla.read.graph(filename="x.adj")
# x.adj <- paste(getwd(), "x.adj", sep ="/")
# inla.debug.graph("x.adj")


x_sp <- as(x, "Spatial")
nb_list <- poly2nb(x_sp, queen = TRUE)
zero_idx <- which(card(nb_list) == 0) # 找出0邻居的省份索引

if (length(zero_idx) > 0) {
  cat("发现", length(zero_idx), "个孤岛，正在自动修复...\n")
  
  # 计算所有省份中心点的坐标，用来算距离
  coords <- coordinates(x_sp)
  dists <- as.matrix(dist(coords))
  
  for (i in zero_idx) {
    # 找到距离这个孤岛最近的省份
    nearest_idx <- which.min(dists[i, -i])
    # 调整索引（因为排除了自己）
    if(nearest_idx >= i) nearest_idx <- nearest_idx + 1
    
    # 强制双向连接
    nb_list[[i]] <- as.integer(nearest_idx)
    nb_list[[nearest_idx]] <- sort(unique(c(nb_list[[nearest_idx]], as.integer(i))))
    cat("  - 第", i, "个省份（孤岛）已连到第", nearest_idx, "个省份\n")
  }
  # 让邻居矩阵重新对称
  nb_list <- make.sym.nb(nb_list)
} else {
  cat("完美，没有发现孤岛，所有省份均连通！\n")
}
g <- inla.read.graph(filename="x.adj")
nb2INLA("x.adj", nb_list)
inla.debug.graph("x.adj")




# # # 计算数据的均值和方差
# mean_y <- mean(d2$Hepatitis.B)
# var_y <- var(d2$Hepatitis.B)
# print(paste("Mean:", mean_y, "Variance:", var_y))
# [1] "Mean: 32031.8680351906 Variance: 910257399.77371"


###空间模型（BYM model）===========================================================
forA  <- Hepatitis.B ~ f(idarea, model = "bym",graph = g)
modelA <- inla(forA, family = "nbinomial", data = d2, E = E2,
               control.predictor = list(compute = TRUE, link = 1),
               control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE),
               verbose = TRUE)
summary(modelA)




###时空模型===========================================================
for0  <- Hepatitis.B ~ f(idarea, model = "bym", scale.model = T, graph = g) + #使用BYM（Besag-York-Mollié）模型（结合了结构化和非结构化空间效应）来捕捉空间自相关
  f(idtime,  model="rw1") +
  f(idtime1,  model="iid")
model0 <- inla(for0, family = "nbinomial", data = d2, E = E2, verbose = T,
               control.predictor = list(compute = TRUE, link = 1),
               control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE))  #control.compute 参数要求计算DIC、CPO和WAIC用于模型评估
summary(model0)

# 提取偏差值
model0$summary.hyperpar




# # 模型θit​=exp(α+ξi​+λi​+γt​+ϕt​)总的相对风险提取
# # 获取模型的固定效应（常数项 alpha）
# alpha <- model0$summary.fixed[1, "mean"]
# # 获取空间效应 ξi 和 λi（BYM模型）
# xi <- model0$summary.random$idarea$mean  # 这里假设 idarea 对应空间效应
# lambda <- model0$summary.random$idarea$sd  # 如果需要λ_i（空间效应的标准差）可以用 sd
# # 获取时间效应 γt（rw1模型）
# gamma <- model0$summary.random$idtime$mean  # 这里假设 idtime 对应时间效应
# # 获取 iid 随机效应 φt
# phi <- model0$summary.random$idtime1$mean  # 这里假设 idtime1 对应iid随机效应
# # 计算总的相对风险 θit = exp(α + ξi + λi + γt + φt)
# # 假设你的数据框 `d2` 中有对应的区域 id 和时间 id，我们可以逐个计算
# # 计算每个区域和时间点的相对风险
# theta_it <- exp(alpha + xi[d2$idarea] + gamma[d2$idtime] + phi[d2$idtime1])
# # 将计算的相对风险加入数据框 `d2`
# d2$theta_it <- theta_it
# # 查看结果
# head(d2)
# # 保存最终数据（包括相对风险、后验概率和分类结果）
# write.csv(d2, 'TotalRR.csv') 











##判断模型是否收敛=======================
#多次运行同一个模型，对比DIC和WAIC等评估是否有一致的结果
model0_1 <- inla(for0, family = "nbinomial", data = d2, E = E2, verbose = T,
                 control.predictor = list(compute = TRUE, link = 1),
                 control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE))  #control.compute 参数要求计算DIC、CPO和WAIC用于模型评估
summary(model0_1)  

model0_2 <- inla(for0, family = "nbinomial", data = d2, E = E2, verbose = T,
                 control.predictor = list(compute = TRUE, link = 1),
                 control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE))  #control.compute 参数要求计算DIC、CPO和WAIC用于模型评估
summary(model0_2)  

#检查参数后验分布稳定性
fixed_effects <- model0$marginals.fixed
random_effects <- model0$marginals.random  # 提取固定效应和随机效应的边际后验分布
plot(fixed_effects[[1]], main = "Posterior Distribution of Fixed Effects")  # 查看固定效应的边际后验分布
plot(random_effects$idarea[[1]], main = "Posterior Distribution of Random Effects (idarea)")  # 查看随机效应的边际后验分布（例如idtime的随机效应的后验均值x; x是后验均值，表示随机效应的估计值；y是后验标准差，表示随机效应估计的不确定性。）
plot(random_effects$idtime[[1]], main = "Posterior Distribution of Random Effects (idtime)")  # 查看随机效应的边际后验分布（例如idtime的随机效应的后验均值x; x是后验均值，表示随机效应的估计值；y是后验标准差，表示随机效应估计的不确定性。）


# ##评估模型拟合值与观测值的偏差==========================
# plot(d2$Incidence,model0[["summary.fitted.values"]][[1]])



## 相对风险_地区=========================
csi <- model0$marginals.random$idarea  # 提取 idarea 随机效应的边际后验分布
# zeta <- lapply(csi, function(x) inla.emarginal(exp, x))  # 使用 lapply 和 inla.emarginal 计算每个区域的相对风险（RR）
# area_data <- data.frame(area = 1:62, RR = unlist(zeta))  # 创建数据框，包含区域和对应的相对风险
# write.csv(area_data,'zeta_area.csv')

# 计算相对风险（RR）及其95% CI（使用2.5%和97.5%分位数）---绘制95%CI
zeta_ci <- lapply(csi, function(x) {
  RR <- inla.emarginal(exp, x)
  lower <- inla.emarginal(function(q) quantile(exp(q), probs = 0.025), x)
  upper <- inla.emarginal(function(q) quantile(exp(q), probs = 0.975), x)
  return(data.frame(RR = RR, lower = lower, upper = upper))
})

# 将结果整理成数据框
area_data <- do.call(rbind, zeta_ci)
area_data <- data.frame(area = rep(1:62, each = 1), RR = area_data$RR, 
                        lower = area_data$lower, upper = area_data$upper)


# 计算后验概率 P(exp(u_i + t_i) > 1)
posterior_prob <- lapply(csi, function(x) {
  # 计算 P(exp(u_i + t_i) > 1)
  prob_upper <- inla.emarginal(function(z) exp(z) > 1, x)  # P(exp(u_i + t_i) > 1)
  return(prob_upper)  # 返回一个概率值
})

# 将后验概率合并为数据框
posterior_prob_df <- data.frame(
  area = 1:62, 
  prob_upper = unlist(posterior_prob)  # 将后验概率合并为单列
)

# 根据后验概率分类区域类型
posterior_prob_df$region_type <- ifelse(posterior_prob_df$prob_upper > 0.8, "Hot Spot",
                                        ifelse(posterior_prob_df$prob_upper < 0.2, "Cold Spot", 
                                               "Non-extreme"))
# 将相对风险与后验概率分类合并到一个数据框
final_data <- merge(area_data, posterior_prob_df, by = "area")

# 保存最终数据（包括相对风险、后验概率和分类结果）
write.csv(final_data[1:31,], 'zeta_area.csv') #选取前31个


## 相对风险_时间===========================
csi1 <- model0$marginals.random$idtime  # 提取idtime随机效应的边际后验分布
# zeta1 <- lapply(csi1, function(x) inla.emarginal(exp, x))  # 使用 lapply 和 inla.emarginal 计算每个区域的相对风险（RR）
# time_data <- data.frame(time = 1:17, RR = unlist(zeta1))  # 创建数据框，包含区域和对应的相对风险
# write.csv(time_data,'zeta_time.csv')
# # 绘制相对风险图
# ggplot(time_data, aes(x = time, y = RR)) +
#   geom_line() +
#   geom_point() +
#   labs(title = "Relative Risk by Time", x = "Time", y = "Relative Risk") +
#   theme_minimal()


# 计算相对风险（RR）及其95% CI（使用2.5%和97.5%分位数）---绘制95%CI
zeta1_ci <- lapply(csi1, function(x) {
  RR <- inla.emarginal(exp, x)
  lower <- inla.emarginal(function(q) quantile(exp(q), probs = 0.025), x)
  upper <- inla.emarginal(function(q) quantile(exp(q), probs = 0.975), x)
  return(data.frame(RR = RR, lower = lower, upper = upper))
})

# 将结果整理成数据框
time_data <- do.call(rbind, zeta1_ci)
time_data <- data.frame(time = rep(1:9, each = 1), RR = time_data$RR, 
                        lower = time_data$lower, upper = time_data$upper)

# Mapping time to years (2004 to 2020)
time_data$year <- 2009 + time_data$time  # This will give years from 2004 to 2020

# 保存数据
# write.csv(time_data, 'zeta_time_with_CI.csv')

# 绘制相对风险图与95% CI
ggplot(time_data, aes(x = year, y = RR)) +
  geom_line(size=1.5) +
  geom_point(size = 1.8) +
  # geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2) +
  scale_x_continuous(breaks = seq(2010, 2020, by = 2)) +  # Set breaks as the years 2004 to 2020
  # expand_limits(y = c(0, 3)) + 
  labs(x = "Year", y = "Relative Risk") +
  theme_bw()+                                                 #设置白色背景
  theme(panel.grid=element_blank(),
        # legend.position = c(0.8,0.55),
        # panel.border = element_rect(size = 0.5),
        axis.text.x=element_text(vjust=1,size=15,color='black'),
        axis.text.y=element_text(vjust=1,size=15,color='black'),
        axis.title.x=element_text(size=18,color='black'),
        axis.title.y=element_text(size=18,color='black'),
        # axis.line = element_line(color = "black"),
        axis.ticks.top = element_blank(),
        axis.ticks.right = element_blank(),
        axis.text.top = element_blank(),
        axis.text.right = element_blank(),
        panel.border = element_blank(),          # 移除面板边框
        axis.line = element_line(color = "black"), # 设置轴线颜色为黑色
        axis.line.y.right = element_blank(),     # 移除右边轴
        axis.line.x.top = element_blank(),       # 移除上边轴
        axis.ticks = element_line(color = "black"), # 小刻度线颜色为黑色
        axis.ticks.length = unit(0.1, "cm"),     # 小刻度线的长度
        legend.key.width = unit(1, "cm"),        # 调整图例宽度
        plot.margin = unit(c(1, 1, 1, 1), "cm"))+
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", size = 0.9) +
  geom_text(aes(label = sprintf("%.3f", RR)), vjust = -0.5, hjust = 0.6,size = 5.2) 
###保存图片width=900,height=600



###时空交互模型========================================================
###1型交互
for1 <- Hepatitis.B ~ 1 +
  f(idarea, model = "bym", graph = g, scale.model = TRUE) +
  f(idtime, model = "rw1") +
  f(idtime1, model = "iid") +
  f(idtimeyear,model="iid")

model1 <- inla(for1,
               family = "nbinomial", data = d2, E = E2,
               control.predictor = list(compute = TRUE),verbose = T,
               control.compute = list(dic=TRUE,cpo=TRUE,waic=TRUE))

summary(model1)
##评估模型拟合值与观测值的偏差==========================
plot(d2$Incidence,model2[["summary.fitted.values"]][[1]])





###2型交互
for2 <- Hepatitis.B ~ 1+
  f(idarea,model="bym", graph = g)+
  f(idtime, model = "rw1")+
  f(idtime1, model = "iid")+
  f(idarea1, model = "iid", group=idtime2, control.group = list(model="ar", order=1))


model2 <- inla(for2,
               family = "nbinomial", data = d2, E = E2,
               control.predictor = list(compute = TRUE),verbose = T,
               control.compute = list(dic=TRUE,cpo=TRUE,waic=TRUE))

summary(model2)


#检查参数后验分布稳定性
fixed_effects2 <- model2$marginals.fixed
random_effects2 <- model2$marginals.random  # 提取固定效应和随机效应的边际后验分布
plot(fixed_effects2[[1]], main = "Posterior Distribution of Fixed Effects")  # 查看固定效应的边际后验分布
plot(random_effects2$idarea[[1]], main = "Posterior Distribution of Random Effects (idarea)")  # 查看随机效应的边际后验分布（例如idtime的随机效应的后验均值x; x是后验均值，表示随机效应的估计值；y是后验标准差，表示随机效应估计的不确定性。）
plot(random_effects2$idtime[[1]], main = "Posterior Distribution of Random Effects (idtime)")  # 查看随机效应的边际后验分布（例如idtime的随机效应的后验均值x; x是后验均值，表示随机效应的估计值；y是后验标准差，表示随机效应估计的不确定性。）
#检查预测效果
plot(d2$cases, model2$summary.fitted.values$mean,
     xlab = 'observed values', ylab = 'Mean Post.pred.distribution')


## 相对风险_时间*地区
# csi_int <- model2$marginals.random$idarea1  # 提取 idarea 随机效应的边际后验分布
# zeta_int <- lapply(csi_int, function(x) inla.emarginal(exp, x))  # 使用 lapply 和 inla.emarginal 计算每个区域的相对风险（RR）
# area_data_int <- data.frame(area = 1:527, RR = unlist(zeta_int))  # 创建数据框，包含区域和对应的相对风险

# d2$时空交互效应RR <- unlist(lapply(model2$marginals.random$idarea1,
#                              function(x) inla.emarginal(exp,x)))
# write.csv(d2,'zeta_time_area.csv')







## 1. 提取时空交互效应的边际后验分布
csi2 <- model2$marginals.random$idarea1  

## 2. 计算RR及其95%CI
zeta_ci2 <- lapply(csi2, function(x) {
  RR <- inla.emarginal(exp, x)  
  lower <- inla.qmarginal(0.025, x) |> exp()   # 直接用分位数函数更合适
  upper <- inla.qmarginal(0.975, x) |> exp()  
  return(data.frame(RR = RR, lower = lower, upper = upper))
})

## 3. 整理成数据框
area_data2 <- do.call(rbind, zeta_ci2)
area_data2 <- data.frame(
  idx = 1:nrow(area_data2),   # 注意这里是 idarea1 × 时间点 的组合
  RR = area_data2$RR,
  lower = area_data2$lower,
  upper = area_data2$upper
)

## 4. 计算后验概率 P(exp(u_i,t) > 1)
posterior_prob2 <- lapply(csi2, function(x) {
  mean(exp(inla.rmarginal(10000, x)) > 1)  # Monte Carlo近似概率
})

posterior_prob_df2 <- data.frame(
  idx = 1:length(posterior_prob2),
  prob_upper = unlist(posterior_prob2)
)

## 5. 分类（Hot Spot / Cold Spot / Non-extreme）
posterior_prob_df2$region_type <- ifelse(
  posterior_prob_df2$prob_upper > 0.8, "Hot Spot",
  ifelse(posterior_prob_df2$prob_upper < 0.2, "Cold Spot", "Non-extreme")
)

## 6. 合并RR和分类结果
final_data2 <- merge(area_data2, posterior_prob_df2, by = "idx")

## 7. 保存结果
write.csv(final_data2, "zeta_area_time_interaction.csv", row.names = FALSE)




# Total relative risk: θit​=exp(β0​+ξi​+λi​+γt​+ϕt​+δit​)
log_theta_it <- model2$summary.linear.predictor$mean # 1. 提取 log(RR) = 线性预测值
d2$theta_it <- exp(log_theta_it) # 2. 计算总相对风险 RR
write.csv(d2, "TotalRR.csv", row.names = FALSE)













##敏感性分析
# 定义先验参数的不同组合
prior_params <- list(
  c(0.001, 0.0005),
  c(0.05, 0.0005),
  c(1, 0.0005),
  c(0.1, 0.001),
  # c(2, 0.01),
  c(0.5, 0.1)
)

# 初始化存储结果的空数据框
results <- data.frame(
  Random_Effect = character(),
  Prior_Distribution = character(),
  DIC = numeric(),
  WAIC = numeric(),
  stringsAsFactors = FALSE
)

# 定义随机效应名称
random_effects <- c("ξ+λ", "γ", "φ", "δ")

# 循环遍历不同的随机效应和先验组合
for (random_effect in random_effects) {
  for (param in prior_params) {
    
    # 更新每个组件的先验
    prior <- list(prec = list(prior = "loggamma", param = param))
    
    # 定义模型公式
    for2 <- Hepatitis.B ~ 1 +
      f(idarea, model = "bym", graph = g) +
      f(idtime, model = "ar", order = 1) +
      f(idtime1, model = "iid") +
      f(idarea1, model = "iid", group = idtime2, control.group = list(model = "ar", order = 1))
    
    # 根据随机效应设置控制参数
    control_family <- list()
    if (random_effect == "ξ+λ") {
      control_family$idarea <- prior
    } else if (random_effect == "γ") {
      control_family$idtime <- prior
    } else if (random_effect == "φ") {
      control_family$idtime1 <- prior
    } else if (random_effect == "δ") {
      control_family$interaction <- prior
    }
    
    # 拟合模型
    model <- inla(for2,
                  family = "nbinomial", data = d2, E = E2,
                  control.predictor = list(compute = TRUE), verbose = TRUE,
                  control.compute = list(dic = TRUE, cpo = TRUE, waic = TRUE),
                  control.family = control_family)
    
    # 提取DIC和WAIC
    dic_value <- model$dic$dic
    waic_value <- model$waic$waic
    
    # 存储结果
    results <- rbind(results, data.frame(
      Random_Effect = random_effect,
      Prior_Distribution = paste("log(𝜏)∼logGamma(", param[1], ", ", param[2], ")", sep = ""),
      DIC = dic_value,
      WAIC = waic_value
    ))
  }
}

# 打印结果
write.csv(results,'sensititve-results.csv')



###3型交互
for3 <- Hepatitis.B ~ 1 +
  f(idarea,model="bym", graph=g)+
  f(idtime,model="rw1")+
  f(idtime1,model="iid")+
  f(idtime2,model="iid", group=idarea1,control.group=list(model="besag",graph=g))

# lcs <- inla.make.lincombs(idtime = diag(17),idtime1 = rep(1, 17))  #可以把时间两个效应组合起来

model3 <- inla(for3, data = d2, #E = E3,
               family = "nbinomial", verbose = TRUE,# lincomb = lcs
               control.compute = list(dic=TRUE,cpo=TRUE,waic=TRUE),
               control.predictor = list(compute = TRUE))

summary(model3)
plot(model3$marginals.hyperpar[[1]])  #超参数（如精度）后验分布清晰、不贴边，说明模型收敛良好



###4型交互
for4 <- Hepatitis.B~1+
  f(idarea,model="bym", graph=g)+
  f(idtime,model="rw1")+
  f(idtime1,model="iid")+
  f(idarea1,model="besag",graph=g,group=idtime2,control.group = list(model="ar",order=1))

model4 <- inla(for4, data = d2, #E = E3,
               family = "nbinomial", verbose = TRUE,
               control.compute = list(dic=TRUE,cpo=TRUE,waic=TRUE),
               control.predictor = list(compute = TRUE,link=1))
summary(model4)





# #散点图矩阵——Iris(WVPlots_PairPlot)
# library(WVPlots) 
# PairPlot(d2_corr, 
#          colnames(d2_corr)[1:5], 
#          "散点图矩阵——Iris(WVPlots_PairPlot)")
###IIDs发病数及影响因素相关性分析======================================
##相关性分析
library(Hmisc)
library(ggcorrplot)
library(ggthemes)
library(corrplot)
d2_corr <- d2[, c(11:18,20:22,25:28)]  # c(13:20,22:24,27:30)
d2_corr_scaled <- cbind(d2[5],scale(d2_corr))  # z-score标准化影响因素，然后跟cases列合并
corr <- rcorr(as.matrix(d2_corr_scaled), type = "spearman")
corr$r
corr$P
# corr$P[is.na(corr$P)] <- 0

ggcorrplot(as.matrix(corr$r), method = 'circle',
           hc.order = F, hc.method = 'ward.D',
           outline.color = 'white',
           ggtheme = theme_bw(),
           type = 'upper',
           colors = c('#6D9EC1', 'white', '#E46726'),
           lab = TRUE, lab_size = 2,
           p.mat = corr$P,
           insig = 'blank') + 
  theme(axis.text.x = element_text(size = 9, color = 'black', angle = 30),  # 设置列名的字号和颜色
        axis.text.y = element_text(size = 9, color = 'black')) +
  guides(fill = guide_colorbar(title = "Correlation \nCoefficient"))

##共线性诊断
library(car)
lmd2 <- lm(Hepatitis.B~PopDensity+PremaritalMed+ProEducation+Urbanization+GRP+`THE/GDP`+`PTHE/THE`+Hospital+Temperature, d2_corr_scaled)
vif(lmd2)



###生态学回归==========================================================
# ##单变量回归-------
# #PopDensity+PremaritalMed+ProEducation+Urbanization+GRP+d2$`THE/GDP`+d2$`PTHE/THE`+Hospital+Temperature+
for5 <- Hepatitis.B~scale(Hospital)+
  f(idarea,model="bym", graph = g)+
  f(idtime, model = "ar", order=1)+
  f(idtime1, model = "iid")+
  f(idarea1, model = "iid", group=idtime2, control.group = list(model="ar", order=1))

model5 <- inla(for5,
               family = "nbinomial", data = d2, E = E2,
               control.predictor = list(compute = TRUE),verbose = T,
               control.compute = list(dic=TRUE,cpo=TRUE,waic=TRUE))

summary(model5)
exp(model5$summary.fixed)



##多变量回归
for6 <- Hepatitis.B~scale(PopDensity)+scale(Urbanization)+
  f(idarea,model="bym", graph = g)+
  f(idtime, model = "ar", order=1)+
  f(idtime1, model = "iid")+
  f(idarea1, model = "iid", group=idtime2, control.group = list(model="ar", order=1))

model6 <- inla(for6,
               family = "nbinomial", data = d2, E = E2,
               control.predictor = list(compute = TRUE),verbose = T,
               control.compute = list(dic=TRUE,cpo=TRUE,waic=TRUE))

summary(model6)
exp(model6$summary.fixed)

##保留有效变量的模型
for7 <- Hepatitis.B~scale(Urbanization)+
  f(idarea,model="bym", graph = g)+
  f(idtime, model = "ar", order=1)+
  f(idtime1, model = "iid")+
  f(idarea1, model = "iid", group=idtime2, control.group = list(model="ar", order=1))

model7 <- inla(for7,
               family = "nbinomial", data = d2, E = E2,
               control.predictor = list(compute = TRUE),verbose = T,
               control.compute = list(dic=TRUE,cpo=TRUE,waic=TRUE))

summary(model7)
exp(model7$summary.fixed)

## Total relative risk: θit​=exp(β0 +βiXi​+ξi​+λi​+γt​+ϕt​+δit​)
log_theta_it <- model7$summary.linear.predictor$mean # 1. 提取 log(RR) = 线性预测值
d2$theta_it <- exp(log_theta_it) # 2. 计算总相对风险 RR
write.csv(d2, "TotalRR.csv", row.names = FALSE)





##预测-2022
hepatitisB1 <- read.xlsx("hepatitisB-factors(2010-2022)-NA.xlsx", sheet = "Sheet1")

nyears1 <- length(unique(hepatitisB1$Year))  # 2004-2020年共17年数据，nyears=17
provineE1 <- rep(unique(hepatitisB1$Region),each = nyears1) # 重复每个省的名称nyears=17次
nprovince1 <- length(unique(hepatitisB1$Region)) # 共31个省份，nprovince=31
yearsE1 <- rep(unique(hepatitisB1$Year),times = nprovince1) # 记录每个年份，并且重复记录nprovince=31次
dE1 <- data.frame(Region = provineE1, Year = yearsE1)
d21 <- merge(hepatitisB1,dE1,by=c("Region","Year"))
d21$idarea <- as.numeric(as.factor(d21$Region))
d21$idarea1 <- d21$idarea
d21$idtime <- 1 + d21$Year - min(d21$Year)
d21$idtime1<-d21$idtime
d21$idtime2<-d21$idtime
d21$idtimeyear<-as.numeric(as.factor(paste(d21$Region, d21$Year, sep = ".")))

link <- rep(NA, length(hepatitisB1$Hepatitis.B))
link[which(is.na(d21$Hepatitis.B))] <- 1
predict <- inla(for7, data = d21, verbose = T,
                family = "nbinomial", Ntrials = d21$Population,
                control.predictor = list(link=link, compute = TRUE))
prediction <- predict$summary.fitted.values  # 预测值以𝜋 scale 展示(we are using the negative Binomial likelihood)
predictions <- cbind(d21[,c(1:4)],prediction)
write.csv(predictions, 'predictions.csv')






##预测-2030
hepatitisB2 <- read.xlsx("hepatitisB-factors(2010-2030)-NA.xlsx", sheet = "Sheet1")

nyears2 <- length(unique(hepatitisB2$Year))  # 2004-2020年共17年数据，nyears=17
provineE2 <- rep(unique(hepatitisB2$Region),each = nyears2) # 重复每个省的名称nyears=17次
nprovince2 <- length(unique(hepatitisB2$Region)) # 共31个省份，nprovince=31
yearsE2 <- rep(unique(hepatitisB2$Year),times = nprovince2) # 记录每个年份，并且重复记录nprovince=31次
dE2 <- data.frame(Region = provineE2, Year = yearsE2)
d22 <- merge(hepatitisB2,dE2,by=c("Region","Year"))
d22$idarea <- as.numeric(as.factor(d22$Region))
d22$idarea1 <- d22$idarea
d22$idtime <- 1 + d22$Year - min(d22$Year)
d22$idtime1<-d22$idtime
d22$idtime2<-d22$idtime
d22$idtimeyear<-as.numeric(as.factor(paste(d22$Region, d22$Year, sep = ".")))


###2型交互
for2 <- Hepatitis.B ~ 1+
  f(idarea,model="bym", graph = g)+
  f(idtime, model = "rw1")+
  f(idtime1, model = "iid")+
  f(idarea1, model = "iid", group=idtime2, control.group = list(model="ar", order=1))


link <- rep(NA, length(hepatitisB2$Hepatitis.B))
link[which(is.na(d22$Hepatitis.B))] <- 1
predict2 <- inla(for2, data = d22, verbose = T,
                family = "nbinomial", Ntrials = d21$Population,
                control.predictor = list(link=link, compute = TRUE))
prediction2 <- predict2$summary.fitted.values  # 预测值以𝜋 scale 展示(we are using the negative Binomial likelihood)
predictions2 <- cbind(d22[,c(1:4)],prediction2)
write.csv(predictions2, 'predictions_2030.csv')
