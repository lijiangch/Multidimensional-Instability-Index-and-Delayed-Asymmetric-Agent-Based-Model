# 加载必要的包
library(dplyr)
library(readr)
library(TTR)


# 安装magrittr包，如果你还没有安装的话
# install.packages("magrittr")

# 加载magrittr包
library(magrittr)

# # 安装必要包
# install.packages("data.table")
# install.packages("zoo")
# install.packages("dplyr")

# 加载包
library(data.table)  # 高效数据处理
library(zoo)         # 滚动窗口计算
library(dplyr)       # 数据管道操作
# 设置工作目录并读取数据
# setwd("D:/WPSDrive/226667228/WPS云盘/Investigation/Stability/Program")
setwd("D:/WORKROOM/Investigation/Stability/Program")

# data <- read_csv("WTIdata.csv")
# 
# # 确保date为Date类型并按date排序
# data <- data %>%
#   mutate(Date = as.Date(Date, format = "%Y/%m/%d")) %>%
#   arrange(Date)

# 1. Calculation of Multidimensional Instability Index ####
# 加载必要的包
library(dplyr)
library(readr)
library(data.table)
library(zoo)
library(TTR)
library(purrr)



# Define the Calculation Function for the Multidimensional Instability Index
calculate_stability_index <- function(data, window_size = 100, VaR_confidence_level = 0.95) {
  
  # 计算逃逸时间 (ET)
  calculate_et <- function(data, N) {
    data$ET <- 0
    for (i in (N + 1):nrow(data)) {
      high_n <- max(data$High[(i - N):(i - 1)], na.rm = TRUE)
      low_n <- min(data$Low[(i - N):(i - 1)], na.rm = TRUE)
      data$ET[i] <- if (data$Close[i] >= low_n && data$Close[i] <= high_n) data$ET[i - 1] + 1 else 1
    }
    return(data$ET)
  }
  
  
  
  # 计算信息熵 (H)
  calculate_entropy <- function(returns, bins = 10) {
    # 检查输入数据是否为空或长度不足
    if (length(returns) == 0 || all(is.na(returns))) {
      return(NA)
    }
    
    # 过滤 NA 值
    returns <- na.omit(returns)
    
    # 如果数据不足以分成 bins，则返回 NA
    if (length(returns) < bins) {
      return(NA)
    }
    
    # 使用直方图估计概率分布
    hist_data <- hist(returns, breaks = bins, plot = FALSE)
    probs <- hist_data$density * diff(hist_data$breaks)
    
    # 过滤零概率
    probs <- probs[probs > 0]
    
    # 计算信息熵
    entropy <- -sum(probs * log(probs))
    return(entropy)
  }
  
  
  # 计算最大回撤 (MDD)
  calculate_MDD <- function(series) {
    peak <- cummax(series)
    drawdown <- (peak - series) / peak 
    return(max(drawdown, na.rm = TRUE))
  }
  
  # 计算VaR
  calculate_VaR <- function(returns, conf_level = VaR_confidence_level) {
    threshold <- quantile(returns, 1 - conf_level, na.rm = TRUE)
    return(-threshold)
  }
  
  # 定义计算安全边际时间的函数
  calculate_safe_margin_time <- function(returns, CV) {
    # 初始化安全边际时间的向量
    safe_margin_time <- rep(0, length(returns))
    # which(returns)
    
    # 逐步计算每一天的安全边际时间
    for (t in 2:length(returns)) {
      if (returns[t] > CV) {
        tau <- 0
        # 从当前时间 t 向前寻找，直到收益率不再大于 CV
        while ((t + tau) <= length(returns) && returns[t + tau] > CV) {
          tau <- tau + 1
        }
        # 记录安全边际时间
        safe_margin_time[t] <- tau
      } else {
        safe_margin_time[t] <- 0
      }
    }
    
    # 返回安全边际时间序列
    return(safe_margin_time)
  }
  
  # CV = -calculate_VaR(log(data$Close / lag(data$Close)),VaR_confidence_level)[[1]]
  # # r =returns = log(data$Close / lag(data$Close))
  # # -calculate_VaR(Return,VaR_confidence_level)
  # # unstable_time
  # # UST
  # # 计算所有指标
  # data <- data %>%
  #   arrange(Date) %>%
  #   mutate(
  #     Return = log(Close / lag(Close)),
  #     SMT = calculate_safe_margin_time(Return, -calculate_VaR(Return,VaR_confidence_level)),
  #     # SMT = calculate_safe_margin_time(Return, CV),
  #     H_t = rollapply(Return, width = window_size, FUN = calculate_entropy, fill = NA, align = "right"),
  #     ARV = abs(Return),
  #     MDD = rollapply(Close, width = window_size, FUN = calculate_MDD, fill = NA, align = "right"),
  #     VaR = rollapply(Return, width = window_size, FUN = calculate_VaR, fill = NA, align = "right")
  #   )
  
  data <- data %>%
    arrange(Date) %>%
    mutate(
      Return = log(Close / lag(Close)),
      Return = zoo::na.locf(Return, na.rm = FALSE),  # 填充 NA 值以避免空窗口
      Return = ifelse(is.na(Return), 0, Return)     # 确保无 NA 参与计算
    ) %>%
    mutate(
      H_t = rollapply(Return, width = window_size, 
                      FUN = calculate_entropy, 
                      by.column = FALSE, align = "right", fill = NA),
      SMT = calculate_safe_margin_time(Return, -calculate_VaR(Return, VaR_confidence_level)),
      ARV = abs(Return),
      MDD = rollapply(Close, width = window_size, FUN = calculate_MDD, fill = NA, align = "right"),
      VaR = rollapply(Return, width = window_size, FUN = calculate_VaR, fill = NA, align = "right")
    )
  
  
  # 标准化所有指标
  normalize <- function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
  
  data <- data %>%
    mutate(
      H_norm = normalize(H_t), 
      ARV_norm = normalize(ARV),
      MDD_norm = normalize(MDD),
      VaR_norm = normalize(VaR),
      UST_norm = 1 - normalize(SMT)  # 反向处理负相关指标
    )
  
  # 计算雷达图面积 A
  calculate_radar_area <- function(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm) {
    r_values <- c(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm)
    theta <- 2 * pi / 5
    area <- 0.5 * sum(r_values * c(r_values[-1], r_values[1]) * sin(theta))
    return(area)
  }
  
  # 应用面积计算函数
  data <- data %>%
    mutate(Radar_Area = pmap_dbl(select(., H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm), calculate_radar_area))
  
  return(data %>% select(Date, H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm, Radar_Area))
}

# 加载数据并运行函数
data <- read_csv("WTIdata.csv") %>%
  mutate(Date = as.Date(Date, format = "%Y/%m/%d"))

result <- calculate_stability_index(data, window_size = 100, VaR_confidence_level = 0.95)



plot(na.omit(result$MDD_norm))
plot(data$Close )


# 查看结果
print(head(result[200:300,]))
# 加载绘图包
library(ggplot2)
library(tidyr)
ggplot(result, aes(x = Date, y = Radar_Area)) +
  geom_line(color = "blue") +
  labs(title = "Composite Instability Index (radar chart area) over time", y = "Instability Index", x = "date") +
  theme_minimal()


# 1. Time Series Visualization
# 加载绘图包
library(ggplot2)
library(tidyr)

# 转换数据为长格式，以便于绘图
data_long <- result %>%
  pivot_longer(cols = c(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm, Radar_Area),
               names_to = "Indicator",
               values_to = "Value")

# 绘制时间序列图
ggplot(data_long, aes(x = Date, y = Value, color = Indicator)) +
  geom_line() +
  labs(title = "多维不稳定性指标的时间序列", y = "标准化值", x = "date") +
  theme_minimal() +
  theme(legend.position = "bottom")

# 
# 2. Radar Chart Visualization for Each Metric
#
# Select specific dates to generate radar charts, enabling comprehensive performance evaluation across dimensions.
# Load required packages
library(fmsb)

# 选择一个date区间的样本数据（例如最近的10天）
sample_data <- tail(result, 10)

# 准备数据格式
radar_data <- as.data.frame(sample_data[, c("H_norm", "UST_norm", "ARV_norm", "MDD_norm", "VaR_norm")])
radar_data <- rbind(rep(1,5) , rep(0,5) , radar_data)  # 添加最大和最小值

# 绘制雷达图
par(mfrow = c(2, 5))  # 设置2行5列布局
for(i in 3:nrow(radar_data)) {  # 跳过最大和最小值
  radarchart(radar_data[c(1,2,i),], axistype = 1,
             title = paste("Radar Chart - Date:", sample_data$Date[i-2]))
}

# 3. 综合不稳定性指数的趋势分析
# 
# 绘制 Radar_Area 的时间序列图，以查看总体不稳定性随时间的变化

ggplot(result, aes(x = Date, y = Radar_Area)) +
  geom_line(color = "blue") +
  labs(title = "Composite Instability Index (radar chart area) over time", y = "Instability Index", x = "date") +
  theme_minimal()

# 4. 指标之间的相关性热力图
# 
# 计算六个指标之间的相关性并绘制热力图，显示各指标与不稳定性之间的相互关系。

# 计算相关矩阵
cor_matrix <- cor(result[, c("H_norm", "UST_norm",  "ARV_norm", "MDD_norm", "VaR_norm", "Radar_Area")], use = "complete.obs")

# 绘制热力图
library(reshape2)
library(ggplot2)

cor_data <- melt(cor_matrix)
ggplot(cor_data, aes(Var1, Var2, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", midpoint = 0, limit = c(-1,1), space = "Lab", name="相关性") +
  theme_minimal() +
  labs(title = "Correlation Heatmap of Multidimensional Instability Indicators") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))





# 2. Model Calculation ####
# R implementation of Delayed Asymmetric Agent-Based Model (DAABM)
# Model calculations are based on continuous prices, which are difficult to match with the low, high, and open prices mentioned earlier. Therefore, either adjust the preceding indicators or calibrate the dimensional factors. 
# Function to create a Delayed Asymmetric Agent-Based Model
DelayedAsymmetricModel <- function(num_agents = 10000, investment_horizon = 150, num_days = 2000, delay = 2, beta = 1.0) {
  # agents <- rep(0, num_agents)  # Initialize agents to hold
  returns <- rep(0, investment_horizon)
  trading_volume <- c()
  # set.seed(as.numeric(Sys.time())) 
  # Parameters for asymmetric trading and herding
  a <- 1.1  # Parameter for asymmetric trading in bull and bear markets
  b <- 0.9  # Parameter for asymmetric trading in bull and bear markets
  p <- 0.0154  # Trading probability base value
  k <- 1  # Scaling factor for returns
  
  psi <- matrix(0, nrow = num_days, ncol = num_agents)  # Matrix for agents' trading decisions (t x n_agents)
  S <- numeric(num_days)  # Stock prices
  r <- numeric(num_days)  # Log returns
  returnv <- numeric(num_days)  # Return values for updating price
  x <- numeric(num_days)  # Log prices
  S[1] <- 100  # Initial stock price
  x[1] <- log(S[1])
  r[1] <- 1
  returnv[1] <- 1/num_agents
  # Function to calculate weighted average return R_0
  weighted_average_return <- function() {
    ci <- sapply(1:investment_horizon, function(i) (i ^ -1.12))
    ci <- ci / sum(ci)  # Normalize weights
    R0 <- sum(sapply(1:investment_horizon, function(i) ci[i] * sum(tail(returns, i))))
    return(R0)
  }
  
  update_trading_probabilities <- function(R0) {
    if (R0 > 0) {
      P_trade <- 2 * p * a
    } else if (R0 < 0) {
      P_trade <- 2 * p * b
    } else {
      P_trade <- 2 * p
    }
    return(P_trade)
  }
  
  # Step : Function for Generating Agent Decisions
  # Function for agents' buy/sell/hold decisions
  agent_decision <- function(p) {
    # set.seed(as.numeric(Sys.time()))
    decision <- sample(c(-1, 0, 1), size = 1, replace = T, prob = c(p, 1 - 2 * p, p))
    return(decision)
  }
  
  simulate <- function() {
    # {
    for (t in 2:num_days) {
      # Calculate weighted average return
      set.seed(as.numeric(Sys.time())) 
      if (t > investment_horizon) { 
        R0 <- weighted_average_return()
      } else {
        R0 <- 0
      }
      # Update trading probability and herding degree
      P_trade <- update_trading_probabilities(R0)
      
      # Step : Calculate the number of opinion groups
      if (t > delay) {
        past_return <- abs(r[t - delay])
        if (past_return <= 1) {
          past_return <- 1
        }
        c_t <- rnorm(1, mean = num_agents / past_return, sd = sqrt(beta * num_agents / past_return))
        c_t <- max(1, min(num_agents, round(c_t)))  # Ensure c_t is between 1 and num_agents
      } else {
        c_t <- num_agents
      }
      
      # Step : Assign agents to opinion groups randomly
      # agent_group_assignment <- sample(1:c_t, num_agents, replace = TRUE)
      
      # Step 6: Assign agents to opinion groups ensuring at least one agent per group
      group_sizes <- rep(1, c_t)  # Start by assigning one agent to each group to ensure minimum
      remainder_agents <- num_agents - c_t  # Remaining agents to be assigned
      
      if (remainder_agents > 0) {
        extra_assignment <- sample(1:c_t, remainder_agents, replace = TRUE)
        group_sizes <- group_sizes + tabulate(extra_assignment, nbins = c_t)
      }
      # sum(num_agents)
      
      # Create agent group assignment vector
      agent_group_assignment <- rep(1:c_t, times = group_sizes)
      
      # Step : Generate decisions for each group
      for (group in 1:c_t) {
        group_decision <- agent_decision(P_trade/2)
        agents_in_group <- which(agent_group_assignment == group)
        psi[t, agents_in_group] <- group_decision
      }
      
      # Step : Calculate Total Demand and Update Price
      # Sum of all agents' decisions for current time period
      d_t <- sum(psi[t, ])
      
      # Calculate log return and update stock price
      r[t] <<- k * d_t
      if(r[t] == 0 ){r[t] <<- 1}
      returnv[t]  <<-  r[t]  / num_agents
      S[t]  <<-  S[t - 1] * exp(returnv[t])
      x[t]  <<-  log(S[t])
      
      
      # Update daily return and agent states
      returns <- c(returns, r[t])
      if (length(returns) > investment_horizon) {
        returns <- returns[-1]
      }
      trading_volume <<- c(trading_volume, abs(r[t]))
    }
    returns <<- returns
  }
  
  get_r_series <- function() {
    return(r)
  }
  
  get_returnM_series <- function() {
    return(returns)
  }
  
  get_return_series <- function() {
    return(returnv)
  }
  
  get_price_series <- function() {
    return(S)
  }
  
  get_lnprice_series <- function() {
    return(x)
  }
  
  get_trading_volume <- function() {
    return(trading_volume)
  }
  
  list(
    simulate = simulate,
    get_r_series = get_r_series,
    get_return_series = get_return_series,
    get_price_series = get_price_series,
    get_lnprice_series = get_lnprice_series,
    get_returnM_series = get_returnM_series,
    get_trading_volume = get_trading_volume
  )
}


set.seed(as.numeric(Sys.time())) 
# Example usage
model <- DelayedAsymmetricModel(num_agents = 10000, investment_horizon = 150, num_days = 2000, delay = 2, beta = 1.0)
simulatev <- model$simulate()
returns <- model$get_return_series()
volumes <- model$get_trading_volume()
r <- model$get_r_series()
prices <- model$get_price_series()
plot(prices)

print("Returns: ")
print(returns)
print("Trading Volumes: ")
print(volumes)

# 3. Parameter Estimation for Proxy Models Simple Type Parameter Estimation PDF ####
# Function to create a Delayed Asymmetric Agent-Based Model

# Function to create a Delayed Asymmetric Agent-Based Model
# Function to create a Delayed Asymmetric Agent-Based Model
DelayedAsymmetricModel <- function(a, b, p, delay, beta) {
  num_agents = 10000
  investment_horizon = 150
  # num_days = 9285
  num_days = 10000
  returns <- rep(0, investment_horizon)
  trading_volume <- c()
  k <- 1  # Scaling factor for returns
  
  psi <- matrix(0, nrow = num_days, ncol = num_agents)  # Matrix for agents' trading decisions (t x n_agents)
  S <- numeric(num_days)  # Stock prices
  r <- numeric(num_days)  # Log returns
  returnv <- numeric(num_days)  # Return values for updating price
  x <- numeric(num_days)  # Log prices
  S[1] <- 15.1    # Initial stock price
  x[1] <- log(S[1])
  r[1] <- 1
  returnv[1] <- 1/num_agents
  
  weighted_average_return <- function() {
    ci <- sapply(1:investment_horizon, function(i) (i ^ -1.12))
    ci <- ci / sum(ci)  # Normalize weights
    R0 <- sum(sapply(1:investment_horizon, function(i) ci[i] * sum(tail(returns, i))))
    return(R0)
  }
  
  update_trading_probabilities <- function(R0) {
    if (R0 > 0) {
      P_trade <- 2 * p * a
    } else if (R0 < 0) {
      P_trade <- 2 * p * b
    } else {
      P_trade <- 2 * p
    }
    return(P_trade)
  }
  
  agent_decision <- function(p) {
    decision <- sample(c(-1, 0, 1), size = 1, replace = TRUE, prob = c(p, 1 - 2 * p, p))
    return(decision)
  }
  
  # 计算累计收益分布（CDF）
  calculate_cumulative_distribution <- function(returns) {
    sorted_returns <- sort(returns)
    cumulative_probabilities <- seq_along(sorted_returns) / length(sorted_returns)
    return(data.frame(Return = sorted_returns, Cumulative_Probability = cumulative_probabilities))
  }
  
  # 计算绝对每日收益 |r_t|的分布 P(|r_t| > x)
  calculate_absolute_return_distribution <- function(returns, threshold) {
    abs_returns <- abs(returns)
    probability_above_threshold <- sum(abs_returns > threshold) / length(abs_returns)
    return(probability_above_threshold)
  }
  
  # 计算收益的概率密度分布
  calculate_density_distribution <- function(returns) {
    density_result <- density(returns, bw = 0.01, adjust = 1, kernel = c("gaussian"), 
                              weights = NULL, window = kernel, width = NULL, 
                              give.Rkern = FALSE, n = 21, from = -0.1, to = 0.1, 
                              cut = 1, na.rm = FALSE)  # 使用核密度估计计算概率密度
    return(data.frame(Return = density_result$x, Density = density_result$y))
  }
  
  simulate <- function() {
    for (t in 2:num_days) {
      set.seed(as.numeric(Sys.time()))
      if (t > investment_horizon) {
        R0 <- weighted_average_return()
      } else {
        R0 <- 0
      }
      P_trade <- update_trading_probabilities(R0)
      
      if (t > delay) {
        past_return <- abs(r[t - delay])
        if (past_return <= 1) {
          past_return <- 1
        }
        c_t <- rnorm(1, mean = num_agents / past_return, sd = sqrt(beta * num_agents / past_return))
        c_t <- max(1, min(num_agents, round(c_t)))
      } else {
        c_t <- num_agents
      }
      
      group_sizes <- rep(1, c_t)
      remainder_agents <- num_agents - c_t
      
      if (remainder_agents > 0) {
        extra_assignment <- sample(1:c_t, remainder_agents, replace = TRUE)
        group_sizes <- group_sizes + tabulate(extra_assignment, nbins = c_t)
      }
      
      agent_group_assignment <- rep(1:c_t, times = group_sizes)
      
      for (group in 1:c_t) {
        group_decision <- agent_decision(P_trade / 2)
        agents_in_group <- which(agent_group_assignment == group)
        psi[t, agents_in_group] <- group_decision
      }
      
      d_t <- sum(psi[t, ])
      
      r[t] <<- k * d_t
      if (r[t] == 0) { r[t] <<- 1 }
      returnv[t] <<- r[t] / num_agents
      S[t] <<- S[t - 1] * exp(returnv[t])
      x[t] <<- log(S[t])
      
      returns <- c(returns, r[t])
      if (length(returns) > investment_horizon) {
        returns <- returns[-1]
      }
      
      trading_volume <<- c(trading_volume, abs(r[t]))
    }
    
    returns <<- returns
  }
  
  get_r_series <- function() { return(r) }
  get_return_series <- function() { return(returnv) }
  get_price_series <- function() { return(S) }
  get_lnprice_series <- function() { return(x) }
  get_trading_volume <- function() { return(trading_volume) }
  
  # 返回各类分布函数和模拟函数
  list(
    simulate = simulate,
    get_r_series = get_r_series,
    get_return_series = get_return_series,
    get_price_series = get_price_series,
    get_lnprice_series = get_lnprice_series,
    get_trading_volume = get_trading_volume,
    calculate_cumulative_distribution = calculate_cumulative_distribution,
    calculate_absolute_return_distribution = calculate_absolute_return_distribution,
    calculate_density_distribution = calculate_density_distribution
  )
}

# Define Parameter Estimation Function

# Define Objective Function: Calculate the Sum of Squared Differences in Density Between Actual and Simulated Data
objective_function <- function(params) {
  # 参数解构
  a <- params[1]
  b <- 1 - a  # 根据 a + b = 1 的约束条件
  p <- params[2]
  delay <- round(params[3])
  beta <- params[4]
  
  # 创建模型实例并模拟
  model <- DelayedAsymmetricModel(a = a, b = b, p = p, delay = delay, beta = beta)
  model$simulate()
  
  # 获取模拟数据的收益序列并计算密度
  simulated_returns <- model$get_return_series()
  density_simulated <- model$calculate_density_distribution(simulated_returns)
  
  # # 计算实际数据的密度分布（使用之前定义的实际收益数据） 
  # data <- read_csv("WTIdata.csv") %>%
  #   mutate(Date = as.Date(Date, format = "%Y/%m/%d"))
  # 
  # actual_returns <- log(data$Close / lag(data$Close))[-1]
  # # 计算实际数据的概率密度分布
  # density_actual <- model$calculate_density_distribution(actual_returns)
  
  # 读取实际数据的密度分布
  density_actual <- read.table("density_actual.txt", header = TRUE, sep = ",")
  
  # 计算密度差的平方和作为目标函数值
  if (length(density_simulated$Density) != length(density_actual$Density)) {
    return(Inf)  # 如果长度不匹配，返回无穷大
  }
  
  mse <- sum((density_simulated$Density - density_actual$Density) ^ 2)
  return(mse)
}

# 定义参数边界和初始值
library(nloptr)

# 参数边界
lower_bounds <- c(0.5, 0.0001, 1, 0.1)
upper_bounds <- c(1.5, 0.2, 50, 10)

# 初始参数值
initial_params <- c(1.0, 0.02, 5, 1.0)

# 运行优化算法
result <- nloptr(
  x0 = initial_params,
  eval_f = objective_function,
  lb = lower_bounds,
  ub = upper_bounds,
  opts = list(
    algorithm = "NLOPT_LN_NELDERMEAD",  # 使用Nelder-Mead单纯形算法
    xtol_rel = 1e-6,
    maxeval = 1000
  )
)

# 打印优化结果
print(result)

# 保存优化结果到文件
write.table(t(result$solution), file = "optimized_params_return_PDF-0.1t0.1.txt", row.names = FALSE, col.names = c("a", "p", "delay", "beta"), sep = ",")
# 使用估计的参数创建新的模型实例并计算密度分布
a <- result$solution[1]
b <- 1 - a
p <- result$solution[2]
delay <- round(result$solution[3])
beta <- result$solution[4]

# 创建新的模型实例并模拟
optimized_model <- DelayedAsymmetricModel(a = a, b = b, p = p, delay = delay, beta = beta)
optimized_model$simulate()


# Obtain the return sequence for the new simulated data and compute its density
density_optimized <- optimized_model$calculate_density_distribution(optimized_model$get_return_series())

# Plot a comparison diagram of the probability density distributions for simulated data and actual data under the estimated parameters
plot(density_optimized$Return, density_optimized$Density, type = "l", col = "red", lwd = 2,
     xlab = "Return", ylab = "PDF", main = "Density Distribution: Optimized Simulated vs Actual")
points(density_actual$Return, density_actual$Density, col = "black", pch = 15)
legend("topright", legend = c("Model", "Actual"), col = c("red", "black"), lwd = 2, pch = c(NA, 15))

write.table(data.frame(density_optimized$Return, density_optimized$Density,density_actual$Return, density_actual$Density), 
            file = "optimized_return_PDF.txt",
            sep = ",")





# 4. Multidimensional Stability Dynamics of Proxy Models ####
 
# Function to create a Delayed Asymmetric Agent-Based Model
DelayedAsymmetricModel <- function(a, b, p, delay, beta) {
  num_agents = 1024
  investment_horizon = 150
  # num_days = 9285
  num_days = 10000
  returns <- rep(0, investment_horizon)
  trading_volume <- c()
  k <- 1  # Scaling factor for returns
  
  psi <- matrix(0, nrow = num_days, ncol = num_agents)  # Matrix for agents' trading decisions (t x n_agents)
  S <- numeric(num_days)  # Stock prices
  r <- numeric(num_days)  # Log returns
  returnv <- numeric(num_days)  # Return values for updating price
  x <- numeric(num_days)  # Log prices
  S[1] <- 15.1    # Initial stock price
  x[1] <- log(S[1])
  r[1] <- 1
  returnv[1] <- 1/num_agents
  
  weighted_average_return <- function() {
    ci <- sapply(1:investment_horizon, function(i) (i ^ -1.12))
    ci <- ci / sum(ci)  # Normalize weights
    R0 <- sum(sapply(1:investment_horizon, function(i) ci[i] * sum(tail(returns, i))))
    return(R0)
  }
  
  update_trading_probabilities <- function(R0) {
    if (R0 > 0) {
      P_trade <- 2 * p * a
    } else if (R0 < 0) {
      P_trade <- 2 * p * b
    } else {
      P_trade <- 2 * p
    }
    return(P_trade)
  }
  
  agent_decision <- function(p) {
    decision <- sample(c(-1, 0, 1), size = 1, replace = TRUE, prob = c(p, 1 - 2 * p, p))
    return(decision)
  }
  
  # 计算累计收益分布（CDF）
  calculate_cumulative_distribution <- function(returns) {
    sorted_returns <- sort(returns)
    cumulative_probabilities <- seq_along(sorted_returns) / length(sorted_returns)
    return(data.frame(Return = sorted_returns, Cumulative_Probability = cumulative_probabilities))
  }
  
  # 计算绝对每日收益 |r_t|的分布 P(|r_t| > x)
  calculate_absolute_return_distribution <- function(returns, threshold) {
    abs_returns <- abs(returns)
    probability_above_threshold <- sum(abs_returns > threshold) / length(abs_returns)
    return(probability_above_threshold)
  }
  
  # 计算收益的概率密度分布
  calculate_density_distribution <- function(returns) {
    density_result <- density(returns, bw = 0.01, adjust = 1, kernel = c("gaussian"), 
                              weights = NULL, window = kernel, width = NULL, 
                              give.Rkern = FALSE, n = 21, from = -0.1, to = 0.1, 
                              cut = 1, na.rm = FALSE)  # 使用核密度估计计算概率密度
    return(data.frame(Return = density_result$x, Density = density_result$y))
  }
  
  simulate <- function() {
    for (t in 2:num_days) {
      set.seed(as.numeric(Sys.time()))
      if (t > investment_horizon) {
        R0 <- weighted_average_return()
      } else {
        R0 <- 0
      }
      P_trade <- update_trading_probabilities(R0)
      
      if (t > delay) {
        past_return <- abs(r[t - delay])
        if (past_return <= 1) {
          past_return <- 1
        }
        c_t <- rnorm(1, mean = num_agents / past_return, sd = sqrt(beta * num_agents / past_return))
        c_t <- max(1, min(num_agents, round(c_t)))
      } else {
        c_t <- num_agents
      }
      
      group_sizes <- rep(1, c_t)
      remainder_agents <- num_agents - c_t
      
      if (remainder_agents > 0) {
        extra_assignment <- sample(1:c_t, remainder_agents, replace = TRUE)
        group_sizes <- group_sizes + tabulate(extra_assignment, nbins = c_t)
      }
      
      agent_group_assignment <- rep(1:c_t, times = group_sizes)
      
      for (group in 1:c_t) {
        group_decision <- agent_decision(P_trade / 2)
        agents_in_group <- which(agent_group_assignment == group)
        psi[t, agents_in_group] <- group_decision
      }
      
      d_t <- sum(psi[t, ])
      
      r[t] <<- k * d_t
      if (r[t] == 0) { r[t] <<- 1 }
      returnv[t] <<- r[t] / num_agents
      S[t] <<- S[t - 1] * exp(returnv[t])
      x[t] <<- log(S[t])
      
      returns <- c(returns, r[t])
      if (length(returns) > investment_horizon) {
        returns <- returns[-1]
      }
      
      trading_volume <<- c(trading_volume, abs(r[t]))
    }
    
    returns <<- returns
  }
  
  get_r_series <- function() { return(r) }
  get_return_series <- function() { return(returnv) }
  get_price_series <- function() { return(S) }
  get_lnprice_series <- function() { return(x) }
  get_trading_volume <- function() { return(trading_volume) }
  
  # 返回各类分布函数和模拟函数
  list(
    simulate = simulate,
    get_r_series = get_r_series,
    get_return_series = get_return_series,
    get_price_series = get_price_series,
    get_lnprice_series = get_lnprice_series,
    get_trading_volume = get_trading_volume,
    calculate_cumulative_distribution = calculate_cumulative_distribution,
    calculate_absolute_return_distribution = calculate_absolute_return_distribution,
    calculate_density_distribution = calculate_density_distribution
  )
}

# 定义多维不稳定性指标计算函数
calculate_stability_index <- function(data, window_size = 252, VaR_confidence_level = 0.90) {
  
  
  # 计算信息熵 (H)
  calculate_entropy <- function(returns, bins = 10) {
    # 检查输入数据是否为空或长度不足
    if (length(returns) == 0 || all(is.na(returns))) {
      return(NA)
    }
    
    # 过滤 NA 值
    returns <- na.omit(returns)
    
    # 如果数据不足以分成 bins，则返回 NA
    if (length(returns) < bins) {
      return(NA)
    }
    
    # 使用直方图估计概率分布
    hist_data <- hist(returns, breaks = bins, plot = FALSE)
    probs <- hist_data$density * diff(hist_data$breaks)
    
    # 过滤零概率
    probs <- probs[probs > 0]
    
    # 计算信息熵
    entropy <- -sum(probs * log(probs))
    return(entropy)
  }
  
 
  
  # 计算最大回撤 (MDD)
  calculate_MDD <- function(series) {
    peak <- cummax(series)
    drawdown <- (peak - series) / peak 
    return(max(drawdown, na.rm = TRUE))
  }
  
  # 计算VaR
  calculate_VaR <- function(returns, conf_level = VaR_confidence_level) {
    threshold <- quantile(returns, 1 - conf_level, na.rm = TRUE)
    return(-threshold)
  }
  
  # 定义计算安全边际时间的函数
  calculate_safe_margin_time <- function(returns, CV) {
    # 初始化安全边际时间的向量
    safe_margin_time <- rep(0, length(returns))
    
    # 逐步计算每一天的安全边际时间
    for (t in 2:length(returns)) {
      if (!is.na(returns[t]) && returns[t] > CV) {
        tau <- 0
        # 从当前时间 t 向前寻找，直到收益率不再大于 CV
        while ((t + tau) <= length(returns) && 
               !is.na(returns[t + tau]) && 
               returns[t + tau] > CV) {
          tau <- tau + 1
        }
        # 记录安全边际时间
        safe_margin_time[t] <- tau
      } else {
        safe_margin_time[t] <- 0
      }
    }
    
    # 返回安全边际时间序列
    return(safe_margin_time)
  }
  
  
  # CV = -calculate_VaR(log(data$Close / lag(data$Close)),0.95)
  # Return = log(data$Close / lag(data$Close))
  # -calculate_VaR(Return,VaR_confidence_level)
  # unstable_time
  # UST
  
  # # 计算所有指标
  # data <- data %>%
  #   arrange(Date) %>%
  #   mutate(
  #     Return = log(Close / lag(Close)), 
  #     # CV = -sd(Return),
  #     # SMT = calculate_safe_margin_time(Return, CV),
  #     SMT = calculate_safe_margin_time(Return, -calculate_VaR(Return,VaR_confidence_level)[[1]]),
  #     H_t = rollapply(Return, width = window_size, FUN = calculate_entropy, fill = NA, align = "right"),
  #     ARV = abs(Return),
  #     MDD = rollapply(Close, width = window_size, FUN = calculate_MDD, fill = NA, align = "right"),
  #     VaR = rollapply(Return, width = window_size, FUN = calculate_VaR, fill = NA, align = "right")
  #   )
  
  data <- data %>%
    arrange(Date) %>%
    mutate(
      Return = log(Close / lag(Close)),
      Return = zoo::na.locf(Return, na.rm = FALSE),  # 填充 NA 值以避免空窗口
      Return = ifelse(is.na(Return), 0, Return)     # 确保无 NA 参与计算
    ) %>%
    mutate(
      H_t = rollapply(Return, width = window_size, 
                      FUN = calculate_entropy, 
                      by.column = FALSE, align = "right", fill = NA),
      SMT = calculate_safe_margin_time(Return, -calculate_VaR(Return, VaR_confidence_level)),
      ARV = abs(Return),
      MDD = rollapply(Close, width = window_size, FUN = calculate_MDD, fill = NA, align = "right"),
      VaR = rollapply(Return, width = window_size, FUN = calculate_VaR, fill = NA, align = "right")
    )

  # 标准化所有指标
  normalize <- function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
  
  data <- data %>%
    mutate(
      H_norm = normalize(H_t), 
      ARV_norm = normalize(ARV),
      MDD_norm = normalize(MDD),
      VaR_norm = normalize(VaR),
      UST_norm = 1 - normalize(SMT)  # 反向处理负相关指标
    )
  
  # 计算雷达图面积 A
  calculate_radar_area <- function(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm) {
    r_values <- c(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm)
    theta <- 2 * pi / 5
    area <- 0.5 * sum(r_values * c(r_values[-1], r_values[1]) * sin(theta))
    return(area)
  }
  
  # 应用面积计算函数
  data <- data %>%
    mutate(Radar_Area = pmap_dbl(select(., H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm), calculate_radar_area))
  
  return(data %>% select(Date, H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm, Radar_Area))
}

# 使用估计的参数
a <- 1.11552462
b <- 1 - a
p <- 0.02270796
delay <- round(5.87825565)
beta <- 0.58942281
 
# 1. 模拟代理人模型的价格序列
# 模拟模型
model <- DelayedAsymmetricModel(a = 1.1, b = 0.9, p = 0.02, delay = 5, beta = 0.5)
model$simulate()

# 提取模拟数据
simulated_prices <- model$get_price_series()
simulated_returns <- diff(log(simulated_prices))  # 收益率序列

# 创建数据框用于进一步分析
simulated_data <- data.frame(
  Date = seq.Date(from = as.Date("2023-01-01"), by = "days", length.out = length(simulated_prices)),
  Close = simulated_prices,
  Return = c(NA, simulated_returns)  # 第一行收益率为NA
)

# 2. 计算多维不稳定性指标
# 使用 `calculate_stability_index` 函数计算多维不稳定性
stability_results <- calculate_stability_index(simulated_data, window_size = 100, VaR_confidence_level = 0.95)

# 查看计算结果
print(head(stability_results))



# 加载必要的库
library(dplyr)

# 3. 参数 a 的变化分析
# 创建不同的 a 参数组合
a_values <- seq(0.1, 1.9, by = 0.1)
LN <- 100  # 每个参数值模拟的轨道数
results <- data.frame(a = numeric(), Radar_Area = numeric())

# 循环分析不同 a 值的多维不稳定性
for (a in a_values) {
  b <- 1 - a  # 确保 a + b = 1
  radar_areas <- numeric(LN)  # 存储多条轨道的雷达图面积
  
  for (ln in 1:LN) {
    # 模拟代理人模型
    model <- DelayedAsymmetricModel(a = a, b = b, p = 0.02270796, delay = 5, beta = 0.58942281)
    model$simulate()
    
    # 获取模拟价格序列
    simulated_prices <- model$get_price_series()[200:length(model$get_price_series())]
    simulated_returns <- diff(log(simulated_prices))
    # simulated_returns <- model$get_return_series()
    # 创建数据框
    simulated_data <- data.frame(
      Date = seq.Date(from = as.Date("2023-01-01"), by = "days", length.out = length(simulated_prices)),
      Close = simulated_prices,
      Return = c(NA, simulated_returns)
    )
    
    # 计算多维不稳定性
    stability_results <- calculate_stability_index(simulated_data, window_size = 252, VaR_confidence_level = 0.90)
    
    # 获取当前轨道的雷达图面积
    radar_areas[ln] <- mean(stability_results$Radar_Area, na.rm = TRUE)
  }
  
  # 平均多条轨道的雷达图面积
  average_radar_area <- mean(radar_areas, na.rm = TRUE)
  
  # 存储结果
  results <- rbind(results, data.frame(a = a, Radar_Area = average_radar_area))
}

# 查看结果
print(results)

# 可视化结果
library(ggplot2)

ggplot(results, aes(x = a, y = Radar_Area)) +
  geom_line(color = "blue", size = 1) +
  geom_point(color = "red", size = 2) +
  labs(title = "Relationship between parameter a and the area of multidimensional instability radar charts (LN = 100)",
       x = "参数 a", y = "Radar chart area") +
  theme_minimal()




# 5. Multidimensional Stability Dynamics of Proxy Models Based on Payoff Sequence Reading####

# Function to create a Delayed Asymmetric Agent-Based Model
DelayedAsymmetricModel <- function(a, b, p, delay, beta) {
  set.seed(as.numeric(Sys.time()))
  num_agents = 1000
  investment_horizon = 150
  # num_days = 9285
  num_days = 10000
  returns <- rep(0, investment_horizon)
  trading_volume <- c()
  k <- 1  # Scaling factor for returns
  
  psi <- matrix(0, nrow = num_days, ncol = num_agents)  # Matrix for agents' trading decisions (t x n_agents)
  S <- numeric(num_days)  # Stock prices
  r <- numeric(num_days)  # Log returns
  returnv <- numeric(num_days)  # Return values for updating price
  x <- numeric(num_days)  # Log prices
  S[1] <- 15.1    # Initial stock price
  x[1] <- log(S[1])
  r[1] <- 1
  returnv[1] <- 1/num_agents
  
  weighted_average_return <- function() {
    ci <- sapply(1:investment_horizon, function(i) (i^-1.12))
    ci <- ci / sum(ci)  # Normalize weights
    R0 <- sum(sapply(1:investment_horizon, function(i) ci[i] * sum(tail(returns, i))))
    return(R0)
  }
  
  update_trading_probabilities <- function(R0) {
    if (R0 > 0) {
      P_trade <- 2 * p * a
    } else if (R0 < 0) {
      P_trade <- 2 * p * b
    } else {
      P_trade <- 2 * p
    }
    return(P_trade)
  }
  
  agent_decision <- function(p) {
    decision <- sample(c(-1, 0, 1), size = 1, replace = TRUE, prob = c(p, 1 - 2 * p, p))
    return(decision)
  }
  
  # 计算累计收益分布（CDF）
  calculate_cumulative_distribution <- function(returns) {
    sorted_returns <- sort(returns)
    cumulative_probabilities <- seq_along(sorted_returns) / length(sorted_returns)
    return(data.frame(Return = sorted_returns, Cumulative_Probability = cumulative_probabilities))
  }
  
  # 计算绝对每日收益 |r_t|的分布 P(|r_t| > x)
  calculate_absolute_return_distribution <- function(returns, threshold) {
    abs_returns <- abs(returns)
    probability_above_threshold <- sum(abs_returns > threshold) / length(abs_returns)
    return(probability_above_threshold)
  }
  
  # 计算收益的概率密度分布
  calculate_density_distribution <- function(returns) {
    density_result <- density(returns, bw = 0.01, adjust = 1, kernel = c("gaussian"), 
                              weights = NULL, window = kernel, width = NULL, 
                              give.Rkern = FALSE, n = 21, from = -0.1, to = 0.1, 
                              cut = 1, na.rm = FALSE)  # 使用核密度估计计算概率密度
    return(data.frame(Return = density_result$x, Density = density_result$y))
  }
  
  simulate <- function() {
    for (t in 2:num_days) {
      set.seed(as.numeric(Sys.time()))
      if (t > investment_horizon) {
        R0 <- weighted_average_return()
      } else {
        R0 <- 0
      }
      P_trade <- update_trading_probabilities(R0)
      
      if (t > delay) {
        past_return <- abs(r[t - delay])
        if (past_return <= 1) {
          past_return <- 1
        }
        c_t <- rnorm(1, mean = num_agents / past_return, sd = sqrt(beta * num_agents / past_return))
        c_t <- max(1, min(num_agents, round(c_t)))
      } else {
        c_t <- num_agents
      }
      
      group_sizes <- rep(1, c_t)
      remainder_agents <- num_agents - c_t
      
      if (remainder_agents > 0) {
        extra_assignment <- sample(1:c_t, remainder_agents, replace = TRUE)
        group_sizes <- group_sizes + tabulate(extra_assignment, nbins = c_t)
      }
      
      agent_group_assignment <- rep(1:c_t, times = group_sizes)
      
      for (group in 1:c_t) {
        group_decision <- agent_decision(P_trade / 2)
        agents_in_group <- which(agent_group_assignment == group)
        psi[t, agents_in_group] <- group_decision
      }
      
      d_t <- sum(psi[t, ])
      
      r[t] <<- k * d_t
      if (r[t] == 0) { r[t] <<- 1 }
      returnv[t] <<- r[t] / num_agents
      S[t] <<- S[t - 1] * exp(returnv[t])
      x[t] <<- x[t - 1] + returnv[t] 
      
      returns <- c(returns, returnv[t])
      if (length(returns) > investment_horizon) {
        returns <- returns[-1]
      }
      
      trading_volume <<- c(trading_volume, abs(r[t]))
    }
    
    returns <<- returns
  }
  
  get_r_series <- function() { return(r) }
  get_return_series <- function() { return(returnv) }
  get_price_series <- function() { return(S) }
  get_lnprice_series <- function() { return(x) }
  get_trading_volume <- function() { return(trading_volume) }
  
  # 返回各类分布函数和模拟函数
  list(
    simulate = simulate,
    get_r_series = get_r_series,
    get_return_series = get_return_series,
    get_price_series = get_price_series,
    get_lnprice_series = get_lnprice_series,
    get_trading_volume = get_trading_volume,
    calculate_cumulative_distribution = calculate_cumulative_distribution,
    calculate_absolute_return_distribution = calculate_absolute_return_distribution,
    calculate_density_distribution = calculate_density_distribution
  )
}

# 定义多维不稳定性指标计算函数
calculate_stability_index <- function(data, window_size , VaR_confidence_level ) {
  
  
  # 计算信息熵 (H)
  calculate_entropy <- function(returns, bins = 20) {
    # 检查输入数据是否为空或长度不足
    if (length(returns) == 0 || all(is.na(returns))) {
      return(NA)
    }
    
    # 过滤 NA 值
    returns <- na.omit(returns)
    
    # 如果数据不足以分成 bins，则返回 NA
    if (length(returns) < bins) {
      return(NA)
    }
    
    # 使用直方图估计概率分布
    hist_data <- hist(returns, breaks = bins, plot = FALSE)
    probs <- hist_data$density * diff(hist_data$breaks)
    
    # 过滤零概率
    probs <- probs[probs > 0]
    
    # 计算信息熵
    entropy <- -sum(probs * log(probs))
    return(entropy)
  }
  
  
  
  # 计算最大回撤 (MDD) 对数
  calculate_MDD <- function(series) {
    peak <- cummax(series)
    drawdown <- peak - series
    return(max(drawdown, na.rm = TRUE))
  }
  
  # 计算VaR
  calculate_VaR <- function(returns, conf_level = VaR_confidence_level) {
    threshold <- quantile(returns, 1 - conf_level, na.rm = TRUE)
    return(-threshold)
  }
  
  # 定义计算安全边际时间的函数
  calculate_safe_margin_time <- function(returns, CV) {
    # 初始化安全边际时间的向量
    safe_margin_time <- rep(0, length(returns))
    
    # 逐步计算每一天的安全边际时间
    for (t in 2:length(returns)) {
      if (!is.na(returns[t]) && returns[t] > CV) {
        tau <- 0
        # 从当前时间 t 向前寻找，直到收益率不再大于 CV
        while ((t + tau) <= length(returns) && 
               !is.na(returns[t + tau]) && 
               returns[t + tau] > CV) {
          tau <- tau + 1
        }
        # 记录安全边际时间
        safe_margin_time[t] <- tau
      } else {
        safe_margin_time[t] <- 0
      }
    }
    
    # 返回安全边际时间序列
    return(safe_margin_time)
  }
  
  
  # CV = -calculate_VaR(log(data$Close / lag(data$Close)),0.95)
  # Return = log(data$Close / lag(data$Close))
  # -calculate_VaR(Return,VaR_confidence_level)
  # unstable_time
  # UST
  
  # # 计算所有指标
  # data <- data %>%
  #   arrange(Date) %>%
  #   mutate(
  #     Return = log(Close / lag(Close)), 
  #     # CV = -sd(Return),
  #     # SMT = calculate_safe_margin_time(Return, CV),
  #     SMT = calculate_safe_margin_time(Return, -calculate_VaR(Return,VaR_confidence_level)[[1]]),
  #     H_t = rollapply(Return, width = window_size, FUN = calculate_entropy, fill = NA, align = "right"),
  #     ARV = abs(Return),
  #     MDD = rollapply(Close, width = window_size, FUN = calculate_MDD, fill = NA, align = "right"),
  #     VaR = rollapply(Return, width = window_size, FUN = calculate_VaR, fill = NA, align = "right")
  #   )
  
  data <- data %>%
    arrange(Date) %>%
    mutate(
      # Return = log(Close / lag(Close)), 
      Return = c(NA, diff(Close)),
      Return = zoo::na.locf(Return, na.rm = FALSE),  # 填充 NA 值以避免空窗口
      Return = ifelse(is.na(Return), 0, Return)     # 确保无 NA 参与计算
    ) %>%
    mutate(
      H_t = rollapply(Return, width = window_size, 
                      FUN = calculate_entropy, 
                      by.column = FALSE, align = "right", fill = NA),
      # SMT = calculate_safe_margin_time(Return, -calculate_VaR(Return, VaR_confidence_level)),
      SMT = calculate_safe_margin_time(Return, -sd(Return)),
      ARV = abs(Return),
      MDD = rollapply(Close, width = window_size, FUN = calculate_MDD, fill = NA, align = "right"),
      VaR = rollapply(Return, width = window_size, FUN = calculate_VaR, fill = NA, align = "right")
    )
  
  # 标准化所有指标
  normalize <- function(x){ (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))}
  
  data <- data %>%
    mutate(
      H_norm = normalize(H_t), 
      ARV_norm = normalize(ARV),
      MDD_norm = normalize(MDD),
      VaR_norm = normalize(VaR),
      UST_norm = 1 - normalize(SMT)  # 反向处理负相关指标
    )
  
  # 计算雷达图面积 A
  calculate_radar_area <- function(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm) {
    r_values <- c(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm)
    theta <- 2 * pi / 5
    area <- 0.5 * sum(r_values * c(r_values[-1], r_values[1]) * sin(theta))
    return(area)
  }
  
  # 应用面积计算函数
  data <- data %>%
    mutate(Radar_Area = pmap_dbl(select(., H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm), calculate_radar_area))
  
  return(data %>% select(Date, H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm, Radar_Area))
}

# 使用估计的参数
a <- 1.11552462
b <- 1 - a
p <- 0.02270796
delay <- round(5.87825565)
beta <- 0.58942281

# 1. Price Series of the Simulated Agent Model
# Simulated Model
model <- DelayedAsymmetricModel(a = 1.1, b = 0.9, p = 0.02, delay = 5, beta = 0.5)
model$simulate()

# 提取模拟数据
simulated_prices <- model$get_price_series()
simulated_returns <- diff(log(simulated_prices))  # 收益率序列

# 创建数据框用于进一步分析
simulated_data <- data.frame(
  Date = seq.Date(from = as.Date("2023-01-01"), by = "days", length.out = length(simulated_prices)),
  Close = simulated_prices,
  Return = c(NA, simulated_returns)  # 第一行收益率为NA
)

# 2. Calculate the Multidimensional Instability Index
# Use the `calculate_stability_index` function to compute multidimensional instability.
stability_results <- calculate_stability_index(simulated_data, window_size = 100, VaR_confidence_level = 0.95)

# 查看计算结果
print(head(stability_results))



# 加载必要的库
library(dplyr)

# 3. Analysis of Parameter a Variations
# Creating Different Combinations of Parameter a
# p_values <- seq(0.01, 0.45, by = 0.01)
a_values <- seq(0.00, 1, by = 0.05)
# a_values <- 10^seq(-2, 1, by = 0.1)
LN <- 500  # 每个参数值模拟的轨道数
results <- data.frame(a = numeric(), Radar_Area = numeric(),
                      H_norm = numeric(), UST_norm = numeric(), ARV_norm= numeric(), 
                      MDD_norm = numeric(), VaR_norm = numeric()   )

# 循环分析不同 a 值的多维不稳定性
for (a in a_values) {
  # b <- 1 - a  # 确保 a + b = 1
  radar_areas <- numeric(LN)  # 存储多条轨道的雷达图面积
  H_norm <- numeric(LN) 
  UST_norm <- numeric(LN) 
  ARV_norm <- numeric(LN) 
  MDD_norm <- numeric(LN) 
  VaR_norm <- numeric(LN) 
  
  
  
  # 使用估计的参数
  # a <- 1.11552462
  b <- 1 - a
  p <- 0.02270796
  delay <- round(5.87825565)
  beta <- 0.58942281
  
  for (ln in 1:LN) {
    # 模拟代理人模型
    model <- DelayedAsymmetricModel(a = a, b = b, p , delay , beta )
    model$simulate()
    
    # 获取模拟价格序列
    simulated_lnprices <- model$get_lnprice_series()[200:length(model$get_lnprice_series())]
    simulated_returns <- diff(simulated_lnprices)
    # simulated_returns <- model$get_return_series()
    # 创建数据框
    simulated_data <- data.frame(
      Date = seq.Date(from = as.Date("2023-01-01"), by = "days", length.out = length(simulated_lnprices)),
      Close = simulated_lnprices,
      Return = c(NA, simulated_returns)
    )
    
    # 计算多维不稳定性
    stability_results <- calculate_stability_index(simulated_data, window_size = 120, VaR_confidence_level = 0.95)
    
    # 获取当前轨道的雷达图面积
    radar_areas[ln] <- mean(stability_results$Radar_Area, na.rm = TRUE)
    # 获取当前轨道的其他指标
    H_norm[ln] <- mean(stability_results$H_norm, na.rm = TRUE)
    UST_norm[ln] <- mean(stability_results$UST_norm, na.rm = TRUE)
    ARV_norm[ln] <- mean(stability_results$ARV_norm, na.rm = TRUE)
    MDD_norm[ln] <- mean(stability_results$MDD_norm, na.rm = TRUE)
    VaR_norm[ln] <- mean(stability_results$VaR_norm, na.rm = TRUE)
  }
  
  # 平均多条轨道的雷达图面积
  average_radar_area <- mean(radar_areas, na.rm = TRUE)
  # 平均多条轨道其他指标
  average_H_norm <- mean(H_norm, na.rm = TRUE)
  average_UST_norm <- mean(UST_norm, na.rm = TRUE)
  average_ARV_norm <- mean(ARV_norm, na.rm = TRUE)
  average_MDD_norm <- mean(MDD_norm, na.rm = TRUE)
  average_VaR_norm <- mean(VaR_norm, na.rm = TRUE)
  
  # 存储结果
  results <- rbind(results, data.frame(a = a, Radar_Area = average_radar_area,
                                       H_norm = average_H_norm,
                                       UST_norm = average_UST_norm,
                                       ARV_norm = average_ARV_norm,
                                       MDD_norm = average_MDD_norm,
                                       VaR_norm = average_VaR_norm
                                       ))
}

# 查看结果
print(results)

# 可视化结果
library(ggplot2)

ggplot(results, aes(x = a, y = Radar_Area)) +
  geom_line(color = "blue", size = 1) +
  geom_point(color = "red", size = 2) +
  labs(title = "参数 a 与多维不稳定性雷达图面积的关系 (LN = 100)",
       x = "参数 a", y = "雷达图面积") +
  theme_minimal()


# 查看结果
plot(results$Radar_Area)
plot(results$H_norm)


# 并行
# 
# 要将上述算法过程修改为并行计算，我们可以使用R语言中的`parallel`和`foreach`包来实现。以下是修改后的代码：
# 
# ```r
# 加载必要的库
library(parallel)
library(foreach)
library(doParallel)

# 设置并行计算的核数，这里设置为4个核
no_cores <- detectCores() - 2
cl <- makeCluster(no_cores)
registerDoParallel(cl)

# 创建不同的 a 参数组合
# a_values <- seq(0.00, 2, by = 0.05)
a_values <- seq(1, 100, by = 1)
LN <- 200  # 每个参数值模拟的轨道数
results <- data.frame(a = numeric(), Radar_Area = numeric(),
                      H_norm = numeric(), UST_norm = numeric(), ARV_norm= numeric(), 
                      MDD_norm = numeric(), VaR_norm = numeric()   )

# 使用并行计算来分析不同 a 值的多维不稳定性
results_list <- foreach(delay = a_values, .packages = c("ggplot2", "dplyr", "zoo", "TTR", "magrittr",  "TTR", "purrr")) %dopar% {
  radar_areas <- numeric(LN)  # 存储多条轨道的雷达图面积
  H_norm <- numeric(LN) 
  UST_norm <- numeric(LN) 
  ARV_norm <- numeric(LN) 
  MDD_norm <- numeric(LN) 
  VaR_norm <- numeric(LN) 
  a <- 1.11552462
  b <- 1 - a
  p <- 0.02270796
  # delay <- round(5.87825565)
  # beta <- 0.58942281
  beta <- 5
  for (ln in 1:LN) {
    # 模拟代理人模型
    model <- DelayedAsymmetricModel(a = a, b = b, p , delay , beta )
    model$simulate()
    
    # 获取模拟价格序列
    simulated_lnprices <- model$get_lnprice_series()[200:length(model$get_lnprice_series())]
    simulated_returns <- diff(simulated_lnprices)
    # 创建数据框
    simulated_data <- data.frame(
      Date = seq.Date(from = as.Date("2023-01-01"), by = "days", length.out = length(simulated_lnprices)),
      Close = simulated_lnprices,
      Return = c(NA, simulated_returns)
    )
    
    # 计算多维不稳定性
    stability_results <- calculate_stability_index(simulated_data, window_size = 120, VaR_confidence_level = 0.95)
    
    # 获取当前轨道的雷达图面积
    radar_areas[ln] <- mean(stability_results$Radar_Area, na.rm = TRUE)
    # 获取当前轨道的其他指标
    H_norm[ln] <- mean(stability_results$H_norm, na.rm = TRUE)
    UST_norm[ln] <- mean(stability_results$UST_norm, na.rm = TRUE)
    ARV_norm[ln] <- mean(stability_results$ARV_norm, na.rm = TRUE)
    MDD_norm[ln] <- mean(stability_results$MDD_norm, na.rm = TRUE)
    VaR_norm[ln] <- mean(stability_results$VaR_norm, na.rm = TRUE)
  }
  
  # 平均多条轨道的雷达图面积
  average_radar_area <- mean(radar_areas, na.rm = TRUE)
  # 平均多条轨道其他指标
  average_H_norm <- mean(H_norm, na.rm = TRUE)
  average_UST_norm <- mean(UST_norm, na.rm = TRUE)
  average_ARV_norm <- mean(ARV_norm, na.rm = TRUE)
  average_MDD_norm <- mean(MDD_norm, na.rm = TRUE)
  average_VaR_norm <- mean(VaR_norm, na.rm = TRUE)
  
  # 存储结果
  data.frame(a = a, 
             p = p, 
             delay = delay, 
             beta = beta, 
             Radar_Area = average_radar_area,
             H_norm = average_H_norm,
             UST_norm = average_UST_norm,
             ARV_norm = average_ARV_norm,
             MDD_norm = average_MDD_norm,
             VaR_norm = average_VaR_norm
  )
}

# 合并结果
results <- do.call(rbind, results_list)

# 停止并行计算
stopCluster(cl)

# 查看结果
print(results)

# 可视化结果
# 加载必要的库
library(ggplot2)
library(reshape2)  # 用于数据的整理

# 将结果数据框从宽格式转换为长格式，以便于画图
results_long <- melt(results, id.vars = "a", measure.vars = c("H_norm", "UST_norm", "ARV_norm", "MDD_norm", "VaR_norm", "Radar_Area"))

# 保存优化结果到文件
write.table(results, file = "in stability vs delay 1-100 ABMmodel beta 5.txt", row.names = FALSE, sep = ",")
# 


# 为每个指标绘制参数 a 与该指标的关系图
par(mfrow = c(2, 3))  # 设置画布布局为2行3列

# 绘制每个指标的关系图
ggplot(results_long, aes(x = a, y = value, color = variable)) +
  geom_line() +
  geom_point() +
  labs(title = "参数 a 与多维不稳定性指标的关系", x = "参数 a", y = "指标值") +
  theme_minimal() +
  theme(legend.position = "none") +
  ggtitle("H_norm")  # 每个图的标题

ggplot(results_long, aes(x = a, y = value, color = variable)) +
  geom_line() +
  geom_point() +
  labs(title = "参数 a 与多维不稳定性指标的关系", x = "参数 a", y = "指标值") +
  theme_minimal() +
  theme(legend.position = "none") +
  ggtitle("UST_norm")

ggplot(results_long, aes(x = a, y = value, color = variable)) +
  geom_line() +
  geom_point() +
  labs(title = "参数 a 与多维不稳定性指标的关系", x = "参数 a", y = "指标值") +
  theme_minimal() +
  theme(legend.position = "none") +
  ggtitle("ARV_norm")

ggplot(results_long, aes(x = a, y = value, color = variable)) +
  geom_line() +
  geom_point() +
  labs(title = "参数 a 与多维不稳定性指标的关系", x = "参数 a", y = "指标值") +
  theme_minimal() +
  theme(legend.position = "none") +
  ggtitle("MDD_norm")

ggplot(results_long, aes(x = a, y = value, color = variable)) +
  geom_line() +
  geom_point() +
  labs(title = "参数 a 与多维不稳定性指标的关系", x = "参数 a", y = "指标值") +
  theme_minimal() +
  theme(legend.position = "none") +
  ggtitle("VaR_norm")

ggplot(results_long, aes(x = a, y = value, color = variable)) +
  geom_line() +
  geom_point() +
  labs(title = "参数 a 与多维不稳定性指标的关系", x = "参数 a", y = "指标值") +
  theme_minimal() +
  theme(legend.position = "none") +
  ggtitle("Radar_Area")
 



# 6. Simulating Multidimensional Stability Dynamics of the Proxy Model Under Different Parameter Variations####

# Function to create a Delayed Asymmetric Agent-Based Model
DelayedAsymmetricModel <- function(a, b, p, delay, beta) {
  set.seed(as.numeric(Sys.time()))
  num_agents = 1000
  investment_horizon = 150
  # num_days = 9285
  num_days = 10000
  returns <- rep(0, investment_horizon)
  trading_volume <- c()
  k <- 1  # Scaling factor for returns
  
  psi <- matrix(0, nrow = num_days, ncol = num_agents)  # Matrix for agents' trading decisions (t x n_agents)
  S <- numeric(num_days)  # Stock prices
  r <- numeric(num_days)  # Log returns
  returnv <- numeric(num_days)  # Return values for updating price
  x <- numeric(num_days)  # Log prices
  S[1] <- 15.1    # Initial stock price
  x[1] <- log(S[1])
  r[1] <- 1
  returnv[1] <- 1/num_agents
  
  weighted_average_return <- function() {
    ci <- sapply(1:investment_horizon, function(i) (i^-1.12))
    ci <- ci / sum(ci)  # Normalize weights
    R0 <- sum(sapply(1:investment_horizon, function(i) ci[i] * sum(tail(returns, i))))
    return(R0)
  }
  
  update_trading_probabilities <- function(R0) {
    if (R0 > 0) {
      P_trade <- 2 * p * a
    } else if (R0 < 0) {
      P_trade <- 2 * p * b
    } else {
      P_trade <- 2 * p
    }
    return(P_trade)
  }
  
  agent_decision <- function(p) {
    decision <- sample(c(-1, 0, 1), size = 1, replace = TRUE, prob = c(p, 1 - 2 * p, p))
    return(decision)
  }
  
  # 计算累计收益分布（CDF）
  calculate_cumulative_distribution <- function(returns) {
    sorted_returns <- sort(returns)
    cumulative_probabilities <- seq_along(sorted_returns) / length(sorted_returns)
    return(data.frame(Return = sorted_returns, Cumulative_Probability = cumulative_probabilities))
  }
  
  # 计算绝对每日收益 |r_t|的分布 P(|r_t| > x)
  calculate_absolute_return_distribution <- function(returns, threshold) {
    abs_returns <- abs(returns)
    probability_above_threshold <- sum(abs_returns > threshold) / length(abs_returns)
    return(probability_above_threshold)
  }
  
  # 计算收益的概率密度分布
  calculate_density_distribution <- function(returns) {
    density_result <- density(returns, bw = 0.01, adjust = 1, kernel = c("gaussian"), 
                              weights = NULL, window = kernel, width = NULL, 
                              give.Rkern = FALSE, n = 21, from = -0.1, to = 0.1, 
                              cut = 1, na.rm = FALSE)  # 使用核密度估计计算概率密度
    return(data.frame(Return = density_result$x, Density = density_result$y))
  }
  
  simulate <- function() {
    for (t in 2:num_days) {
      set.seed(as.numeric(Sys.time()))
      if (t > investment_horizon) {
        R0 <- weighted_average_return()
      } else {
        R0 <- 0
      }
      P_trade <- update_trading_probabilities(R0)
      
      if (t > delay) {
        past_return <- abs(r[t - delay])
        if (past_return <= 1) {
          past_return <- 1
        }
        c_t <- rnorm(1, mean = num_agents / past_return, sd = sqrt(beta * num_agents / past_return))
        c_t <- max(1, min(num_agents, round(c_t)))
      } else {
        c_t <- num_agents
      }
      
      group_sizes <- rep(1, c_t)
      remainder_agents <- num_agents - c_t
      
      if (remainder_agents > 0) {
        extra_assignment <- sample(1:c_t, remainder_agents, replace = TRUE)
        group_sizes <- group_sizes + tabulate(extra_assignment, nbins = c_t)
      }
      
      agent_group_assignment <- rep(1:c_t, times = group_sizes)
      
      for (group in 1:c_t) {
        group_decision <- agent_decision(P_trade / 2)
        agents_in_group <- which(agent_group_assignment == group)
        psi[t, agents_in_group] <- group_decision
      }
      
      d_t <- sum(psi[t, ])
      
      r[t] <<- k * d_t
      if (r[t] == 0) { r[t] <<- 1 }
      returnv[t] <<- r[t] / num_agents
      S[t] <<- S[t - 1] * exp(returnv[t])
      x[t] <<- x[t - 1] + returnv[t] 
      
      returns <- c(returns, returnv[t])
      if (length(returns) > investment_horizon) {
        returns <- returns[-1]
      }
      
      trading_volume <<- c(trading_volume, abs(r[t]))
    }
    
    returns <<- returns
  }
  
  get_r_series <- function() { return(r) }
  get_return_series <- function() { return(returnv) }
  get_price_series <- function() { return(S) }
  get_lnprice_series <- function() { return(x) }
  get_trading_volume <- function() { return(trading_volume) }
  
  # 返回各类分布函数和模拟函数
  list(
    simulate = simulate,
    get_r_series = get_r_series,
    get_return_series = get_return_series,
    get_price_series = get_price_series,
    get_lnprice_series = get_lnprice_series,
    get_trading_volume = get_trading_volume,
    calculate_cumulative_distribution = calculate_cumulative_distribution,
    calculate_absolute_return_distribution = calculate_absolute_return_distribution,
    calculate_density_distribution = calculate_density_distribution
  )
}

# Define the Calculation Function for the Multidimensional Instability Index
calculate_stability_index <- function(data, window_size , VaR_confidence_level ) {
  
  
  # 计算信息熵 (H)
  calculate_entropy <- function(returns, bins = 20) {
    # 检查输入数据是否为空或长度不足
    if (length(returns) == 0 || all(is.na(returns))) {
      return(NA)
    }
    
    # 过滤 NA 值
    returns <- na.omit(returns)
    
    # 如果数据不足以分成 bins，则返回 NA
    if (length(returns) < bins) {
      return(NA)
    }
    
    # 使用直方图估计概率分布
    hist_data <- hist(returns, breaks = bins, plot = FALSE)
    probs <- hist_data$density * diff(hist_data$breaks)
    
    # 过滤零概率
    probs <- probs[probs > 0]
    
    # 计算信息熵
    entropy <- -sum(probs * log(probs))
    return(entropy)
  }
  
  
  
  # 计算最大回撤 (MDD) 对数
  calculate_MDD <- function(series) {
    peak <- cummax(series)
    drawdown <- peak - series
    return(max(drawdown, na.rm = TRUE))
  }
  
  # 计算VaR
  calculate_VaR <- function(returns, conf_level = VaR_confidence_level) {
    threshold <- quantile(returns, 1 - conf_level, na.rm = TRUE)
    return(-threshold)
  }
  
  # 定义计算安全边际时间的函数
  calculate_safe_margin_time <- function(returns, CV) {
    # 初始化安全边际时间的向量
    safe_margin_time <- rep(0, length(returns))
    
    # 逐步计算每一天的安全边际时间
    for (t in 2:length(returns)) {
      if (!is.na(returns[t]) && returns[t] > CV) {
        tau <- 0
        # 从当前时间 t 向前寻找，直到收益率不再大于 CV
        while ((t + tau) <= length(returns) && 
               !is.na(returns[t + tau]) && 
               returns[t + tau] > CV) {
          tau <- tau + 1
        }
        # 记录安全边际时间
        safe_margin_time[t] <- tau
      } else {
        safe_margin_time[t] <- 0
      }
    }
    
    # 返回安全边际时间序列
    return(safe_margin_time)
  }
  
  
  # CV = -calculate_VaR(log(data$Close / lag(data$Close)),0.95)
  # Return = log(data$Close / lag(data$Close))
  # -calculate_VaR(Return,VaR_confidence_level)
  # unstable_time
  # UST
  
  # # 计算所有指标
  # data <- data %>%
  #   arrange(Date) %>%
  #   mutate(
  #     Return = log(Close / lag(Close)), 
  #     # CV = -sd(Return),
  #     # SMT = calculate_safe_margin_time(Return, CV),
  #     SMT = calculate_safe_margin_time(Return, -calculate_VaR(Return,VaR_confidence_level)[[1]]),
  #     H_t = rollapply(Return, width = window_size, FUN = calculate_entropy, fill = NA, align = "right"),
  #     ARV = abs(Return),
  #     MDD = rollapply(Close, width = window_size, FUN = calculate_MDD, fill = NA, align = "right"),
  #     VaR = rollapply(Return, width = window_size, FUN = calculate_VaR, fill = NA, align = "right")
  #   )
  
  data <- data %>%
    arrange(Date) %>%
    mutate(
      # Return = log(Close / lag(Close)), 
      Return = c(NA, diff(Close)),
      Return = zoo::na.locf(Return, na.rm = FALSE),  # 填充 NA 值以避免空窗口
      Return = ifelse(is.na(Return), 0, Return)     # 确保无 NA 参与计算
    ) %>%
    mutate(
      H_t = rollapply(Return, width = window_size, 
                      FUN = calculate_entropy, 
                      by.column = FALSE, align = "right", fill = NA),
      # SMT = calculate_safe_margin_time(Return, -calculate_VaR(Return, VaR_confidence_level)),
      SMT = calculate_safe_margin_time(Return, -sd(Return)),
      ARV = abs(Return),
      MDD = rollapply(Close, width = window_size, FUN = calculate_MDD, fill = NA, align = "right"),
      VaR = rollapply(Return, width = window_size, FUN = calculate_VaR, fill = NA, align = "right")
    )
  
  # 标准化所有指标
  normalize <- function(x){ (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))}
  
  data <- data %>%
    mutate(
      H_norm = normalize(H_t), 
      ARV_norm = normalize(ARV),
      MDD_norm = normalize(MDD),
      VaR_norm = normalize(VaR),
      UST_norm = 1 - normalize(SMT)  # 反向处理负相关指标
    )
  
  # 计算雷达图面积 A
  calculate_radar_area <- function(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm) {
    r_values <- c(H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm)
    theta <- 2 * pi / 5
    area <- 0.5 * sum(r_values * c(r_values[-1], r_values[1]) * sin(theta))
    return(area)
  }
  
  # 应用面积计算函数
  data <- data %>%
    mutate(Radar_Area = pmap_dbl(select(., H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm), calculate_radar_area))
  
  return(data %>% select(Date, H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm, Radar_Area))
}

# # 使用估计的参数
# a <- 1.11552462
# b <- 1 - a
# p <- 0.02270796
# delay <- round(5.87825565)
# beta <- 0.58942281
 
# Parallel
#
# To modify the above algorithm for parallel computation, we can utilize the `parallel` and `foreach` packages in R. The modified code is as follows:
#
# ```r
# Load necessary libraries
library(parallel)
library(foreach)
library(doParallel)

# 设置并行计算的核数，这里设置为4个核
no_cores <- detectCores() - 1
cl <- makeCluster(no_cores)
registerDoParallel(cl)

# 创建不同的 a 参数组合
# a_values <- seq(0.00, 2, by = 0.1)
# a_values <- seq(0.00, 2, by = 0.05)
# a_values <- seq(1, 100, by = 1)
# a_values <- seq(0.01, 0.49, by = 0.02)

a_values <- 10^seq(-4, -0.4, by = 0.2)

LN <- 300  # 每个参数值模拟的轨道数
results <- data.frame(a = numeric(), Radar_Area = numeric(),
                      H_norm = numeric(), UST_norm = numeric(), ARV_norm= numeric(), 
                      MDD_norm = numeric(), VaR_norm = numeric()   )

# 使用并行计算来分析不同 a 值的多维不稳定性
results_list <- foreach(p = a_values, .packages = c("ggplot2", "dplyr", "zoo", "TTR", "magrittr",  "TTR", "purrr")) %dopar% {
  radar_areas <- numeric(LN)  # 存储多条轨道的雷达图面积
  H_norm <- numeric(LN) 
  UST_norm <- numeric(LN) 
  ARV_norm <- numeric(LN) 
  MDD_norm <- numeric(LN) 
  VaR_norm <- numeric(LN) 
  a <- 1.11552462
  # a <- 0
  b <- 1 - a
  # p <- 0.02270796
  # p <- 0.4
  delay <- round(5.87825565)
  # delay <- 100
  # beta <- 0.58942281
  beta <- 100
  for (ln in 1:LN) {
    # 模拟代理人模型
    model <- DelayedAsymmetricModel(a = a, b = b, p , delay , beta )
    model$simulate()
    
    # 获取模拟价格序列
    simulated_lnprices <- model$get_lnprice_series()[200:length(model$get_lnprice_series())]
    simulated_returns <- diff(simulated_lnprices)
    # 创建数据框
    simulated_data <- data.frame(
      Date = seq.Date(from = as.Date("2023-01-01"), by = "days", length.out = length(simulated_lnprices)),
      Close = simulated_lnprices,
      Return = c(NA, simulated_returns)
    )
    
    # 计算多维不稳定性
    stability_results <- calculate_stability_index(simulated_data, window_size = 120, VaR_confidence_level = 0.95)
    
    # 获取当前轨道的雷达图面积
    radar_areas[ln] <- mean(stability_results$Radar_Area, na.rm = TRUE)
    # 获取当前轨道的其他指标
    H_norm[ln] <- mean(stability_results$H_norm, na.rm = TRUE)
    UST_norm[ln] <- mean(stability_results$UST_norm, na.rm = TRUE)
    ARV_norm[ln] <- mean(stability_results$ARV_norm, na.rm = TRUE)
    MDD_norm[ln] <- mean(stability_results$MDD_norm, na.rm = TRUE)
    VaR_norm[ln] <- mean(stability_results$VaR_norm, na.rm = TRUE)
  }
  
  # 平均多条轨道的雷达图面积
  average_radar_area <- mean(radar_areas, na.rm = TRUE)
  # 平均多条轨道其他指标
  average_H_norm <- mean(H_norm, na.rm = TRUE)
  average_UST_norm <- mean(UST_norm, na.rm = TRUE)
  average_ARV_norm <- mean(ARV_norm, na.rm = TRUE)
  average_MDD_norm <- mean(MDD_norm, na.rm = TRUE)
  average_VaR_norm <- mean(VaR_norm, na.rm = TRUE)
  
  # 存储结果
  data.frame(a = a, 
             p = p, 
             delay = delay, 
             beta = beta, 
             Radar_Area = average_radar_area,
             H_norm = average_H_norm,
             UST_norm = average_UST_norm,
             ARV_norm = average_ARV_norm,
             MDD_norm = average_MDD_norm,
             VaR_norm = average_VaR_norm
  )
}

# 合并结果
results <- do.call(rbind, results_list)

# 停止并行计算
stopCluster(cl)

# 查看结果
print(results)

# 可视化结果
# 加载必要的库
library(ggplot2)
library(reshape2)  # 用于数据的整理

# 将结果数据框从宽格式转换为长格式，以便于画图
results_long <- melt(results, id.vars = "a", measure.vars = c("H_norm", "UST_norm", "ARV_norm", "MDD_norm", "VaR_norm", "Radar_Area"))

# 保存优化结果到文件
write.table(results, file = "in s vs log p ABM a delay beta 100.txt", row.names = FALSE, sep = ",")
# 

# 7. Radar Chart Pattern Analysis Under Extreme Risk Events ####
library(dplyr)
library(zoo)
library(purrr)
library(ggplot2)
library(fmsb)  # 用于绘制雷达图
# 假设 calculate_stability_index 函数已定义，并生成了含有以下变量的结果数据：
# Date, H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm, Radar_Area

# 读取数据并计算各指标
data <- readr::read_csv("WTIdata.csv") %>%
  mutate(Date = as.Date(Date, format = "%Y/%m/%d"))

result <- calculate_stability_index(data, window_size = 120, VaR_confidence_level = 0.95)

# 事件区间划分
extreme_events <- list(
  Crisis2008 = c(as.Date("2007-01-01"), as.Date("2009-12-31")),
  OilCrash = c(as.Date("2014-01-01"), as.Date("2016-12-31")),
  COVID2020 = c(as.Date("2020-01-01"), as.Date("2020-12-31")),
  Geopolitical = c(as.Date("2022-01-01"), as.Date("2024-10-17"))
)

# 平稳期：除去上述极端事件区间的数据
# 此处简单将极端事件区间外的数据视为平稳期
stable_period <- result %>% 
  filter(!(Date >= as.Date("2007-01-01") & Date <= as.Date("2009-12-31") |
             Date >= as.Date("2014-01-01") & Date <= as.Date("2016-12-31") |
             Date >= as.Date("2020-01-01") & Date <= as.Date("2020-12-31") |
             Date >= as.Date("2022-01-01")))

# 函数：绘制单个区间的雷达图
plot_radar_chart <- function(data_subset, title = "雷达图") {
  # 计算各指标的平均值
  avg_vals <- data_subset %>%
    summarise(
      H = mean(H_norm, na.rm = TRUE),
      UST = mean(UST_norm, na.rm = TRUE),
      ARV = mean(ARV_norm, na.rm = TRUE),
      MDD = mean(MDD_norm, na.rm = TRUE),
      VaR = mean(VaR_norm, na.rm = TRUE)
    ) %>% as.data.frame()
  
  # fmsb 雷达图需要指定最大值与最小值
  max_min <- data.frame(
    H = c(1, 0),
    UST = c(1, 0),
    ARV = c(1, 0),
    MDD = c(1, 0),
    VaR = c(1, 0)
  )
  
  radar_data <- rbind(max_min, avg_vals)
  
  radarchart(radar_data, axistype = 1,
             pcol = "red", pfcol = rgb(1,0,0,0.3), plwd = 2,
             cglcol = "grey", cglty = 1, axislabcol = "grey", caxislabels = seq(0,1,0.2),
             vlcex = 0.8,
             title = title)
}

# 绘制各极端事件区间的雷达图
par(mfrow = c(2,2))
for(event_name in names(extreme_events)){
  period <- extreme_events[[event_name]]
  event_data <- result %>% filter(Date >= period[1] & Date <= period[2])
  plot_radar_chart(event_data, title = paste(event_name, ""))
}

# 恢复绘图布局
par(mfrow = c(1,1))

# 对比MDI均值和波动性：分别计算极端事件区间与平稳期的MDI
mdi_stats <- function(data_subset){
  data_subset %>%
    summarise(
      MDI_mean = mean(Radar_Area, na.rm = TRUE),
      MDI_sd = sd(Radar_Area, na.rm = TRUE),
      Count = n()
    )
}

# 计算各极端事件区间MDI统计量
mdi_event_stats <- lapply(extreme_events, function(period) {
  result %>% filter(Date >= period[1] & Date <= period[2]) %>% mdi_stats()
})
mdi_event_stats <- bind_rows(mdi_event_stats, .id = "Event")

# 计算平稳期MDI统计量
mdi_stable_stats <- stable_period %>% mdi_stats() %>% mutate(Event = "Stable")

print("极端事件MDI统计量:")
print(mdi_event_stats)

print("平稳期MDI统计量:")
print(mdi_stable_stats)

# 绘制MDI随时间变化的箱线图：对比极端事件区间与平稳期
result <- result %>%
  mutate(Event = case_when(
    Date >= as.Date("2007-01-01") & Date <= as.Date("2009-12-31") ~ "Crisis2008",
    Date >= as.Date("2014-01-01") & Date <= as.Date("2016-12-31") ~ "OilCrash",
    Date >= as.Date("2020-01-01") & Date <= as.Date("2020-12-31") ~ "COVID2020",
    Date >= as.Date("2022-01-01") ~ "Geopolitical",
    TRUE ~ "Stable"
  ))
# 绘制MDI随时间变化的箱线图：对比极端事件区间与平稳期
result <- result %>%
  mutate(Event = case_when(
    Date >= as.Date("2007-01-01") & Date <= as.Date("2009-12-31") ~ "2008",
    Date >= as.Date("2014-01-01") & Date <= as.Date("2016-12-31") ~ "2014-2016",
    Date >= as.Date("2020-01-01") & Date <= as.Date("2020-12-31") ~ "2020",
    Date >= as.Date("2022-01-01") ~ "Geopolitical",
    TRUE ~ "Stable"
  ))

# Comparison of MDI distribution between different event intervals
ggplot(result, aes(x = Event, y = Radar_Area, fill = Event)) +
  geom_boxplot() +
  labs(title = "", x = " ", y = "MDI") +
  theme_minimal()

ggplot(result, aes(x = Event, y = Radar_Area, fill = Event)) +
  geom_boxplot() +
  labs(title = "不同事件区间MDI分布对比", x = "事件区间", y = "MDI（雷达图面积）") +
  theme_minimal()

# 统计检验：例如比较极端事件与平稳期的MDI均值差异（此处采用t检验，仅作为示例）
extreme_mdi <- result %>% filter(Event != "Stable") %>% pull(Radar_Area)
stable_mdi <- result %>% filter(Event == "Stable") %>% pull(Radar_Area)
t_test_res <- t.test(extreme_mdi, stable_mdi)
print(t_test_res)

# --
# 假设 calculate_stability_index 函数已经定义，并生成了 result 数据框，
# 其中 result 包含 Date, H_norm, UST_norm, ARV_norm, MDD_norm, VaR_norm, Radar_Area
# 加载必要包
library(dplyr)
library(zoo)
library(purrr)
library(ggplot2)
library(tidyr)
library(readr)
library(fmsb)  # 如果需要单独绘制雷达图

# 读取WTI数据（请确保WTIdata.csv中包含Date, Close, High, Low等列）
data <- read_csv("WTIdata.csv") %>%
  mutate(Date = as.Date(Date, format = "%Y/%m/%d"))

# 计算各指标及MDI
result <- calculate_stability_index(data, window_size = 120, VaR_confidence_level = 0.95)

# 合并原始收盘价数据到 result 中
plot_data <- result %>%
  left_join(data %>% select(Date, Close), by = "Date")

# 将数据转换成长格式，以便绘制分面图
plot_data_long <- plot_data %>%
  pivot_longer(cols = c("Close", "Radar_Area", "H_norm", "UST_norm", "ARV_norm", "MDD_norm", "VaR_norm"),
               names_to = "Variable", values_to = "Value")

# 定义极端事件区间数据框
extreme_events_df <- data.frame(
  Event = c("Crisis2008", "OilCrash", "COVID2020", "Geopolitical"),
  Start = as.Date(c("2007-01-01", "2014-01-01", "2020-01-01", "2022-01-01")),
  End   = as.Date(c("2009-12-31", "2016-12-31", "2020-12-31", "2024-10-17"))
)

# 绘制时间序列图，使用facet_wrap显示各变量，并在图中添加极端事件区间背景
ggplot(plot_data_long, aes(x = Date, y = Value)) +
  # 添加极端事件区间阴影（所有面板共用）
  geom_rect(data = extreme_events_df,
            inherit.aes = FALSE,
            aes(xmin = Start, xmax = End, ymin = -Inf, ymax = Inf),
            fill = "grey", alpha = 0.2) +
  geom_line(color = "blue") +
  facet_wrap(~ Variable, scales = "free_y", ncol = 1) +
  labs( x = "Date", y = "") +
  theme_minimal() +
  theme(strip.text = element_text(size = 12))

# 绘制时间序列图，使用facet_wrap显示各变量，并在图中添加极端事件区间背景
ggplot(plot_data_long, aes(x = Date, y = Value)) +
  # 添加极端事件区间阴影（所有面板共用）
  geom_rect(data = extreme_events_df,
            inherit.aes = FALSE,
            aes(xmin = Start, xmax = End, ymin = -Inf, ymax = Inf),
            fill = "grey", alpha = 0.2) +
  geom_line(color = "blue") +
  facet_wrap(~ Variable, scales = "free_y", ncol = 1) +
  labs(title = "WTI原油期货收盘价及多维不稳定性指标随时间变化",
       x = "date", y = "数值") +
  theme_minimal() +
  theme(strip.text = element_text(size = 12))

# --
  # 将变量转换为因子，按照指定顺序排列
  plot_data_long <- plot_data %>%
  pivot_longer(cols = c("Close", "Radar_Area", "H_norm", "UST_norm", "ARV_norm", "MDD_norm", "VaR_norm"),
               names_to = "Variable", values_to = "Value") %>%
  mutate(Variable = factor(Variable, 
                           levels = c("Close", "Radar_Area", "H_norm", "UST_norm", "ARV_norm", "MDD_norm", "VaR_norm")))

# 定义新的标签映射：将"Radar_Area"替换为"MDI"，"H_norm"替换为"H"等
facet_labels <- c("Close" = "Close", 
                  "Radar_Area" = "MDI", 
                  "H_norm" = "H", 
                  "UST_norm" = "UST", 
                  "ARV_norm" = "ARV", 
                  "MDD_norm" = "MDD", 
                  "VaR_norm" = "VaR")

# 绘制时间序列图，按照新顺序和标签显示各变量，并在图中添加极端事件区间背景
ggplot(plot_data_long, aes(x = Date, y = Value)) +
  geom_rect(data = extreme_events_df,
            inherit.aes = FALSE,
            aes(xmin = Start, xmax = End, ymin = -Inf, ymax = Inf),
            fill = "grey", alpha = 0.2) +
  geom_line(color = "blue") +
  facet_wrap(~ Variable, scales = "free_y", ncol = 1,
             labeller = as_labeller(facet_labels)) +
  labs(title = " ",
       x = "Date", y = " ") +
  theme_minimal() +
  theme(strip.text = element_text(size = 10))