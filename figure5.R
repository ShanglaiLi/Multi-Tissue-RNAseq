# 加载必要的包
library(ggplot2)
library(dplyr)
# 创建数据框
#figure5A
data <- data.frame(
  alternative = c("A3", "A5", "AF", "AL", "MX", "RI", "SE"),
  count = c(6925, 8241, 10801, 2180, 1559, 2323, 14691)
)
# 计算总和
total_count <- sum(data$count)
# 计算占比
data <- data %>%
  mutate(percentage = count / total_count * 100)
# 绘制占比柱状图
ggplot(data, aes(x = alternative, y = percentage, fill = alternative)) +
  geom_bar(stat = "identity") +
  labs(title = "",
       x = "",
       y = "Percentage (%)") +scale_fill_brewer(palette = "Set2") +
  theme_bw()+ #去掉背景颜色
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),#添加横纵坐标轴
        panel.border = element_blank()) +
  theme(legend.position = "none",axis.title.x = element_text(color="black"),
        axis.title.y = element_text(color="black"),axis.text = element_text(color = "black") ) +
  geom_text(
    aes(label = paste0(round(percentage, 1), "%")),
    vjust = -0.3,          # 微调垂直位置
    size = 3.5,            # 调整字体大小
    color = "black"        # 字体颜色
  ) # 添加百分比标签
#figure5B
# 加载必要的包
library(ggplot2)
# 创建数据框
data <- data.frame(
  tissue = c("testis", "hypothalamic", "ovdiuct", "pineal", "liver", 
             "muscle", "ovary", "pituitary", "placenta", "uters"),
  amount = c(1201, 1935, 8090, 7487, 7185, 4397, 10904, 1374, 9932, 11054)
)
# 绘制折线图
ggplot(data, aes(x = tissue, y = amount, group = 1)) +
  geom_line(color = "black") +  # 添加折线
  geom_point(color = "blue", size = 1) +  # 添加数据点
  labs(title = "",
       x = "",
       y = "") +
  theme_bw()+ #去掉背景颜色
  theme(axis.text.x = element_text(angle = 45, hjust = 1), # 旋转 x 轴文本
        axis.text = element_text(colour = "black"),
        axis.line = element_line(colour = "black"))

#figure5C
# 加载必要的包
library(ggplot2)
library(reshape2)
library(dplyr)
# 创建数据框
data <- data.frame(
  tissue = c("testis", "hypothalamic", "ovdiuct", "pineal", "liver", 
             "muscle", "ovary", "pituitary", "placenta", "uters"),
  A3 = c(383, 497, 1624, 1792, 1712, 1111, 2033, 411, 2099, 2210),
  A5 = c(234, 308, 1606, 1278, 1492, 790, 2158, 196, 2076, 2186),
  AF = c(65, 270, 1771, 1117, 1018, 540, 2477, 244, 1787, 2245),
  AL = c(89, 113, 442, 473, 338, 156, 546, 73, 342, 536),
  MX = c(17, 33, 163, 168, 165, 120, 265, 22, 262, 294),
  RI = c(133, 136, 403, 567, 488, 278, 523, 79, 507, 564),
  SE = c(280, 578, 2081, 2092, 1972, 1402, 2902, 349, 2859, 3019)
)
# 将数据转换为长格式
data_long <- melt(data, id.vars = "tissue", variable.name = "type", value.name = "amount")
# 计算每个组织的总数
data_long <- data_long %>%
  group_by(tissue) %>%
  mutate(total = sum(amount)) %>%
  ungroup() %>%
  mutate(percentage = amount / total * 100)  # 计算占比
# 绘制堆积柱状图
ggplot(data_long, aes(x = tissue, y = percentage, fill = type)) +
  geom_bar(stat = "identity") +  # 使用身份统计
  labs(title = "",
       x = "Tissue",
       y = "Percentage (%)") +
  theme_bw()+ #去掉背景颜色
  theme(axis.text.x = element_text(angle = 45, hjust = 1,,size = 10),# 旋转 x 轴文本
        axis.title.y = element_text(color="black"),axis.text = element_text(color = "black")) + 
  scale_fill_brewer(palette = "Set3")  # 使用调色板

