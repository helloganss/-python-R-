library(readxl)
library(ggplot2)
library(scales)
library(dplyr)

# 读取数据
df <- read_excel("蒙特卡洛_CDF数据.xlsx")

# 科学计数法标签（两个图共用，保留）
label_sci <- function(x) {
  sapply(x, function(val) {
    if (val == 0) return("0")
    fmt <- format(val, scientific = TRUE, trim = TRUE)
    parse(text = gsub("e", "%*%10^", fmt))
  })
}

###########################################################################
# 一、独立绘制 TCR 图（可单独修改所有参数，不影响 HI）
###########################################################################
p_tcr <- ggplot(df %>% filter(RiskType == "TCR")) +
  # 风险分级背景色块
  annotate("rect", xmin=1e-8, xmax=1e-6, ymin=0, ymax=1, fill="#E8F4FD", alpha=0.4) +
  annotate("rect", xmin=1e-6, xmax=1e-4, ymin=0, ymax=1, fill="#FFF9C4", alpha=0.4) +
  annotate("rect", xmin=1e-4, xmax=1.5e-2, ymin=0, ymax=1, fill="#FFE5E5", alpha=0.4) +
  # CDF 曲线
  geom_line(aes(x=Value, y=Probability, color=Group), linewidth=0.6) +
  # 阈值虚线
  geom_vline(xintercept = c(1e-6, 1e-4), linetype="dashed", color="black", linewidth=0.6) +
  geom_hline(yintercept=0.95, linetype="dashed", color="black", linewidth=0.6) +
  # X 轴（对数坐标）
  scale_x_log10(
    limits = c(1e-8, 1.5e-2),
    breaks = 10^seq(-8, -2, 1),
    expand = c(0,0),
    labels = label_sci
  ) +
  # Y 轴
  scale_y_continuous(limits=c(0,1), breaks=seq(0,1,0.2), expand=c(0,0)) +
  # 配色
  scale_color_manual(values=c(
    "Children"="#42A5F5",
    "Adult females"="#E53935",
    "Adult males"="#43A047"),
  limits = c("Children", "Adult males", "Adult females")
  ) +
  # 标签
  labs(x=NULL, y="Probability", color=NULL) +
  # 主题
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    text = element_text(family = "Times New Roman", face = "bold"),
    axis.text.x = element_text(size=8, family="Times New Roman", face="bold"),
    legend.position = "top",
    legend.text = element_text(size=10),
    panel.border = element_rect(linewidth=0.8, color="black", fill=NA)
  )

# 保存 TCR 图
ggsave("Figures/TCR_CDF_5.pdf", p_tcr, width=12, height=9, units="cm", dpi=300, bg="white", device = cairo_pdf)

###########################################################################
# 二、独立绘制 HI 图（完全独立，可自由修改）
###########################################################################
p_hi <- ggplot(df %>% filter(RiskType == "HI")) +
  # 风险分级背景色块
  annotate("rect", xmin=1e-5, xmax=1e0, ymin=0, ymax=1, fill="#E8F4FD", alpha=0.4) +
  annotate("rect", xmin=1e0, xmax=1.5e1, ymin=0, ymax=1, fill="#FFE5E5", alpha=0.4) +
  # CDF 曲线
  geom_line(aes(x=Value, y=Probability, color=Group), linewidth=0.6) +
  # 阈值虚线
  geom_vline(xintercept = c(1e0), linetype="dashed", color="black", linewidth=0.6) +
  geom_hline(yintercept=0.95, linetype="dashed", color="black", linewidth=0.6) +
  # X 轴（对数坐标）
  scale_x_log10(
    limits = c(1e-5, 1.5e1),
    breaks = 10^seq(-5, 1, 1),
    expand = c(0,0),
    labels = label_sci
  ) +
  # Y 轴
  scale_y_continuous(limits=c(0,1), breaks=seq(0,1,0.2), expand=c(0,0)) +
  # 配色
  scale_color_manual(values=c(
    "Children"="#42A5F5",
    "Adult females"="#E53935",
    "Adult males"="#43A047"
    ),
  limits = c("Children", "Adult males", "Adult females")
  ) +
  # 标签
  labs(x=NULL, y="Probability", color=NULL) +
  # 主题
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    text = element_text(family = "Times New Roman", face = "bold"),
    axis.text.x = element_text(size=8, family="Times New Roman", face="bold"),
    legend.position = "top",
    legend.text = element_text(size=10),
    panel.border = element_rect(linewidth=0.8, color="black", fill=NA)
  )

# 保存 HI 图
ggsave("Figures/HI_CDF_5.pdf", p_hi, width=12, height=9, units="cm", dpi=300, bg="white", device = cairo_pdf)