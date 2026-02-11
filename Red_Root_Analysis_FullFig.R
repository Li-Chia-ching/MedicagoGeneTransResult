# ==============================================================================
# 0. 环境准备与数据检查 (Environment Setup)
# ==============================================================================
# 检查并加载必要的包
packages <- c("ggplot2", "tidyr", "dplyr", "stringr", "ggpubr", "ggsci", "scales", "ggcorrplot", "corrplot")
new_packages <- packages[!(packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) install.packages(new_packages)
library(ggplot2)
library(tidyr)
library(dplyr)
library(stringr)
library(ggpubr)
library(ggsci)
library(scales)
library(ggcorrplot)
library(corrplot)

# --- 智能数据加载 ---
# 既然数据已导入 Environment，我们直接引用。
# 容错处理：检查对象名是 'red_root' 还是 'red_root.csv' (RStudio有时会保留后缀)
if(exists("red_root.csv")) { red_root <- `red_root.csv` }
if(exists("root_length.csv")) { root_length <- `root_length.csv` }
# 最终检查
if(!exists("red_root") | !exists("root_length")) {
  stop("错误：在Environment中未找到名为 'red_root' 或 'root_length' 的数据框。请确保已导入数据。")
}

# --- 创建带有时间戳的输出文件夹 ---
timestamp <- format(Sys.time(), "%Y-%m-%d_%H-%M")
output_dir <- paste0("Results_", timestamp)
dir.create(output_dir, showWarnings = FALSE)
message(paste("输出文件夹创建：", output_dir))

# ==============================================================================
# 1. 数据清洗与特征工程 (Data Cleaning)
# ==============================================================================
# --- 清洗 red_root 数据 ---
red_root_clean <- red_root %>%
  # 提取地区 (Region) 和 AS浓度
  # 假设 Variety 格式如 "Huaiyang_as200"
  mutate(
    Region = str_split(Variety, "_", simplify = TRUE)[,1],
    # 提取数字作为 AS 浓度，如果是 ck 则设为 0
    AS_String = str_split(Variety, "_", simplify = TRUE)[,2],
    AS_Conc = as.numeric(str_extract(AS_String, "\\d+"))
  ) %>%
  mutate(AS_Conc = ifelse(is.na(AS_Conc), 0, AS_Conc)) %>%
  # 设置因子水平，确保图表按浓度逻辑排序
  mutate(Treatment = factor(AS_String, levels = c("ck", "as0", "as100", "as200")))

# --- 清洗 root_length 数据 ---
root_length_long <- root_length %>%
  pivot_longer(cols = c("Length_CK", "Length_Red"), # 修正为列名
               names_to = "Group",
               values_to = "Length") %>%
  filter(!is.na(Length)) %>%
  mutate(Group = factor(Group,
                        levels = c("Length_CK", "Length_Red"),
                        labels = c("Control (CK)", "RUBY Transgenic")))

# ==============================================================================
# 2. 基础可视化 (Fig 1 & Fig 2)
# ==============================================================================
# --- Fig 1: 转化效率对比 (Transformation Efficiency) ---
plot_data_eff <- red_root_clean %>%
  filter(Treatment != "ck") %>%
  pivot_longer(cols = c("Transient_Rate_DAY10", "Stable_Rate_DAY30"),
               names_to = "Stage", values_to = "Rate") %>%
  mutate(Stage = factor(Stage,
                        levels = c("Transient_Rate_DAY10", "Stable_Rate_DAY30"),
                        labels = c("Transient (Day 10)", "Stable (Day 30)")))
write.csv(plot_data_eff, file.path(output_dir, "Fig1_data.csv"), row.names = FALSE)
p1 <- ggplot(plot_data_eff, aes(x = Treatment, y = Rate, fill = Stage)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7, color = "black", linewidth = 0.2) +
  facet_grid(~Region) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0,0), limits = c(0, 0.65)) +
  scale_fill_npg() +
  theme_pubr() +
  theme(strip.background = element_rect(fill = "gray95", color = NA),
        strip.text = element_text(face = "bold", size = 12),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.position = "top",
        legend.title = element_blank()) +
  labs(title = "Fig 1. Comparison of Transformation Efficiencies", x = "Acetosyringone (AS) Concentration", y = "Transformation Rate (%)")
ggsave(file.path(output_dir, "Fig1_Transformation_Efficiency.pdf"), p1, width = 10, height = 6, dpi = 600)
ggsave(file.path(output_dir, "Fig1_Transformation_Efficiency.png"), p1, width = 10, height = 6, dpi = 600)

# --- Fig 2: 根系生长抑制 (Root Inhibition) ---
write.csv(root_length_long, file.path(output_dir, "Fig2_data.csv"), row.names = FALSE)
p2 <- ggplot(root_length_long, aes(x = Group, y = Length, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.4, color = NA) +
  geom_boxplot(width = 0.2, color = "black", alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.1, size = 2, alpha = 0.6, color = "black") +
  stat_compare_means(method = "t.test", label.y = max(root_length_long$Length) * 1.05, label.x = 1.3, size = 5) +
  scale_fill_manual(values = c("#8491B4FF", "#DC0000FF")) +
  theme_pubr() +
  theme(legend.position = "none") +
  labs(title = "Fig 2. Impact of RUBY Expression on Root Elongation", y = "Root Length (mm)", x = NULL)
ggsave(file.path(output_dir, "Fig2_Root_Inhibition.pdf"), p2, width = 5, height = 6, dpi = 600)
ggsave(file.path(output_dir, "Fig2_Root_Inhibition.png"), p2, width = 5, height = 6, dpi = 600)

# ==============================================================================
# 3. 深度挖掘可视化 (Fig 3 & Fig 4 - Deep Insights)
# ==============================================================================
# --- Fig 3: 优化版相关性热图 (Correlation Heatmap with Significance Stars) ---
# 验证：叶片红斑是否能预测稳定转化？
corr_cols <- c("Transient_Rate_DAY10", "Stable_Rate_DAY15", "Stable_Rate_DAY30", "White_Root_Rate", "Red_Spot_Rate_DAY30")
if(all(corr_cols %in% colnames(red_root_clean))) {
  corr_data <- red_root_clean %>% 
    filter(Treatment != "ck") %>% 
    select(all_of(corr_cols)) %>%
    rename(
      "Transient\n(D10)" = Transient_Rate_DAY10,
      "Stable\n(D15)" = Stable_Rate_DAY15,
      "Stable\n(D30)" = Stable_Rate_DAY30,
      "White Root\n(%)" = White_Root_Rate,
      "Leaf Red Spot\n(%)" = Red_Spot_Rate_DAY30
    )
  write.csv(corr_data, file.path(output_dir, "Fig3_data.csv"), row.names = FALSE)
  
  M <- cor(corr_data, use = "complete.obs")
  testRes <- cor.mtest(corr_data, conf.level = 0.95)
  
  # 保存为 PDF (矢量图)
  pdf(file.path(output_dir, "Fig3_Correlation_Heatmap.pdf"), width = 6, height = 6)
  corrplot(M, method = "color", 
           col = COL2('RdBu', 10), 
           type = "lower", 
           order = "original", 
           addCoef.col = "black", 
           number.cex = 1.0, 
           tl.col = "black", 
           tl.srt = 45, 
           p.mat = testRes$p, 
           sig.level = 0.05, 
           insig = "label_sig", 
           pch.col = "red", 
           pch.cex = 1.5, 
           diag = FALSE,
           title = "Fig 3. Correlation Matrix of Transformation Indicators",
           mar = c(0,0,1,0))  # 添加标题并调整边距
  dev.off()
  
  # 保存为 PNG (位图)
  png(file.path(output_dir, "Fig3_Correlation_Heatmap.png"), width = 2000, height = 2000, res = 300)
  corrplot(M, method = "color", 
           col = COL2('RdBu', 10), 
           type = "lower", 
           order = "original", 
           addCoef.col = "black", 
           number.cex = 1.0, 
           tl.col = "black", 
           tl.srt = 45, 
           p.mat = testRes$p, 
           sig.level = 0.05, 
           insig = "label_sig", 
           pch.col = "red", 
           pch.cex = 1.5, 
           diag = FALSE,
           title = "Fig 3. Correlation Matrix of Transformation Indicators",
           mar = c(0,0,1,0))
  dev.off()
} else {
  message("警告：缺少相关性分析所需的列，跳过 Fig 3")
}

# --- Fig 4: 基因型 x AS浓度 交互作用 (GxE Interaction) ---
# 揭示：AS对不同品种的相反作用
trend_data <- red_root_clean %>%
  filter(Treatment != "ck") %>%
  group_by(Region, AS_Conc) %>%
  summarise(Mean_Stable = mean(Stable_Rate_DAY30, na.rm = TRUE), .groups = 'drop')
write.csv(trend_data, file.path(output_dir, "Fig4_data.csv"), row.names = FALSE)
p4 <- ggplot(trend_data, aes(x = AS_Conc, y = Mean_Stable, color = Region, group = Region)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 4, shape = 18) +
  scale_x_continuous(breaks = c(0, 100, 200), labels = c("0 µM", "100 µM", "200 µM")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0,0)) +
  scale_color_npg() +
  theme_pubr() +
  labs(title = "Fig 4. Genotype-Specific Response to Acetosyringone",
       subtitle = "Divergent effects: AS promotes in some genotypes but inhibits in others",
       x = "AS Concentration", y = "Mean Stable Transformation Rate (Day 30)")
ggsave(file.path(output_dir, "Fig4_AS_Interaction.pdf"), p4, width = 7, height = 5, dpi = 600)
ggsave(file.path(output_dir, "Fig4_AS_Interaction.png"), p4, width = 7, height = 5, dpi = 600)

message("所有图表 (Fig 1-4) 绘制完成！结果已保存至：", output_dir)
