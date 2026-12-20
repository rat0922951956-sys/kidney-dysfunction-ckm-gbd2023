# 方案三（CKM 全口径：Kidney dysfunction 归因 CKD + CVD 联合负担）全量实证结果汇总

- 运行时间：2026-12-17 21:33:49
- 覆盖范围：204 国 + 6 WHO 区域 + 21 GBD 亚区（1990–2023），成功关联 191 国 HDI 与 191 国 WHO UHC 指数

## 1. 2023 年“肾功能受损冰山结构”全景（Deaths）
- **全人群（All ages）**：总归因死亡 **3,709,813** 例；其中直接死于 CKD **1,519,732** 例（41.0%），归因心血管病 **2,190,081** 例（**59.0%**）
- **65+ 老年人群**：总归因死亡 **2,769,602** 例（ASMR = **288.40**/10万）；其中直接死于 CKD **1,032,667** 例（37.3%），归因心血管病 **1,736,936** 例（**62.7%**，含 IHD 1,170,608 / Stroke 543,791 / PAD 22,538）

## 2. HDI 与 WHO UHC 公平性关联（Spearman 相关，65+）
- **总归因 ASMR vs. HDI** (n=191): rs = **-0.519** (P = 1.516e-14)
- **CVD/CKD 死亡比值 vs. HDI** (n=191): rs = **-0.032** (P = 6.602e-01)
- **总归因 ASMR vs. WHO UHC 指数** (n=191): rs = **-0.463** (P = 1.537e-11)

## 3. 2000–2023 年趋势（APC）与 Das Gupta 分解（65+ Global）
- **All causes**：ASMR APC = **-1.15%** (Decreasing)
- **Attributable CVD**：ASMR APC = **-1.72%** (Decreasing)
- **Direct CKD**：ASMR APC = **0.05%** (Stable)
- **IHD**：ASMR APC = **-1.4%** (Decreasing)
- **PAD**：ASMR APC = **-1.52%** (Decreasing)
- **Stroke**：ASMR APC = **-2.33%** (Decreasing)
- **Das Gupta 分解最大恒等式残差**：1.86e-09

## 4. 5 模型竞技选优与 2050 双情景预测（65+ Global 死亡）
- **最优模型**：**ARIMA**（见 `TableS2_Five_Model_Benchmark_CKM.csv`）
- **UN WPP 2024 纯人口学情景 2050**：总归因死亡 **6,294,434** 例（Direct CKD **2,340,810** 例；Attributable CVD **3,953,625** 例）
- **GBD 2023 ARIMA 外推情景 2050**：总归因死亡 **4,312,253** 例（95% PI: 3,134,666–5,489,839；去 COVID 偏差 **45.71%**）；其中 Direct CKD **1,946,662** 例，Attributable CVD **2,303,363** 例
