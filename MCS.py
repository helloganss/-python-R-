import numpy as np
import pandas as pd
from scipy.stats import lognorm, uniform, triang

# ====================== 1. 基础参数设置（完全按你文献Table S2/S3）======================
# 1.1 模拟次数（建议10000次，论文里常用）
n_sim = 10000

# 1.2 暴露参数分布（儿童/成人）
params = {
    "children": {
        "BW": lognorm(s=1.96/19.6, scale=19.6),       # Log-normal(19.6,1.96)
        "IngR": lognorm(s=50/100, scale=100),          # Log-normal(100,50)
        "SA": 0.23 * 10000,                            # 固定值：0.23 m² → 2300 cm²
        "AF": lognorm(s=1.2/0.65, scale=0.65),          # Log-normal(0.65,1.2)
        # 修正三角分布参数
        "EF": triang(c=(350-180)/(365-180), loc=180, scale=365-180),
        "ED": uniform(loc=0, scale=6),                 # Uniform(0,6)
        "AT_noncancer": 6*365,
        "AT_cancer": 70*365
    },
    "female": {
        "BW": lognorm(s=8.03/57.59, scale=57.59),
        "IngR": lognorm(s=75/50, scale=50),
        "SA": 0.49 * 10000,
        "AF": lognorm(s=0.54/0.49, scale=0.49),
        "EF": triang(c=(350-180)/(365-180), loc=180, scale=365-180),
        "ED": uniform(loc=0, scale=24),
        "AT_noncancer": 24*365,
        "AT_cancer": 70*365
    },
    "male": {
        "BW": lognorm(s=8.72/67.55, scale=67.55),
        "IngR": lognorm(s=75/50, scale=50),
        "SA": 0.54 * 10000,
        "AF": lognorm(s=0.54/0.49, scale=0.49),
        "EF": triang(c=(350-180)/(365-180), loc=180, scale=365-180),
        "ED": uniform(loc=0, scale=24),
        "AT_noncancer": 24*365,
        "AT_cancer": 70*365
    }
}

# 1.3 毒性参数（Table S3）
toxic_params = {
    "As": {
        "RfD_ing": 3.00E-04, "RfD_der": 1.23E-04,
        "SF_ing": 1.5, "SF_der": 36.6, "carcinogenic": True
    },
    "Cd": {
        "RfD_ing": 1.00E-03, "RfD_der": 1.00E-05,
        "SF_ing": 6.1, "SF_der": 20.0, "carcinogenic": True
    },
    "Cr": {
        "RfD_ing": 3.00E-03, "RfD_der": 6.00E-05,
        "SF_ing": 0.5, "SF_der": 20.0, "carcinogenic": True
    },
    "Cu": {
        "RfD_ing": 4.00E-02, "RfD_der": 1.20E-02,
        "SF_ing": None, "SF_der": None, "carcinogenic": False
    },
    "Pb": {
        "RfD_ing": 3.50E-03, "RfD_der": 5.25E-04,
        "SF_ing": 0.0085, "SF_der": None, "carcinogenic": True
    },
    "Ni": {
        "RfD_ing": 2.00E-02, "RfD_der": 5.40E-03,
        "SF_ing": None, "SF_der": None, "carcinogenic": False
    },
    "Zn": {
        "RfD_ing": 3.00E-01, "RfD_der": 6.00E-02,
        "SF_ing": None, "SF_der": None, "carcinogenic": False
    }
}
metals = list(toxic_params.keys())

# ====================== 2. 读取重金属浓度数据 ======================
df = pd.read_excel("data2.xlsx")
# 取第一个样品做蒙特卡洛模拟
conc = df.loc[0, metals].to_dict()


# ====================== 3. 蒙特卡洛模拟函数 ======================
def monte_carlo_risk(group):
    p = params[group]
    # 3.1 抽样参数
    BW = p["BW"].rvs(n_sim)
    IngR = p["IngR"].rvs(n_sim)
    SA = np.full(n_sim, p["SA"])
    AF = p["AF"].rvs(n_sim)
    EF = p["EF"].rvs(n_sim)
    ED = p["ED"].rvs(n_sim)

    # 3.2 初始化结果数组
    HI = np.zeros(n_sim)
    TCR = np.zeros(n_sim)

    for m in metals:
        tp = toxic_params[m]
        C = conc[m]

        # --- 经口摄入ADD ---
        add_ing = (C * IngR * EF * ED) / (BW * p["AT_noncancer"]) * 1e-6
        # --- 皮肤接触ADD ---
        abf = 0.01 if tp["carcinogenic"] else 0.001
        at = p["AT_cancer"] if tp["carcinogenic"] else p["AT_noncancer"]
        add_der = (C * SA * AF * abf * EF * ED) / (BW * at) * 1e-6

        # --- 非致癌风险HQ ---
        hq_ing = add_ing / tp["RfD_ing"]
        hq_der = add_der / tp["RfD_der"]
        HI += hq_ing + hq_der

        # --- 致癌风险CR ---
        if tp["carcinogenic"]:
            cr = add_ing * tp["SF_ing"]
            if tp["SF_der"] is not None:
                cr += add_der * tp["SF_der"]
            TCR += cr

    return HI, TCR


# ====================== 4. 运行模拟 ======================
print(f"开始蒙特卡洛模拟，模拟次数：{n_sim}")
hi_child, tcr_child = monte_carlo_risk("children")
hi_female, tcr_female = monte_carlo_risk("female")
hi_male, tcr_male = monte_carlo_risk("male")


# ====================== 5. 输出CDF数据 ======================
def get_cdf_data(arr, group_name, risk_type):
    arr_sorted = np.sort(arr)
    prob = np.arange(1, len(arr_sorted) + 1) / len(arr_sorted)
    return pd.DataFrame({# 绘图函数（一次画HI或TCR）
        "Value": arr_sorted,
        "Probability": prob,
        "Group": group_name,
        "RiskType": risk_type
    })


# 合并HI和TCR的CDF数据
hi_data = pd.concat([
    get_cdf_data(hi_child, "Children", "HI"),
    get_cdf_data(hi_female, "Adult females", "HI"),
    get_cdf_data(hi_male, "Adult males", "HI")
])
tcr_data = pd.concat([
    get_cdf_data(tcr_child, "Children", "TCR"),
    get_cdf_data(tcr_female, "Adult females", "TCR"),
    get_cdf_data(tcr_male, "Adult males", "TCR")
])
all_data = pd.concat([hi_data, tcr_data])

# 保存结果
all_data.to_excel("蒙特卡洛_CDF数据.xlsx", index=False)
print("✅ 模拟完成，CDF数据已保存到 蒙特卡洛_CDF数据.xlsx")


# ====================== 6. 输出关键统计值 ======================
def print_stats(arr, name):
    p50 = np.percentile(arr, 50)
    p95 = np.percentile(arr, 95)
    print(f"{name}: 中位数={p50:.2E}, 95%分位数={p95:.2E}")


print("\n=== HI 统计结果 ===")
print_stats(hi_child, "Children")
print_stats(hi_female, "Adult females")
print_stats(hi_male, "Adult males")

print("\n=== TCR 统计结果 ===")
print_stats(tcr_child, "Children")
print_stats(tcr_female, "Adult females")
print_stats(tcr_male, "Adult males")

# ====================== 7. 输出 TCR > 1E-6 的概率 ======================
def calc_prob_above_threshold(arr, threshold):
    count = np.sum(arr > threshold)
    prob = count / len(arr) * 100
    return prob

threshold = 1e-6
print(f"\n=== TCR > {threshold:.0E} 的概率 ===")
prob_child = calc_prob_above_threshold(tcr_child, threshold)
prob_female = calc_prob_above_threshold(tcr_female, threshold)
prob_male = calc_prob_above_threshold(tcr_male, threshold)

print(f"Children ({prob_child:.2f}%) > {threshold:.0E}")
print(f"Adult females ({prob_female:.2f}%) > {threshold:.0E}")
print(f"Adult males ({prob_male:.2f}%) > {threshold:.0E}")