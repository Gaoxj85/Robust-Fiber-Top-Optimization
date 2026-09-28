import numpy as np
import scipy.stats as stats
import matplotlib.pyplot as plt
import time
import json

# 设置随机种子基准，保证可复现
np.random.seed(2026)

# ==========================================
# 1. 精确理论解析解 (Exact Analytical Moments)
# ==========================================
def exact_direction_moments(mu, sigma):
    E_cos2 = 0.5 * (1.0 + np.cos(2*mu) * np.exp(-2 * sigma**2))
    E_sin2 = 0.5 * (1.0 - np.cos(2*mu) * np.exp(-2 * sigma**2))
    E_cos4 = (3.0 + 4.0 * np.cos(2*mu) * np.exp(-2 * sigma**2) + np.cos(4*mu) * np.exp(-8 * sigma**2)) / 8.0
    E_sin4 = (3.0 - 4.0 * np.cos(2*mu) * np.exp(-2 * sigma**2) + np.cos(4*mu) * np.exp(-8 * sigma**2)) / 8.0
    E_cos2_sin2 = (1.0 - np.cos(4*mu) * np.exp(-8 * sigma**2)) / 8.0
    return {
        "Xi2_11": E_cos2,
        "Xi2_22": E_sin2,
        "Xi4_1111": E_cos4,
        "Xi4_2222": E_sin4,
        "Xi4_1122": E_cos2_sin2
    }

def exact_magnitude_moments(mu1, mu2, sig1, sig2, rho):
    cov12 = rho * sig1 * sig2
    E_h1_2 = mu1**2 + sig1**2
    E_h2_2 = mu2**2 + sig2**2
    E_h1_4 = mu1**4 + 6 * mu1**2 * sig1**2 + 3 * sig1**4
    E_h2_4 = mu2**4 + 6 * mu2**2 * sig2**2 + 3 * sig2**4
    E_X2_Y2 = sig1**2 * sig2**2 + 2 * cov12**2
    E_h1_2_h2_2 = E_X2_Y2 + mu2**2 * sig1**2 + 4 * mu1 * mu2 * cov12 + mu1**2 * sig2**2 + mu1**2 * mu2**2
    return {
        "Xi2_11": E_h1_2,
        "Xi2_22": E_h2_2,
        "Xi4_1111": E_h1_4,
        "Xi4_2222": E_h2_4,
        "Xi4_1122": E_h1_2_h2_2
    }

# ==========================================
# 2. 独立重复采样统计函数
# ==========================================
def run_repeated_sampling_direction(mu, sigma, N, M=20):
    t_list = []
    records = {k: [] for k in ["Xi2_11", "Xi2_22", "Xi4_1111", "Xi4_2222", "Xi4_1122"]}
    for m in range(M):
        t0 = time.time()
        ang = np.random.normal(mu, sigma, N)
        xi1 = np.cos(ang)
        xi2 = np.sin(ang)
        records["Xi2_11"].append(np.mean(xi1**2))
        records["Xi2_22"].append(np.mean(xi2**2))
        records["Xi4_1111"].append(np.mean(xi1**4))
        records["Xi4_2222"].append(np.mean(xi2**4))
        records["Xi4_1122"].append(np.mean((xi1**2) * (xi2**2)))
        t_list.append(time.time() - t0)
    return records, t_list

def run_repeated_sampling_magnitude(mu1, mu2, sig1, sig2, rho, N, M=20):
    mean_vec = [mu1, mu2]
    cov_mat = [[sig1**2, rho*sig1*sig2], [rho*sig1*sig2, sig2**2]]
    t_list = []
    records = {k: [] for k in ["Xi2_11", "Xi2_22", "Xi4_1111", "Xi4_2222", "Xi4_1122"]}
    for m in range(M):
        t0 = time.time()
        R = np.random.multivariate_normal(mean_vec, cov_mat, N)
        h1 = R[:, 0]
        h2 = R[:, 1]
        records["Xi2_11"].append(np.mean(h1**2))
        records["Xi2_22"].append(np.mean(h2**2))
        records["Xi4_1111"].append(np.mean(h1**4))
        records["Xi4_2222"].append(np.mean(h2**4))
        records["Xi4_1122"].append(np.mean((h1**2) * (h2**2)))
        t_list.append(time.time() - t0)
    return records, t_list

# 计算统计量：均值、标准差、变异系数、95%置信区间半宽
def compute_stats(records, exact_dict, M=20):
    # t分布或正态临界值 (M=20, df=19, t_0.025 = 2.093)
    t_crit = stats.t.ppf(0.975, df=M-1)
    stats_dict = {}
    for k, vals in records.items():
        arr = np.array(vals)
        mean_val = np.mean(arr)
        std_val = np.std(arr, ddof=1)
        cov_val = (std_val / mean_val) * 100.0  # %
        ci_half = t_crit * std_val / np.sqrt(M)
        mean_bias = abs(mean_val - exact_dict[k]) / exact_dict[k] * 100.0
        stats_dict[k] = {
            "exact": exact_dict[k],
            "mean": mean_val,
            "std": std_val,
            "cov": cov_val,
            "ci_half": ci_half,
            "ci_lower": mean_val - ci_half,
            "ci_upper": mean_val + ci_half,
            "mean_bias": mean_bias,
            "raw": arr
        }
    return stats_dict

# ==========================================
# 3. 运行对比：N = 10,000 vs N = 10,000,000
# ==========================================
M = 20
N1 = 10000
N2 = 10000000

# 例子A：载荷方向不确定性 (柱结构, mu = -pi/2, sigma = pi/6)
mu_dir = -np.pi / 2.0
sig_dir = np.pi / 6.0
exact_dir = exact_direction_moments(mu_dir, sig_dir)

print(f"正在运行【载荷方向不确定性】的 20 次独立重复采样实验...")
rec_dir_1e4, t_dir_1e4 = run_repeated_sampling_direction(mu_dir, sig_dir, N1, M)
rec_dir_1e7, t_dir_1e7 = run_repeated_sampling_direction(mu_dir, sig_dir, N2, M)
stats_dir_1e4 = compute_stats(rec_dir_1e4, exact_dir, M)
stats_dir_1e7 = compute_stats(rec_dir_1e7, exact_dir, M)

# 打印对比结果
keys = ["Xi2_11", "Xi2_22", "Xi4_1111", "Xi4_2222", "Xi4_1122"]
name_map = {
    "Xi2_11": "Xi_{2,11} (2nd)",
    "Xi2_22": "Xi_{2,22} (2nd)",
    "Xi4_1111": "Xi_{4,1111} (4th)",
    "Xi4_2222": "Xi_{4,2222} (4th)",
    "Xi4_1122": "Xi_{4,1122} (4th)"
}

print("\n" + "="*95)
print(f"载荷方向不确定性 (Column, sigma=pi/6): N = 10^4 vs N = 10^7 (20次独立重复采样)")
print("="*95)
print(f"{'分量':<18} | {'理论真值':<10} | {'指标':<12} | {'N = 10^4 (1万)':<18} | {'N = 10^7 (1000万)':<20} | {'改善倍数(降低)':<10}")
print("-"*95)

for k in keys:
    ex = exact_dir[k]
    s1 = stats_dir_1e4[k]
    s2 = stats_dir_1e7[k]
    cov_ratio = s1["cov"] / s2["cov"]
    ci_ratio = s1["ci_half"] / s2["ci_half"]
    print(f"{name_map[k]:<18} | {ex:<10.6f} | 估计均值     | {s1['mean']:<18.6f} | {s2['mean']:<20.6f} | -")
    print(f"{' ':18} | {' ':10} | 标准差 (Std) | {s1['std']:<18.4e} | {s2['std']:<20.4e} | {s1['std']/s2['std']:<6.1f}x")
    print(f"{' ':18} | {' ':10} | 变异系数 COV | {s1['cov']:<17.4f}% | {s2['cov']:<19.4f}% | {cov_ratio:<6.1f}x")
    print(f"{' ':18} | {' ':10} | 95% CI半宽   | ±{s1['ci_half']:<17.4e} | ±{s2['ci_half']:<19.4e} | {ci_ratio:<6.1f}x")
    print(f"{' ':18} | {' ':10} | 均值相对偏差 | {s1['mean_bias']:<17.4f}% | {s2['mean_bias']:<19.4f}% | -")
    print("-"*95)

avg_t_1e4 = np.mean(t_dir_1e4)
avg_t_1e7 = np.mean(t_dir_1e7)
print(f"单次离线采样计算耗时: N=10^4 平均 {avg_t_1e4*1000:.2f} ms | N=10^7 平均 {avg_t_1e7:.3f} s")
print("="*95)

# ==========================================
# 4. 生成出版级置信区间对比图
# ==========================================
plt.rcParams.update({
    'font.size': 11,
    'font.family': 'sans-serif',
    'axes.labelsize': 12,
    'axes.titlesize': 13,
    'figure.titlesize': 14
})

fig, axes = plt.subplots(1, 2, figsize=(13, 5), dpi=300)

# (a) 相对变异系数 (COV, %) 对比柱状图
ax1 = axes[0]
x_pos = np.arange(len(keys))
width = 0.35

covs_1e4 = [stats_dir_1e4[k]["cov"] for k in keys]
covs_1e7 = [stats_dir_1e7[k]["cov"] for k in keys]

rects1 = ax1.bar(x_pos - width/2, covs_1e4, width, label=r'$N = 10^4$ (10,000)', color='#e74c3c', alpha=0.85, edgecolor='black')
rects2 = ax1.bar(x_pos + width/2, covs_1e7, width, label=r'$N = 10^7$ (10,000,000)', color='#2980b9', alpha=0.85, edgecolor='black')

ax1.set_ylabel('Coefficient of Variation (COV, %)')
ax1.set_title('(a) Relative Dispersion (COV) across 20 Independent Runs')
ax1.set_xticks(x_pos)
ax1.set_xticklabels([r'$\Xi_{2,11}$', r'$\Xi_{2,22}$', r'$\Xi_{4,1111}$', r'$\Xi_{4,2222}$', r'$\Xi_{4,1122}$'])
ax1.legend(framealpha=0.9)
ax1.grid(axis='y', linestyle='--', alpha=0.4)
ax1.set_yscale('log')
ax1.set_ylim([0.003, 3.0])

# 在柱状图上方标注具体数值和降幅
for i in range(len(keys)):
    ax1.annotate(f"{covs_1e4[i]:.2f}%", (x_pos[i] - width/2, covs_1e4[i]),
                 textcoords="offset points", xytext=(0,4), ha='center', fontsize=9, fontweight='bold', color='#c0392b')
    ax1.annotate(f"{covs_1e7[i]:.4f}%\n({covs_1e4[i]/covs_1e7[i]:.0f}x lower)", (x_pos[i] + width/2, covs_1e7[i]),
                 textcoords="offset points", xytext=(0,4), ha='center', fontsize=8.5, fontweight='bold', color='#1f618d')

# (b) 20次重复采样散点分布与95%置信区间对比 (以四阶矩 Xi_{4,1111} 为代表)
ax2 = axes[1]
target_key = "Xi4_1111"
ex_val = exact_dir[target_key]
raw_1e4 = stats_dir_1e4[target_key]["raw"]
raw_1e7 = stats_dir_1e7[target_key]["raw"]

# 绘制散点
np.random.seed(42)
jitter1 = np.random.normal(1.0, 0.04, M)
jitter2 = np.random.normal(2.0, 0.04, M)

ax2.scatter(jitter1, raw_1e4, color='#e74c3c', alpha=0.6, edgecolors='none', s=45, label='20 Run Realizations ($10^4$)')
ax2.scatter(jitter2, raw_1e7, color='#2980b9', alpha=0.6, edgecolors='none', s=45, label='20 Run Realizations ($10^7$)')

# 绘制均值与95%置信区间
m1, ci1 = stats_dir_1e4[target_key]["mean"], stats_dir_1e4[target_key]["ci_half"]
m2, ci2 = stats_dir_1e7[target_key]["mean"], stats_dir_1e7[target_key]["ci_half"]

ax2.errorbar([1.0], [m1], yerr=[ci1], fmt='o', color='#922b21', ecolor='#922b21', elinewidth=2.5, capsize=8, capthick=2, markersize=8, label=r'Mean $\pm$ 95% CI')
ax2.errorbar([2.0], [m2], yerr=[ci2], fmt='s', color='#154360', ecolor='#154360', elinewidth=2.5, capsize=8, capthick=2, markersize=8)

# 理论真值参考线
ax2.axhline(ex_val, color='black', linestyle='--', linewidth=1.8, label=f'Exact Analytical Truth ({ex_val:.6f})')

ax2.set_xticks([1.0, 2.0])
ax2.set_xticklabels([r'$N = 10^4$ (10,000)' + f'\nCI: $\\pm${ci1:.1e}', r'$N_{MC} = 10^7$ (10,000,000)' + f'\nCI: $\\pm${ci2:.1e}'])
ax2.set_ylabel(r'Estimated Value of $\Xi_{4,1111}$')
ax2.set_title(r'(b) Sample Realizations & 95% CI for $\Xi_{4,1111}$')
ax2.grid(True, linestyle='--', alpha=0.4)
ax2.legend(loc='lower left', framealpha=0.9, fontsize=9.5)

plt.tight_layout()
plt.savefig('confidence_interval_1e4_vs_1e7.pdf')
print("confidence_interval_1e4_vs_1e7.pdf 和 .png")

