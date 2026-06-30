"""
verify_polyphase.py  —  验证 多相+DFT 快速算法 == 直接卷积, 并锁定输出归一化常数

这一步不依赖原型是否达标(任何 h 都能验证算法等价性), 目的是:
  1) 确认多相分解 + 8点DFT/IDFT 的索引/对齐正确
  2) 锁定 C 代码最终输出该乘的常数 (避免幅度错/溢出)
读取 design_proto_pr.py 生成的 h (从 subband_coeff.h 解析).
"""

import numpy as np, re

D = 8
PI = np.pi

# --- 从 subband_coeff.h 读回 h ---
txt = open("DSP_LAB_0507/Code/User/user_driver/20_adda/subband_coeff.h", encoding="utf-8").read()
N = int(re.search(r"SUBBAND_ORDER\s+(\d+)", txt).group(1))
vals = re.findall(r"(-?\d+\.\d+e[+-]\d+)f", txt)
h = np.array([float(v) for v in vals], dtype=np.float64)
assert len(h) == N, f"读到 {len(h)} 个系数, 期望 {N}"
print(f"读入原型: N={N}, sum(h)={h.sum():.6f}")

n = np.arange(N)
hk = np.array([h * np.exp(1j * 2 * PI * k * n / D) for k in range(D)])

# ============ 方法A: 直接法 (当前C代码的等价) ============
def direct(x):
    L = len(x)
    sub = np.zeros((D, L), dtype=complex)
    for k in range(D):
        sub[k] = np.convolve(x, hk[k])[:L]
    # 抽取D + 插零
    sub_z = np.zeros_like(sub)
    sub_z[:, ::D] = sub[:, ::D]
    y = np.zeros(L, dtype=complex)
    for k in range(D):
        y += np.convolve(sub_z[k], hk[k])[:L]
    return np.real(y) * D   # 当前代码 ×D

# ============ 方法B: 多相 + 8点DFT/IDFT (C将要实现的) ============
POLY = (N + D - 1) // D   # 每多相分量抽头数

def polyphase(x):
    L = len(x)
    DEC = L // D
    # 卷积 sub_k(t) = Σ_n hk[k,n] x(t-n).  抽取点 t=mD.
    # 写成多相: x(mD-n), n=lD+p => x((m-l)D - p)
    # 用一个含历史的输入(前置N-1个0), 索引 t 对应 xpad[N-1+t]
    xpad = np.concatenate([np.zeros(N - 1), x])
    def xs(t):  # x(t), t可为负, 负=历史0
        i = (N - 1) + t
        return xpad[i] if 0 <= i < len(xpad) else 0.0
    # --- 分析: 先算多相分量 v_p(m)=Σ_l h[lD+p] x(mD-lD-p), 再DFT ---
    sub = np.zeros((D, DEC), dtype=complex)
    for m in range(DEC):
        v = np.zeros(D)
        for p in range(D):
            acc = 0.0
            for l in range(POLY):
                idx = l * D + p
                if idx < N:
                    acc += h[idx] * xs(m * D - idx)
            v[p] = acc
        for k in range(D):
            th = 2 * PI * k * np.arange(D) / D
            sub[k, m] = np.sum(v * (np.cos(th) + 1j * np.sin(th)))
    # --- 处理: 直通 ---
    sub_in = sub
    # --- 合成: IDFT -> 多相 ---
    # 合成端: \hat x(t)=Σ_k Σ_n hk[k,n] sub_up[k](t-n), sub_up=插零上采样.
    # sub_up[k](s) 仅在 s=mD 非零, 值= sub_in[k,m].
    # \hat x(qD+r)=Σ_k Σ_{n} hk[k,n] sub_up[k](qD+r-n), 非零要求 qD+r-n=mD => n=(q-m)D+r
    # => \hat x(qD+r)=Σ_l [Σ_k hk[k,(lD+r)] sub_in[k, q-l]],  n=lD+r
    # Σ_k hk[k,lD+r] sub_in[k,m] = h[lD+r] Σ_k e^{+j2πk(lD+r)/D} sub_in[k,m]
    #                            = h[lD+r] Σ_k e^{+j2πkr/D} sub_in[k,m]  (因 e^{j2πk l}=1)
    # 定义 w_r(m)=Σ_k sub_in[k,m] e^{+j2πkr/D}  (对r的8点IDFT, 无归一)
    w = np.zeros((D, DEC), dtype=complex)
    for m in range(DEC):
        for r in range(D):
            th = 2 * PI * np.arange(D) * r / D
            w[r, m] = np.sum(sub_in[:, m] * (np.cos(th) + 1j * np.sin(th)))
    # \hat x(qD+r)=Σ_l h[lD+r] w_r(q-l)
    def ws(r, m):
        return w[r, m] if 0 <= m < DEC else 0.0
    y = np.zeros(L)
    for q in range(DEC):
        for r in range(D):
            acc = 0.0 + 0j
            for l in range(POLY):
                idx = l * D + r
                if idx < N:
                    acc += h[idx] * ws(r, q - l)
            ni = q * D + r
            if ni < L:
                y[ni] = np.real(acc)
    return y

# ---- 对比 ----
np.random.seed(0)
x = np.random.randn(2048) * 0.3
ya = direct(x)
yb = polyphase(x)

# 多相输出常数: 推导上 polyphase 比 direct 多/少一个 D 因子, 实测比值
# 取稳态段, 用最小二乘求标量增益 k 使 ya ≈ k*yb
seg = slice(N, 2048 - N)
scale = np.sum(ya[seg] * yb[seg]) / np.sum(yb[seg] ** 2)
resid = np.linalg.norm(ya[seg] - scale * yb[seg]) / np.linalg.norm(ya[seg])
print(f"[算法等价] direct ≈ {scale:.6f} × polyphase   相对残差={resid:.2e}")
print(f"  => C多相实现最终输出应 × {scale:.6f}  (相对直接法×D的口径)")

# 端到端增益(polyphase原始, 未补偿): \hat x / x
gnorm = np.sqrt(np.mean(yb[seg] ** 2)) / np.sqrt(np.mean(x[seg] ** 2))
print(f"[polyphase原始增益] RMS(out)/RMS(in)={gnorm:.6f}")
print(f"[结论] 若要 out≈in, polyphase输出该 ×{1.0/gnorm:.6f}")
