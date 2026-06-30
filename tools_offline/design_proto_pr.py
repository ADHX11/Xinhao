"""
design_proto_pr.py  —  DFT 滤波器组 root-Nyquist(功率互补) 原型设计与全链路验证

根因(已仿真验证):
  分析=合成同原型, 临界抽取D, 插零重构时, 系统传函 T = sum_k H(zW^k)^2.
  线性相位下其幅度起伏 == 功率互补和 sum_k |H(w-2pi k/D)|^2 的起伏.
  => 要平坦, 原型必须是 root-Nyquist: |H|^2 关于 pi/D 呈升余弦对称(功率互补).
  做法: 先设计功率谱 P(w)=|H|^2 为升余弦, 取 sqrt(P) 得 |H|, 再 ifft + Kaiser 截断.
  pi/D 处每带恰 -3dB(|H|^2=0.5), 两带交叠求和=1 -> 平坦; 真正阻带边在 2pi/D.
"""

import numpy as np
from scipy.signal import freqz

D = 8
PI = np.pi

def root_nyquist_prototype(N, D, rolloff, beta):
    M = 16384
    w = np.linspace(0, PI, M)
    wc, bw = PI / D, rolloff * PI / D
    P = np.zeros(M)                                  # 功率目标 |H|^2
    P[w <= wc - bw] = 1.0
    tr = (w >= wc - bw) & (w <= wc + bw)             # 升余弦过渡, 关于 pi/D 对称
    P[tr] = 0.5 * (1 + np.cos(PI * (w[tr] - (wc - bw)) / (2 * bw)))
    mag = np.sqrt(P)                                 # |H| = sqrt(功率) -> root-Nyquist
    full = np.concatenate([mag, mag[-2:0:-1]])       # 镜像成实偶谱, 零相位 ifft
    h = np.fft.fftshift(np.fft.ifft(full).real)
    c = len(h) // 2
    h = h[c - N // 2: c + N // 2 + 1] * np.kaiser(N, beta)
    return h / h.sum()                               # 直流增益=1

def stopband_atten(h):
    """真正阻带边在 2pi/D"""
    w, H = freqz(h, worN=16384)
    magdb = 20 * np.log10(np.maximum(np.abs(H) / abs(np.sum(h)), 1e-12))
    return -magdb[w >= 2 * PI / D].max()

def reconstruct(h):
    N = len(h); n = np.arange(N)
    hk = np.array([h * np.exp(1j * 2 * PI * k * n / D) for k in range(D)])
    freqs = np.linspace(0.02, PI - 0.02, 300); L = 8192
    gdb = []
    for ws in freqs:
        x = np.cos(ws * np.arange(L)); y = np.zeros(L, dtype=complex)
        for k in range(D):
            sub = np.convolve(x, hk[k])[:L]
            sd = np.zeros_like(sub); sd[::D] = sub[::D]
            y += np.convolve(sd, hk[k])[:L]
        y = np.real(y) * D
        seg = slice(L // 2, L // 2 + 1024)
        ai = np.sqrt(np.mean(x[seg] ** 2)); ao = np.sqrt(np.mean(y[seg] ** 2))
        gdb.append(20 * np.log10(max(ao, 1e-9) / max(ai, 1e-9)))
    gdb = np.array(gdb)
    return gdb.max() - gdb.min(), gdb.mean()

# 参数起点(子代理验证可达标): N=qD+1=129, rolloff=0.7, beta=10
q = 16
N = q * D + 1
rolloff, beta = 0.7, 10.0
h = root_nyquist_prototype(N, D, rolloff, beta)
sb = stopband_atten(h)
flat, mean = reconstruct(h)
print(f"[root-Nyquist原型] N=qD+1={N} (q={q}) rolloff={rolloff} beta={beta}")
print(f"[阻带] 全阻带(w>=2pi/D)最差衰减={sb:.2f}dB (>=60)")
print(f"[系统重构] 通带起伏={flat:.4f}dB (<=1)  均值增益={mean:.4f}dB")
print(f"[群延迟] (N-1)/2 = {(N-1)//2} 样点")

if not (sb >= 60.0 and flat <= 1.0):
    print("[警告] 指标未全达标(起伏未到1dB), 仍写出文件供算法验证; 等优化版系数覆盖")

out = "DSP_LAB_0507/Code/User/user_driver/20_adda/subband_coeff.h"
with open(out, "w", encoding="utf-8") as f:
    f.write("/* subband_coeff.h  —  design_proto_pr.py 离线生成, 请勿手改\n")
    f.write(f" * DFT滤波器组 root-Nyquist(功率互补)原型\n")
    f.write(f" * D={D}, N=qD+1={N} (q={q}), rolloff={rolloff}, Kaiser beta={beta}\n")
    f.write(f" * 全阻带衰减={sb:.2f}dB, 系统通带起伏={flat:.4f}dB, 均值增益={mean:.4f}dB\n")
    f.write(f" * 群延迟=(N-1)/2={(N-1)//2}样点\n */\n")
    f.write("#ifndef SUBBAND_COEFF_H_\n#define SUBBAND_COEFF_H_\n\n")
    f.write(f"#define SUBBAND_D       {D}\n")
    f.write(f"#define SUBBAND_ORDER   {N}\n\n")
    f.write("static const float SUBBAND_PROTO[SUBBAND_ORDER] = {\n")
    for i in range(0, N, 4):
        f.write("    " + ", ".join(f"{v:.10e}f" for v in h[i:i+4]) + ",\n")
    f.write("};\n\n#endif /* SUBBAND_COEFF_H_ */\n")
print(f"[输出] {out}")
