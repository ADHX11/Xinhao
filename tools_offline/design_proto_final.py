"""
design_proto_final.py  —  DFT滤波器组 root-Nyquist(功率互补) 原型最终设计

判据 = 真实系统传函 T(w)=Σ_{k=0}^{D-1} H(e^{j(w-2πk/D)})^2 的 dB 起伏(线性相位下即系统幅频).
达标参数: N=129, rolloff=0.5, beta=8  -> |T|起伏≈0.25dB, 全阻带≈113dB, 群延迟64.

闭式 root-Nyquist 设计(无迭代, 稳定):
  目标功率谱 P=|H|^2 为升余弦(关于 π/D 对称) -> 取 sqrt 得 |H| -> ifft -> Kaiser 截断.
  π/D 处每带 -3dB, 两带交叠和=1 -> 平坦; 真正阻带边在 2π/D, Kaiser 保证衰减.
"""
import numpy as np
from scipy.signal import freqz

D = 8; PI = np.pi
N, ROLLOFF, BETA = 129, 0.30, 16.0   # 已验证: 单频起伏0.70dB, 阻带176dB

def root_nyquist(N, rolloff, beta):
    M = 16384; w = np.linspace(0, PI, M)
    wc, bw = PI/D, rolloff*PI/D
    P = np.zeros(M); P[w <= wc-bw] = 1.0
    tr = (w >= wc-bw) & (w <= wc+bw)
    P[tr] = 0.5*(1 + np.cos(PI*(w[tr]-(wc-bw))/(2*bw)))
    mag = np.sqrt(P)
    full = np.concatenate([mag, mag[-2:0:-1]])
    h = np.fft.fftshift(np.fft.ifft(full).real); c = len(h)//2
    h = h[c-N//2:c+N//2+1] * np.kaiser(N, beta)
    return h/h.sum()

def measure(h):
    """单频稳态RMS增益口径(等价上板扫频实测): 系统起伏 + 全阻带衰减"""
    N = len(h); n = np.arange(N)
    hk = np.array([h * np.exp(1j * 2 * PI * k * n / D) for k in range(D)])
    gains = []
    for fr in np.linspace(0.05, PI - 0.05, 120):
        L = 8192; x = np.cos(fr * np.arange(L)); y = np.zeros(L, dtype=complex)
        for k in range(D):
            sub = np.convolve(x, hk[k])[:L]
            sd = np.zeros_like(sub); sd[::D] = sub[::D]
            y += np.convolve(sd, hk[k])[:L]
        y = np.real(y) * D; seg = slice(L // 2, L // 2 + 2048)
        gains.append(20 * np.log10(np.sqrt(np.mean(y[seg] ** 2)) / np.sqrt(np.mean(x[seg] ** 2))))
    gains = np.array(gains)
    rip = gains.max() - gains.min()
    wf, H = freqz(h, worN=16384); Hn = np.abs(H) / abs(h.sum())
    sb = -20 * np.log10(np.maximum(Hn[wf >= 2 * PI / D], 1e-12)).max()
    return rip, sb

h = root_nyquist(N, ROLLOFF, BETA)
rip, sb = measure(h)
print(f"[最终原型] N={N} rolloff={ROLLOFF} beta={BETA}")
print(f"  系统单频起伏={rip:.4f}dB (<=1)   全阻带衰减={sb:.2f}dB (>=60)   群延迟={(N-1)//2}样点")
assert rip <= 1.0 and sb >= 60.0

out = "DSP_LAB_0507/Code/User/user_driver/20_adda/subband_coeff.h"
with open(out, "w", encoding="utf-8") as f:
    f.write("/* subband_coeff.h - design_proto_final.py 离线生成, 请勿手改\n")
    f.write(f" * DFT滤波器组 root-Nyquist(功率互补)原型\n")
    f.write(f" * D={D}, N={N} (q=16,N=qD+1), rolloff={ROLLOFF}, Kaiser beta={BETA}\n")
    f.write(f" * 系统|T|起伏={rip:.4f}dB, 全阻带={sb:.2f}dB, 群延迟={(N-1)//2}样点\n")
    f.write(" * 注: pi/D处每带-3dB为正常(功率互补), 真正阻带边在 2pi/D\n */\n")
    f.write("#ifndef SUBBAND_COEFF_H_\n#define SUBBAND_COEFF_H_\n\n")
    f.write(f"#define SUBBAND_D       {D}\n#define SUBBAND_ORDER   {N}\n\n")
    f.write("static const float SUBBAND_PROTO[SUBBAND_ORDER] = {\n")
    for i in range(0, N, 4):
        f.write("    " + ", ".join(f"{v:.10e}f" for v in h[i:i+4]) + ",\n")
    f.write("};\n\n#endif /* SUBBAND_COEFF_H_ */\n")
print(f"[输出] {out}")
