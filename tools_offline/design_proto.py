"""
design_proto.py  —  忠实复现指导书 3.2.6 搜索算法, 设计原型低通并生成 subband_coeff.h

指导书判据(单点):
  固定 ωp=(15/16)(π/D), ωs=π/D
  外层搜索阶数 q (N=qD), 内层扫描 sinc 截止频率 omiga∈(ωp, ωs]
  Hann 窗 sinc:  h[n] = sin((n-(N-1)/2)·omiga)/(π(n-(N-1)/2)) · (0.5-0.5cos((2n+1)π/N))
  达标条件: 20log10|H(ωp)/H(0)| > -0.4dB  且  20log10|H(ωs)/H(0)| < -60dB
取满足条件的最小 q。
"""

import numpy as np
from scipy.signal import freqz

D = 8
PI = np.pi
OMG_PASS = (15.0 * PI) / (16.0 * D)   # ωp
OMG_STOP = PI / D                     # ωs

def proto(N, omiga):
    n = np.arange(N)
    c = (N - 1) / 2.0
    x = n - c
    sinc = np.sin(x * omiga) / (PI * x)   # x 恒为半整数, 不会除零(N偶)
    win = 0.5 - 0.5 * np.cos((2 * n + 1) * PI / N)
    return sinc * win

def resp_db(h, w):
    n = np.arange(len(h))
    H = np.sum(h * np.exp(-1j * w * n))
    H0 = np.sum(h)
    return 20 * np.log10(abs(H) / abs(H0))

def search():
    for q in range(10, 400):
        N = q * D
        omiga = OMG_STOP
        while omiga > OMG_PASS:
            h = proto(N, omiga)
            a_wp = resp_db(h, OMG_PASS)
            a_ws = resp_db(h, OMG_STOP)
            if a_wp > -0.4 and a_ws < -60.0:
                return q, N, omiga, h, a_wp, a_ws
            omiga -= 1.0e-4
    return None

def full_stopband_atten(h):
    """整个阻带 [ωs, π] 的最差(最小)衰减, 供参考——单点达标不代表全阻带达标"""
    w, H = freqz(h, worN=16384)
    magdb = 20 * np.log10(np.maximum(np.abs(H) / abs(np.sum(h)), 1e-12))
    sb = magdb[w >= OMG_STOP]
    return -sb.max()

def reconstruct_flatness(h):
    """多相等价的整条链路系统幅频起伏(时域仿真验证)"""
    N = len(h)
    n = np.arange(N)
    hk = np.array([h * np.exp(1j * 2 * PI * k * n / D) for k in range(D)])
    freqs = np.linspace(0.02, PI - 0.02, 240)
    L = 4096
    gdb = []
    for wsig in freqs:
        x = np.cos(wsig * np.arange(L))
        y = np.zeros(L, dtype=complex)
        for k in range(D):
            sub = np.convolve(x, hk[k])[:L]
            sd = np.zeros_like(sub); sd[::D] = sub[::D]
            y += np.convolve(sd, hk[k])[:L]
        y = np.real(y) * D
        seg = slice(L // 2, L // 2 + 512)
        ai = np.sqrt(np.mean(x[seg] ** 2)); ao = np.sqrt(np.mean(y[seg] ** 2))
        gdb.append(20 * np.log10(max(ao, 1e-9) / max(ai, 1e-9)))
    gdb = np.array(gdb)
    return gdb.max() - gdb.min(), gdb.mean()

if __name__ == "__main__":
    res = search()
    if res is None:
        print("搜索失败: q<400 未找到满足单点指标的阶数")
        raise SystemExit(1)
    q, N, omiga, h, a_wp, a_ws = res
    print(f"[原型] q={q}  N=qD={N}  omiga(截止)={omiga:.6f}")
    print(f"[单点指标] H(wp)={a_wp:.4f}dB (>-0.4)   H(ws)={a_ws:.4f}dB (<-60)")
    print(f"[全阻带] 最差衰减={full_stopband_atten(h):.2f}dB")
    flat, mean = reconstruct_flatness(h)
    print(f"[系统重构] 通带起伏={flat:.4f}dB  均值增益={mean:.4f}dB")

    out = "DSP_LAB_0507/Code/User/user_driver/20_adda/subband_coeff.h"
    with open(out, "w", encoding="utf-8") as f:
        f.write("/* subband_coeff.h  —  design_proto.py 离线生成, 请勿手改\n")
        f.write(f" * D={D}, N=qD={N} (q={q}), Hann窗sinc, 截止omiga={omiga:.6f}\n")
        f.write(f" * H(wp)={a_wp:.4f}dB, H(ws)={a_ws:.4f}dB, 系统起伏={flat:.4f}dB\n */\n")
        f.write("#ifndef SUBBAND_COEFF_H_\n#define SUBBAND_COEFF_H_\n\n")
        f.write(f"#define SUBBAND_D       {D}\n")
        f.write(f"#define SUBBAND_ORDER   {N}\n\n")
        f.write("static const float SUBBAND_PROTO[SUBBAND_ORDER] = {\n")
        for i in range(0, N, 4):
            f.write("    " + ", ".join(f"{v:.10e}f" for v in h[i:i+4]) + ",\n")
        f.write("};\n\n#endif /* SUBBAND_COEFF_H_ */\n")
    print(f"[输出] {out}")
