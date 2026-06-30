/* test_unit1_bands.c — 【单元测试1】各子频带滤波器幅频响应测试
 *
 * 测什么: 第 k 个子带分析滤波器 h_k(n) = h(n)·exp(j2πkn/D) 的幅频响应 |H_k(e^jw)|。
 * 为什么: 滤波器组每条支路都是把原型 h(n) 频移到中心频率 k·(2π/D)。要验证
 *   (a) 每条支路确实把通带搬到了正确的中心频率 (k=0 基带, k=1 中心 2π/8, ...);
 *   (b) 各支路阻带衰减足够 (这里用原型本身的阻带衰减衡量);
 *   (c) 相邻子带在交叠频点 (π/D 的奇数倍) 上是 -3dB 功率互补交叠。
 *   只有每条支路幅频正确, 整组分析才能做到频带不混叠、合成才能重构。
 *
 * 做法: 直接对 h_k(n) 做 DFT 扫频 (而非近似), 在 [0,π] 上密集取点, 打印
 *   每个子带的中心频率、通带峰值、阻带最大泄漏, 并检查 π/D 处的 -3dB 交叠。
 *
 * 编译(PC, 与CCS无关): gcc -O2 -o test_unit1 test_unit1_bands.c -lm
 */
#include <stdio.h>
#include <math.h>
#include "subband_core.h"

#define NFREQ 4096   /* [0,π] 频率采样点数 */

/* 计算原型 h 频移 k 子带后, 在数字频率 w 处的幅度(dB), 相对通带峰值未归一 */
static double Hk_mag(int k, double w)
{
    double wc = 2.0 * M_PI * k / SUBBAND_D;   /* 子带中心 */
    double re = 0.0, im = 0.0;
    int n;
    for (n = 0; n < SUBBAND_ORDER; n++) {
        /* h_k(n) = h(n)·e^{j wc n}; 其 DTFT 在 w 处 = Σ h(n) e^{j(wc - w) n} */
        double ang = (wc - w) * n;
        re += SUBBAND_PROTO[n] * cos(ang);
        im += SUBBAND_PROTO[n] * sin(ang);
    }
    return sqrt(re * re + im * im);
}

int main(void)
{
    int k, i;
    printf("=== 单元测试1: 各子带滤波器幅频响应 (D=%d, N=%d) ===\n", SUBBAND_D, SUBBAND_ORDER);
    printf("子带 中心频率(×π)  通带峰值(dB)  实测中心(×π)  阻带最大泄漏(dB)\n");

    for (k = 0; k < SUBBAND_D; k++) {
        double peak = -1e9, peak_w = 0.0;
        /* 通带峰值与位置 */
        for (i = 0; i <= NFREQ; i++) {
            double w = M_PI * i / NFREQ;
            double mdb = 20.0 * log10(Hk_mag(k, w) + 1e-300);
            if (mdb > peak) { peak = mdb; peak_w = w; }
        }
        /* 阻带最大泄漏: 距中心 > 2π/D 之外区域 (真正阻带边在 2π/D) */
        double wc = 2.0 * M_PI * k / SUBBAND_D;
        double stop = -1e9;
        for (i = 0; i <= NFREQ; i++) {
            double w = M_PI * i / NFREQ;
            double d = fabs(w - wc);
            if (d > 2.0 * M_PI / SUBBAND_D) {
                double mdb = 20.0 * log10(Hk_mag(k, w) + 1e-300) - peak;
                if (mdb > stop) stop = mdb;
            }
        }
        printf(" %2d   %8.4f      %8.3f     %8.4f       %8.2f\n",
               k, (double)k / SUBBAND_D * 2.0, peak, peak_w / M_PI, stop);
    }

    /* 相邻子带 π/D 交叠点功率互补检查: k=0 与 k=1 在 w=π/D 处应各约 -3dB */
    double w_cross = M_PI / SUBBAND_D;
    double p0 = 20.0 * log10(Hk_mag(0, w_cross) + 1e-300);
    double p1 = 20.0 * log10(Hk_mag(1, w_cross) + 1e-300);
    double peak0 = 20.0 * log10(Hk_mag(0, 0.0) + 1e-300);
    printf("\n相邻子带交叠 (w=π/D=%.4fπ):\n", 1.0 / SUBBAND_D);
    printf("  子带0 相对峰值 = %.2f dB, 子带1 相对峰值 = %.2f dB (功率互补理论值约 -3dB)\n",
           p0 - peak0, p1 - peak0);
    return 0;
}
