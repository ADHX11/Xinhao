/* test_sys1_group_delay.c — 【总体测试1】分析/合成系统群延迟测试
 *
 * 测什么: 系统输出相对输入的延迟样点数。
 * 为什么: DFT 滤波器组采用线性相位 FIR 原型, 理论群延迟 = (N-1)/2 = (129-1)/2 = 64 样点。
 *   群延迟直接影响系统的实时性指标(延迟 64/50000 = 1.28ms)。
 *   测量方法: 在稳态帧内, 求 argmax|xcorr(output, input)| 即为延迟样点数;
 *   再从重构误差角度: yout[t] - xin[t - GD] 的 RMS 应接近 0。
 *
 * 编译: gcc -O2 -o test_sys1 test_sys1_group_delay.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "subband_core.h"

#define NFRM 4

int main(void)
{
    int L = NFRM * SBC_FRM_LEN;
    short *xin = malloc(L * sizeof(short));
    float *yout = malloc(L * sizeof(float));
    int t, f;

    /* 用通带平坦区正弦 (w=0.25π=子带k=1中心, 增益≈1.0) 测群延迟, 比白噪声干净。
     * 叠加两个频率避免周期性导致互相关多峰。 */
    for (t = 0; t < L; t++) {
        double v = 800.0 * sin(0.25 * M_PI * t) + 600.0 * sin(0.30 * M_PI * t);
        xin[t] = (short)v;
    }

    sbc_init();
    for (f = 0; f < NFRM; f++)
        sbc_analysis(xin + f * SBC_FRM_LEN), sbc_synthesis(yout + f * SBC_FRM_LEN);

    /* 互相关法: 在稳态帧 (f=2) 测量, 避开冷启动 */
    int base = 2 * SBC_FRM_LEN;
    int max_lag = SUBBAND_ORDER;  /* 搜索范围 */
    double best_corr = -1e300;
    int best_lag = 0;
    int lag;
    for (lag = 0; lag <= max_lag; lag++) {
        double corr = 0.0, nx = 0.0, ny = 0.0;
        for (t = base + lag; t < base + SBC_FRM_LEN; t++) {
            corr += (double)xin[t - lag] * (double)yout[t];
            nx   += (double)xin[t - lag] * (double)xin[t - lag];
            ny   += (double)yout[t] * (double)yout[t];
        }
        double cc = (nx > 0 && ny > 0) ? corr / sqrt(nx * ny) : 0.0;
        if (cc > best_corr) { best_corr = cc; best_lag = lag; }
    }

    /* RMS 残差法: y[t] - x[t - best_lag] */
    double num = 0.0, den = 0.0;
    for (t = base + best_lag; t < base + SBC_FRM_LEN; t++) {
        double e = (double)yout[t] - (double)xin[t - best_lag];
        num += e * e;
        den += (double)xin[t - best_lag] * (double)xin[t - best_lag];
    }
    double rms_rel = sqrt(num / den);

    printf("=== 总体测试1: 系统群延迟 ===\n");
    printf("理论群延迟 = N-1 = %d 样点 (%.3f ms @ 50kHz)\n",
           SBC_GD, (double)SBC_GD / 50000.0 * 1000.0);
    printf("  [分析端(N-1)/2 + 合成端(N-1)/2 = %d + %d]\n", (SUBBAND_ORDER-1)/2, (SUBBAND_ORDER-1)/2);
    printf("互相关测得延迟 = %d 样点 (相关系数=%.6f)\n", best_lag, best_corr);
    printf("相对RMS残差 (y[t]-x[t-%d]) = %.4e (越小越好)\n", best_lag, rms_rel);

    int pass = (best_lag == SBC_GD) && (rms_rel < 0.05);
    printf("\n结论: %s (延迟须=%d 样点; 平坦区残差<5%%)\n", pass ? "通过 ✓" : "失败 ✗", SBC_GD);

    free(xin); free(yout);
    return pass ? 0 : 1;
}
