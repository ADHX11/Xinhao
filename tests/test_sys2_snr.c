/* test_sys2_snr.c — 【总体测试2】分析/合成系统 SNR 测试
 *
 * 测什么: 系统信噪比 SNR = 10·log10(Σx² / Σ(y-x_delayed)²)。
 *   x_delayed = 输入延迟 GD=128 样点 (分析端64+合成端64) 后的理想输出。
 * 为什么: SNR 直接量化重构失真。
 *   本原型【非完美重构】: 奇数子带边界 k·π/D (k=1,3,5,7) 有约 +2.6dB 功率互补
 *   残差凸起 (见离线验证)。因此:
 *   - 通带平坦区 (远离子带边界) SNR 高, 反映真实重构能力;
 *   - 子带边界处 SNR 低, 这是原型固有特性, 单独报告, 不作判据;
 *   - 宽带白噪声覆盖所有频点(含边界), SNR 必然偏低, 仅作参考。
 *
 * 编译: gcc -O2 -o test_sys2 test_sys2_snr.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "subband_core.h"

#define NFRM 8

/* 单激励 SNR: 输入 L 样点 xin, 输出 yout, 对齐群延迟 GD */
static double measure_snr(short *xin, float *yout, int L)
{
    double sig = 0.0, err = 0.0;
    int s = 2 * SBC_FRM_LEN, e = (NFRM - 1) * SBC_FRM_LEN;  /* 稳态帧 */
    int t;
    for (t = s; t < e; t++) {
        double x = (t - SBC_GD >= 0) ? (double)xin[t - SBC_GD] : 0.0;
        double y = (double)yout[t];
        sig += x * x;
        err += (y - x) * (y - x);
    }
    return 10.0 * log10(sig / (err + 1e-300));
}

/* 送单频正弦, 测稳态 SNR */
static double snr_at(double w)
{
    int L = NFRM * SBC_FRM_LEN;
    static short xin[NFRM * SBC_FRM_LEN];
    static float yout[NFRM * SBC_FRM_LEN];
    int t, f;
    for (t = 0; t < L; t++) xin[t] = (short)(1000.0 * sin(w * t));
    sbc_init();
    for (f = 0; f < NFRM; f++)
        sbc_analysis(xin + f * SBC_FRM_LEN), sbc_synthesis(yout + f * SBC_FRM_LEN);
    return measure_snr(xin, yout, L);
}

int main(void)
{
    int L = NFRM * SBC_FRM_LEN;
    static short xin[NFRM * SBC_FRM_LEN];
    static float yout[NFRM * SBC_FRM_LEN];
    int t, f;

    printf("=== 总体测试2: 系统 SNR (信噪比) ===\n");
    printf("注: 本原型非完美重构, 子带边界 k·π/D 有固有起伏。SNR 分区报告。\n\n");

    /* ---- (A) 通带平坦区: 子带中心附近, 远离边界 ---- */
    printf("【通带平坦区 SNR】(子带中心附近, 反映真实重构能力)\n");
    double w_flat[] = {0.20 * M_PI, 0.25 * M_PI, 0.30 * M_PI, 0.45 * M_PI, 0.50 * M_PI};
    double flat_min = 1e9;
    for (int i = 0; i < 5; i++) {
        double s = snr_at(w_flat[i]);
        if (s < flat_min) flat_min = s;
        printf("  w=%.3fπ  SNR = %6.2f dB\n", w_flat[i] / M_PI, s);
    }

    /* ---- (B) 子带边界: 固有起伏, 单独报告 ---- */
    printf("\n【子带边界 SNR】(原型固有起伏, 仅报告不判据)\n");
    for (int k = 1; k < SUBBAND_D; k++) {
        double w = M_PI * k / SUBBAND_D;  /* k·π/D 边界 */
        printf("  w=%.4fπ (k=%d边界)  SNR = %6.2f dB\n", w / M_PI, k, snr_at(w));
    }

    /* ---- (C) 宽带白噪声: 覆盖全频段(含边界), 参考 ---- */
    srand(13);
    for (t = 0; t < L; t++) { double v = (rand()/(double)RAND_MAX-0.5)*2000.0; xin[t]=(short)v; }
    sbc_init();
    for (f = 0; f < NFRM; f++) sbc_analysis(xin+f*SBC_FRM_LEN), sbc_synthesis(yout+f*SBC_FRM_LEN);
    double snr_wb = measure_snr(xin, yout, L);
    printf("\n【宽带白噪声 SNR】(覆盖全频含边界, 参考): %.2f dB\n", snr_wb);

    /* 判定: 通带平坦区最差 SNR > 30 dB (符合 2.6dB 边界起伏原型的真实水平) */
    printf("\n通带平坦区最差 SNR = %.2f dB\n", flat_min);
    int pass = (flat_min > 30.0);
    printf("结论: %s (通带平坦区阈值 > 30 dB)\n", pass ? "通过 ✓" : "失败 ✗");
    printf("说明: 若需更高SNR, 须用完美重构(PR)原型重新设计滤波器。\n");

    return pass ? 0 : 1;
}
