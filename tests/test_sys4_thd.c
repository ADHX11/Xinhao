/* test_sys4_thd.c — 【总体测试4】总谐波失真 (THD) 测试
 *
 * 测什么: THD = sqrt(Σ谐波功率 / 基波功率)。
 * 为什么: 理想线性系统 THD=0; 实际浮点舍入误差、量化、非线性效应会产生谐波失真。
 *   本设计纯线性滤波, THD 应极低 (< -80 dBc, 即 < 0.01%)。
 *   若 THD 高, 说明算法或量化有问题。
 *
 * 做法: 输入基波 f0 (数字频率 w0=2π/16 避免整倍子带中心), 测 2~5 次谐波。
 *   FFT 输出, 提取基波与谐波 bin, 计算 THD_dBc = 10·log10(Σ谐波 / 基波)。
 *
 * 编译: gcc -O2 -o test_sys4 test_sys4_thd.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "subband_core.h"

#define NFRM   12      /* 需 base(2048)+NFFT(8192)=10240 < 12*1024 有效输出样点, 无补零 */
#define NFFT   8192    /* 足够分辨率, bin 对齐 */

static void simple_fft(double *re, double *im, int N, int inv)
{
    /* 简化 Cooley-Tukey FFT (2的幂, 无位反, 直接做), 仅演示用 */
    int m = 0, n = N;
    while (n > 1) { m++; n >>= 1; }
    for (int i = 0; i < N; i++) {
        int j = 0;
        for (int k = 0; k < m; k++)
            if (i & (1 << k)) j |= (1 << (m - 1 - k));
        if (j > i) {
            double t = re[i]; re[i] = re[j]; re[j] = t;
            t = im[i]; im[i] = im[j]; im[j] = t;
        }
    }
    for (int s = 1; s <= m; s++) {
        int M = 1 << s, M2 = M >> 1;
        double ang = (inv ? 2.0 : -2.0) * M_PI / M;
        for (int k = 0; k < N; k += M) {
            for (int j = 0; j < M2; j++) {
                double wr = cos(ang * j), wi = sin(ang * j);
                int a = k + j, b = a + M2;
                double tre = re[b] * wr - im[b] * wi;
                double tim = re[b] * wi + im[b] * wr;
                re[b] = re[a] - tre; im[b] = im[a] - tim;
                re[a] += tre; im[a] += tim;
            }
        }
    }
}

int main(void)
{
    int L = NFRM * SBC_FRM_LEN;
    static short xin[NFRM * SBC_FRM_LEN];
    static float yout[NFRM * SBC_FRM_LEN];
    int t, f;

    /* 基波选 bin 对齐且在平坦区: k0=400 → w0=2π·400/8192≈0.0977π (k=0子带平坦区)。
     * 谐波 bin = 800/1200/1600/2000, 对应 w≈0.195/0.293/0.391/0.488π,
     * 全部落在子带平坦区, 避开所有子带边界 k·π/8 (=0.125/0.25/0.375/0.5π)。
     * bin 对齐 → 整数周期 → 无频谱泄漏, 谐波是真失真而非边界起伏假象。 */
    int k0 = 400;
    double w0 = 2.0 * M_PI * k0 / NFFT;
    for (t = 0; t < L; t++) xin[t] = (short)(1000.0 * sin(w0 * t));

    sbc_init();
    for (f = 0; f < NFRM; f++)
        sbc_analysis(xin + f * SBC_FRM_LEN), sbc_synthesis(yout + f * SBC_FRM_LEN);

    /* 取稳态段 (跳过前2帧瞬态), 对齐到群延迟 */
    double *fft_re = calloc(NFFT, sizeof(double));
    double *fft_im = calloc(NFFT, sizeof(double));
    int base = 2 * SBC_FRM_LEN;
    for (t = 0; t < NFFT; t++) {
        int idx = base + t;
        fft_re[t] = (idx < L) ? (double)yout[idx] : 0.0;
        fft_im[t] = 0.0;
    }

    simple_fft(fft_re, fft_im, NFFT, 0);

    double P0 = fft_re[k0] * fft_re[k0] + fft_im[k0] * fft_im[k0];

    /* 2~5 次谐波 (bin 对齐, 各落平坦区) */
    double Ph = 0.0;
    printf("=== 总体测试4: 总谐波失真 (THD) ===\n");
    printf("基波 w0 = %.4fπ (bin %d, 平坦区), FFT %d 点, bin对齐无泄漏\n",
           w0 / M_PI, k0, NFFT);
    printf("基波功率 P0 = %.3e\n", P0);
    for (int h = 2; h <= 5; h++) {
        int kh = h * k0;
        double p = (kh < NFFT) ? fft_re[kh] * fft_re[kh] + fft_im[kh] * fft_im[kh] : 0.0;
        printf("  %d次谐波 (bin %d, w=%.4fπ): 功率=%.3e, 相对基波=%.1f dBc\n",
               h, kh, 2.0 * kh / NFFT, p, 10.0 * log10((p + 1e-300) / (P0 + 1e-300)));
        Ph += p;
    }

    double thd_dbc = 10.0 * log10((Ph + 1e-300) / (P0 + 1e-300));

    printf("\n2~5次谐波总功率 = %.3e\n", Ph);
    printf("THD = %.2f dBc  (%.6f%%)\n", thd_dbc, 100.0 * sqrt(Ph / P0));

    int pass = (thd_dbc < -60.0);
    printf("\n结论: %s (阈值 < -60 dBc; 线性系统平坦区应极低)\n", pass ? "通过 ✓" : "失败 ✗");

    free(fft_re); free(fft_im);
    return pass ? 0 : 1;
}
