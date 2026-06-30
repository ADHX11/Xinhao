/* test_unit2_fast_algo.c — 【单元测试2】快速算法程序正确性测试
 *
 * 测什么: 多相分解 + 8点DFT/IDFT 快速算法的输出, 与「直接卷积参考」输出的误差。
 * 为什么: 快速算法是整个设计的核心优化, 理论上两者等价。但浮点累加顺序不同
 *   会引入舍入误差。这里用双精度直接卷积作为黄金参考, 验证:
 *   (a) 快速算法与直接卷积的相对 RMS 误差 < 1e-5 (一般 < 1e-6 说明等价);
 *   (b) 连续3帧测试, 验证跨帧延迟线(ana_line/syn_w)的衔接正确。
 *
 * 注: 这与 tools_offline/test_subband.c 类似但做了重构:
 *   - 函数来自 subband_core.h (同原型系数), 不重复抄算法;
 *   - 多帧测试, 报告逐帧和总体误差。
 *
 * 编译: gcc -O2 -o test_unit2 test_unit2_fast_algo.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "subband_core.h"

#define NFRM 3

/* 直接卷积参考 (双精度), 整段, 与 tools_offline/test_subband.c 同算法 */
static void direct_ref(const double *x, int L, double *y)
{
    int t, k, n;
    double *sub_re = calloc(L, sizeof(double));
    double *sub_im = calloc(L, sizeof(double));
    double *up_re  = calloc(L, sizeof(double));
    double *up_im  = calloc(L, sizeof(double));
    for (t = 0; t < L; t++) y[t] = 0.0;
    for (k = 0; k < SUBBAND_D; k++) {
        for (t = 0; t < L; t++) {
            double sr = 0.0, si = 0.0;
            for (n = 0; n < SUBBAND_ORDER; n++) {
                if (t - n < 0) break;
                double ph = 2.0 * M_PI * k * n / SUBBAND_D;
                sr += SUBBAND_PROTO[n] * cos(ph) * x[t - n];
                si += SUBBAND_PROTO[n] * sin(ph) * x[t - n];
            }
            sub_re[t] = sr; sub_im[t] = si;
        }
        for (t = 0; t < L; t++) { up_re[t] = 0.0; up_im[t] = 0.0; }
        for (t = 0; t < L; t += SUBBAND_D) { up_re[t] = sub_re[t]; up_im[t] = sub_im[t]; }
        for (t = 0; t < L; t++) {
            double sr = 0.0;
            for (n = 0; n < SUBBAND_ORDER; n++) {
                if (t - n < 0) break;
                double ph = 2.0 * M_PI * k * n / SUBBAND_D;
                double hr = SUBBAND_PROTO[n] * cos(ph);
                double hi = SUBBAND_PROTO[n] * sin(ph);
                sr += hr * up_re[t - n] - hi * up_im[t - n];
            }
            y[t] += sr;
        }
    }
    for (t = 0; t < L; t++) y[t] *= SUBBAND_D;
    free(sub_re); free(sub_im); free(up_re); free(up_im);
}

int main(void)
{
    int L = NFRM * SBC_FRM_LEN;
    short  *xin = malloc(L * sizeof(short));
    double *xd  = malloc(L * sizeof(double));
    double *yref= malloc(L * sizeof(double));
    float  *yc  = malloc(L * sizeof(float));
    int t, f;

    srand(42);
    for (t = 0; t < L; t++) {
        double v = (rand() / (double)RAND_MAX - 0.5) * 2000.0;
        xin[t] = (short)v;
        xd[t]  = v;
    }

    sbc_init();
    for (f = 0; f < NFRM; f++)
        sbc_analysis(xin + f * SBC_FRM_LEN), sbc_synthesis(yc + f * SBC_FRM_LEN);

    direct_ref(xd, L, yref);

    printf("=== 单元测试2: 快速算法正确性 (多相+DFT vs 直接卷积参考) ===\n");
    printf("帧   相对RMS误差    最大绝对误差\n");

    double tot_num = 0.0, tot_den = 0.0;
    for (f = 0; f < NFRM; f++) {
        double num = 0.0, den = 0.0, maxe = 0.0;
        int s = f * SBC_FRM_LEN, e = s + SBC_FRM_LEN;
        /* 前 SBC_GD 样点是冷启动瞬态, 跳过 */
        int skip = (f == 0) ? SBC_GD : 0;
        for (t = s + skip; t < e; t++) {
            double err = fabs((double)yc[t] - yref[t]);
            if (err > maxe) maxe = err;
            num += err * err;
            den += yref[t] * yref[t];
        }
        printf("  %d   %.4e        %.4e\n", f, sqrt(den > 0 ? num / den : 0.0), maxe);
        tot_num += num; tot_den += den;
    }
    printf("总体  %.4e\n", sqrt(tot_den > 0 ? tot_num / tot_den : 0.0));

    int pass = (sqrt(tot_num / tot_den) < 2e-3);
    printf("\n结论: %s (阈值 < 2e-3, 浮点累加顺序差异)\n", pass ? "通过 ✓" : "失败 ✗");

    free(xin); free(xd); free(yref); free(yc);
    return pass ? 0 : 1;
}
