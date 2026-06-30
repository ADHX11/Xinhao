/* subband_core.h — 子带分析/合成算法核心 (PC端测试共享)
 *
 * 这是 user_adda.c 中 Analysis()/Synthesis() 的「去硬件」镜像:
 *   - 完全相同的多相分解 + 8点DFT/IDFT 快速算法与系数表
 *   - 去掉 ADC/DAC/EDMA 依赖, 输入输出改为 float 数组, 方便 PC 上测量
 *   - 函数/全局符号一律加 sbc_ 前缀, 仅供 tests/ 下的离线程序使用
 *
 * 重要: 本头文件【不】参与 CCS/C6748 工程编译。
 *   CCS 工程根 (DSP_LAB_0507/) 递归编译其下所有 .c; tests/ 在工程根之外,
 *   故不会被纳入固件构建, 与 user_adda.c 不存在符号冲突。
 *
 * 唯一共享物: subband_coeff.h (原型系数表), 保证测的就是上板那套系数。
 */
#ifndef SUBBAND_CORE_H_
#define SUBBAND_CORE_H_

#include <math.h>
#include <string.h>

/* 复用上板同一份原型系数 (SUBBAND_D, SUBBAND_ORDER, SUBBAND_PROTO[]) */
#include "../Code/User/user_driver/20_adda/subband_coeff.h"

#define SBC_FRM_LEN 1024
#define SBC_DEC     (SBC_FRM_LEN / SUBBAND_D)
#define SBC_POLY    ((SUBBAND_ORDER + SUBBAND_D - 1) / SUBBAND_D)
#define SBC_PI      3.14159265358979323846f
#define SBC_GD      (SUBBAND_ORDER - 1)   /* 系统群延迟 = 分析端(N-1)/2 + 合成端(N-1)/2 = N-1 = 128 样点 */

/* ---- 与 user_adda.c 同构的静态状态 ---- */
static float sbc_poly_h[SUBBAND_D][SBC_POLY];
static float sbc_tw_cos[SUBBAND_D][SUBBAND_D];
static float sbc_tw_sin[SUBBAND_D][SUBBAND_D];
static float sbc_ana_line[SUBBAND_ORDER - 1 + SBC_FRM_LEN];
static float sbc_sub_band[SUBBAND_D][SBC_DEC][2];
static float sbc_syn_w[SUBBAND_D][SBC_POLY - 1 + SBC_DEC][2];

static void sbc_init(void)
{
    long p, l, k, idx;
    for (p = 0; p < SUBBAND_D; p++)
        for (l = 0; l < SBC_POLY; l++) {
            idx = l * SUBBAND_D + p;
            sbc_poly_h[p][l] = (idx < SUBBAND_ORDER) ? SUBBAND_PROTO[idx] : 0.0f;
        }
    for (k = 0; k < SUBBAND_D; k++)
        for (p = 0; p < SUBBAND_D; p++) {
            float ph = 2.0f * SBC_PI * (float)k * (float)p / (float)SUBBAND_D;
            sbc_tw_cos[k][p] = cosf(ph);
            sbc_tw_sin[k][p] = sinf(ph);
        }
    memset(sbc_ana_line, 0, sizeof(sbc_ana_line));
    memset(sbc_syn_w, 0, sizeof(sbc_syn_w));
}

/* 分析: 一帧 short 输入 -> sbc_sub_band[k][m][re/im] (与 user_adda.c::Analysis 同) */
static void sbc_analysis(const short *audio)
{
    long n, m, p, l, k;
    for (n = 0; n < SUBBAND_ORDER - 1; n++)
        sbc_ana_line[n] = sbc_ana_line[n + SBC_FRM_LEN];
    for (n = 0; n < SBC_FRM_LEN; n++)
        sbc_ana_line[n + SUBBAND_ORDER - 1] = (float)audio[n];

    for (m = 0; m < SBC_DEC; m++) {
        float v[SUBBAND_D];
        long base = (SUBBAND_ORDER - 1) + m * SUBBAND_D;
        for (p = 0; p < SUBBAND_D; p++) {
            float acc = 0.0f;
            for (l = 0; l < SBC_POLY; l++) {
                long idx = l * SUBBAND_D + p;
                if (idx < SUBBAND_ORDER)
                    acc += sbc_poly_h[p][l] * sbc_ana_line[base - idx];
            }
            v[p] = acc;
        }
        for (k = 0; k < SUBBAND_D; k++) {
            float re = 0.0f, im = 0.0f;
            for (p = 0; p < SUBBAND_D; p++) {
                re += v[p] * sbc_tw_cos[k][p];
                im += v[p] * sbc_tw_sin[k][p];
            }
            sbc_sub_band[k][m][0] = re;
            sbc_sub_band[k][m][1] = im;
        }
    }
}

/* 合成: sbc_sub_band -> 一帧 float 输出 (不量化, ×D 归一, 与 user_adda.c::Synthesis 同) */
static void sbc_synthesis(float *out)
{
    long m, r, k, q, l;
    for (r = 0; r < SUBBAND_D; r++)
        for (m = 0; m < SBC_POLY - 1; m++) {
            sbc_syn_w[r][m][0] = sbc_syn_w[r][m + SBC_DEC][0];
            sbc_syn_w[r][m][1] = sbc_syn_w[r][m + SBC_DEC][1];
        }
    for (m = 0; m < SBC_DEC; m++)
        for (r = 0; r < SUBBAND_D; r++) {
            float re = 0.0f, im = 0.0f;
            for (k = 0; k < SUBBAND_D; k++) {
                re += sbc_sub_band[k][m][0] * sbc_tw_cos[k][r] - sbc_sub_band[k][m][1] * sbc_tw_sin[k][r];
                im += sbc_sub_band[k][m][0] * sbc_tw_sin[k][r] + sbc_sub_band[k][m][1] * sbc_tw_cos[k][r];
            }
            sbc_syn_w[r][SBC_POLY - 1 + m][0] = re;
            sbc_syn_w[r][SBC_POLY - 1 + m][1] = im;
        }
    for (q = 0; q < SBC_DEC; q++)
        for (r = 0; r < SUBBAND_D; r++) {
            float acc = 0.0f;
            for (l = 0; l < SBC_POLY; l++)
                acc += sbc_poly_h[r][l] * sbc_syn_w[r][SBC_POLY - 1 + q - l][0];
            out[q * SUBBAND_D + r] = acc * (float)SUBBAND_D;
        }
}

#endif /* SUBBAND_CORE_H_ */
