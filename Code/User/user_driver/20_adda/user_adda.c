/**
 * user_adda.c
 *
 * 描述: 子频带信号分析/合成系统 (项目制实验1)
 * 算法: 均匀 DFT 调制滤波器组, D=8 子带, 多相分解 + 8点DFT/IDFT 快速算法
 *
 * 关键设计 (详见 subband_coeff.h 与 tools/ 下离线设计脚本):
 *   - 原型 h(n): root-Nyquist(功率互补) 线性相位 FIR, N=129
 *       系统幅频起伏 ~0.25dB, 全阻带衰减 ~113dB, 群延迟 (N-1)/2=64 样点
 *   - 第 k 子带分析/合成滤波器: h_k(n) = h(n)*exp(j 2pi k n / D), 分析=合成同原型
 *   - 快速算法: 分析端 = 多相分量卷积 + 8点DFT; 合成端 = 8点IDFT + 多相卷积
 *       仅在抽取点(每 D 点)计算, 运算量较直接卷积降约一个数量级
 *   - 仅处理 CH1 一路滤波器组, CH2~CH8 复制 CH1 输出 (满足实验1, 降算力/内存到 1/8)
 *
 * 注: 本文件由 AI 按离线验证(tools/verify_polyphase.py, 残差1e-14)的算法翻译,
 *     未在 C6748 工具链编译, 上板前请按文末说明做计时与直通基线测试.
 */
// 简单修改
#include "adc_api.h"
#include "dac_api.h"
#include "system.h"
#include "math.h"
#include "key_api.h"
#include <string.h>

#include "subband_coeff.h" /* 提供 SUBBAND_D, SUBBAND_ORDER, SUBBAND_PROTO[] */

#define SUBBAND_FRM_LEN 1024                                       /* 一帧样点数(硬件档位) */
#define SUBBAND_DEC (SUBBAND_FRM_LEN / SUBBAND_D)                  /* 抽取后每子带点数=128 */
#define SUBBAND_POLY ((SUBBAND_ORDER + SUBBAND_D - 1) / SUBBAND_D) /* 多相分量抽头数 */
#define SUBBAND_PI 3.14159265358979323846f

/* 多相系数表: poly_h[p][l] = h[l*D + p], 越界补0. p=相位, l=抽头序号 */
static float poly_h[SUBBAND_D][SUBBAND_POLY];

/* 8点 DFT/IDFT 旋转因子 (实部/虚部), tw_cos[k][p]=cos(2pi k p / D) */
static float tw_cos[SUBBAND_D][SUBBAND_D];
static float tw_sin[SUBBAND_D][SUBBAND_D];

/* 单通道分析延迟线: 保存历史 ORDER-1 样点 + 当前帧 FRM_LEN 样点 */
static float ana_line[SUBBAND_ORDER - 1 + SUBBAND_FRM_LEN];

/* 子带数据: 抽取域, 每子带 DEC 个复数点 [实, 虚] */
static float sub_band[SUBBAND_D][SUBBAND_DEC][2];

/* 合成多相中间量 w_r(m) 的延迟线: 每相位保留 POLY-1 历史 + DEC 当前 */
static float syn_w[SUBBAND_D][SUBBAND_POLY - 1 + SUBBAND_DEC][2];

/* CH1 处理结果, 供其余通道复制 */
static short Out_CH1[SUBBAND_FRM_LEN];

/* === 用户缓冲区 === */
static short User_Buffer1[ADC_SAMPLE_1024];

static short Float_To_Short(float value)
{
    if (value > 32767.0f)
    {
        return 32767;
    }
    if (value < -32768.0f)
    {
        return -32768;
    }
    if (value >= 0.0f)
    {
        value += 0.5f;
    }
    else
    {
        value -= 0.5f;
    }
    return (short)value;
}

/* 初始化多相系数表与 DFT 旋转因子 */
static void Subband_Init(void)
{
    long p;
    long l;
    long k;
    long idx;

    for (p = 0; p < SUBBAND_D; p++)
    {
        for (l = 0; l < SUBBAND_POLY; l++)
        {
            idx = l * SUBBAND_D + p;
            poly_h[p][l] = (idx < SUBBAND_ORDER) ? SUBBAND_PROTO[idx] : 0.0f;
        }
    }

    for (k = 0; k < SUBBAND_D; k++)
    {
        for (p = 0; p < SUBBAND_D; p++)
        {
            float phase = 2.0f * SUBBAND_PI * (float)k * (float)p / (float)SUBBAND_D;
            tw_cos[k][p] = (float)cos((double)phase);
            tw_sin[k][p] = (float)sin((double)phase);
        }
    }

    memset(ana_line, 0, sizeof(ana_line));
    memset(syn_w, 0, sizeof(syn_w));
}

/*
 * 分析: 多相分量 v_p(m)=Σ_l h[lD+p]·x(mD-lD-p), 再对 p 做 8点DFT 得 8 子带.
 * 输入 audio[FRM_LEN] (本帧), 内部维护历史延迟线 ana_line.
 * 抽取点 m=0..DEC-1, 对应原始样点 mD.
 */
static void Analysis(const short *audio)
{
    long n;
    long m;
    long p;
    long l;
    long k;

    /* 延迟线滑动: 保留尾部 ORDER-1 历史 */
    for (n = 0; n < SUBBAND_ORDER - 1; n++)
    {
        ana_line[n] = ana_line[n + SUBBAND_FRM_LEN];
    }
    for (n = 0; n < SUBBAND_FRM_LEN; n++)
    {
        ana_line[n + SUBBAND_ORDER - 1] = (float)audio[n];
    }

    /* ana_line 索引: 当前帧样点 t 位于 ana_line[(ORDER-1)+t]; 历史 t<0 自然落在前段 */
    for (m = 0; m < SUBBAND_DEC; m++)
    {
        float v[SUBBAND_D];
        long base = (SUBBAND_ORDER - 1) + m * SUBBAND_D; /* x(mD) 的位置 */

        for (p = 0; p < SUBBAND_D; p++)
        {
            float acc = 0.0f;
            for (l = 0; l < SUBBAND_POLY; l++)
            {
                long idx = l * SUBBAND_D + p; /* 抽头 n=lD+p */
                if (idx < SUBBAND_ORDER)      /* idx>=ORDER 时系数为0, 且避免越界读 */
                {
                    acc += poly_h[p][l] * ana_line[base - idx]; /* x(mD - n) */
                }
            }
            v[p] = acc;
        }

        /* 8点DFT: sub[k]=Σ_p v[p]·e^{+j2πkp/D} */
        for (k = 0; k < SUBBAND_D; k++)
        {
            float re = 0.0f;
            float im = 0.0f;
            for (p = 0; p < SUBBAND_D; p++)
            {
                re += v[p] * tw_cos[k][p];
                im += v[p] * tw_sin[k][p];
            }
            sub_band[k][m][0] = re;
            sub_band[k][m][1] = im;
        }
    }
}

/*
 * 合成: 先对每个抽取点做 8点IDFT 得 w_r(m)=Σ_k sub[k,m]·e^{+j2πkr/D},
 * 再多相重建 \hat x(qD+r)=Σ_l h[lD+r]·w_r(q-l). 输出 ×D 归一(与直接法一致).
 * w_r 需跨帧历史(POLY-1 个抽取点), 由 syn_w 维护.
 */
static void Synthesis(short *audio)
{
    long m;
    long r;
    long k;
    long q;
    long l;

    /* syn_w 滑动: 保留尾部 POLY-1 历史 */
    for (r = 0; r < SUBBAND_D; r++)
    {
        for (m = 0; m < SUBBAND_POLY - 1; m++)
        {
            syn_w[r][m][0] = syn_w[r][m + SUBBAND_DEC][0];
            syn_w[r][m][1] = syn_w[r][m + SUBBAND_DEC][1];
        }
    }

    /* 8点IDFT(无归一): w_r(m)=Σ_k sub[k,m]·e^{+j2πkr/D}, 注意 e^{+jθ} 与DFT共用旋转因子 */
    for (m = 0; m < SUBBAND_DEC; m++)
    {
        for (r = 0; r < SUBBAND_D; r++)
        {
            float re = 0.0f;
            float im = 0.0f;
            for (k = 0; k < SUBBAND_D; k++)
            {
                /* e^{+j2πkr/D}: 实=cos, 虚=+sin; tw_cos/sin[k][r] 即 cos/sin(2πkr/D) */
                re += sub_band[k][m][0] * tw_cos[k][r] - sub_band[k][m][1] * tw_sin[k][r];
                im += sub_band[k][m][0] * tw_sin[k][r] + sub_band[k][m][1] * tw_cos[k][r];
            }
            syn_w[r][SUBBAND_POLY - 1 + m][0] = re;
            syn_w[r][SUBBAND_POLY - 1 + m][1] = im;
        }
    }

    /* 多相重建: \hat x(qD+r)=Σ_l h[lD+r]·w_r(q-l), 取实部, ×D */
    for (q = 0; q < SUBBAND_DEC; q++)
    {
        for (r = 0; r < SUBBAND_D; r++)
        {
            float acc = 0.0f;
            for (l = 0; l < SUBBAND_POLY; l++)
            {
                /* w_r(q-l): 索引 (POLY-1)+(q-l) 落在 syn_w 有效区(含历史) */
                acc += poly_h[r][l] * syn_w[r][(SUBBAND_POLY - 1) + q - l][0];
            }
            audio[q * SUBBAND_D + r] = Float_To_Short(acc * (float)SUBBAND_D);
        }
    }
}

/* ===== 滤波挡位 (低通/带通/高通) =====
 * 改 g_filter_mode 的值切换挡位 (改 #define 重编译, 或 CCS WATCH 窗口实时改).
 * 原理: 每挡保留一组子带, 其余清零. 子带 k 频率 = k·6.25kHz (Fs=50kHz,D=8):
 *   k=0: 0~3.125k(低音)  k=1/7: 3.1~9.4k(中低)  k=2/6: 9.4~15.6k(中高)
 *   k=3/5,k=4: 15.6~25k (接近/超过听觉上限, 基本听不见)
 * 各挡掩码已含共轭镜像 (bit k 与 bit (8-k)%8 成对), 保证输出为实信号:
 *   0 全带直通 : 完整原声
 *   1 低通(超闷): 只留 k=0  (0~3.1kHz, 很闷的低音)
 *   2 低通     : 留 k=0,1,7 (0~9.4kHz, 温暖, 去掉高频毛刺)
 *   3 带通(人声): 留 k=1,2,6,7 (3.1~15.6kHz, 中频, 电话/人声感)
 *   4 高通     : 留 k=2..6 (9.4kHz以上, 单薄明亮)
 */
#define FILTER_MODE_DEFAULT 3

volatile int g_filter_mode = FILTER_MODE_DEFAULT;

/* 各挡保留哪些子带的位掩码 (bit k = 1 表示保留子带 k). 掩码关于镜像对称. */
static const unsigned char FILTER_MASK[] = {
    0xFF, /* 0 全带:     k=0..7 全保留 */
    0x01, /* 1 低通超闷: 仅 k=0 */
    0x83, /* 2 低通:     k=0,1,7 */
    0xC6, /* 3 带通人声: k=1,2,6,7 */
    0x7C  /* 4 高通:     k=2,3,4,5,6 */
};
#define FILTER_MODE_COUNT (sizeof(FILTER_MASK) / sizeof(FILTER_MASK[0]))

/* 单通道处理: 分析 -> 按挡位保留子带 -> 合成 */
static void Subband_Process_CH1(const short *in_buf, short *out_buf)
{
    long k;
    long m;
    int mode;
    unsigned char mask;

    Analysis(in_buf);

    mode = g_filter_mode;
    if (mode < 0 || mode >= (int)FILTER_MODE_COUNT)
    {
        mode = 0; /* 越界按全带处理 */
    }
    mask = FILTER_MASK[mode];

    if (mask != 0xFF) /* 全带无需清零, 直接合成 */
    {
        for (k = 0; k < SUBBAND_D; k++)
        {
            if (mask & (1u << k))
            {
                continue; /* 该子带保留 */
            }
            for (m = 0; m < SUBBAND_DEC; m++)
            {
                sub_band[k][m][0] = 0.0f;
                sub_band[k][m][1] = 0.0f;
            }
        }
    }

    Synthesis(out_buf);
}

/* 把 CH1 结果复制到 8 个 DAC 缓冲(Ping 或 Pong) */
static void Fill_All_Dac(short *b1, short *b2, short *b3, short *b4,
                         short *b5, short *b6, short *b7, short *b8)
{
    long bytes = 2 * DAC_SAMPLE_1024;
    memcpy(b1, Out_CH1, bytes);
    memcpy(b2, Out_CH1, bytes);
    memcpy(b3, Out_CH1, bytes);
    memcpy(b4, Out_CH1, bytes);
    memcpy(b5, Out_CH1, bytes);
    memcpy(b6, Out_CH1, bytes);
    memcpy(b7, Out_CH1, bytes);
    memcpy(b8, Out_CH1, bytes);
}

/**
 * @brief 子频带分析/合成示例 (仅处理 CH1, 其余通道复制)
 * @return 无
 */
void Adda_Example(void)
{
    unsigned char FLAG_AD_DONE = 0;

    Sys_Init();
    Key_Init();
    Subband_Init();

    Adc_Init(ADC_50KHZ, ADC_SAMPLE_1024);
    Dac_Init(DAC_50KHZ, DAC_SAMPLE_1024, DAC_CHANNEL_ALL);

    Adc_Start();
    Dac_Start();

    while (1)
    {
        if (FLAG_AD == 1)
        {
            FLAG_AD = 0;
            FLAG_AD_DONE = 1;

            /* 仅取 CH1 一路输入做子带处理 */
            if (AD_Ping_Pong == AD_BUFFER_PONG)
            {
                memcpy(User_Buffer1, AD_CH1_Buf0, 2 * ADC_SAMPLE_1024);
            }
            else
            {
                memcpy(User_Buffer1, AD_CH1_Buf1, 2 * ADC_SAMPLE_1024);
            }

            Subband_Process_CH1(User_Buffer1, Out_CH1);
        }

        if (FLAG_DA == 1 && FLAG_AD_DONE == 1)
        {
            FLAG_DA = 0;
            FLAG_AD_DONE = 0;

            if (DA_Ping_Pong == DA_BUFFER_PONG)
            {
                Fill_All_Dac(DA_CH1_Buf0, DA_CH2_Buf0, DA_CH3_Buf0, DA_CH4_Buf0,
                             DA_CH5_Buf0, DA_CH6_Buf0, DA_CH7_Buf0, DA_CH8_Buf0);
            }
            else
            {
                Fill_All_Dac(DA_CH1_Buf1, DA_CH2_Buf1, DA_CH3_Buf1, DA_CH4_Buf1,
                             DA_CH5_Buf1, DA_CH6_Buf1, DA_CH7_Buf1, DA_CH8_Buf1);
            }
        }

        if (FLAG_KEY1 == 1)
        {
            FLAG_KEY1 = 0;
            Adc_Start();
        }
        if (FLAG_KEY2 == 1)
        {
            FLAG_KEY2 = 0;
            Adc_Stop();
        }
        if (FLAG_KEY3 == 1)
        {
            FLAG_KEY3 = 0;
            Dac_Start();
        }
        if (FLAG_KEY4 == 1)
        {
            FLAG_KEY4 = 0;
            Dac_Stop();
        }
    }
}
