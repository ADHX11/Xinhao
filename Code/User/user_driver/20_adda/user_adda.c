/**
 * user_adda.c
 *
 * 描述: ADDA 用户使用示例文件
 * 功能: 展示 ADDA 的使用方法和示例
 */

#include "adc_api.h"
#include "dac_api.h"
#include "system.h"
#include "math.h"
#include "key_api.h"

#define EQ_SEG_NUM             10
#define EQ_FS                  50000.0f
#define EQ_PI                  3.14159265358979323846f
#define OCTAVE                 1.0f
#define EQ_RAMP_SAMPLE_NUM     5000.0f

typedef struct {
    float x[EQ_SEG_NUM][3];
    float y[EQ_SEG_NUM][3];
    float current_gain[EQ_SEG_NUM];
    float target_gain[EQ_SEG_NUM];
    float gain_step[EQ_SEG_NUM];
} EQ_STATE;

// 定义用户缓冲区
static short User_Buffer1[ADC_SAMPLE_1024];
static short User_Buffer2[ADC_SAMPLE_1024];
static short User_Buffer3[ADC_SAMPLE_1024];
static short User_Buffer4[ADC_SAMPLE_1024];
static short User_Buffer5[ADC_SAMPLE_1024];
static short User_Buffer6[ADC_SAMPLE_1024];
static short User_Buffer7[ADC_SAMPLE_1024];
static short User_Buffer8[ADC_SAMPLE_1024];

static short User_EqBuffer1[ADC_SAMPLE_1024];
static short User_EqBuffer2[ADC_SAMPLE_1024];
static short User_EqBuffer3[ADC_SAMPLE_1024];
static short User_EqBuffer4[ADC_SAMPLE_1024];
static short User_EqBuffer5[ADC_SAMPLE_1024];
static short User_EqBuffer6[ADC_SAMPLE_1024];
static short User_EqBuffer7[ADC_SAMPLE_1024];
static short User_EqBuffer8[ADC_SAMPLE_1024];

static EQ_STATE Equalizer_State[8];
static float equalizer_filter[EQ_SEG_NUM][5];

static const float equalizer_center_hz[EQ_SEG_NUM] = {
    31.25f, 62.5f, 125.0f, 250.0f, 500.0f,
    1000.0f, 2000.0f, 4000.0f, 8000.0f, 16000.0f
};

static const float equalizer_gain_db[EQ_SEG_NUM] = {
    4.0f, 5.0f, 3.0f, 0.0f, -2.0f,
    -3.0f, -2.0f, 2.0f, 4.0f, 3.0f
};

static float Db_To_Linear(float db)
{
    return (float)pow(10.0, db / 20.0f);
}

static short Float_To_Short(float value)
{
    if (value > 32767.0f) {
        return 32767;
    }
    if (value < -32768.0f) {
        return -32768;
    }
    if (value >= 0.0f) {
        value += 0.5f;
    } else {
        value -= 0.5f;
    }
    return (short)value;
}

static void Equalizer_Design_Filter(void)
{
    long p;
    double Q_factor;

    Q_factor = (pow(2.0, OCTAVE) + 1.0) / (pow(2.0, OCTAVE) - 1.0);

    for (p = 0; p < EQ_SEG_NUM; p++)
    {
        double w0;
        double alpha;
        double sn;
        double cs;
        double a0;

        w0 = 2.0 * EQ_PI * equalizer_center_hz[p] / EQ_FS;
        sn = sin(w0);
        cs = cos(w0);
        alpha = sn / (2.0 * Q_factor);
        a0 = 1.0 + alpha;

        equalizer_filter[p][0] = (float)(alpha / a0);
        equalizer_filter[p][1] = 0.0f;
        equalizer_filter[p][2] = (float)(-alpha / a0);
        equalizer_filter[p][3] = (float)((-2.0 * cs) / a0);
        equalizer_filter[p][4] = (float)((1.0 - alpha) / a0);
    }
}

static void Equalizer_Init(void)
{
    long ch;
    long p;
    long j;

    Equalizer_Design_Filter();

    for (ch = 0; ch < 8; ch++)
    {
        for (p = 0; p < EQ_SEG_NUM; p++)
        {
            Equalizer_State[ch].current_gain[p] = 1.0f;
            Equalizer_State[ch].target_gain[p] = Db_To_Linear(equalizer_gain_db[p]);
            Equalizer_State[ch].gain_step[p] =
                (Equalizer_State[ch].target_gain[p] - Equalizer_State[ch].current_gain[p]) / EQ_RAMP_SAMPLE_NUM;

            for (j = 0; j < 3; j++)
            {
                Equalizer_State[ch].x[p][j] = 0.0f;
                Equalizer_State[ch].y[p][j] = 0.0f;
            }
        }
    }
}

static void Equalizer_Run(long ch, short *in_buf, short *out_buf)
{
    long n;
    long p;

    for (n = 0; n < ADC_SAMPLE_1024; n++)
    {
        float input;
        float output;

        input = (float)in_buf[n];
        output = 0.0f;

        for (p = 0; p < EQ_SEG_NUM; p++)
        {
            float v;

            Equalizer_State[ch].x[p][2] = Equalizer_State[ch].x[p][1];
            Equalizer_State[ch].x[p][1] = Equalizer_State[ch].x[p][0];
            Equalizer_State[ch].x[p][0] = input;

            Equalizer_State[ch].y[p][2] = Equalizer_State[ch].y[p][1];
            Equalizer_State[ch].y[p][1] = Equalizer_State[ch].y[p][0];

            v = equalizer_filter[p][0] * Equalizer_State[ch].x[p][0]
              + equalizer_filter[p][1] * Equalizer_State[ch].x[p][1]
              + equalizer_filter[p][2] * Equalizer_State[ch].x[p][2]
              - equalizer_filter[p][3] * Equalizer_State[ch].y[p][1]
              - equalizer_filter[p][4] * Equalizer_State[ch].y[p][2];

            Equalizer_State[ch].y[p][0] = v;

            if (Equalizer_State[ch].gain_step[p] > 0.0f)
            {
                Equalizer_State[ch].current_gain[p] += Equalizer_State[ch].gain_step[p];
                if (Equalizer_State[ch].current_gain[p] > Equalizer_State[ch].target_gain[p])
                {
                    Equalizer_State[ch].current_gain[p] = Equalizer_State[ch].target_gain[p];
                    Equalizer_State[ch].gain_step[p] = 0.0f;
                }
            }
            else if (Equalizer_State[ch].gain_step[p] < 0.0f)
            {
                Equalizer_State[ch].current_gain[p] += Equalizer_State[ch].gain_step[p];
                if (Equalizer_State[ch].current_gain[p] < Equalizer_State[ch].target_gain[p])
                {
                    Equalizer_State[ch].current_gain[p] = Equalizer_State[ch].target_gain[p];
                    Equalizer_State[ch].gain_step[p] = 0.0f;
                }
            }

            output += v * Equalizer_State[ch].current_gain[p];
        }

        out_buf[n] = Float_To_Short(output);
    }
}

/**
 * @brief DAC 输出示例
 * @return 无
 */
void Adda_Example(void)
{
    // 定义标志位
    unsigned char FLAG_AD_DONE = 0;

    // 初始化系统
    Sys_Init();
    
    // 初始化按键
    Key_Init();

    Equalizer_Init();
    
    // 初始化 ADC，设置输入频率为 50kHz，输入长度为 1024
    Adc_Init(ADC_50KHZ, ADC_SAMPLE_1024);

    // 初始化 DAC，设置输出频率为 50kHz，输出长度为 1024，通道选择为全部通道
    Dac_Init(DAC_50KHZ, DAC_SAMPLE_1024, DAC_CHANNEL_ALL);//DAC_CHANNEL_ALL

    /* 同时启动 ADC 输入和 DAC 输出 */
    // 开始 ADC 输入
    Adc_Start();
    // 开始 DAC 输出
    Dac_Start();
    
    while(1)
    {
        // 检查 ADC 采集完成标志
        if (FLAG_AD == 1)
        {
            // 清除标志位
            FLAG_AD = 0;

            // 设置 ADC 采集完成标志位
            FLAG_AD_DONE = 1;

            // 根据 Ping-Pong 标志确定当前使用的缓冲区
            if (AD_Ping_Pong == AD_BUFFER_PONG)
            {
                // 使用 Ping 缓冲区数据
                memcpy(&User_Buffer1, AD_CH1_Buf0, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer2, AD_CH2_Buf0, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer3, AD_CH3_Buf0, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer4, AD_CH4_Buf0, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer5, AD_CH5_Buf0, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer6, AD_CH6_Buf0, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer7, AD_CH7_Buf0, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer8, AD_CH8_Buf0, 2*ADC_SAMPLE_1024);
            }
            else
            {
                // 使用 Pong 缓冲区数据
                memcpy(&User_Buffer1, AD_CH1_Buf1, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer2, AD_CH2_Buf1, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer3, AD_CH3_Buf1, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer4, AD_CH4_Buf1, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer5, AD_CH5_Buf1, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer6, AD_CH6_Buf1, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer7, AD_CH7_Buf1, 2*ADC_SAMPLE_1024);
                memcpy(&User_Buffer8, AD_CH8_Buf1, 2*ADC_SAMPLE_1024);
            }

            Equalizer_Run(0, User_Buffer1, User_EqBuffer1);
            Equalizer_Run(1, User_Buffer2, User_EqBuffer2);
            Equalizer_Run(2, User_Buffer3, User_EqBuffer3);
            Equalizer_Run(3, User_Buffer4, User_EqBuffer4);
            Equalizer_Run(4, User_Buffer5, User_EqBuffer5);
            Equalizer_Run(5, User_Buffer6, User_EqBuffer6);
            Equalizer_Run(6, User_Buffer7, User_EqBuffer7);
            Equalizer_Run(7, User_Buffer8, User_EqBuffer8);
        }
        // 检查 DAC 输出完成标志
        if (FLAG_DA == 1 && FLAG_AD_DONE == 1)
        {
            // 清除标志位
            FLAG_DA = 0;
            
            // 清除 ADC 采集完成标志位
            FLAG_AD_DONE = 0;

            // 根据 Ping-Pong 标志确定当前使用的缓冲区
            if (DA_Ping_Pong == DA_BUFFER_PONG)
            {
                // 使用 Ping 缓冲区数据
                // 可以在这里更新 Ping 缓冲区的数据
                memcpy(DA_CH1_Buf0, &User_EqBuffer1, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH2_Buf0, &User_EqBuffer2, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH3_Buf0, &User_EqBuffer3, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH4_Buf0, &User_EqBuffer4, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH5_Buf0, &User_EqBuffer5, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH6_Buf0, &User_EqBuffer6, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH7_Buf0, &User_EqBuffer7, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH8_Buf0, &User_EqBuffer8, 2*DAC_SAMPLE_1024);
            }
            else
            {
                // 使用 Pong 缓冲区数据
                // 可以在这里更新 Pong 缓冲区的数据
                memcpy(DA_CH1_Buf1, &User_EqBuffer1, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH2_Buf1, &User_EqBuffer2, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH3_Buf1, &User_EqBuffer3, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH4_Buf1, &User_EqBuffer4, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH5_Buf1, &User_EqBuffer5, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH6_Buf1, &User_EqBuffer6, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH7_Buf1, &User_EqBuffer7, 2*DAC_SAMPLE_1024);
                memcpy(DA_CH8_Buf1, &User_EqBuffer8, 2*DAC_SAMPLE_1024);
            }
        }
        // 检查按键标志位
        if (FLAG_KEY1 == 1)
        {
            FLAG_KEY1 = 0;
            // 开始 DAC 输出
            Adc_Start();
        }
        // 检查按键标志位
        if (FLAG_KEY2 == 1)
        {
            FLAG_KEY2 = 0;
            // 停止 DAC 输出
            Adc_Stop();
        }
        // 检查按键标志位
        if (FLAG_KEY3 == 1)
        {
            FLAG_KEY3 = 0;
            // 开始 DAC 输出
            Dac_Start();
        }
        // 检查按键标志位
        if (FLAG_KEY4 == 1)
        {
            FLAG_KEY4 = 0;
            // 停止 DAC 输出
            Dac_Stop();
        }
    }
}
