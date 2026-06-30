/* test_sys6_onboard_profile.c — 【总体测试6】板上性能剖析 (运算周期 + 内存占用)
 *
 * ================================ 重要说明 ================================
 * 本文件【不】参与 PC 端 gcc 编译(Makefile 不编译它), 仅供板上实测参考。
 * 因为需要:
 *   (1) C6748 TSC (Time Stamp Counter) 寄存器读周期数 → 需 C674x intrinsics
 *   (2) CCS 链接器生成的 .map 文件统计静态内存 → 需上板编译
 *   (3) 栈/堆峰值需 CCS 调试器或手工插桩
 *
 * ========================================================================
 *
 * 测什么:
 *   (a) 处理一帧 (1024样点) 的 CPU 周期数 → 对比 50kHz 采样实时性余量
 *   (b) 静态数据(全局数组)内存 → 从 .map 文件读, 或用 sizeof 估算
 *   (c) 栈峰值 → 最坏路径手工分析或 CCS Stack Analysis
 *
 * 为什么:
 *   快速算法理论复杂度已在 test_sys5 测试; 但实际周期受 Cache/流水/编译器影响。
 *   内存占用决定能否在单核 128KB SRAM 中运行, 是否需 SDRAM。
 *
 * 上板步骤:
 *   1. 在 DSP_LAB_0507 工程中打开本文件 (或新建配置), 取消 main.c 的 main(),
 *      改为调用本文件的 main_profile()。
 *   2. 编译 Release 配置 (-O3), 在 CCS 调试器中运行, 读 TSCL/TSCH。
 *   3. 从生成的 .map 文件中搜索 "sbc_" / "ana_line" / "sub_band" 等全局符号,
 *      累加其 size 列, 得静态内存总量。
 *   4. 用 CCS Stack Analysis 或在函数入口/出口插桩 SP, 测栈峰值。
 *
 * 编译: 在 CCS 工程中编译(不用 gcc)。本文件仅作为板上测试模板。
 */

#ifdef __TI_COMPILER_VERSION__  /* TI C6000 编译器 */
#include <c6x.h>   /* for TSCL/TSCH if available */
#endif

#include <stdio.h>
#include <string.h>

/* 板上会链接真正的 user_adda.c, 这里不重复定义算法。
   只需声明其初始化和处理函数(需在 user_adda.h 或自己声明外部符号)。
   若要独立测试, 可把 subband_core.h 改成 C6x 兼容(去掉 cosf/sinf → cos/sin)。
*/

/* 下面是伪代码骨架, 上板时替换成实际调用 */
extern void Subband_Init(void);  /* user_adda.c 中若为 static, 需改 non-static 或复制算法 */
extern void Subband_Process_CH1(const short *in, short *out);

/* 或者直接复用 subband_core.h (需确保 C6x 工具链兼容 cosf/sinf) */
// #include "subband_core.h"
// #define Subband_Init()           sbc_init()
// #define Subband_Process_CH1(i,o) (sbc_analysis(i), sbc_synthesis((float*)tmp_out), /* 量化到 o */)

#define FRM_LEN 1024

static short test_in[FRM_LEN];
static short test_out[FRM_LEN];

/* ========== 周期计时 (C6748 TSC) ========== */
static inline unsigned long long read_tsc(void)
{
#ifdef __TI_COMPILER_VERSION__
    /* C6748 TSC: TSCL (低32位), TSCH (高32位), 需在 CSL 初始化后使能 */
    unsigned long long tsc = ((unsigned long long)TSCH << 32) | TSCL;
    return tsc;
#else
    return 0;  /* PC 端无效 */
#endif
}

/* ========== 静态内存估算 (编译时 sizeof) ========== */
/* user_adda.c 中主要全局数组(需对应实际符号名):
   poly_h[8][17], tw_cos/sin[8][8], ana_line[1152], sub_band[8][128][2],
   syn_w[8][145][2], Out_CH1[1024] → 共约 (17*8 + 2*64 + 1152 + 8*128*2 + 8*145*2 + 1024)*4 ≈ 23 KB
*/
extern float poly_h[8][17];      /* 若 user_adda.c 中是 static, 此 extern 会链接失败 → 需改 non-static */
extern float ana_line[1152];
extern float sub_band[8][128][2];
extern float syn_w[8][145][2];
extern short Out_CH1[1024];

static void estimate_memory(void)
{
    /* 这只是编译时估算, 实际以 .map 文件为准 */
    size_t m = sizeof(poly_h) + sizeof(ana_line) + sizeof(sub_band) + sizeof(syn_w) + sizeof(Out_CH1);
    printf("静态数据内存估算 (sizeof 全局数组): %u 字节 = %.1f KB\n", (unsigned)m, m / 1024.0);
    printf("  (实际须查看 .map 文件 .bss/.data 段总大小)\n");
}

int main_profile(void)
{
    int i;
    printf("=== 总体测试6: 板上性能剖析 (运算周期 + 内存) ===\n");

    /* 准备测试激励 */
    for (i = 0; i < FRM_LEN; i++) test_in[i] = (short)(i % 1000 - 500);

    Subband_Init();

    /* ---- 测运算周期 ---- */
    unsigned long long t0 = read_tsc();
    Subband_Process_CH1(test_in, test_out);
    unsigned long long t1 = read_tsc();
    unsigned long long cyc = t1 - t0;

    printf("\n【运算周期】\n");
    printf("处理一帧 (%d 样点) 用时: %llu 周期\n", FRM_LEN, cyc);
    double freq_mhz = 300.0;  /* C6748 主频, 按实际填 */
    double time_us = (double)cyc / freq_mhz;
    double frame_time_us = (double)FRM_LEN / 50.0;  /* 50kHz 采样 */
    double load = time_us / frame_time_us * 100.0;
    printf("  @ %.0f MHz: %.1f us (一帧时长 %.1f us, 负载 %.1f%%)\n",
           freq_mhz, time_us, frame_time_us, load);
    printf("  实时余量: %.1f × %s\n", frame_time_us / time_us,
           (load < 50.0) ? "✓" : "(负载偏高, 需优化)");

    /* ---- 静态内存 ---- */
    printf("\n【静态内存占用】\n");
    estimate_memory();

    /* ---- 栈峰值 ---- */
    printf("\n【栈内存峰值】\n");
    printf("  需用 CCS Stack Analysis 或手工插桩 SP 测量:\n");
    printf("  - Subband_Init(): 栈深约 32 字节 (局部变量 p,l,k,idx,phase)\n");
    printf("  - Analysis():     栈深约 128 字节 (v[8], 循环索引)\n");
    printf("  - Synthesis():    栈深约 128 字节 (同上)\n");
    printf("  估算总栈 < 512 字节, 实际以调试器为准。\n");

    printf("\n【.map 文件检查】\n");
    printf("  编译后打开 Debug/<project>.map, 搜索节:\n");
    printf("    .bss  (未初始化全局)\n");
    printf("    .data (已初始化全局)\n");
    printf("  累加所有 user_adda / subband 相关符号的 size, 得精确值。\n");

    return 0;
}

/* 若要在 main.c 中调用, 需在 main.c 里注释原 Adda_Example(), 改为:
   extern int main_profile(void);
   int main(void) { Sys_Init(); main_profile(); while(1); }
*/
