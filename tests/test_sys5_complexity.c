/* test_sys5_complexity.c — 【总体测试5】计算复杂度 (理论运算量) 测试
 *
 * 测什么: 处理一帧 (1024样点) 需要的「乘法」和「加法」次数。
 * 为什么: 多相+DFT 快速算法的核心价值是运算量比直接卷积降一个数量级:
 *   - 直接卷积: 每子带 N*L_out 次乘法 (N=129, L_out≈1024) × D=8 支路 → ~1M 次/帧
 *   - 多相+8点DFT: 只在抽取点 (DEC=128点) 计算, 约 N*DEC*2 (分析+合成) → ~33k 次/帧
 *   (2倍是因为分析端+合成端各一次多相卷积, 8点DFT/IDFT用 O(D²)=64 次)
 *
 * 这里不做真实计时(需上板), 而是静态统计算法里所有乘/加操作, 验证:
 *   (a) 快速算法运算量约为直接法的 ~1/30;
 *   (b) 给出每帧周期数估算, 对比 C6748@300MHz 实时性余量。
 *
 * 编译: gcc -O2 -o test_sys5 test_sys5_complexity.c -lm
 */
#include <stdio.h>
#include "subband_core.h"

int main(void)
{
    /* ---- 快速算法 (多相+DFT) ---- */
    /* 分析端: 每个抽取点 m,
       多相卷积 v[p] = Σ_l (0..POLY-1) poly_h[p][l]*x[..], 有效抽头约 POLY, 每相位 POLY 次乘加;
       8点DFT: sub[k]=Σ_p v[p]*tw[k][p], D 次乘加(复数=2次实乘); 共 D 子带 → D²次
    */
    long ana_mul_per_m = SUBBAND_D * SBC_POLY + SUBBAND_D * SUBBAND_D * 2;  /* v卷积 + DFT */
    long ana_add_per_m = SUBBAND_D * (SBC_POLY - 1) + SUBBAND_D * SUBBAND_D * 2;
    long ana_mul = ana_mul_per_m * SBC_DEC;
    long ana_add = ana_add_per_m * SBC_DEC;

    /* 合成端: 8点IDFT + 多相卷积, 结构同分析 */
    long syn_mul_per_q = SUBBAND_D * SUBBAND_D * 2 + SUBBAND_D * SBC_POLY;
    long syn_add_per_q = SUBBAND_D * SUBBAND_D * 2 + SUBBAND_D * (SBC_POLY - 1);
    long syn_mul = syn_mul_per_q * SBC_DEC;
    long syn_add = syn_add_per_q * SBC_DEC;

    long fast_mul = ana_mul + syn_mul;
    long fast_add = ana_add + syn_add;

    /* ---- 直接卷积参考 (每子带直接卷N阶FIR, 抽取, 合成再卷) ---- */
    /* 分析: D 子带 × ORDER × FRM_LEN 输出点 */
    long direct_ana_mul = (long)SUBBAND_D * SUBBAND_ORDER * SBC_FRM_LEN;
    /* 上采样 × D, 合成再卷: D 子带 × ORDER × FRM_LEN */
    long direct_syn_mul = (long)SUBBAND_D * SUBBAND_ORDER * SBC_FRM_LEN;
    long direct_mul = direct_ana_mul + direct_syn_mul;
    long direct_add = direct_mul;  /* 加法同量级 */

    printf("=== 总体测试5: 算法计算复杂度 (理论运算量) ===\n");
    printf("一帧 = %d 样点\n\n", SBC_FRM_LEN);

    printf("【快速算法】(多相分解 + 8点DFT/IDFT)\n");
    printf("  分析端: %ld 次乘法, %ld 次加法\n", ana_mul, ana_add);
    printf("  合成端: %ld 次乘法, %ld 次加法\n", syn_mul, syn_add);
    printf("  总计:   %ld 次乘法, %ld 次加法\n", fast_mul, fast_add);

    printf("\n【直接卷积参考】(每子带直接卷N阶FIR)\n");
    printf("  总计:   %ld 次乘法 (加法同量级)\n", direct_mul);

    double speedup = (double)direct_mul / (double)fast_mul;
    printf("\n运算量加速比 = %.1f × (快速算法降到直接法的 1/%.1f)\n", speedup, speedup);

    /* C6748@300MHz 实时性估算: 一帧时长 = 1024/50000 = 20.48ms
       若每次乘法约 1 周期(流水), 则 fast_mul 周期 = 33k → 0.11ms, 余量 = 185× */
    double frame_time_ms = (double)SBC_FRM_LEN / 50000.0 * 1000.0;
    double cyc_approx = (double)fast_mul;  /* 假设每乘1周期 */
    double time_approx_ms = cyc_approx / 300e6 * 1000.0;
    double margin = frame_time_ms / time_approx_ms;

    printf("\n实时性估算 (C6748@300MHz, 每乘法≈1周期):\n");
    printf("  一帧时长 = %.2f ms (50kHz采样)\n", frame_time_ms);
    printf("  快速算法约 %.0f 周期 = %.3f ms\n", cyc_approx, time_approx_ms);
    printf("  理论余量 ≈ %.0f × (实际需验证上板计时)\n", margin);

    int pass = (speedup > 20.0) && (margin > 50.0);
    printf("\n结论: %s (加速比>20×, 余量>50×)\n", pass ? "通过 ✓" : "失败 ✗");

    return pass ? 0 : 1;
}
