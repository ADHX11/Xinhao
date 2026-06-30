#!/usr/bin/env bash
# run_all.sh — 编译并运行所有 PC 端测试 (gcc), 无需 make
# 用法: bash run_all.sh
set -e
cd "$(dirname "$0")"

CC=${CC:-gcc}
CFLAGS="-O2 -I."
LDFLAGS="-lm"

TESTS=(
  test_unit1_bands
  test_unit2_fast_algo
  test_sys1_group_delay
  test_sys2_snr
  test_sys3_freq_response
  test_sys4_thd
  test_sys5_complexity
)

echo "=========================================="
echo " 编译所有测试 (gcc)"
echo "=========================================="
for t in "${TESTS[@]}"; do
  echo "  CC $t"
  $CC $CFLAGS -o "$t.exe" "$t.c" $LDFLAGS
done

echo ""
echo "=========================================="
echo " 运行所有测试"
echo "=========================================="
FAIL=0
for t in "${TESTS[@]}"; do
  echo ""
  echo ">>> $t"
  if ./"$t.exe"; then :; else echo "  [$t 失败]"; FAIL=1; fi
done

echo ""
echo "=========================================="
if [ $FAIL -eq 0 ]; then
  echo " 全部 ${#TESTS[@]} 项测试通过 ✓"
else
  echo " 有测试失败 ✗"
fi
echo "=========================================="
echo "注: test_sys6_onboard_profile.c 需在 CCS 上板测试, 不在此运行。"
exit $FAIL
