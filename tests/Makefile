# Makefile for subband filterbank tests (PC, gcc)

CC = gcc
CFLAGS = -O2 -Wall -I.
LDFLAGS = -lm

# PC 端可编译的测试 (test_sys6 需板上 CCS, 不编译)
TESTS = test_unit1_bands \
        test_unit2_fast_algo \
        test_sys1_group_delay \
        test_sys2_snr \
        test_sys3_freq_response \
        test_sys4_thd \
        test_sys5_complexity

all: $(TESTS)

test_unit1_bands: test_unit1_bands.c subband_core.h
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test_unit2_fast_algo: test_unit2_fast_algo.c subband_core.h
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test_sys1_group_delay: test_sys1_group_delay.c subband_core.h
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test_sys2_snr: test_sys2_snr.c subband_core.h
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test_sys3_freq_response: test_sys3_freq_response.c subband_core.h
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test_sys4_thd: test_sys4_thd.c subband_core.h
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

test_sys5_complexity: test_sys5_complexity.c subband_core.h
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

# 运行所有测试
run: all
	@echo "=========================================="
	@echo " 运行所有测试 (PC 端)"
	@echo "=========================================="
	@for t in $(TESTS); do echo ""; echo ">>> 运行 $$t"; ./$$t || exit 1; done
	@echo ""
	@echo "=========================================="
	@echo " 全部测试通过 ✓"
	@echo "=========================================="

clean:
	rm -f $(TESTS) *.o *.exe

.PHONY: all run clean
