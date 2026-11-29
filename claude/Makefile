# Log-Dispersion Transform playground.  Plain C11 + libm.
#   make            build everything into build/
#   make test       build and run every testbench
#   make quick      same, but skip the slow Monte-Carlo comparison
#
# SIM points at the original sources; tb_legacy_port links against them to
# prove the baseline port is bit-exact.  It is skipped if they are absent.

CC      ?= gcc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -pedantic
LDLIBS   = -lm
SIM     ?= ../sim
B        = build

LIB_SRC  = src/fft.c src/rng.c src/synth.c src/psd.c src/plan.c src/legacy.c src/io.c src/wav.c
LIB_OBJ  = $(LIB_SRC:src/%.c=$(B)/%.o)

TB_FAST  = tb_fft tb_synth tb_psd tb_kernel tb_dedisp tb_null tb_ambiguity tb_legacy_timing \
           tb_semicoherent tb_roundtrip tb_audio
TB_SLOW  = tb_vs_legacy
ifneq ($(wildcard $(SIM)/tools.c),)
TB_FAST += tb_legacy_port
endif
TBS      = $(TB_FAST) $(TB_SLOW)
APPS     = ldt_scan ldt_gen ldt_compare ldt_disperse

all: $(TBS:%=$(B)/%) $(APPS:%=$(B)/%)

$(B):
	mkdir -p $(B)

$(B)/%.o: src/%.c src/ldt.h | $(B)
	$(CC) $(CFLAGS) -c $< -o $@

# the original sources are compiled as they are (gnu11, warnings off)
$(B)/sim_%.o: $(SIM)/%.c | $(B)
	$(CC) -std=gnu11 -O2 -w -I$(SIM) -c $< -o $@

$(B)/tb_legacy_port: tb/tb_legacy_port.c tb/tb.h $(LIB_OBJ) $(B)/sim_tools.o $(B)/sim_biquad.o
	$(CC) $(CFLAGS) $< $(B)/sim_tools.o $(B)/sim_biquad.o $(LIB_OBJ) -o $@ $(LDLIBS)

$(B)/tb_%: tb/tb_%.c tb/tb.h $(LIB_OBJ)
	$(CC) $(CFLAGS) $< $(LIB_OBJ) -o $@ $(LDLIBS)

$(B)/ldt_%: apps/ldt_%.c $(LIB_OBJ)
	$(CC) $(CFLAGS) $< $(LIB_OBJ) -o $@ $(LDLIBS)

quick: $(TB_FAST:%=$(B)/%)
	@fail=0; for t in $(TB_FAST); do $(B)/$$t || fail=1; done; \
	if [ $$fail = 0 ]; then echo "ALL TESTBENCHES PASSED"; else echo "SOME TESTBENCHES FAILED"; exit 1; fi

test: $(TBS:%=$(B)/%)
	@fail=0; for t in $(TBS); do $(B)/$$t || fail=1; done; \
	if [ $$fail = 0 ]; then echo "ALL TESTBENCHES PASSED"; else echo "SOME TESTBENCHES FAILED"; exit 1; fi

clean:
	rm -rf $(B)

.PHONY: all test quick clean
