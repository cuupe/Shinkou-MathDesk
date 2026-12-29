# make test / make benchmark / make windows
CC ?= gcc
WINCC ?= i686-w64-mingw32-gcc
CFLAGS ?= -O3 -std=c99 -Wall -Wextra -Wpedantic -Isrc
LDLIBS = -lm
CORE := src/expr.c src/numeric.c src/prob.c src/poly.c src/matrix.c src/work.c src/analysis.c src/exactval.c src/exact.c src/rde.c src/ratint.c src/exactcheck.c src/dtower.c src/logcoef.c src/euler.c src/solver.c src/ansatz.c src/weier.c src/bigint.c src/dfield.c src/rtower.c src/risch_rde.c src/risch_trans.c src/risch_alg.c src/mathfmt.c src/view.c src/family.c src/hp.c src/htree.c src/hjet.c src/hquad.c src/hwork.c src/hmatrix.c src/hfields.c src/hmultiple.c src/multi.c src/complex_calc.c src/big.c src/special.c src/proof.c
MPD := $(wildcard vendor/mpdec/*.c)
GUI := src/win.c src/graph.c src/gpu.c src/ui_draw.c src/mathview.c src/mathedit.c src/matedit.c src/statchart.c
WINDRES ?= windres
HEADERS := $(wildcard src/*.h src/*.inc vendor/mpdec/*.h)
WFLAGS := -std=c99 -Wall -Wextra -O3 -Isrc -march=i486 -mstackrealign -static -s \
          -DWINVER=0x0501 -D_WIN32_WINNT=0x0501 -DUNICODE -D_UNICODE \
          -Wl,--stack,16777216,--major-subsystem-version,5,--minor-subsystem-version,1,--no-insert-timestamp
TESTS := $(sort $(patsubst tests/%.c,%,$(wildcard tests/test_*.c)))
OBJ := $(patsubst src/%.c,out/%.o,$(CORE)) $(patsubst vendor/mpdec/%.c,out/mpd_%.o,$(MPD))

.PHONY: all test benchmark windows clean
all: out/mathcli
out:
	mkdir -p out
out/mpd_%.o: vendor/mpdec/%.c | out
	$(CC) $(CFLAGS) -c $< -o $@
out/%.o: src/%.c $(HEADERS) | out
	$(CC) $(CFLAGS) -c $< -o $@
out/mathcli: $(OBJ) out/cli.o
	$(CC) $(CFLAGS) $^ -o $@ $(LDLIBS)
out/test_%: tests/test_%.c $(OBJ) $(HEADERS) | out
	$(CC) $(CFLAGS) $< $(OBJ) -o $@ $(LDLIBS)
out/bench: tests/bench.c $(OBJ) $(HEADERS) | out
	$(CC) $(CFLAGS) $< $(OBJ) -o $@ $(LDLIBS)
test: $(addprefix out/,$(TESTS)) out/mathcli
	@set -e; for id in $(TESTS); do ./out/$$id; done
	@./out/mathcli --self-test
benchmark: out/bench
	./out/bench

out/app.res: src/app.rc assets/shinkou_mathdesk.ico assets/app.manifest | out
	$(WINDRES) src/app.rc -O coff -o $@
windows: ShinkouMathDesk.exe mathcli.exe bench.exe
ShinkouMathDesk.exe: $(GUI) $(CORE) $(MPD) $(HEADERS) out/app.res
	$(WINCC) $(WFLAGS) -mwindows $(CORE) $(MPD) $(GUI) out/app.res -o $@ -lgdiplus -lgdi32 -luser32 $(LDLIBS)
mathcli.exe: src/cli.c $(CORE) $(MPD) $(HEADERS)
	$(WINCC) $(WFLAGS) -municode -mconsole $(CORE) $(MPD) src/cli.c -o $@ $(LDLIBS)
bench.exe: tests/bench.c src/expr.c src/prob.c src/matrix.c src/exactval.c src/special.c $(HEADERS)
	$(WINCC) $(WFLAGS) -mconsole $(filter %.c,$^) -o $@ $(LDLIBS)
clean:
	rm -rf out
