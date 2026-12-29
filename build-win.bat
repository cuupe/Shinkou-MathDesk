@echo off
setlocal
cd /d "%~dp0"
if not defined WINCC (
    where i686-w64-mingw32-gcc >nul 2>nul
    if errorlevel 1 (
        set "WINCC=gcc"
    ) else (
        set "WINCC=i686-w64-mingw32-gcc"
    )
)
"%WINCC%" -dumpmachine 2>nul | findstr /i "x86_64" >nul
if errorlevel 1 (
    set "CFLAGS=-std=c99 -Wall -Wextra -O3 -Isrc -march=i486 -mstackrealign -static -s -DWINVER=0x0501 -D_WIN32_WINNT=0x0501 -DUNICODE -D_UNICODE -Wl,--stack,16777216,--major-subsystem-version,5,--minor-subsystem-version,1,--no-insert-timestamp"
) else (
    set "CFLAGS=-std=c99 -Wall -Wextra -O3 -Isrc -static -s -DWINVER=0x0601 -D_WIN32_WINNT=0x0601 -DUNICODE -D_UNICODE -Wl,--stack,16777216,--no-insert-timestamp"
)
if not defined WINDRES set "WINDRES=windres"
set "CORE=src/expr.c src/numeric.c src/prob.c src/poly.c src/matrix.c src/work.c src/analysis.c src/exactval.c src/exact.c src/rde.c src/ratint.c src/exactcheck.c src/dtower.c src/logcoef.c src/euler.c src/solver.c src/ansatz.c src/weier.c src/bigint.c src/dfield.c src/rtower.c src/risch_rde.c src/risch_trans.c src/risch_alg.c src/mathfmt.c src/view.c src/family.c src/hp.c src/htree.c src/hjet.c src/hquad.c src/hwork.c src/hmatrix.c src/hfields.c src/hmultiple.c src/big.c src/complex_calc.c src/multi.c src/proof.c src/special.c vendor/mpdec/basearith.c vendor/mpdec/constants.c vendor/mpdec/context.c vendor/mpdec/convolute.c vendor/mpdec/crt.c vendor/mpdec/difradix2.c vendor/mpdec/fnt.c vendor/mpdec/fourstep.c vendor/mpdec/io.c vendor/mpdec/mpalloc.c vendor/mpdec/mpdecimal.c vendor/mpdec/mpsignal.c vendor/mpdec/numbertheory.c vendor/mpdec/sixstep.c vendor/mpdec/transpose.c"
set "GUI=src/win.c src/graph.c src/gpu.c src/ui_draw.c src/mathview.c src/mathedit.c src/matedit.c src/statchart.c"
if not exist out mkdir out
"%WINDRES%" src/app.rc -O coff -o out/app.res
if errorlevel 1 exit /b 1
"%WINCC%" %CFLAGS% -mwindows %CORE% %GUI% out/app.res -o ShinkouMathDesk.exe -lgdiplus -lgdi32 -luser32 -lm
if errorlevel 1 exit /b 1
"%WINCC%" %CFLAGS% -municode -mconsole %CORE% src/cli.c -o mathcli.exe -lm
if errorlevel 1 exit /b 1
"%WINCC%" %CFLAGS% -mconsole tests/bench.c src/expr.c src/prob.c src/matrix.c src/exactval.c src/special.c -o bench.exe -lm
if errorlevel 1 exit /b 1
mathcli.exe --self-test
exit /b %errorlevel%
