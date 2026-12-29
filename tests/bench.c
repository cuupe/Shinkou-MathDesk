/* Informational single-thread throughput test. Does not set a pass threshold.
   Compile with the same optimization and precision flags used by the app. */
#include "../src/calc.h"
#include "../src/matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define D 128
#define BATCH 8192
#define MIN_SECONDS 0.30
static double a[D*D],b[D*D],c[D*D];

static double elapsed(clock_t start) {
    clock_t now=clock();
    if(start==(clock_t)-1 || now==(clock_t)-1 || now<start) {
        fprintf(stderr,"clock() unavailable or wrapped\n");exit(1);
    }
    return (double)(now-start)/CLOCKS_PER_SEC;
}
static void time_matrix(void) {
    int i,loops=0;
    double sec,sum=0;
    clock_t start;
    for(i=0;i<D*D;++i) {
        a[i]=(i%31+1)/32.0;
        b[i]=(i%13+1)/16.0;
        c[i]=0;
    }
    start=clock();
    do {
        matrix_madd(c,a,b,D,D,D);
        ++loops;
        sec=elapsed(start);
    } while(sec<MIN_SECONDS);
    for(i=0;i<D*D;++i) sum+=c[i];
    printf("matrix (%s, %dx%d): %.3f GFLOP/s, %d runs, %.3f s, checksum %.10g\n",
        matrix_cpu(),D,D,2e-9*D*D*D*loops/sec,loops,sec,sum/loops);
}
static void time_expression(void) {
    const char *src="sin(x)*exp(-x*x/10)+sqrt(1+x*x)";
    char err[ERRLEN];
    Expr *f=expr_parse(src,err);
    double sum=0,sec;
    int i,loops=0;
    clock_t start;
    if(!f) {fprintf(stderr,"%s\n",err);exit(1);}
    start=clock();
    do {
        for(i=0;i<BATCH;++i) sum+=expr_eval(f,(i-BATCH/2)/1024.0,0,0);
        ++loops;
        sec=elapsed(start);
    } while(sec<MIN_SECONDS);
    printf("%s (compiled once): %.3f M eval/s, %.0f evaluations, %.3f s, checksum %.10g\n",
        src,1e-6*BATCH*loops/sec,(double)BATCH*loops,sec,sum/loops);
    expr_free(f);
}
int main(void) {
    time_matrix();
    matrix_init();
    time_matrix();
    time_expression();
    return 0;
}
