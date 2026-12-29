#include "../src/calc.h"
#include "../src/matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int checks;
static char out[RESLEN],err[ERRLEN];
#define CHECK(cond) do {++checks;if(!(cond)) { \
    fprintf(stderr,"test_matrix:%d (%s): %s\n%s\n%s\n",__LINE__,matrix_cpu(),#cond,err,out); \
    exit(1); \
}} while(0)

#define N (MAT_MAX*MAT_MAX)
static double a[N+2],b[N+2],c[N+2],ref[N];
static void kernel(int m,int k,int n) {
    int i,j,t;
    /* All values are dyadic numbers. Every product and sum for these sizes
       fits exactly in a double, independent of vectorization or FMA. */
    for(i=0;i<m*k;i++) a[i+1]=i%7?(i%31-15)/16.0:0;
    for(i=0;i<k*n;i++) b[i+1]=(i%19-9)/8.0;
    for(i=0;i<m*n;i++) ref[i]=c[i+1]=(i%11-5)/4.0;
    c[0]=123; c[m*n+1]=-456;
    for(i=0;i<m;++i)
        for(j=0;j<n;++j)
            for(t=0;t<k;++t)
                ref[i*n+j]+=a[1+i*k+t]*b[1+t*n+j];
    /* One-double offset deliberately exercises unaligned vector loads. */
    matrix_madd(c+1,a+1,b+1,m,k,n);
    CHECK(c[0]==123 && c[m*n+1]==-456);
    for(i=0;i<m*n;++i) CHECK(c[i+1]==ref[i]);
}
static void kernels(void) {
    int n;
    for(n=1;n<=17;++n) kernel(7,9,n);
    kernel(1,1,1);
    kernel(13,17,31);
    kernel(64,63,65);
    kernel(127,125,127);
    kernel(MAT_MAX,MAT_MAX,MAT_MAX);
}
static int run(const char *op,const char *x,const char *y) {
    out[0]=err[0]=0;
    return matrix_run(op,x,y,out,sizeof out,err);
}
static void equal(const char *op,const char *x,const char *y,const char *expected) {
    CHECK(run(op,x,y));
    CHECK(!strcmp(out,expected));
}
static void matrix_ops(void) {
    equal("mul","1 2 3;4 5 6","7,8\r\n9,10\r\n11,12","58  64\n139  154");
    equal("mul","-1.5 0.25","2;4","-2");
    equal("add","1 2 3;4 5 6","1 2 3;1 2 3","2  4  6\n5  7  9");
    equal("sub","1 2","1 4","0  -2");
    equal("trans","1,2;3,4;5,6",NULL,"1  3  5\n2  4  6");
    equal("det","0 1;1 0",NULL,"det(A) = -1");
    equal("det","1 2;2 4",NULL,"det(A) = 0");
    equal("det","1e200 0 0 0;0 1e200 0 0;0 0 1e-200 0;0 0 0 1e-200",NULL,"det(A) = 1");
    equal("rank","1 1e16;0 1",NULL,"rank(A) = 2");
    equal("det","1 1e16;0 1",NULL,"det(A) = 1");
    equal("det","1e-16 1;0 1e16",NULL,"det(A) = 1");
    CHECK(!run("det","1 1;1 1.000000000000001",NULL));
    CHECK(!matrix_run("det","1",NULL,out,2,err));
    CHECK(!matrix_run("rank","1",NULL,out,2,err));
    equal("rank","1 2 3;2 4 6",NULL,"rank(A) = 1");
    equal("rank","0 0;0 0;0 0",NULL,"rank(A) = 0");
    equal("rref","0 1 1;0 0 2;0 0 0",NULL,"0  1  0\n0  0  1\n0  0  0");
    equal("inv","0 1;2 1",NULL,"-0.5  0.5\n1  0");
    equal("solve","2 1;1 -1","7;2","3\n1");
    equal("solve","0 1;1 2","3 4;7 10","1  2\n3  4");
    CHECK(!run("solve","1 1;2 2","1;2") && err[0]);
    CHECK(!run("solve","1 0;0 1","1") && err[0]);
    CHECK(!run("inv","1 2;2 4",NULL) && err[0]);
    CHECK(!run("det","1 2 3",NULL) && err[0]);
    CHECK(!run("mul","1 2","3 4") && err[0]);
    CHECK(!run("add","1 2","1;2") && err[0]);
    CHECK(!run("mul","1e308","1e308") && err[0]);
    CHECK(!run("det","1e308 0;0 1e308",NULL) && err[0]);
    CHECK(!run("rank","1 2;3",NULL) && err[0]);
    CHECK(!run("rank","1,,2",NULL) && err[0]);
    CHECK(!run("rank","1;,2",NULL) && err[0]);
    CHECK(!run("rank","1 xyz",NULL) && err[0]);
    CHECK(!run("rank","1e999",NULL) && err[0]);
    CHECK(!run("trans"," ",NULL) && err[0]);
    CHECK(!run("missing","1",NULL) && err[0]);
    CHECK(!matrix_run("trans","1 2",NULL,out,2,err));
}
static void dimensions(void) {
    char line[2*MAT_MAX+4]={0};
    int i;
    for(i=0;i<MAT_MAX;i++) strcat(line,"1 ");
    CHECK(run("trans",line,NULL));
    strcat(line,"1");
    CHECK(!run("trans",line,NULL));
    for(i=0;i<MAT_MAX;++i) line[2*i+1]=';';
    CHECK(!run("trans",line,NULL));
}
int main(void) {
    kernels();                       /* built-in scalar implementation */
    matrix_init();
    kernels();                       /* runtime-dispatched implementation */
    matrix_ops();
    dimensions();
    printf("Matrix scalar and %s: %d checks passed.\n",matrix_cpu(),checks);
    return 0;
}
