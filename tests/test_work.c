#include "../src/work.h"
#include "../src/matrix.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
static int tests;
#define CHECK(x) do {tests++;if(!(x)){fprintf(stderr,"failed line %d: %s\n",__LINE__,#x);exit(1);}}while(0)
int main(void)
{
    matrix_init();
    for(int i=0;i<MODES;i++){
        Request r={0};r.mode=i;
        for(int j=0;j<NARGS;j++)r.a[j]=modes[i].initial[j];
        for(int j=0;j==0||modes[i].ops[j];j++){
            r.op=j;
            if(i==MATRIX && (j==1 || j==2))r.a[1]=r.a[0];
            else r.a[1]=modes[i].initial[1];
            Answer *a=calloc(1,sizeof *a);
            CHECK(a);
            int ok=calculate(&r,a,0);
            if(!ok)fprintf(stderr,"%s/%d: %s\n",modes[i].cmd,j,a->err);
            CHECK(ok && a->out[0]);
            if(i==INT1)CHECK(strstr(a->out," 2\n")&&a->plot.area);
            if(i==SOLVE)CHECK(a->plot.nroots==3);
            if(i==PLOT)CHECK(fabs(plot_at(&a->plot,1,0)-1)<1e-12);
            discard(a);
        }
    }
    Request equality={EVAL,0,{"sin(x)^2+cos(x)^2＝1","1.23","0","0"}};
    Answer *test=calloc(1,sizeof *test);
    CHECK(test && calculate(&equality,test,0) && strstr(test->out,"数值相等"));
    discard(test);test=calloc(1,sizeof *test);
    equality.a[0]="2+2=5";
    CHECK(test && calculate(&equality,test,0) && strstr(test->out,"数值不等"));
    discard(test);
    Request bad[]={{EVAL,0,{"sqrt(x)","-2","0","0"}},{INT2,0,{"x","y","1","0","1",".01"}},
      {SOLVE,0,{"x==2","0","3"}},{PLOT,0,{"sin(x)","y","","0","1"}},{MATRIX,3,{"1 2;2 4"}}};
    for(int i=0;i<5;i++){
        Answer *a=calloc(1,sizeof *a);CHECK(a);CHECK(!calculate(&bad[i],a,0)&&*a->err);discard(a);
    }
    printf("Workflows: %d checks passed\n",tests);
    return 0;
}
