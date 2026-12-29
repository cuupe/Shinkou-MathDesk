#include "../src/work.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
static int checks;
#define REQUIRE(b) do{ ++checks; if(!(b)){fprintf(stderr,"precision workflow failure at %d: %s\n",__LINE__,#b);exit(1);} }while(0)
static void verify(Request r,int digits,const char *expected,const char *trace)
{
    Answer *a=calloc(1,sizeof *a);REQUIRE(a);
    int ok=calculate_digits(&r,a,0,digits);
    if(ok!=!!expected||(expected&&!strstr(a->out,expected))||(trace&&!strstr(a->steps,trace)))
        fprintf(stderr,"input %s  got %.260s %.130s\n",r.a[0],a->out,a->err);
    REQUIRE(ok==!!expected);
    REQUIRE(expected?strstr(a->out,expected)!=NULL:a->err[0]!=0);
    if(trace)REQUIRE(strstr(a->steps,trace));
    discard(a);
}
static void check_seven(void)
{
    for(int i=1;i<=7;i++){
        char q[120],formula[RESLEN],df[RESLEN],err[ERRLEN];
        if(i==7)strcpy(q,"（1+x^2）/（1+x^4）");
        else snprintf(q,sizeof q,"1/（1+x^%d）",i);
        Expr *f=expr_parse(q,err);REQUIRE(f);
        REQUIRE(expr_anti(f,0,formula,sizeof formula,err));
        REQUIRE(!strchr(formula,'.'));
        Expr *F=expr_parse(formula,err);REQUIRE(F);
        REQUIRE(expr_diff(F,0,df,sizeof df,err));
        Expr *d=expr_parse(df,err);REQUIRE(d);
        for(int j=-480;j<=480;j++){
            double x=j/100.;
            if(i<7&&i%2&&x==-1)continue;
            double y=expr_eval(f,x,0,0),v=expr_eval(d,x,0,0);
            REQUIRE(isfinite(v)&&fabs(y-v)<1e-12*fmax(1,fabs(y)));
        }
        expr_free(f);expr_free(F);expr_free(d);
        verify((Request){ANTI,0,{q}},0,"+ C","验算");
    }
}
int main(void)
{
    check_seven();
    verify((Request){ANTI,0,{"(1+x^2)/(1+x^5)"}},0,"+ C","最大比例误差");
    verify((Request){ANTI,0,{"(x^8+3*x+2)/(1+x^5)"}},0,"+ C","长除法");
    verify((Request){ANTI,0,{"(x^4+x^3+x+1)/(1+x^6)"}},0,"+ C","最大比例误差");
    verify((Request){FAMILY,0,{"1/（1+x^t）","1","6"}},0,"已求得 6 / 6","共轭");
    verify((Request){FAMILY,0,{"1/(1+x^t)","1","18"}},0,"已求得 18 / 18","t = 18");
    verify((Request){FAMILY,0,{"atan(x)","1","6"}},0,NULL,NULL);
    verify((Request){FAMILY,0,{"x^t","4","2"}},0,NULL,NULL);
    verify((Request){ANTI,0,{"(1+x²)/(1+x⁴)"}},0,"(atan(sqrt(2)*x-1)+atan(sqrt(2)*x+1))/sqrt(2)","比较系数");
    verify((Request){ANTI,0,{"exp(i*x)"}},0,"-i*exp(i*x)","9 个有效点");
    verify((Request){ANTI,0,{"1/(x+i)"}},0,"ln(x+i)","复数反向检查");
    verify((Request){DIFF,0,{"exp(i*x)","4"}},0,"exp(i*x)",NULL);
    verify((Request){EVAL,0,{"1+1e100-1e100"}},50,"1","保护数字");
    verify((Request){EVAL,0,{"1000!/999!+i"}},50,"1000+i",NULL);
    verify((Request){EVAL,0,{"2i*x+3","1+2i"}},0,"-1+2i",NULL);
    verify((Request){EVAL,0,{"1/（1+２^３）"}},50,"0.111111111111111111111111111",NULL);
    verify((Request){EVAL,0,{"sin(pi/6)"}},50,"0.5",NULL);
    verify((Request){EVAL,0,{"x+("}},50,NULL,NULL);
    verify((Request){EVAL,0,{"x/0"}},50,NULL,NULL);
    verify((Request){EVAL,0,{"sqrt(-1)"}},50,"i",NULL);
    verify((Request){M_CPLX,0,{"z^2","3+4i"}},80,"-7+24i",NULL);
    verify((Request){JET,0,{"exp(i*x)","101","0"}},80,"i",NULL);
    verify((Request){JET,0,{"sin(x)","1000000","1"}},50,"0.841470984807896506652502",NULL);
    verify((Request){MIXED,0,{"x^3*y^2+i*x*y","xxy","1","2","0"}},70,"24",NULL);
    verify((Request){GRAD,0,{"x^2*y+i*z","2","3","0"}},50,"(12, 4, i)",NULL);
    verify((Request){NEWTON,0,{"x^2+1=0","i"}},50,"x ≈ i","残差");
    verify((Request){NEWTON,0,{"x^2-2","1"}},50,"1.4142135623730950488016887242096980785696718753769",NULL);
    verify((Request){NEWTON,0,{"x^2+1","0"}},50,NULL,NULL);
    verify((Request){LINEINT,2,{"z^2","0","1+i"}},50,"-0.666666666666666666666666","直线段");
    verify((Request){INT1,0,{"exp(i*x)","0","pi"}},50,"2i","勒让德");
    verify((Request){INT2,0,{"i*x+y","0","1","0","1-x"}},50,"+0.1666666666666666666",NULL);
    verify((Request){INT3,0,{"1","0","1","0","1-x","0","1-x-y"}},100,"0.166666666666666666666666666666",NULL);
    verify((Request){MATRIX,0,{"1 i;2 1+i","1+i 0;2 1"}},50,"[ 1+3i   i ]",NULL);
    verify((Request){MATRIX,1,{"i 1","1 -i"}},50,"[ 1+i   1-i ]",NULL);
    verify((Request){MATRIX,2,{"i 1","1 -i"}},50,"[ -1+i   1+i ]",NULL);
    verify((Request){MATRIX,3,{"1 i;i 2"}},50,"0.666666666666666666666666","残差");
    verify((Request){MATRIX,4,{"1+i 2;3 i"}},50,"-7+i",NULL);
    verify((Request){MATRIX,5,{"i 2; 2i 4"}},50,"秩 = 1",NULL);
    verify((Request){MATRIX,6,{"1 i; 2 1+i"}},50,"[ i   1+i ]",NULL);
    verify((Request){MATRIX,7,{"i i;2 1"}},50,"[ 0   1 ]",NULL);
    verify((Request){MATRIX,8,{"1 i;i 2","1+i;2+i"}},50,"[ 1 ]\n[ 1 ]","残差");
    verify((Request){MATRIX,9,{"1 i;2 1+i"}},0,"[ -i   1-i ]",NULL);
    verify((Request){MATRIX,3,{"1 2;2 4"}},50,NULL,NULL);
    verify((Request){MATRIX,2,{"1 2;2","1 2"}},50,NULL,NULL);
    verify((Request){MATRIX,0,{"sqrt(2)+i 1","3 4"}},50,NULL,NULL);
    printf("Unified precision and seven requested primitives: %d checks passed.\n",checks);
    return 0;
}
