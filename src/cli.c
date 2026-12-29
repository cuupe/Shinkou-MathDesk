#include "work.h"
#include "matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif

static void usage(void)
{
    puts("Shinkou MathDesk   ·   mathcli [--steps] [--digits 位数] <命令> [操作] 参数 ...");
    for(int i=0;i<MODES;i++){
        const Mode *m=modes+i;
        printf("  %-7s ",m->cmd);
        if(m->ops[0]){
            putchar('[');
            for(int j=0;m->ops[j];j++)printf("%s%s",j?"|":"",m->ops[j]);
            printf("] ");
        }
        for(int j=0;j<NARGS&&m->labels[j];j++)printf("<%s> ",m->labels[j]);
        printf("   %s\n",m->title);
    }
    puts("加 --digits 50 使用高精度复数计算。jet、line、newton 默认使用 50 位。\n"
         "mathcli --steps family x \"1/(1+x^t)\" 1 6\n"
         "mathcli --digits 60 jet x \"exp(i*x)\" 5 0\n"
         "mathcli --digits 60 int \"exp(i*x)\" 0 pi");
    puts("加 --steps 展开计算步骤。\nmathcli --steps risch x \"exp(x)/(1+exp(2*x))\"\nmathcli --steps diff x \"sin(x)\" 100\nmathcli --steps mixed \"x^3*y^2\" xxy 1 2 0\nmathcli --steps anti x \"exp(-x^2)\"");
    puts("x、y、z 求值点默认 0，容差默认 1e-8。poly info 的 x 用第二个参数。\n"
         "mathcli int2 \"x+y\" 0 1 0 \"1-x\"\nmathcli matrix solve \"4 1;1 3\" \"1;2\"");
}
static int selftest(void)
{
    static const struct { Request r; const char *expect; } cases[]={
        {{EVAL,0,{"2+3*4^2","0","0","0"}},"50"},
        {{PLOT,0,{"sin(x)","cos(x)","","-2*pi","2*pi"}},"g(x)"},
        {{SOLVE,0,{"x^2=4","-3","3"}},"x2 = 2"},
        {{POLY,0,{"(x-1)^2",NULL,"3"}},"P(3) = 4"},
        {{DIFF,0,{"x^2"}},"2*x"},
        {{DVAL,0,{"x^2","2","0","0"}},"= 4"},
        {{GRAD,0,{"x+2*y","1","2","0"}},"df = "},
        {{RISCH,0,{"(1+ln(x))/(1+x*ln(x))^3"}},"+ C"},
        {{RISCH,0,{"exp(x^2)"}},"无初等原函数"},
        {{RISCH,0,{"1/ln(x)"}},"无初等原函数"},
        {{RISCH,0,{"1/(x*(1+ln(x)^2))"}},"atan("},
        {{RISCH,0,{"(2*x*ln(x)-1/x)/ln(x)^2*exp(x^2)"}},"+ C"},
        {{RISCH,0,{"(2*x*ln(x)+1/x)/ln(x)^2*exp(x^2)"}},"无初等原函数"},
        {{RISCH,0,{"exp(x^2)+sin(exp(x^2))"}},"无初等原函数"},
        {{RISCH,0,{"exp(y*x)*sin(z*x)"}},"+ C"},
        {{RISCH,0,{"(3*x+2)/sqrt(x^4+2*x^3+x^2+2*x+2)"}},"+ C"},
        {{RISCH,0,{"1/sqrt(x^3+1)"}},"无初等原函数"},
        {{ANTI,0,{"cos(x)"}},"sin(x)"},
        {{INT1,0,{"sin(x)","0","pi","1e-9"}}," 2\n"},
        {{INT2,0,{"1","0","1","0","1-x","1e-8"}}," 0.5"},
        {{INT3,0,{"1","0","1","0","1-x","0","1-x-y","1e-8"}},"0.1666666"},
        {{PROB,0,{"normcdf(0,0,1)","0"}},"0.5"},
        {{STATS,0,{"1 2 3 4"}},"2.5"},
        {{MATRIX,8,{"2 1;1 -1","7;2"}},"3\n1"}
        ,{{MIXED,0,{"x^3*y^2","xxy","1","2","0"}},"点值 = 24"},
        {{MULTI,1,{"x^2+y^2+z^2","0","0","0"}},"点值 = 6"},
        {{VECTOR,1,{"x","y","z","1","2","0"}},"点值 = 3"},
        {{IMPLICIT,0,{"x^2+y^2=25","3","4","0"}},"-0.75"},
        {{PARAM,0,{"x*y","0","1"}},"y"},
        {{M_CPLX,0,{"z^2","3+4i"}},"-7 + 24i"},
        {{M_BIG,0,{"2^100","0"}},"1267650600228229401496703205376"},
        {{DIFF,0,{"sin(x)","1000000"}},"sin(x)"},
        {{ANTI,0,{"exp(-x^2)"}},"erf("},
        {{ANTI,0,{"sin(x^2)"}},"fresnels("},
        {{ANTI,0,{"exp(x)/x"}},"ei("},
        {{FAMILY,0,{"1/(1+x^t)","1","6"}},"6 / 6"},
        {{ANTI,0,{"（1+x^2）/（1+x^4）"}},"atan(sqrt(2)*x-1)"},
        {{ANTI,0,{"exp(i*x)"}},"i*exp(i*x)"},
        {{ANTI,0,{"1/(1+exp(x^2))"}},"erf"},
        {{JET,0,{"exp(i*x)","101","0","0","0"}},"i"},
        {{NEWTON,0,{"x^2-2","1"}},"1.4142135623730950488"},
        {{LINEINT,2,{"z^2","0","1+i","0","0","0"}},"-0.66666666666666666666"},
        {{MATRIX,9,{"1 i;2 1+i"}},"1-i"},
        {{LIMIT,0,{"sin(x)/x","0"}},"1"},
        {{LIMIT,0,{"(1+1/x)^x","inf"}},"e"},
        {{LIMIT,0,{"(1-cos(x))/x^2","0"}},"1/2"},
        {{SEQ,0,{"(1+1/n)^n","1","10"}},"e"},
        {{SEQ,2,{"x+y","1","1"}},"(1+sqrt(5))/2"},
        {{SERIES,0,{"1/n^2","1"}},"pi^2/6"},
        {{SERIES,0,{"(-1)^(n+1)/n","1"}},"ln(2)"},
        {{SERIES,1,{"sin(x)","0","5"}},"1/120"}
    };
    printf("Matrix CPU: %s\n",matrix_cpu());
    for(size_t i=0;i<sizeof cases/sizeof *cases;i++){
        Answer *a=calloc(1,sizeof *a);
        if(!a)return 3;
        int ok=calculate(&cases[i].r,a,0)&&strstr(a->out,cases[i].expect);
        printf("%-8s  %s\n",modes[cases[i].r.mode].cmd,ok?"PASS":"FAIL");
        if(!ok)fprintf(stderr,"%s%s\n",a->err,a->out);
        discard(a);
        if(!ok)return 1;
    }
    return 0;
}
static int dispatch(int argc,char **argv)
{
    matrix_init();
    if(!argv)return 3;
    int steps=0,digits=0;
    while(argc>=2){
        if(!strcmp(argv[1],"--steps")){steps=1;--argc;++argv;}
        else if(!strcmp(argv[1],"--digits")){
            if(argc<3||strlen(argv[2])>5||argv[2][strspn(argv[2],"0123456789")]||
               (digits=atoi(argv[2]))<1||digits>10000){fputs("精度需要 1 至 10000。\n",stderr);return 2;}
            argc-=2;argv+=2;
        }else break;
    }
    if(argc==2&&!strcmp(argv[1],"--self-test"))return selftest();
    if(argc<2||!strcmp(argv[1],"--help")){usage();return 0;}
    if(!strcmp(argv[1],"--cpu")){puts(matrix_cpu());return 0;}
    Request req={0};
    int i=0,idx=2;
    for(;i<MODES;i++)if(!strcmp(modes[i].cmd,argv[1]))break;
    if(i==MODES){usage();return 2;}
    if(i==DIFF&&digits)i=JET;
    req.mode=i;
    const Mode *mode=modes+i;
    if(mode->ops[0]){
        int j=0;
        while(mode->ops[j]&&idx<argc&&strcmp(mode->ops[j],argv[idx]))j++;
        if(idx>=argc||!mode->ops[j]){usage();return 2;}
        req.op=j;idx++;
    }
    int count=0;
    while(count<NARGS&&mode->labels[count])count++;
    if(i==MULTI&&req.op!=2)count=4;
    if(i==POLY)count=req.op==1?1:2;
    if(i==MATRIX && req.op>2 && req.op!=8)count=1;
    if(i==SERIES && req.op==0)count=2;
    if(argc-idx>count||argc==idx){usage();return 2;}
    for(int j=0;j<count;j++){
        const char *s=idx<argc?argv[idx++]:NULL;
        if(!s&&(i==DIFF||i==JET)&&j==1)s="1";
        if(!s&&((i==JET&&j>=2)||(i==LINEINT&&j>=3)))s="0";
        if(!s&&i==FAMILY&&j>0)s=j==1?"1":"6";
        if(!s&&i==LIMIT&&j==1)s="0";
        if(!s&&i==SEQ&&j>0)s=(j==1?"1":(req.op==2?"1":"10"));
        if(!s&&i==SERIES&&j>0)s=(j==1?(req.op==0?"1":"0"):"7");
        if(!s&&(i==M_BIG||i==M_CPLX||(i==MIXED&&j>=2)||i==IMPLICIT||
            (i==MULTI&&j<=3)||(i==VECTOR&&j>=3)))s="0";
        if(!s && (i==EVAL||i==PROB||i==GRAD||i==DVAL||i==POLY))s="0";
        if(!s && i>=INT1&&i<=INT3 && j==count-1)s="1e-8";
        if(!s && i==PLOT)s=j<3?"":mode->initial[j];
        if(!s || (!*s && i!=PLOT)){usage();return 2;}
        req.a[i==POLY&&!req.op&&j==1?2:j]=s;
    }
    Answer *ans=calloc(1,sizeof *ans);
    if(!ans)return 3;
    int ok=calculate_digits(&req,ans,0,digits);
    fprintf(ok?stdout:stderr,"%s\n",ok?ans->out:ans->err);
    if(ok&&steps&&ans->steps[0])printf("\n计算步骤\n%s\n",ans->steps);
    discard(ans);
    return ok?0:1;
}

#ifndef _WIN32
int main(int argc,char **argv){return dispatch(argc,argv);}
#else
int wmain(int argc,wchar_t **wargv)
{
    char **args=calloc((size_t)argc+1,sizeof *args);
    if(!args)return 3;
    int code=3;
    UINT cp=GetConsoleOutputCP();
    if(cp)SetConsoleOutputCP(CP_UTF8);
    for(int i=0;i<argc;i++){
        int n=WideCharToMultiByte(CP_UTF8,0,wargv[i],-1,NULL,0,NULL,NULL);
        if(n<=0 || !(args[i]=malloc((size_t)n)))goto done;
        WideCharToMultiByte(CP_UTF8,0,wargv[i],-1,args[i],n,NULL,NULL);
    }
    code=dispatch(argc,args);
done:
    fflush(stdout);fflush(stderr);
    if(cp)SetConsoleOutputCP(cp);
    for(int i=0;i<argc;i++)free(args[i]);
    free(args);return code;
}
#endif
