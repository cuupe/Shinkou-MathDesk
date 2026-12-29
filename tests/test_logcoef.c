#include "../src/risch.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int checks;
static const char *tag="";
static char text[65536];
#define CHECK(x) do { checks++; if(!(x)){fprintf(stderr,"logcoef line %d (%s) %s\n",__LINE__,tag,#x);exit(1);} }while(0)

static QF rat(const char *s)
{
    char err[ERRLEN];
    Expr *f=expr_parse(s,err);
    CHECK(f);
    QF v=qfparse(f->nodes,f->root,0);
    expr_free(f);
    CHECK(qfok(v));
    return v;
}

static void check_solution(QF h,QF g,QF actual,Q value,Q expected)
{
    CHECK(qeq(value,expected));
    QF cg=qfmul(g,(QF){qpconst(value),qpconst(qi(1))});
    QF residual=qfsub(qfadd(qfder(actual),cg),h);
    CHECK(qfok(residual)&&qpzero(residual.p));
}

static void equation(const char *htext,const char *gtext,int status,int num,int den)
{
    tag=htext;
    QF h=rat(htext),g=rat(gtext),y;
    Q c=qi(17);
    StepLog log={text,0,sizeof text,0};
    step(&log,"seed\n");
    int got=logcoef(h,g,&y,&c,"x",&log);
    if(got!=status)fprintf(stderr,"%s %s expected %d got %d\n%s\n",htext,gtext,status,got,text);
    CHECK(got==status&&!log.full);
    if(status==1){
        check_solution(h,g,y,c,qfrac(num,den));
        CHECK(strstr(text,"系数方程")&&strstr(text,"逐列消元")&&strstr(text,"回代"));
        CHECK(strstr(text,"精确约分")&&strstr(text,"c 唯一"));
    }else{
        CHECK(qeq(c,qi(17)));
        if(!status)CHECK(!strcmp(text,"seed\n")&&log.len==5);
        else CHECK(strstr(text,"矛盾")&&strstr(text,"不存在有理函数解"));
    }
}

static void generated(void)
{
    static const char *gs[]={"1/x","2/(x-1)","2*x/(x^2+1)","1/(x-1)-1/(x+1)"};
    static const char *ys[]={"0","2*x+1","x^3","1/x","1/x^2","1/(x-1)","1/(x^2+1)"};
    for(size_t i=0;i<sizeof gs/sizeof *gs;i++){
        tag=gs[i];QF g=rat(gs[i]);
        for(size_t j=0;j<sizeof ys/sizeof *ys;j++){
            tag=ys[j];QF y=rat(ys[j]),dy=qfder(y);
            CHECK(qfok(dy));
            for(int k=-2;k<=2;k++){
                Q target=qfrac(k,3),c;
                QF scaled=qfmul(g,(QF){qpconst(target),qpconst(qi(1))});
                QF h=qfadd(dy,scaled),sol;
                CHECK(qfok(h));
                CHECK(logcoef(h,g,&sol,&c,"x",NULL)==1);
                check_solution(h,g,sol,c,target);
            }
        }
    }
}

int main(void)
{
    equation("0","1/x",1,0,1);
    equation("1/x","1/x",1,1,1);
    equation("2*x+3/x","1/x",1,3,1);
    equation("1/x^2+2/(x-1)","1/(x-1)",1,2,1);
    equation("(x^2-1)/(x^2+1)^2+5*x/(x^2+1)","2*x/(x^2+1)",1,5,2);
    equation("1/x-3/(2*(x-1))","2/x-3/(x-1)",1,1,2);
    equation("1/(x-1)^2+2/(x+1)^2","1/x",1,0,1);
    equation("x^47","1/x",1,0,1);
    equation("1/x","1/(x-1)",-1,0,1);
    equation("1/(x^2+1)","2*x/(x^2+1)",-1,0,1);
    equation("1/x+1/(x-1)","1/x", -1,0,1);
    equation("1/x^2+1/x-1/(x+1)","1/x+1/(x+1)",-1,0,1);
    equation("x^48","1/x",0,0,1);
    equation("1/x","0",0,0,1);
    equation("1/x","x",0,0,1);
    equation("1/x","1/x^2",0,0,1);
    equation("1/x","x/(x+1)",0,0,1);
    equation("1/x","9223372036854775807/(x+1)^2",0,0,1);
    generated();
    printf("logcoef: %d checks passed\n",checks);
    return 0;
}
