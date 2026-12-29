#include "../src/hwork.h"
#include <assert.h>

/* Compare rounded decimal results, including all requested 10,000 digits. */
static void check(int digits,const char *f,const char *x0,const char *x1,
                  const char *y0,const char *y1,const char *z0,const char *z1,
                  const char *expected)
{
    const char *bounds[]={f,x0,x1,y0,y1,z0,z1};
    char result[22000]={0},text[16384]={0},ref[22000]={0};
    StepLog o={result,0,sizeof result,0},log={text,0,sizeof text,0};
    HP h;int ok=hp_init(&h,digits,32);assert(ok);
    HTree *t=ht_parse(&h,f);assert(t);
    hmultiple(&h,t,z0?3:2,bounds,&o,&log);
    if(expected){
        H value=ht_const(&h,expected);
        if(!value||!hp_fmt(&h,value,digits,ref,sizeof ref)||strcmp(ref,result)){
            fprintf(stderr,"%s got %.100s expected %.100s. %s\n%s\n",f,result,ref,h.err,text);
            assert(0);
        }
        assert(!o.full&&!log.full&&strstr(text,"积分"));
        hp_drop(value);
    }else assert(*h.err&&!o.len);
    ht_free(t);hp_end(&h);
}
#define DOUBLE_TEST(d,f,a,b,c,e,w) check(d,f,a,b,c,e,NULL,NULL,w)
int main(void)
{
    DOUBLE_TEST(10000,"1","0","1","0","x^2","1/3");
    DOUBLE_TEST(400,"x*y","0","1","x^2","x","1/24");
    DOUBLE_TEST(200,"x+y","0","1","0","1-x","1/3");
    DOUBLE_TEST(200,"(x+y)^3","0","1","0","1-x","1/5");
    DOUBLE_TEST(200,"(x+y)^4","0","1","0","1","31/15");
    DOUBLE_TEST(200,"x+i*y","0","1","0","i*x","i/6");
    DOUBLE_TEST(100,"(x+y)/2","1","0","0","1","-1/2");
    DOUBLE_TEST(100,"sin(pi/2)*(1+i)","0","i","0","1","-1+i");
    DOUBLE_TEST(100,"x^1000*y^1000","0","1","0","1","1/1002001");
    DOUBLE_TEST(100,"0.00000000000000000001*y","0","1","0","x","1e-20/6");
    DOUBLE_TEST(50,"-x+y","0","1","0","1","0");
    check(150,"x*y*z","0","1","0","1-x","0","1-x-y","1/720");
    check(150,"(x+y+z)^3","0","1","0","1-x","0","1-x-y","1/12");
    check(150,"1","0","1","0","x^2","x*y","x","1/6");
    check(50,"0","-1","1","2*x","0","x^2-y","x+y","0");
    check(50,"x","0","1","0","x","0","z",NULL);
    DOUBLE_TEST(100,"x+y","x","1","0","x",NULL);
    DOUBLE_TEST(100,"x+y","0","1","0","z",NULL);
    DOUBLE_TEST(100,"z","0","1","0","x",NULL);
    DOUBLE_TEST(100,"exp(x)","0","1","0","x",NULL);
    DOUBLE_TEST(100,"1/x","0","1","0","x",NULL);
    DOUBLE_TEST(100,"1/(y-y)","0","1","0","x",NULL);
    DOUBLE_TEST(100,"x^0.5","0","1","0","x",NULL);
    DOUBLE_TEST(100,"x^-1","0","1","0","x",NULL);
    DOUBLE_TEST(100,"y^2048","0","1","0","x^2",NULL);
    DOUBLE_TEST(100,"(1+x+y)^80","0","1","0","1",NULL);
    puts("High-precision polynomial double and triple integration passed.");
    return 0;
}
