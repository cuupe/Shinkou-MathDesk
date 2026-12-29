#include "../src/calc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define CHECK(c) do{ ++checks; if(!(c)){ \
    fprintf(stderr,"test_complex.c:%d %s  input=%s\n%s%s\n",__LINE__,#c,src,err,out); \
    exit(1); } } while(0)
static int checks;
static char out[1024],err[ERRLEN];
static const char *src="";
static int close_enough(double a,double b)
{
    return fabs(a-b)<=1e-12*fmax(1.0,fabs(b));
}

static void value(const char *s,const char *z,double re,double im)
{
    src=s;
    CHECK(complex_calc(s,z,out,sizeof out,err));
    char sign;
    double a,b,norm,radians,degrees;
    CHECK(sscanf(out,"%lf %c %lfi\n模 = %lf",&a,&sign,&b,&norm)==4);
    CHECK(sign=='+'||sign=='-');
    if(sign=='-')b=-b;
    CHECK(close_enough(a,re) && close_enough(b,im));
    CHECK(close_enough(norm,hypot(re,im)));
    if(re==0 && im==0)CHECK(strstr(out,"辐角无定义"));
    else{
        const char *p=strstr(out,"主辐角");
        CHECK(p && sscanf(p,"主辐角 = %lf rad  (%lf",&radians,&degrees)==2);
        CHECK(close_enough(radians,atan2(im,re)) && close_enough(degrees,radians*180/PI));
    }
}
static void bad(const char *s,const char *z)
{
    src=s;
    CHECK(!complex_calc(s,z,out,sizeof out,err));
    CHECK(err[0] && !out[0]);
}

int main(void)
{
    value("3+4i",NULL,3,4);
    value("(-2+i)/(1-2i)",NULL,-.8,-.6);
    value("z^2","3+4i",-7,24);
    value("2Z + conj(z)","2-i",6,-1);
    value("z","",0,0);
    value("2(1+i)(1-i)",NULL,4,0);
    value("z(1+i)", "2i", -2,2);
    value("2^3^2",NULL,512,0);
    value("-2^2",NULL,-4,0);
    value("i^-3",NULL,0,1);
    value("pow(i,1000000002)",NULL,-1,0);
    value("(-9)^0.5",NULL,0,3);
    value("i^i",NULL,exp(-PI/2),0);
    value("0^1.5",NULL,0,0);
    value("1e-6i + 2E3",NULL,2000,1e-6);
    value("arg(-2)",NULL,PI,0);
    value("ln(-1)",NULL,0,PI);
    value("log(i)",NULL,0,PI/2);
    value("sqrt(-1)",NULL,0,1);
    value("sqrt(3-4i)",NULL,2,-1);
    value("abs(3+4i)+mod(5-12i)",NULL,18,0);
    value("log10(100)+log2(8)",NULL,5,0);
    value("exp(i*pi)",NULL,-1,0);
    value("exp(i*pi)+1",NULL,0,0);
    value("ｅｘｐ（π×Ｉ）＋１",NULL,0,0);
    value("ln(e)+sin(tau/4)",NULL,2,0);
    value("polar(2, -pi/2)",NULL,0,-2);
    value("polar(2, rad(60))",NULL,1,sqrt(3));
    value("deg(arg(1+i))",NULL,45,0);
    value("real(3+4i)+imag(5-6i)i",NULL,3,-6);
    value("re(3+4i)+im(5-6i)i",NULL,3,-6);
    value("sin(i)",NULL,0,sinh(1));
    value("cos(i)",NULL,cosh(1),0);
    value("tan(i)",NULL,0,tanh(1));
    value("sinh(i)",NULL,0,sin(1));
    value("cosh(i)",NULL,cos(1),0);
    value("tanh(i)",NULL,0,tan(1));
    value("sin(asin(z))","1+2i",1,2);
    value("cos(acos(z))","2-3i",2,-3);
    value("tan(atan(z))","2+i",2,1);
    value("sinh(asinh(z))","2+3i",2,3);
    value("cosh(acosh(z))","3+2i",3,2);
    value("tanh(atanh(z))","0.2+i",.2,1);
    value("exp(ln(z))","-123.45+0.99i",-123.45,.99);
    value("polar(abs(z),arg(z))","-3-4i",-3,-4);
    value("(1e250+1e250i)/(1e250-1e250i)",NULL,0,1);
    const char *bad_input[]={"","(","()","3-","i^","i/0","z/(1-1)","arg(0)","log(0)","0^0",
        "0^i","0^-2","imag()","sqrt(-1,2)","pow(2)","polar(-1,2)","polar(i,1)","polar(2,i)",
        "atan(i)","atanh(-1)","tan(pi/2)","tanh(i*pi/2)","2e309","1e-99999","1e+","1..4","1 2",
        "1i+*3i","bad(z)","z=x","x+3","i)","nan","inf","@","2^10000",NULL};
    for(int k=0;bad_input[k];k++)bad(bad_input[k],NULL);
    bad("z+1","z");
    bad("z","sqrt(");
    char nested[EXPRLEN+32];
    memset(nested,'-',sizeof nested);nested[sizeof nested-1]=0;
    bad(nested,NULL);nested[500]='i';nested[501]=0;bad(nested,NULL);
    CHECK(!complex_calc("z+1","1",out,2,err)&&!out[0]);
    printf("Complex expressions: %d checks passed.\n",checks);
    return 0;
}
