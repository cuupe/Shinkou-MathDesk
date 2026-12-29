/* Reference values rounded from 85-digit mpmath evaluations of the binary64
   inputs. Independent finite differences check normalization and signs. */
#include "../src/calc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <float.h>

#define PI 3.14159265358979323846
#define CHECK(test) do { ++checks; if(!(test)){ \
    fprintf(stderr,"test_special.c:%d %s\n",__LINE__,#test);exit(1); \
} } while(0)
static int checks;
typedef double (*Unary)(double);
typedef struct {double x,want;} Sample;
static const Sample ei_cases[] = {
    {-730,-1.2623e-320},
    {-700,-1.406518766234033e-307},
    {-100,-3.683597761682032e-46},
    {-2.00001,-0.04889983403671998},
    {-2,-0.04890051070806112},
    {-1.9999,-0.04890727797975846},
    {-1,-0.21938393439552029},
    {-0.1,-1.8229239584193906},
    {-1e-24,-54.684826566955564},
    {1e-300,-690.1983122333122},
    {0.1,-1.6228128139692766},
    {0.3725,-2.8874183188745963e-05},
    {0.4,0.10476521861932488},
    {1,1.8951178163559368},
    {2,4.95423435600189},
    {24,1154115391.8491828},
    {40,6039718263611242.0},
    {47.9999,1.4934840382714128e+19},
    {48,1.4936302131129932e+19},
    {48.1,1.6472085748039256e+19},
    {90,1.371416869507252e+37},
    {230,3.3721253551958986e+97},
    {710,3.1509156882062014e+305},
    {716.3,1.70078733598698e+308}
};
static const Sample ci_cases[] = {
    {1e-300,-690.1983122333122},
    {1e-20,-45.474486194979384},
    {0.1,-1.7278683866572966},
    {0.6165054856,-2.7416609778033193e-11},
    {1,0.33740392290096816},
    {3.99999,-0.1409800637663756},
    {4,-0.1409816978869304},
    {4.00001,-0.14098333198447982},
    {6,-0.06805724389324713},
    {17.1,-0.05657243811129704},
    {90,0.009986124071643133},
    {321.4,0.002538821381844239},
    {100000.0,3.5758791572935135e-07},
    {1000000000.0,5.458434486108124e-10},
    {10000000000.0,-4.8750602517482264e-11}
};
static const Sample erfi_cases[] = {
    {1e-300,1.1283791670955126e-300},
    {1e-14,1.1283791670955125e-14},
    {0.2,0.2287212992439713},
    {0.5,0.614952094696511},
    {1,1.6504257587975428},
    {2,18.564802414575553},
    {3.8,288073.4994598205},
    {6.999,1.5321140991011098e+20},
    {7,1.553486253460504e+20},
    {7.001,1.5751597223111324e+20},
    {11,1.8259051895059906e+51},
    {21,8.985993273815335e+189},
    {25,6.135986249821951e+269},
    {26.7,8.499867261268985e+307}
};
static const Sample fresnel_s_cases[] = {
    {1e-30,5.23598775598299e-91},
    {0.1,0.0005235895476122107},
    {0.5,0.06473243285999927},
    {1,0.43825914739035476},
    {1.5957,0.6421710393191374},
    {1.5958,0.6420953653365503},
    {2,0.34341567836369824},
    {2.5,0.6191817558195929},
    {5,0.49919138191711687},
    {10,0.46816997858488224},
    {20.25,0.5156444831120306},
    {91.001,0.5009862992920275},
    {1000000.25,0.49999968322294214},
    {1000000000.3,0.4999999998656333},
    {10000000000000.25,0.4999999999999683}
};
static const Sample fresnel_c_cases[] = {
    {1e-30,1e-30},
    {0.1,0.09999753262708508},
    {0.5,0.4923442258714464},
    {1,0.7798934003768229},
    {1.5957,0.36823816624017686},
    {1.5958,0.3681727946243944},
    {2,0.48825340607534073},
    {2.5,0.45741300964177706},
    {5,0.5636311887040122},
    {10,0.49989869420551575},
    {20.25,0.49847141366782455},
    {91.001,0.5033559387562992},
    {1000000.25,0.500000031199817},
    {1000000000.3,0.5000000002885598},
    {10000000000000.25,0.5000000000000031}
};

static void compare(Unary fn,const Sample *sample,size_t n,int odd)
{
    CHECK(isnan(fn(NAN)) && isnan(fn(INFINITY)) && isnan(fn(-INFINITY)));
    for(size_t j=0;j<n;j++){
        double x=sample[j].x, expected=sample[j].want, actual=fn(x);
        double allowed=fabs(expected)*2e-13;
        /* Logarithmic series lose relative precision near their zeros. */
        if(!odd && x>0 && x<4)allowed=fmax(allowed,1e-15);
        allowed=fmax(allowed,2*nextafter(0.,1.));
        if(!(fabs(actual-expected)<=allowed))
            fprintf(stderr,"x=%.17g want=%.17g got=%.17g\n",x,expected,actual);
        CHECK(fabs(actual-expected)<=allowed);
        if(odd)CHECK(fn(-x)==-actual);
    }
}
static void slope(Unary fn,double x,double expected)
{
    double h=1e-5;
    double d=(8*(fn(x+h)-fn(x-h))-(fn(x+2*h)-fn(x-2*h)))/(12*h);
    CHECK(fabs(d-expected)<1e-8*fmax(1,fabs(expected)));
}
#define CASES(seq,odd) compare(md_##seq,seq##_cases,sizeof seq##_cases/sizeof(Sample),odd)
int main(void)
{
    CASES(ei,0);CASES(ci,0);CASES(erfi,1);
    CASES(fresnel_s,1);CASES(fresnel_c,1);
    CHECK(isnan(md_ei(0)) && isnan(md_ei(716.4)) && isnan(md_ei(DBL_MAX)));
    CHECK(md_ei(-DBL_MAX)==0);
    CHECK(isnan(md_ci(0)) && isnan(md_ci(-.1)));
    CHECK(isnan(md_erfi(26.72)) && isnan(md_erfi(-27)));
    CHECK(md_fresnel_s(DBL_MAX)==.5 && md_fresnel_c(-DBL_MAX)==-.5);
    CHECK(md_erfi(0)==0 && md_fresnel_s(0)==0 && md_fresnel_c(0)==0);
    for(int n=-35;n<=35;++n){
        double x=.2*n, theta=PI*x*x/2;
        if(n)slope(md_ei,x,exp(x)/x);
        if(n>0)slope(md_ci,x,cos(x)/x);
        slope(md_erfi,x,2/sqrt(PI)*exp(x*x));
        slope(md_fresnel_s,x,sin(theta));
        slope(md_fresnel_c,x,cos(theta));
    }
    printf("Special functions: %d checks passed.\n",checks);
    return 0;
}
