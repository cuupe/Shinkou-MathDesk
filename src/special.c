/* Real-valued antiderivative kernels. Public arguments and results are
   binary64. Long-double work variables help near zero and at switches.
   Non-finite input, domain errors and positive overflow return NaN. */
#include "calc.h"
#include <math.h>
#include <float.h>

#define PI 3.141592653589793238462643383279502884L
#define EULER_GAMMA 0.577215664901532860606512090082402431L
#define INV_SQRT_PI 0.564189583547756286948079451560772586L

/* Evaluate H(a,z) = Gamma(a,z) exp(z) / z^a by backward recurrence
       H = 1 / (b0 + a1/(b1 + a2/(b2 + ...))),
       b_n = z + 1 - a + 2n,  a_n = n(a-n).
   These kernels use only positive real z >= 2 or purely imaginary
   |z| >= 4 and a = 0 or 1/2. Keep well away from the negative real cut.
   The term count is bounded and chosen conservatively for this region.
   Splitting real/imag parts avoids a complex library dependency. */
typedef struct { long double re,im; } Pair;
static Pair gamma_fraction(long double a,long double re,long double im)
{
    int n=14+(int)(320/(re+fabsl(im)));
    long double x=0,y=0,b=re+1-a;
    if(im==0){
        for(int j=n;j>0;--j)x=j*(a-j)/(b+2*j+x);
        return (Pair){1/(b+x),0};
    }
    for(int j=n;j>0;--j){
        long double u=b+2*j+x,v=im+y;
        long double scale=j*(a-j)/(u*u+v*v);
        x=u*scale;
        y=-v*scale;
    }
    x+=b;
    y+=im;
    long double d=x*x+y*y;
    return (Pair){x/d,-y/d};
}

static double binary64(long double r)
{
    return isfinite(r)&&fabsl(r)<=DBL_MAX?(double)r:NAN;
}

/* Ei is real on both sides of 0. It has derivative exp(x)/x. */
double md_ei(double value)
{
    long double x=value;
    if(!isfinite(value)||value==0||x>=717)return NAN;
    if(x<=-750)return -0.0;
    if(x<=-2){
        /* Ei(-t) = -Gamma(0,t) for t>0. */
        return (double)(-expl(x)*gamma_fraction(0,-x,0).re);
    }
    if(x<48){
        /* Ei(x) = gamma + ln|x| + sum_{k>0} x^k/(k k!). */
        long double term=1,sum=EULER_GAMMA+logl(fabsl(x));
        for(int k=1;k<=256;++k){
            term*=x/k;
            long double v=term/k;
            sum+=v;
            if(fabsl(v)<=LDBL_EPSILON*fabsl(sum))break;
        }
        return binary64(sum);
    }
    /* Large positive x. Stop the asymptotic series before its terms
       start increasing. Split the exponential to keep Ei(710) finite
       even on targets where long double has the range of double. */
    long double term=1,sum=1;
    for(int k=1;k<x && k<100;++k){
        term*=k/x;
        sum+=term;
        if(term<=LDBL_EPSILON*sum)break;
    }
    long double half=expl(x/2);
    return binary64(half*(half*(sum/x)));
}

/* Ci on the positive real axis, with derivative cos(x)/x. */
double md_ci(double value)
{
    if(!isfinite(value)||value<=0)return NAN;
    long double x=value;
    if(x<4){
        long double term=1,sum=EULER_GAMMA+logl(x);
        for(int k=2;k<=96;k+=2){
            term*=-x*x/(k*(k-1));
            long double v=term/k;
            sum+=v;
            if(fabsl(v)<=LDBL_EPSILON*fabsl(sum))break;
        }
        return (double)sum;
    }
    /* Ci(x) = -Re Gamma(0,i*x). For very large x use two terms
       directly, avoiding x*x overflow in the complex reciprocal. */
    if(x>=1e9L)return (double)((sin(value)-cos(value)/x)/x);
    Pair h=gamma_fraction(0,0,x);
    return (double)(-h.re*cos(value)-h.im*sin(value));
}

/* erfi(x) = 2/sqrt(pi) integral_0^x exp(t*t) dt, odd. */
double md_erfi(double value)
{
    if(!isfinite(value)||fabs(value)>=27)return NAN;
    long double x=fabsl(value),t=x*x,term=1,sum=1;
    if(x<7){
        for(int k=1;k<=256;++k){
            term*=t/k;
            long double v=term/(2*k+1);
            sum+=v;
            if(v<=LDBL_EPSILON*sum)break;
        }
        return copysign((double)(2*INV_SQRT_PI*x*sum),value);
    }
    for(int k=1;2*k-1<2*t && k<100;++k){
        term*=(2*k-1)/(2*t);
        sum+=term;
        if(term<=LDBL_EPSILON*sum)break;
    }
    long double half=expl(t/2);
    return copysign(binary64(half*(half*(sum*INV_SQRT_PI/x))),value);
}

/* Evaluate exp(i*pi*x^2/2) without losing its phase when x*x no
   longer fits the mantissa. Write x=n+f, n=floor(x). n^2 mod 4 is its
   parity. The significant bits of n and f together fit in one double,
   so the product 2*n*f is exact. Only f^2 needs rounding. */
static Pair fresnel_phase(double x)
{
    double n=floor(x),f=x-n;
    long double cycles=fmod(n,2.)+fmod((2*n)*f,4.);
    cycles+=(long double)f*f;
    int q=(int)(cycles+.5L);
    double angle=(double)((PI/2)*(cycles-q));
    long double c=cos(angle),s=sin(angle);
    switch(q&3){
    case 0:return (Pair){c,s};
    case 1:return (Pair){-s,c};
    case 2:return (Pair){-c,-s};
    default:return (Pair){s,-c};
    }
}

/* C(x)+i S(x) = integral_0^x exp(i*pi*t^2/2) dt. */
static double fresnel(double value,int sine)
{
    if(!isfinite(value))return NAN;
    long double x=fabsl(value);
    /* The leading tail amplitude is 1/(pi*x), below half an ulp here. */
    if(x>=0x1p54)return copysign(.5,value);
    long double t=PI*x*x/2;
    if(t<4){
        /* Expand the integrand at zero and integrate term-by-term. */
        long double term=sine?t:1,sum=term/(2*sine+1);
        for(int k=2+sine;k<=96;k+=2){
            term*=-t*t/(k*(k-1));
            long double v=term/(2*k+1);
            sum+=v;
            if(fabsl(v)<=LDBL_EPSILON*fabsl(sum))break;
        }
        return copysign((double)(x*sum),value);
    }
    /* Integral from x to infinity = x/2 exp(i*t) H(1/2,-i*t). */
    Pair h=gamma_fraction(.5L,0,-t),u=fresnel_phase(fabs(value));
    long double tail=sine?u.re*h.im+u.im*h.re:u.re*h.re-u.im*h.im;
    return copysign((double)(.5L-x/2*tail),value);
}
double md_fresnel_s(double x){return fresnel(x,1);}
double md_fresnel_c(double x){return fresnel(x,0);}

/* Real dilogarithm on the principal real domain. Reflection, inversion
   and the fractional-linear transform keep the series argument <= 1/2. */
double md_li2(double x)
{
    if(!isfinite(x)||x>1)return NAN;
    if(x==1)return (double)(PI*PI/6);
    if(x < -1){long double l=logl(-x);return (double)(-PI*PI/6-l*l/2-md_li2(1/x));}
    if(x<0){long double l=log1pl(-x);return (double)(-md_li2(x/(x-1))-l*l/2);}
    if(x>.5)return (double)(PI*PI/6-logl(x)*log1pl(-x)-md_li2(1-x));
    long double s=0,t=x;
    for(int j=1;j<=80;j++){
        long double u=t/(j*j);s+=u;
        if(fabsl(u)<1e-20L*fabsl(s))break;
        t*=x;
    }
    return (double)s;
}
/* Inverse tangent integral: Euler transformation of its alternating
   Taylor series for |x|<=1, reciprocal functional equation elsewhere. */
double md_ti2(double x)
{
    if(!isfinite(x))return NAN;
    if(x<0)return -md_ti2(-x);
    if(x>1)return (double)(PI/2*logl(x)+md_ti2(1/x));
    long double s=0,t=x,q=(long double)x*x;
    if(x<.65){
        for(int i=1;i<=125;i+=2){
            long double a=t/(i*i);s+=a;
            if(fabsl(a)<1e-20L*fabsl(s))break;
            t*=-q;
        }
    }else{
        long double diff[60];
        for(int i=0;i<60;i++){diff[i]=t/((2*i+1)*(2*i+1));t*=q;}
        long double m=.5L;
        for(int i=0;i<60;i++){
            s+=diff[0]*m;m*=.5L;
            for(int j=0;j<59-i;j++)diff[j]-=diff[j+1];
        }
    }
    return (double)s;
}
/* Cl2(x) = -integral_0^x log|2 sin(t/2)| dt. Reduce by trigonometric
   phase, then integrate the log-sine expansion on [-pi,pi]. */
double md_cl2(double x)
{
    if(!isfinite(x))return NAN;
#ifdef _WIN32
    /* Large phase reduction in x87 sincosl loses low bits. */
    if(fabs(x)>1e9)return NAN;
#endif
    long double t=fabs(x)<=PI?x:atan2l(sinl(x),cosl(x));
    if(!t)return 0;
    static const long double zeta_even[] = {
        1.6449340668482264364724L,
        1.082323233711138191516L,
        1.0173430619844491397145L,
        1.0040773561979443393787L,
        1.0009945751278180853371L,
        1.0002460865533080482986L,
        1.0000612481350587048293L,
        1.0000152822594086518717L,
        1.0000038172932649998399L,
        1.0000009539620338727961L,
        1.000000238450502727733L,
        1.0000000596081890512595L,
        1.000000014901554828365L,
        1.0000000037253340247885L,
        1.0000000009313274324197L,
        1.0000000002328311833677L,
        1.000000000058207720879L,
        1.000000000014551921891L,
        1.0000000000036379795474L,
        1.000000000000909494784L,
        1.0000000000002273736846L,
        1.0000000000000568434199L,
        1.0000000000000142108548L,
        1.0000000000000035527137L,
        1.0000000000000008881784L};
    long double z=t/(2*PI),q=z*z,r=q,s=1-logl(fabsl(t));
    for(int i=1;i<=34;i++){
        long double v=i<=25?zeta_even[i-1]:1;
        s+=v*r/(i*(2*i+1));r*=q;
    }
    return (double)(t*s);
}
