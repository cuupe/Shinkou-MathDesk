/* Dense real polynomials in x, coefficients stored in ascending powers.
   Use extended precision for long division, root finding and validation. */
#include "calc.h"
#include "exactval.h"
#include <float.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXDEG 64
#define MAXROOT 32

typedef struct {char *dst; size_t left; int failed;} Writer;

static void put(Writer *w,const char *fmt,...) {
    va_list args;
    int n;
    if(w->failed) return;
    va_start(args,fmt); n=vsnprintf(w->dst,w->left,fmt,args); va_end(args);
    if(n<0 || (size_t)n>=w->left) {w->failed=1;return;}
    w->dst+=n; w->left-=(size_t)n;
}
static int error(char *err,const char *msg) {
    snprintf(err,ERRLEN,"%s",msg);
    return 0;
}
static int fits(long double v) {
    return isfinite(v) && fabsl(v)<=DBL_MAX && (v==0 || (double)v!=0);
}
static void show_num(Writer *w,long double v) {
    if(!fits(v)) w->failed=2;
    else put(w,"%.13g",v==0?0:(double)v);
}
static int trim(const long double *a,int n) {
    while(n>0 && a[n]==0) --n;
    return n;
}
static void show_poly(Writer *w,const long double *a,int n) {
    int i,first=1;
    for(i=n;i>=0;--i) {
        long double x=a[i];
        if(x==0) continue;
        if(first) {if(x<0) put(w,"-"); first=0;}
        else put(w,x<0?" - ":" + ");
        if(!i || fabsl(x)!=1) {
            show_num(w,fabsl(x));
            if(i) put(w,"*");
        }
        if(i==1) put(w,"x");
        else if(i>1) put(w,"x^%d",i);
    }
    if(first) put(w,"0");
}

static int read_poly(const Expr *p,long double *a,int *n,char *err) {
    int i;
    double tmp[MAXDEG+1]={0};
    if(!p) return error(err,"缺少多项式");
    if(!expr_poly(p,tmp,MAXDEG,n,err)) return 0;
    if(*n<0) *n=0;
    if(*n>MAXDEG) return error(err,"输入多项式最高支持 64 次");
    for(i=0;i<=*n;++i) {
        if(!isfinite(tmp[i])) return error(err,"多项式系数超出范围");
        a[i]=tmp[i];
    }
    *n=trim(a,*n);
    return 1;
}

/* Complex arithmetic kept local so that the Win32 build needs no complex ABI. */
typedef struct {long double r,i;} Cx;
static Cx cx(long double r,long double i) {Cx z={r,i};return z;}
static Cx plus(Cx a,Cx b) {return cx(a.r+b.r,a.i+b.i);}
static Cx minus(Cx a,Cx b) {return cx(a.r-b.r,a.i-b.i);}
static Cx mul(Cx a,Cx b) {return cx(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r);}
static Cx scale(Cx a,long double x) {return cx(a.r*x,a.i*x);}
static long double mag(Cx a) {return hypotl(a.r,a.i);}
static Cx divide(Cx a,Cx b) {
    long double t,d;
    if(fabsl(b.r)>=fabsl(b.i)) {
        t=b.i/b.r; d=b.r+b.i*t;
        return cx((a.r+a.i*t)/d,(a.i-a.r*t)/d);
    }
    t=b.r/b.i; d=b.i+b.r*t;
    return cx((a.r*t+a.i)/d,(a.i*t-a.r)/d);
}
static Cx radical(Cx z) {
    long double t=sqrtl((mag(z)+fabsl(z.r))/2);
    if(t==0) return cx(0,0);
    if(z.r>=0) return cx(t,z.i/(2*t));
    return cx(fabsl(z.i)/(2*t),z.i<0?-t:t);
}

typedef struct {Cx f,d,h; long double norm;} Jet;
/* f, f', f''/2 and the absolute coefficient bound at |z| by Horner's rule. */
static Jet eval_poly(const long double *a,int n,Cx z) {
    Jet j={ {a[n],0},{0,0},{0,0},fabsl(a[n]) };
    long double r=mag(z);
    int i;
    for(i=n-1;i>=0;--i) {
        j.h=plus(mul(z,j.h),j.d);
        j.d=plus(mul(z,j.d),j.f);
        j.f=plus(mul(z,j.f),cx(a[i],0));
        j.norm=j.norm*r+fabsl(a[i]);
    }
    return j;
}
static long double residual(Jet j) {
    if(!isfinite(j.norm) || !isfinite(j.f.r) || !isfinite(j.f.i)) return HUGE_VALL;
    return j.norm?mag(j.f)/j.norm:0;
}

/* Laguerre iteration. The step is written in terms of f, f', f'' to avoid
   division by f near a zero. Use the larger denominator and break cycles
   with damped steps. The original polynomial is retained for final checks. */
static int laguerre(const long double *a,int n,Cx *root) {
    long double radius=expl((logl(fabsl(a[0]))-logl(fabsl(a[n])))/n);
    int seed,iter;
    for(seed=0;seed<6;seed++) {
        Cx z=seed?cx(radius*cos(2.4*seed),radius*sin(2.4*seed)):cx(0,0);
        for(iter=1;iter<=96;++iter) {
            Jet j=eval_poly(a,n,z);
            long double norm,err=residual(j);
            Cx sq,u,v,den,step,next;
            if(!isfinite(err)) break;
            /* Some x87 hosts keep the precision control at 53 bits. */
            if(err<=16*n*LDBL_EPSILON || (iter>=20 && err<=4*n*DBL_EPSILON)) {
                *root=z;return 1;
            }
            norm=fmaxl(mag(j.f),fmaxl(mag(j.d),mag(j.h)));
            if(!isfinite(norm) || norm==0) break;
            j.f=scale(j.f,1/norm); j.d=scale(j.d,1/norm); j.h=scale(j.h,1/norm);
            sq=radical(scale(minus(scale(mul(j.d,j.d),n-1),
                                    scale(mul(j.f,j.h),2*n)),n-1));
            u=plus(j.d,sq); v=minus(j.d,sq);
            den=mag(u)>mag(v)?u:v;
            if(mag(den)==0) break;
            step=divide(scale(j.f,n),den);
            if(iter%10==0) step=scale(step,0.54L);
            next=minus(z,step);
            if(next.r==z.r && next.i==z.i) {
                if(err<1e-12L) {*root=z;return 1;}
                break;
            }
            z=next;
        }
    }
    return 0;
}

/* Repeated roots are notoriously ill-conditioned. For small integer
   coefficients split P into gcd(P,P') and P/gcd before Laguerre. Every
   intermediate integer must fit safely in the significand; otherwise
   skip this optional step. No tolerance-based merging of close roots. */
#define EXACT_CAP 4503599627370496.0L
static void primitive(long double *a,int n) {
    int i;
    long double g=0;
    for(i=n;i>=0;--i) {
        long double v=fabsl(a[i]);
        while(v) {long double t=fmodl(g,v);g=v;v=t;}
        if(g==1) return;
    }
    if(g) for(i=0;i<=n;++i) a[i]/=g;
}

static int split_gcd(const long double *p,int degree,long double *factor,long double *q) {
    long double a[MAXROOT+1],b[MAXROOT+1],r[MAXROOT+1];
    int n=degree,m=n-1,i,j;
    if(n<=1) return 0;
    for(i=0;i<=n;++i) {
        if(fabsl(p[i])>EXACT_CAP/degree || p[i]!=floorl(p[i])) return 0;
        a[i]=r[i]=p[i];
        if(i) b[i-1]=p[i]*i;
    }
    primitive(b,m);
    while(m>0) {
        while(n>=m) {
            long double lead=a[n];
            for(j=0;j<n;++j) {
                long double left=a[j]*b[m],right=j<n-m?0:lead*b[j-n+m];
                if(fabsl(left)>EXACT_CAP || fabsl(right)>EXACT_CAP) return 0;
                a[j]=left-right;
            }
            a[n]=0;
            n=trim(a,n);
            primitive(a,n);
        }
        if(n==0 && a[0]==0) break;
        for(j=0;j<=m;++j) {
            long double t=b[j]; b[j]=a[j]; a[j]=t;
        }
        i=n;n=m;m=i;
    }
    if(!m) return 0;
    for(i=degree-m;i>=0;--i) {
        q[i]=r[i+m]/b[m];
        if(q[i]!=floorl(q[i])) return 0;
        for(j=0;j<=m;++j) {
            long double t=q[i]*b[j];
            if(fabsl(t)>EXACT_CAP) return 0;
            r[i+j]-=t;
            if(fabsl(r[i+j])>EXACT_CAP) return 0;
        }
    }
    for(i=0;i<=degree;++i) if(r[i]!=0) return 0;
    for(i=0;i<=m;++i) factor[i]=b[i];
    return m;
}

static int all_roots(const long double *p,int degree,Cx *roots) {
    long double a[MAXROOT+1]={0}, top=0;
    long double factor[MAXROOT+1],q[MAXROOT+1];
    int n=degree,i,k=0,exponent,m=split_gcd(p,degree,factor,q);
    if(m) return all_roots(factor,m,roots) && all_roots(q,n-m,roots+m);
    for(i=0;i<=n;i++) top=fmaxl(top,fabsl(p[i]));
    /* Scale by an exact power of two so that a zero discriminant stays zero. */
    frexpl(top,&exponent);
    for(i=0;i<=n;i++) {
        a[i]=ldexpl(p[i],-exponent);
        if(a[i]==0 && p[i]!=0) return 0;
    }
    /* Strip exact factors of x before using a nonzero constant term. */
    while(n && a[0]==0) {
        roots[k++]=cx(0,0);
        for(i=0;i<n;++i) a[i]=a[i+1];
        n--;
    }
    while(n>2) {
        Cx z={0,0};
        long double b[MAXROOT+1]={0};
        if(!laguerre(a,n,&z) || !fits(z.r) || !fits(z.i)) return 0;
        if(fabsl(z.i)<1e-10L*(1+fabsl(z.r)) &&
           residual(eval_poly(a,n,cx(z.r,0)))<1e-14L) z.i=0;
        roots[k++]=z;
        if(z.i==0) {
            b[n-1]=a[n];
            for(i=n-2;i>=0;--i) b[i]=a[i+1]+z.r*b[i+1];
            n--;
        } else {
            /* Divide by a quadratic to retain real coefficients. */
            long double sq=z.r*z.r+z.i*z.i;
            roots[k++]=cx(z.r,-z.i);
            for(i=n-2;i>=0;--i) b[i]=a[i+2]+2*z.r*b[i+1]-sq*b[i+2];
            n-=2;
        }
        for(i=0;i<=n;++i) a[i]=b[i];
        if(a[0]==0) return 0;
    }
    if(n==2) {
        long double disc=a[1]*a[1]-4*a[2]*a[0];
        if(disc<0) {
            long double r=-a[1]/(2*a[2]),v=sqrtl(-disc)/(2*fabsl(a[2]));
            roots[k++]=cx(r,v);roots[k++]=cx(r,-v);
        } else {
            long double q=-0.5L*(a[1]+(a[1]>=0?1:-1)*sqrtl(disc));
            roots[k++]=cx(q/a[2],0);roots[k++]=cx(a[0]/q,0);
        }
    } else if(n==1) roots[k++]=cx(-a[0]/a[1],0);
    return k==degree;
}

static int compare_root(const void *a,const void *b) {
    Cx x=*(const Cx*)a,y=*(const Cx*)b;
    if(x.r!=y.r) return (x.r>y.r)-(x.r<y.r);
    return (x.i>y.i)-(x.i<y.i);
}

/* Validate BOTH individual residuals and the coefficient vector rebuilt
   from all roots: small residuals alone would not catch a missing root. */
static int check_roots(const long double *a,int n,Cx *r,long double *worst,int *sensitive) {
    Cx b[MAXROOT+1]={{0,0}};
    long double norm=0,delta=0;
    int i,j;
    *worst=0;
    *sensitive=0;
    b[0]=cx(a[n],0);
    for(i=0;i<n;i++) {
        Jet h=eval_poly(a,n,r[i]);
        long double err=residual(h);
        if(!fits(r[i].r) || !fits(r[i].i) || !isfinite(err)) return 0;
        /* Newton polishing on the original polynomial only when the
           displacement is small and the residual strictly decreases. */
        for(j=0;j<6 && err>8*LDBL_EPSILON && mag(h.d)>0;++j) {
            Cx step=divide(h.f,h.d),z=minus(r[i],step);
            Jet h1;
            if(mag(step)>0.01L*(1+mag(r[i]))) break;
            h1=eval_poly(a,n,z);
            if(residual(h1)>=err) break;
            r[i]=z; h=h1; err=residual(h);
        }
        if(fabsl(r[i].r)<8*LDBL_EPSILON*fabsl(r[i].i)) {
            Cx z=cx(0,r[i].i);
            Jet h1=eval_poly(a,n,z);
            if(residual(h1)<=err) {r[i]=z; h=h1; err=residual(h1);}
        }
        if(err>1e-8L) return 0;
        *worst=fmaxl(*worst,err);
        if(mag(h.d)*(1+mag(r[i]))<=1e-8L*h.norm) *sensitive=1;
        for(j=i+1;j>0;--j) b[j]=minus(b[j-1],mul(b[j],r[i]));
        b[0]=scale(mul(b[0],r[i]),-1);
    }
    for(i=0;i<=n;i++) {
        if(!isfinite(b[i].r) || !isfinite(b[i].i)) return 0;
        norm=fmaxl(norm,fabsl(a[i]));
        delta=fmaxl(delta,mag(minus(b[i],cx(a[i],0))));
    }
    return delta<=1e-7L*norm;
}

static int show_roots(Writer *w,const long double *a,int n,char *err) {
    Cx r[MAXROOT];
    long double worst=0;
    int sensitive,i;
    if(n>MAXROOT) return error(err,"复数求根最高支持 32 次");
    if(!n) {
        put(w,a[0]==0?"零多项式，任意复数都是根":"非零常数多项式，无根");
        return 1;
    }
    if(!all_roots(a,n,r) || !check_roots(a,n,r,&worst,&sensitive))
        return error(err,"多项式求根未收敛或精度校验未通过，请尝试变量缩放或分解因式");
    qsort(r,n,sizeof(Cx),compare_root);
    put(w,"近似根（含重数，共 %d 个）",n);
    for(i=0;i<n;++i) {
        put(w,"\nx%d = ",i+1);
        show_num(w,r[i].r);
        if(r[i].i!=0) {
            put(w,r[i].i<0?" - ":" + ");
            show_num(w,fabsl(r[i].i));put(w,"i");
        }
    }
    put(w,"\n最大相对残差（内部精度） = %.3g",(double)worst);
    if(sensitive) put(w,"\n可能存在重根或相近的根，有效位数可能降低");
    return 1;
}

int poly_report(const Expr *p,const Expr *q,const char *op,double x,char *out,size_t cap,char *err) {
    long double a[MAXDEG+1]={0},b[MAXDEG+1]={0},r[2*MAXDEG+1]={0};
    int n,m,i,j;
    Writer w={out,cap,0};
    err[0]=0;
    if(!read_poly(p,a,&n,err)) return 0;
    if(!strcmp(op,"roots")) {
        if(!show_roots(&w,a,n,err)) return 0;
    } else if(!strcmp(op,"info")) {
        long double value=a[n];
        put(&w,"P(x) = ");show_poly(&w,a,n);
        if(n==0 && a[0]==0) put(&w,"\n零多项式（次数未定义）");
        else put(&w,"\n次数 = %d",n);
        for(i=n-1;i>=0;--i) value=value*x+a[i];
        put(&w,"\nP(");show_num(&w,x);put(&w,") = ");show_num(&w,value);
        put(&w,"\nP'(x) = ");
        for(i=1;i<=n;i++) r[i-1]=a[i]*i;
        show_poly(&w,r,n?n-1:0);
        put(&w,"\n原函数 = ");
        r[0]=0;
        for(i=0;i<=n;i++) r[i+1]=a[i]/(i+1);
        show_poly(&w,r,n+1); put(&w," + C");
        put(&w,"\n系数（降幂） = [");
        for(i=n;i>=0;--i) {if(i<n) put(&w,", ");show_num(&w,a[i]);}
        put(&w,"]");
    } else {
        if(!read_poly(q,b,&m,err)) return 0;
        if(!strcmp(op,"add") || !strcmp(op,"sub")) {
            int add=!strcmp(op,"add"),d=m>n?m:n;
            for(i=0;i<=d;i++) r[i]=a[i]+(add?b[i]:-b[i]);
            put(&w,add?"P + Q = ":"P - Q = ");show_poly(&w,r,d);
        } else if(!strcmp(op,"mul")) {
            for(i=0;i<=n;i++) for(j=0;j<=m;j++) r[i+j]+=a[i]*b[j];
            put(&w,"P * Q = ");show_poly(&w,r,n+m);
        } else if(!strcmp(op,"div")) {
            if(!b[m]) return error(err,"除数不能是零多项式");
            for(i=n-m;i>=0;--i) {
                r[i]=a[i+m]/b[m];
                if(!fits(r[i])) return error(err,"商的系数超出双精度范围");
                for(j=0;j<m;j++) a[i+j]-=r[i]*b[j];
                a[i+m]=0;
            }
            put(&w,"商 = ");show_poly(&w,r,n>=m?n-m:0);
            put(&w,"\n余式 = ");show_poly(&w,a,m?m-1:0);
            put(&w,"\nP = Q * 商 + 余式");
        } else return error(err,"未知的多项式运算");
    }
    if(w.failed) return error(err,w.failed==2?"计算结果超出双精度范围":"结果过长");
    return 1;
}

/* ==================== Exact Rational Polynomial Arithmetic & Exact Rational/Quadratic Roots ==================== */

static int ld_to_erat(long double x, ERat *out) {
    if (!isfinite(x) || fabsl(x) > 1e12L) return 0;
    long double r = roundl(x);
    if (fabsl(x - r) <= 1e-12L * fmaxl(1.0L, fabsl(r))) return erat_make((int64_t)r, 1, out);
    for (int q = 2; q <= 256; q++) {
        long double p = roundl(x * q);
        if (fabsl(p) <= 1e10L && fabsl(x - p / q) <= 1e-12L * fmaxl(1.0L, fabsl(x)))
            return erat_make((int64_t)p, q, out);
    }
    return 0;
}

static void show_rpoly(Writer *w, const ERat *a, int n) {
    int first = 1;
    for (int i = n; i >= 0; --i) {
        if (a[i].p == 0) continue;
        int neg = a[i].p < 0;
        ERat ac = { neg ? -a[i].p : a[i].p, a[i].q };
        if (first) { if (neg) put(w, "-"); first = 0; }
        else put(w, neg ? " - " : " + ");
        if (i == 0 || !(ac.p == 1 && ac.q == 1)) {
            char nb[48]; erat_fmt(ac, nb, sizeof nb);
            if (i > 0 && ac.q > 1) put(w, "(%s)*", nb);
            else { put(w, "%s", nb); if (i > 0) put(w, "*"); }
        }
        if (i == 1) put(w, "x");
        else if (i > 1) put(w, "x^%d", i);
    }
    if (first) put(w, "0");
}

static int poly_exact_eval_at(const ERat *a, int n, ERat x, ERat *out) {
    ERat acc = a[n];
    for (int i = n - 1; i >= 0; --i) {
        if (!erat_mul(acc, x, &acc) || !erat_add(acc, a[i], &acc)) return 0;
    }
    *out = acc;
    return 1;
}

int poly_report_exact(const Expr *p, const Expr *q, const char *op, const char *x_str, double x,
                      char *exact_out, size_t ecap, char *approx_out, size_t acap, char *err)
{
    if (exact_out && ecap) exact_out[0] = 0;
    if (!poly_report(p, q, op, x, approx_out, acap, err)) return 0;
    if (!exact_out || ecap < 32) return 1;

    long double a[MAXDEG + 1] = {0}, b[MAXDEG + 1] = {0};
    ERat ra[MAXDEG + 1], rb[MAXDEG + 1], rr[2 * MAXDEG + 1];
    int n = 0, m = 0;
    char lerr[ERRLEN] = {0};
    if (!read_poly(p, a, &n, lerr)) return 1;
    for (int i = 0; i <= n; i++) if (!ld_to_erat(a[i], &ra[i])) return 1;

    Writer w = { exact_out, ecap, 0 };
    if (!strcmp(op, "info")) {
        ERat xv, val;
        if (!x_str || !erat_parse_literal(x_str, &xv)) {
            if (!ld_to_erat(x, &xv)) return 1;
        }
        if (!poly_exact_eval_at(ra, n, xv, &val)) return 1;
        put(&w, "P(x) = "); show_rpoly(&w, ra, n);
        if (n == 0 && ra[0].p == 0) put(&w, "\n零多项式（次数未定义）");
        else put(&w, "\n次数 = %d", n);
        char xs[48], vs[48]; erat_fmt(xv, xs, sizeof xs); erat_fmt(val, vs, sizeof vs);
        put(&w, "\nP(%s) = %s", xs, vs);
        put(&w, "\nP'(x) = ");
        for (int i = 1; i <= n; i++) if (!erat_mul(ra[i], (ERat){i, 1}, &rr[i - 1])) { exact_out[0] = 0; return 1; }
        if (n == 0) rr[0] = (ERat){0, 1};
        show_rpoly(&w, rr, n ? n - 1 : 0);
        put(&w, "\n原函数 = ");
        rr[0] = (ERat){0, 1};
        for (int i = 0; i <= n; i++) if (!erat_div(ra[i], (ERat){i + 1, 1}, &rr[i + 1])) { exact_out[0] = 0; return 1; }
        show_rpoly(&w, rr, n + 1); put(&w, " + C");
        put(&w, "\n系数（降幂） = [");
        for (int i = n; i >= 0; --i) {
            char cs[48]; erat_fmt(ra[i], cs, sizeof cs);
            put(&w, "%s%s", i < n ? ", " : "", cs);
        }
        put(&w, "]");
    } else if (!strcmp(op, "div")) {
        if (!read_poly(q, b, &m, lerr)) return 1;
        for (int i = 0; i <= m; i++) if (!ld_to_erat(b[i], &rb[i])) return 1;
        if (rb[m].p == 0) return 1;
        for (int i = 0; i <= n; i++) rr[i] = (ERat){0, 1};
        for (int i = n - m; i >= 0; --i) {
            if (!erat_div(ra[i + m], rb[m], &rr[i])) { exact_out[0] = 0; return 1; }
            for (int j = 0; j < m; j++) {
                ERat prod;
                if (!erat_mul(rr[i], rb[j], &prod) || !erat_sub(ra[i + j], prod, &ra[i + j])) { exact_out[0] = 0; return 1; }
            }
            ra[i + m] = (ERat){0, 1};
        }
        put(&w, "商 = "); show_rpoly(&w, rr, n >= m ? n - m : 0);
        put(&w, "\n余式 = "); show_rpoly(&w, ra, m ? m - 1 : 0);
        put(&w, "\nP = Q * 商 + 余式");
    } else if (!strcmp(op, "add") || !strcmp(op, "sub") || !strcmp(op, "mul")) {
        if (!read_poly(q, b, &m, lerr)) return 1;
        for (int i = 0; i <= m; i++) if (!ld_to_erat(b[i], &rb[i])) return 1;
        if (!strcmp(op, "mul")) {
            for (int i = 0; i <= n + m; i++) rr[i] = (ERat){0, 1};
            for (int i = 0; i <= n; i++) for (int j = 0; j <= m; j++) {
                ERat prod;
                if (!erat_mul(ra[i], rb[j], &prod) || !erat_add(rr[i + j], prod, &rr[i + j])) { exact_out[0] = 0; return 1; }
            }
            put(&w, "P * Q = "); show_rpoly(&w, rr, n + m);
        } else {
            int add = !strcmp(op, "add"), d = m > n ? m : n;
            for (int i = 0; i <= d; i++) {
                ERat va = i <= n ? ra[i] : (ERat){0, 1}, vb = i <= m ? rb[i] : (ERat){0, 1};
                int ok_e = add ? erat_add(va, vb, &rr[i]) : erat_sub(va, vb, &rr[i]);
                if (!ok_e) { exact_out[0] = 0; return 1; }
            }
            put(&w, add ? "P + Q = " : "P - Q = "); show_rpoly(&w, rr, d);
        }
    } else if (!strcmp(op, "roots") && n >= 1 && n <= 16) {
        /* Try exact Rational Root Theorem + exact quadratic formula when all roots split! */
        ERat cur[MAXDEG + 1];
        for (int i = 0; i <= n; i++) cur[i] = ra[i];
        int deg = n;
        char rlist[16][96];
        int nr = 0;
        /* Factor out x = 0 roots */
        while (deg > 0 && cur[0].p == 0) {
            strcpy(rlist[nr++], "0");
            for (int i = 0; i < deg; i++) cur[i] = cur[i + 1];
            deg--;
        }
        /* Clear denominators to integer primitive polynomial for Rational Root Theorem */
        while (deg >= 1) {
            int64_t lcm_q = 1;
            int int_ok = 1;
            for (int i = 0; i <= deg; i++) {
                if (cur[i].q > 10000) { int_ok = 0; break; }
                ERat tmp;
                if (!erat_make(lcm_q, cur[i].q, &tmp)) { int_ok = 0; break; }
                int64_t g = cur[i].q / tmp.q; /* Wait: gcd(lcm_q, cur[i].q) */
                if (lcm_q > 1000000 / (cur[i].q / (g ? g : 1))) { int_ok = 0; break; }
                lcm_q = lcm_q * (cur[i].q / (g ? g : 1));
            }
            if (!int_ok) break;
            int64_t c_int[MAXDEG + 1];
            for (int i = 0; i <= deg; i++) {
                ERat sc;
                if (!erat_mul(cur[i], (ERat){lcm_q, 1}, &sc) || sc.q != 1 || llabs(sc.p) > 100000) { int_ok = 0; break; }
                c_int[i] = sc.p;
            }
            if (!int_ok || c_int[0] == 0 || c_int[deg] == 0) break;
            int64_t a0 = llabs(c_int[0]), an = llabs(c_int[deg]);
            int found = 0;
            ERat r_found = {0, 1};
            for (int64_t qd = 1; qd <= an && !found; qd++) {
                if (an % qd != 0) continue;
                for (int64_t pd = 1; pd <= a0 && !found; pd++) {
                    if (a0 % pd != 0) continue;
                    for (int sgn = -1; sgn <= 1 && !found; sgn += 2) {
                        ERat cand, ev;
                        if (erat_make(sgn * pd, qd, &cand) && poly_exact_eval_at(cur, deg, cand, &ev) && ev.p == 0) {
                            r_found = cand; found = 1;
                        }
                    }
                }
            }
            if (!found) break;
            erat_fmt(r_found, rlist[nr++], sizeof rlist[0]);
            /* Synthetic division by (x - r_found) */
            ERat nxt[MAXDEG + 1];
            nxt[deg - 1] = cur[deg];
            for (int i = deg - 2; i >= 0; --i) {
                ERat prod;
                if (!erat_mul(nxt[i + 1], r_found, &prod) || !erat_add(cur[i + 1], prod, &nxt[i])) { deg = 99; break; }
            }
            if (deg == 99) break;
            deg--;
            for (int i = 0; i <= deg; i++) cur[i] = nxt[i];
        }
        if (deg == 2) {
            /* Exact quadratic formula: cur[2]*x^2 + cur[1]*x + cur[0] = 0 */
            ERat b2, ac, four_ac, disc, two_a, mid;
            if (erat_mul(cur[1], cur[1], &b2) && erat_mul(cur[2], cur[0], &ac) &&
                erat_mul(ac, (ERat){4, 1}, &four_ac) && erat_sub(b2, four_ac, &disc) &&
                erat_mul(cur[2], (ERat){2, 1}, &two_a) && erat_div((ERat){-cur[1].p, cur[1].q}, two_a, &mid)) {
                ERat adisc = { disc.p < 0 ? -disc.p : disc.p, disc.q };
                ERat d4a2, two_a_sq;
                if (erat_mul(two_a, two_a, &two_a_sq) && erat_div(adisc, two_a_sq, &d4a2)) {
                    char rad[64], ms[48];
                    int is_r = 0;
                    if (exact_simplify_sqrt_rat(d4a2, rad, sizeof rad, &is_r)) {
                        erat_fmt(mid, ms, sizeof ms);
                        if (disc.p < 0) {
                            if (mid.p == 0) {
                                snprintf(rlist[nr++], sizeof rlist[0], strcmp(rad, "1") == 0 ? "-i" : "-%s*i", rad);
                                snprintf(rlist[nr++], sizeof rlist[0], strcmp(rad, "1") == 0 ? "i" : "%s*i", rad);
                            } else {
                                snprintf(rlist[nr++], sizeof rlist[0], strcmp(rad, "1") == 0 ? "%s - i" : "%s - %s*i", ms, rad);
                                snprintf(rlist[nr++], sizeof rlist[0], strcmp(rad, "1") == 0 ? "%s + i" : "%s + %s*i", ms, rad);
                            }
                            deg = 0;
                        } else if (disc.p > 0) {
                            if (mid.p == 0) {
                                snprintf(rlist[nr++], sizeof rlist[0], "-%s", rad);
                                snprintf(rlist[nr++], sizeof rlist[0], "%s", rad);
                            } else {
                                snprintf(rlist[nr++], sizeof rlist[0], "%.40s - %.48s", ms, rad);
                                snprintf(rlist[nr++], sizeof rlist[0], "%.40s + %.48s", ms, rad);
                            }
                            deg = 0;
                        }
                    }
                }
            }
        }
        if (deg == 0 && nr == n) {
            put(&w, "精确根（含重数，共 %d 个）", n);
            for (int i = 0; i < nr; i++) put(&w, "\nx%d = %s", i + 1, rlist[i]);
        } else {
            exact_out[0] = 0;
        }
    }
    if (w.failed) exact_out[0] = 0;
    return 1;
}
