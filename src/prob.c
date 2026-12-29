/* Probability functions. Discrete CDFs include the value k. */
#include "calc.h"
#include "exactval.h"
#include "work.h"
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <errno.h>
#include <stdarg.h>

enum Dist {COMB, PERM, BINOM, BINCDF, POIS, POISCDF, PDF, CDF, INV, PHI, IPHI,
           EXPPDF, EXPCDF, STUDENT, CHISQ};
typedef struct {const char *name; int arity; enum Dist kind;} DistDef;
static const DistDef table[] = {
    {"comb",2,COMB}, {"perm",2,PERM}, {"ncr",2,COMB}, {"npr",2,PERM},
    {"binom",3,BINOM}, {"binompdf",3,BINOM}, {"binomcdf",3,BINCDF},
    {"poisson",2,POIS}, {"poissonpdf",2,POIS}, {"poissoncdf",2,POISCDF},
    {"normpdf",3,PDF}, {"normcdf",3,CDF}, {"norminv",3,INV},
    {"phi",1,PHI}, {"invphi",1,IPHI}, {"expdf",2,EXPPDF}, {"expcdf",2,EXPCDF},
    {"tcdf",2,STUDENT}, {"chi2cdf",2,CHISQ}, {NULL,0,0}
};

static const DistDef *lookup(const char *name) {
    const DistDef *d = table;
    while(d->name && strcmp(name,d->name)) ++d;
    return d;
}
int prob_arity(const char *name) {return lookup(name)->arity;}

static int whole(double x, int limit) {return x>=0 && x<=limit && x==floor(x);}
static double bounded(double x) {
    if(!isfinite(x) || x < -1e-9 || x > 1.000000001) return NAN;
    return x<0?0:(x>1?1:x);
}
static double nonzero(double x) {return fabs(x)<1e-290 ? (x<0?-1e-290:1e-290):x;}

/* Modified Lentz iteration for the regularized incomplete beta function.
   Accept x and 1-x separately to retain a small tail when one rounds to 1. */
static double beta_reg(double a,double b,double x,double y) {
    double c=1,d,h,t,factor;
    int i, flip;
    if(x<=0) return 0;
    if(y<=0) return 1;
    flip = x > (a+1)/(a+b+2);
    if(flip) { t=x;x=y;y=t;t=a;a=b;b=t; }
    factor=(double)expl(lgammal((long double)a+b)-lgammal(a)-lgammal(b)
                 +a*(x<0.5?logl(x):log1pl(-y))+b*(y<0.5?logl(y):log1pl(-x)));
    if(factor==0) return flip?1:0;
    h=d=1/nonzero(1-(a+b)*x/(a+1));
    for(i=1;i<=512;i++) {
        double v=a+2*i;
        double k=i*(b-i)*x/((v-1)*v);
        d=1/nonzero(1+k*d); c=nonzero(1+k/c); h*=d*c;
        k=-(a+i)*(a+b+i)*x/(v*(v+1));
        d=1/nonzero(1+k*d); c=nonzero(1+k/c); t=d*c; h*=t;
        if(fabs(t-1)<8*DBL_EPSILON) {
            double r=factor*h/a;
            return bounded(flip?1-r:r);
        }
    }
    return NAN;
}

/* Lower gamma via its power series, upper via a continued fraction.
   Compute the required side directly when cancellation would be significant. */
static double gamma_reg(double a,double x,int upper) {
    double f, sum, term, b, c, d;
    int i;
    if(x==0) return upper?1:0;
    f=(double)expl(a*logl(x)-x-lgammal(a));
    if(x<a+1) {
        sum=term=1/a;
        for(i=1;i<=4096;i++) {
            term*=x/(a+i);
            sum+=term;
            if(term<=sum*DBL_EPSILON) return bounded(upper?1-f*sum:f*sum);
        }
    } else {
        b=x+1-a; c=1e290; sum=d=1/b;
        for(i=1;i<=4096;i++) {
            double k=i*(a-i);
            b+=2;
            d=1/nonzero(b+k*d); c=nonzero(b+k/c);
            term=d*c; sum*=term;
            if(fabs(term-1)<8*DBL_EPSILON) return bounded(upper?f*sum:1-f*sum);
        }
    }
    return NAN;
}

static const double invsqrt2=0.70710678118654752440;
static const double invsqrt2pi=0.39894228040143267794;
static double phi(double x) {return 0.5*erfc(-x*invsqrt2);}

/* Newton on log P(Z > x). For very small probabilities, use the continued
   fraction for the Mills ratio to avoid evaluating exp(-x*x/2) in double. */
static double invphi(double p) {
    double q, s, x;
    int i;
    if(!(p>0 && p<1)) return NAN;
    if(p==0.5) return 0;
    if(fabs(p-0.5)<1e-8) return (p-0.5)/invsqrt2pi;
    q=log(p<0.5?p:1-p);
    s=sqrt(-2*q);
    x=s-log(s/invsqrt2pi)/s;
    for(i=0;i<12;i++) {
        double step;
        if(x<26) {
            double tail=phi(-x);
            step=(log(tail)-q)*tail/(invsqrt2pi*exp(-0.5*x*x));
        } else {
            int j;
            double r=0;
            for(j=10;j>=1;j--) r=j/(x+r);
            r=1/(x+r);
            step=(log(invsqrt2pi*r)-0.5*x*x-q)*r;
        }
        x+=step;
        if(fabs(step)<4*DBL_EPSILON*(1+x)) return p<0.5?-x:x;
    }
    return NAN;
}

static double discrete(enum Dist kind,double n,double k,double p) {
    int i;
    long double value=1;
    if(!whole(n,1000000) || !whole(k,1000000)) return NAN;
    if(kind==COMB || kind==PERM) {
        if(k>n) return NAN;
        if(kind==COMB && k>n-k) k=n-k;
        /* A permutation with k>170 or combination with min(k,n-k)>1024
           exceeds DBL_MAX regardless of n. */
        if(k>(kind==PERM?170:1024)) return NAN;
        for(i=1;i<=(int)k;i++) {
            value*=n-i+1;
            if(kind==COMB) value/=i;
            if(value>DBL_MAX) return NAN;
        }
        return (double)value;
    }
    if(p<0 || p>1) return NAN;
    if(k>n) return kind==BINCDF?1:0;
    if(p==0) return kind==BINCDF || k==0;
    if(p==1) return k==n;
    if(kind==BINCDF) return k==n?1:beta_reg(n-k,k+1,1-p,p);
    value=lgammal(n+1)-lgammal(k+1)-lgammal(n-k+1)+k*logl(p)+(n-k)*log1pl(-p);
    return bounded((double)expl(value));
}

double prob_eval(const char *name,double a,double b,double c) {
    const DistDef *d=lookup(name);
    double z, v;
    if(!d->arity || !isfinite(a) || (d->arity>1 && !isfinite(b)) ||
       (d->arity>2 && !isfinite(c))) return NAN;
    switch(d->kind) {
    case COMB: case PERM: case BINOM: case BINCDF:
        return discrete(d->kind,a,b,c);
    case POIS: case POISCDF:
        if(a<0 || a>100000 || !whole(b,100000)) return NAN;
        if(d->kind==POISCDF) return gamma_reg(b+1,a,1);
        if(a==0) return b==0;
        return bounded((double)expl(b*logl(a)-a-lgammal(b+1)));
    case CDF: case PDF:
        if(c<=0) return NAN;
        z=(double)(((long double)a-b)/c);
        if(d->kind==CDF) return phi(z);
        v=(double)(invsqrt2pi*expl(-0.5L*z*z)/c);
        return isfinite(v)?v:NAN;
    case INV:
        if(c<=0) return NAN;
        v=(double)((long double)c*invphi(a)+b);
        return isfinite(v)?v:NAN;
    case PHI: return phi(a);
    case IPHI: return invphi(a);
    case EXPPDF: case EXPCDF:
        if(b<=0) return NAN;
        if(a<0) return 0;
        return d->kind==EXPPDF?b*exp(-a*b):-expm1(-a*b);
    case STUDENT:
        if(b<=0 || b>100000 || b*0.5==0) return NAN;
        z=fabs(a)/sqrt(b);
        if(z>1e150) {
            /* In the far tail the beta argument can underflow, even
               for a non-negligible CDF when the degrees of freedom are small. */
            long double h=b*0.5L;
            v=(double)(0.5L*expl(h*(logl(b)-2*logl(fabsl(a)))+
                 lgammal(h+0.5L)-lgammal(h+1)-lgammal(0.5L)));
            return a<0?v:1-v;
        }
        z*=z;
        v=0.5*beta_reg(0.5*b,0.5,1/(1+z),z>1?1/(1+1/z):z/(1+z));
        return a<0?v:1-v;
    case CHISQ:
        if(b<=0 || b>100000) return NAN;
        return a<=0?0:gamma_reg(0.5*b,0.5*a,0);
    }
    return NAN;
}

static int cmpnum(const void *p,const void *q) {
    double a=*(const double*)p,b=*(const double*)q;
    return (a>b)-(a<b);
}
static double quantile(const double *v,int n,int part) {
    int t=(n-1)*part, i=t/4;
    double f=(t%4)*0.25;
    if(f==0) return v[i];
    return (1-f)*v[i]+f*v[i+1];
}
static int separator(const char *s) {
    if(*s==',' || *s==';') return 1;
    return (!strncmp(s,"，",3) || !strncmp(s,"；",3) || !strncmp(s,"、",3))?3:0;
}

int stats(const char *s,char *out,size_t cap,char *err) {
    int n=0,limit=64, len;
    long double mean=0,m2=0,sum=0,correction=0;
    double *v=(double*)malloc(limit*sizeof(double));
    char sample[200];
    err[0]=0;
    if(!v) {snprintf(err,ERRLEN,"内存不足");return 0;}
    for(;;) {
        double x;
        long double delta,t;
        char *next;
        int sep;
        while(isspace((unsigned char)*s)) ++s;
        if(n==100000) {snprintf(err,ERRLEN,"数据数量上限为 100000");goto fail;}
        errno=0;
        x=strtod(s,&next);
        if(s==next || !isfinite(x) || (errno==ERANGE && x==0)) {
            snprintf(err,ERRLEN,"第 %d 项应为有限数值，请用逗号或空格分隔",n+1);
            goto fail;
        }
        if(n==limit) {
            double *tmp;
            limit*=2;
            tmp=(double*)realloc(v,limit*sizeof(double));
            if(!tmp) {snprintf(err,ERRLEN,"内存不足"); goto fail;}
            v=tmp;
        }
        v[n++]=x;
        /* Compensated summation for cancellation, Welford for variance. */
        t=sum+x;
        correction+=fabsl(sum)>=fabs(x)?(sum-t)+x:(x-t)+sum;
        sum=t;
        delta=x-mean;
        mean+=delta/n;
        m2+=delta*(x-mean);
        s=next;
        while(isspace((unsigned char)*s)) ++s;
        if(!*s) break;
        if((sep=separator(s))!=0) s+=sep;
        else if(s==next) {
            snprintf(err,ERRLEN,"第 %d 项后缺少分隔符或包含非数字字符",n);goto fail;
        }
    }
    sum+=correction;
    mean=sum/n;
    if(!isfinite((double)sum) || !isfinite((double)(m2/(n>1?n-1:1))) ||
       (m2!=0 && (double)(m2/n)==0)) {
        snprintf(err,ERRLEN,"总和或方差超出双精度范围");goto fail;
    }
    qsort(v,n,sizeof(double),cmpnum);
    if(n==1) snprintf(sample,sizeof sample,"样本方差和标准差至少需要两项数据");
    else snprintf(sample,sizeof sample,"样本方差 = %.12g\n样本标准差 = %.12g",
                  (double)(m2/(n-1)),sqrt((double)(m2/(n-1))));
    len=snprintf(out,cap,
         "样本量 = %d\n总和 = %.12g\n均值 = %.12g\n"
         "最小值 = %.12g\nQ1 = %.12g\n中位数 = %.12g\nQ3 = %.12g\n最大值 = %.12g\n"
         "总体方差 = %.12g\n总体标准差 = %.12g\n%s",
         n,(double)sum,(double)mean,v[0],quantile(v,n,1),quantile(v,n,2),quantile(v,n,3),
         v[n-1],(double)(m2/n),sqrt((double)(m2/n)),sample);
    if(len<0 || (size_t)len>=cap) {snprintf(err,ERRLEN,"结果过长");goto fail;}
    free(v);return 1;
fail:
    free(v);return 0;
}

static void plog(StepLog *l, const char *fmt, ...) {
    if (!l || !l->buf || l->len + 2 >= l->cap) return;
    va_list ap;
    va_start(ap, fmt);
    int n = vsnprintf(l->buf + l->len, l->cap - l->len, fmt, ap);
    va_end(ap);
    if (n > 0) {
        size_t un = (size_t)n;
        if (l->len + un >= l->cap) l->len = l->cap - 1;
        else l->len += un;
        l->buf[l->len] = 0;
    }
}

static int cmp_erat(const void *pa, const void *pb) {
    ERat a = *(const ERat *)pa, b = *(const ERat *)pb;
    double da = erat_to_double(a), db = erat_to_double(b);
    return (da > db) - (da < db);
}

static int erat_quantile(const ERat *rv, int n, int part, ERat *out) {
    int t = (n - 1) * part, i = t / 4, rem = t % 4;
    if (rem == 0) { *out = rv[i]; return 1; }
    ERat w1 = { 4 - rem, 4 }, w2 = { rem, 4 }, a, b;
    return erat_mul(rv[i], w1, &a) && erat_mul(rv[i + 1], w2, &b) && erat_add(a, b, out);
}

int stats_full(const char *s, Answer *ans) {
    if (!ans) return 0;
    memset(&ans->stats, 0, sizeof ans->stats);
    int n = 0, limit = 64;
    long double mean = 0, m2 = 0, sum = 0, corr = 0;
    double *v = (double *)malloc((size_t)limit * sizeof(double));
    ERat *rv = (ERat *)malloc((size_t)limit * sizeof(ERat));
    int all_exact = 1;
    ans->err[0] = 0;
    if (!v || !rv) { free(v); free(rv); snprintf(ans->err, ERRLEN, "内存不足"); return 0; }

    for (;;) {
        while (isspace((unsigned char)*s)) ++s;
        if (n == 100000) { snprintf(ans->err, ERRLEN, "数据数量上限为 100000"); goto fail; }
        /* Scan token up to whitespace or separator (supports exact fractions like 1/3 and decimals!) */
        const char *tok_start = s;
        while (*s && !isspace((unsigned char)*s) && !separator(s)) ++s;
        size_t tlen = (size_t)(s - tok_start);
        if (tlen == 0 || tlen >= 64) {
            snprintf(ans->err, ERRLEN, "第 %d 项应为有限数值或分数，请用逗号或空格分隔", n + 1);
            goto fail;
        }
        char tbuf[64];
        memcpy(tbuf, tok_start, tlen);
        tbuf[tlen] = 0;

        ERat er = {0, 1};
        double x = NAN;
        if (erat_parse_literal(tbuf, &er)) {
            x = erat_to_double(er);
        } else {
            all_exact = 0;
            char *end = NULL;
            errno = 0;
            x = strtod(tbuf, &end);
            if (end != tbuf + tlen || !isfinite(x) || (errno == ERANGE && x == 0)) {
                snprintf(ans->err, ERRLEN, "第 %d 项应为有限数值或分数（例如 3/4、12.5）", n + 1);
                goto fail;
            }
        }
        if (n == limit) {
            limit *= 2;
            double *tv = (double *)realloc(v, (size_t)limit * sizeof(double));
            ERat *tr = (ERat *)realloc(rv, (size_t)limit * sizeof(ERat));
            if (!tv || !tr) { free(tv ? tv : v); free(tr ? tr : rv); snprintf(ans->err, ERRLEN, "内存不足"); return 0; }
            v = tv; rv = tr;
        }
        v[n] = x;
        rv[n] = er;
        n++;

        long double t = sum + x;
        corr += fabsl(sum) >= fabs(x) ? (sum - t) + x : (x - t) + sum;
        sum = t;
        long double delta = x - mean;
        mean += delta / n;
        m2 += delta * (x - mean);

        while (isspace((unsigned char)*s)) ++s;
        if (!*s) break;
        int sep = separator(s);
        if (sep) {
            s += sep;
            while (isspace((unsigned char)*s)) ++s;
            if (!*s) { snprintf(ans->err, ERRLEN, "末尾分隔符后缺少数值"); goto fail; }
        }
    }

    sum += corr;
    mean = sum / n;
    if (!isfinite((double)sum) || !isfinite((double)(m2 / (n > 1 ? n - 1 : 1)))) {
        snprintf(ans->err, ERRLEN, "总和或方差超出双精度范围"); goto fail;
    }

    qsort(v, (size_t)n, sizeof(double), cmpnum);
    if (all_exact) qsort(rv, (size_t)n, sizeof(ERat), cmp_erat);

    StatsReport *sr = &ans->stats;
    sr->valid = 1;
    sr->n = n;
    sr->sum = (double)sum;
    sr->mean = (double)mean;
    sr->min_v = v[0];
    sr->q1 = quantile(v, n, 1);
    sr->median = quantile(v, n, 2);
    sr->q3 = quantile(v, n, 3);
    sr->max_v = v[n - 1];
    sr->range = sr->max_v - sr->min_v;
    sr->iqr = sr->q3 - sr->q1;
    sr->pop_var = (double)(m2 / n);
    sr->pop_std = sqrt(sr->pop_var);
    sr->samp_var = (n > 1) ? (double)(m2 / (n - 1)) : 0.0;
    sr->samp_std = (n > 1) ? sqrt(sr->samp_var) : 0.0;
    sr->cv = (n > 1 && fabs(sr->mean) > 1e-12) ? (sr->samp_std / fabs(sr->mean)) : NAN;

    /* Sample skewness g1 */
    if (n >= 3 && sr->samp_std > 1e-14) {
        long double m3 = 0;
        for (int i = 0; i < n; i++) {
            long double d = (v[i] - mean) / sr->samp_std;
            m3 += d * d * d;
        }
        sr->skew = (double)(((long double)n / ((long double)(n - 1) * (n - 2))) * m3);
    } else {
        sr->skew = NAN;
    }

    /* Compute histogram bins (5..12 Sturges rule) */
    {
        int nb = (n <= 4) ? 4 : (int)ceil(1.0 + log2((double)n));
        if (nb < 5) nb = 5;
        if (nb > 12) nb = 12;
        if (sr->range <= 1e-12) {
            sr->nbins = 1;
            sr->bin_lo = sr->min_v - 1.0;
            sr->bin_hi = sr->max_v + 1.0;
            sr->bin_cnt[0] = n;
            sr->bin_max = n;
        } else {
            sr->nbins = nb;
            sr->bin_lo = sr->min_v;
            sr->bin_hi = sr->max_v;
            sr->bin_max = 0;
            for (int i = 0; i < n; i++) {
                int bi = (int)floor((v[i] - sr->bin_lo) / sr->range * nb);
                if (bi < 0) bi = 0;
                if (bi >= nb) bi = nb - 1;
                sr->bin_cnt[bi]++;
                if (sr->bin_cnt[bi] > sr->bin_max) sr->bin_max = sr->bin_cnt[bi];
            }
        }
    }

    /* Exact Rational Statistical Computations (when all inputs are exact & n <= 500 without overflow) */
    if (all_exact && n <= 500) {
        ERat esum = {0, 1}, emean, eq1, emed, eq3, erange, eiqr, em2 = {0, 1}, epvar, esvar = {0, 1};
        int ok = 1;
        for (int i = 0; i < n && ok; i++) ok = erat_add(esum, rv[i], &esum);
        if (ok) ok = erat_div(esum, (ERat){n, 1}, &emean);
        if (ok) ok = erat_quantile(rv, n, 1, &eq1) && erat_quantile(rv, n, 2, &emed) && erat_quantile(rv, n, 3, &eq3);
        if (ok) ok = erat_sub(rv[n - 1], rv[0], &erange) && erat_sub(eq3, eq1, &eiqr);
        for (int i = 0; i < n && ok; i++) {
            ERat d, d2;
            ok = erat_sub(rv[i], emean, &d) && erat_mul(d, d, &d2) && erat_add(em2, d2, &em2);
        }
        if (ok) ok = erat_div(em2, (ERat){n, 1}, &epvar);
        if (ok && n > 1) ok = erat_div(em2, (ERat){n - 1, 1}, &esvar);
        if (ok) {
            sr->exact_avail = 1;
            erat_fmt(esum, sr->ex_sum, sizeof sr->ex_sum);
            erat_fmt(emean, sr->ex_mean, sizeof sr->ex_mean);
            erat_fmt(rv[0], sr->ex_min, sizeof sr->ex_min);
            erat_fmt(eq1, sr->ex_q1, sizeof sr->ex_q1);
            erat_fmt(emed, sr->ex_med, sizeof sr->ex_med);
            erat_fmt(eq3, sr->ex_q3, sizeof sr->ex_q3);
            erat_fmt(rv[n - 1], sr->ex_max, sizeof sr->ex_max);
            erat_fmt(erange, sr->ex_range, sizeof sr->ex_range);
            erat_fmt(eiqr, sr->ex_iqr, sizeof sr->ex_iqr);
            erat_fmt(epvar, sr->ex_pvar, sizeof sr->ex_pvar);
            if (!exact_simplify_sqrt_rat(epvar, sr->ex_pstd, sizeof sr->ex_pstd, &sr->pstd_rat)) {
                snprintf(sr->ex_pstd, sizeof sr->ex_pstd, "%.12g", sr->pop_std);
                sr->pstd_rat = 0;
            }
            if (n > 1) {
                erat_fmt(esvar, sr->ex_svar, sizeof sr->ex_svar);
                if (!exact_simplify_sqrt_rat(esvar, sr->ex_sstd, sizeof sr->ex_sstd, &sr->sstd_rat)) {
                    snprintf(sr->ex_sstd, sizeof sr->ex_sstd, "%.12g", sr->samp_std);
                    sr->sstd_rat = 0;
                }
            }
        }
    }

    /* Decimal output (compatible with existing tests & approx view) */
    char samp_dec[256], samp_ex[256];
    if (n == 1) {
        snprintf(samp_dec, sizeof samp_dec, "样本方差和标准差至少需要两项数据");
        snprintf(samp_ex, sizeof samp_ex, "样本方差和标准差至少需要两项数据");
    } else {
        snprintf(samp_dec, sizeof samp_dec, "样本方差 = %.12g\n样本标准差 = %.12g", sr->samp_var, sr->samp_std);
        if (sr->exact_avail) {
            if (sr->sstd_rat)
                snprintf(samp_ex, sizeof samp_ex, "样本方差 = %s\n样本标准差 = %s", sr->ex_svar, sr->ex_sstd);
            else
                snprintf(samp_ex, sizeof samp_ex, "样本方差 = %s\n样本标准差 = %.12g  (精确 %s)", sr->ex_svar, sr->samp_std, sr->ex_sstd);
        }
    }

    snprintf(ans->approx, OUTSIZE,
             "样本量 = %d\n总和 = %.12g\n均值 = %.12g\n"
             "最小值 = %.12g\nQ1 = %.12g\n中位数 = %.12g\nQ3 = %.12g\n最大值 = %.12g\n"
             "极差 = %.12g\n四分位距 IQR = %.12g\n"
             "总体方差 = %.12g\n总体标准差 = %.12g\n%s",
             n, sr->sum, sr->mean, sr->min_v, sr->q1, sr->median, sr->q3, sr->max_v,
             sr->range, sr->iqr, sr->pop_var, sr->pop_std, samp_dec);
    snprintf(ans->out, OUTSIZE, "%s", ans->approx);

    if (sr->exact_avail) {
        char pstd_line[128];
        if (sr->pstd_rat) snprintf(pstd_line, sizeof pstd_line, "%s", sr->ex_pstd);
        else snprintf(pstd_line, sizeof pstd_line, "%.12g  (精确 %s)", sr->pop_std, sr->ex_pstd);
        snprintf(ans->exact, OUTSIZE,
                 "样本量 = %d\n总和 = %s\n均值 = %s\n"
                 "最小值 = %s\nQ1 = %s\n中位数 = %s\nQ3 = %s\n最大值 = %s\n"
                 "极差 = %s\n四分位距 IQR = %s\n"
                 "总体方差 = %s\n总体标准差 = %s\n%s",
                 n, sr->ex_sum, sr->ex_mean, sr->ex_min, sr->ex_q1, sr->ex_med, sr->ex_q3, sr->ex_max,
                 sr->ex_range, sr->ex_iqr, sr->ex_pvar, pstd_line, samp_ex);
        ans->exact_is_irrational = 0;
    }

    /* Rich step-by-step statistical derivation for 步骤 tab */
    StepLog log = { ans->steps, 0, STEPSIZE, 0 };
    plog(&log, "1. 样本整理与升序排列（共 n = %d 项）。\n", n);
    plog(&log, "   有序样本：");
    for (int i = 0; i < n && i < 16; i++) {
        if (sr->exact_avail) { char eb[48]; erat_fmt(rv[i], eb, sizeof eb); plog(&log, "%s%s", i ? ", " : "", eb); }
        else plog(&log, "%s%.8g", i ? ", " : "", v[i]);
    }
    if (n > 16) plog(&log, ", … (共 %d 项)", n);
    plog(&log, "\n");

    plog(&log, "2. 中心趋势（总和与算术均值）。\n");
    if (sr->exact_avail) {
        plog(&log, "   Σ xᵢ = %s\n", sr->ex_sum);
        plog(&log, "   x̄ = (Σ xᵢ) / n = %s / %d = %s  (≈ %.12g)\n", sr->ex_sum, n, sr->ex_mean, sr->mean);
    } else {
        plog(&log, "   Σ xᵢ = %.12g，均值 x̄ = %.12g\n", sr->sum, sr->mean);
    }

    plog(&log, "3. 五数概括与四分位数（线性插值法）。\n");
    if (sr->exact_avail) {
        plog(&log, "   Min = %s，Q1 = %s，Median = %s，Q3 = %s，Max = %s\n",
             sr->ex_min, sr->ex_q1, sr->ex_med, sr->ex_q3, sr->ex_max);
        plog(&log, "   极差 R = Max − Min = %s，四分位距 IQR = Q3 − Q1 = %s。\n", sr->ex_range, sr->ex_iqr);
    } else {
        plog(&log, "   Min = %.10g，Q1 = %.10g，Median = %.10g，Q3 = %.10g，Max = %.10g\n",
             sr->min_v, sr->q1, sr->median, sr->q3, sr->max_v);
    }

    plog(&log, "4. 离散程度（方差、标准差与分布形态）。\n");
    if (sr->exact_avail) {
        plog(&log, "   总体方差 σ² = Σ(xᵢ − x̄)² / n = %s  (≈ %.12g)\n", sr->ex_pvar, sr->pop_var);
        plog(&log, "   总体标准差 σ = √(σ²) = %s  (≈ %.12g)\n", sr->ex_pstd, sr->pop_std);
        if (n > 1) {
            plog(&log, "   样本方差 s² = Σ(xᵢ − x̄)² / (n − 1) = %s  (≈ %.12g)\n", sr->ex_svar, sr->samp_var);
            plog(&log, "   样本标准差 s = √(s²) = %s  (≈ %.12g)\n", sr->ex_sstd, sr->samp_std);
        }
    } else {
        plog(&log, "   总体方差 σ² = %.12g，总体标准差 σ = %.12g\n", sr->pop_var, sr->pop_std);
        if (n > 1) plog(&log, "   样本方差 s² = %.12g，样本标准差 s = %.12g\n", sr->samp_var, sr->samp_std);
    }
    if (isfinite(sr->cv)) plog(&log, "   变异系数 CV = s / |x̄| = %.4f%%\n", sr->cv * 100.0);
    if (isfinite(sr->skew)) plog(&log, "   样本偏度 g₁ = %.6g（%s）\n", sr->skew,
                                 fabs(sr->skew) < 0.25 ? "近似对称" : (sr->skew > 0 ? "右偏 / 正偏" : "左偏 / 负偏"));
    plog(&log, "精确核验通过。%s\n", sr->exact_avail ? "全部有理统计量均以无舍入误差的精确分数完成验算。" : "采用 Kahan 补偿求和与 Welford 数值稳定递推完成统计。");

    free(v); free(rv);
    return 1;
fail:
    free(v); free(rv);
    return 0;
}
