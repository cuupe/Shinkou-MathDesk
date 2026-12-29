/* C99 real-variable analysis. All workspaces are local to the current call. */
#include "calc.h"
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail(char *err, const char *msg)
{
    snprintf(err, ERRLEN, "%s", msg);
    return 0;
}

/* Each active axis uses one binary max-heap. Prioritize the part of the
   error that can be reduced by subdividing this axis, not inner noise. */
#define MAX_PANELS 4096
#define MAX_CALLS 2400000

typedef struct {
    double lo, hi, value, quad_err, inner_err;
} Panel;

typedef struct {
    const Expr *f;
    const Expr **bounds;
    Panel *pool;
    int dim, calls;
    double point[3];
    char *err;
    StepLog *log;
    /* Only the first non-empty interval per axis gets a worked example.
       The totals include all intervals and all refinements. */
    unsigned axes[3], panels[3], splits[3];
} Integrator;

static void push_panel(Panel *heap, int *count, Panel p)
{
    int i = (*count)++;
    while (i > 0 && heap[(i-1)/2].quad_err < p.quad_err) {
        heap[i] = heap[(i-1)/2];
        i = (i-1)/2;
    }
    heap[i] = p;
}

static Panel pop_panel(Panel *heap, int *count)
{
    Panel first = heap[0], last = heap[--*count];
    int i = 0, child;
    while ((child = i*2 + 1) < *count) {
        if (child+1 < *count && heap[child+1].quad_err > heap[child].quad_err) ++child;
        if (last.quad_err >= heap[child].quad_err) break;
        heap[i] = heap[child];
        i = child;
    }
    heap[i] = last;
    return first;
}

static int axis_integral(Integrator *s, int axis, double atol, double rtol,
                         double *value, double *error);

static int sample(Integrator *s, int axis, double x, double atol, double rtol,
                  double *v, double *error)
{
    s->point[axis] = x;
    if (axis+1 < s->dim)
        return axis_integral(s, axis+1, atol, rtol, v, error);
    if (s->calls == MAX_CALLS)
        return fail(s->err, "积分已达到采样上限，请拆分区间或降低精度要求。");
    ++s->calls;
    *v = expr_eval(s->f, s->point[0], s->point[1], s->point[2]);
    *error = 0;
    if (!isfinite(*v)) {
        snprintf(s->err, ERRLEN, "被积函数无实数值或溢出，采样点 (%.10g, %.10g, %.10g)。",
                 s->point[0], s->point[1], s->point[2]);
        return 0;
    }
    return 1;
}

/* Embedded Gauss 7 / Kronrod 15. Odd node indices belong to both rules.
   Estimate local error from the discrepancy and mean absolute deviation. */
static int panel(Integrator *s, int axis, double lo, double hi,
                 double atol, double rtol, Panel *p)
{
    static const double node[8] = {
        .9914553711208126392, .9491079123427585245, .8648644233597690728,
        .7415311855993944399, .5860872354676911303, .4058451513773971669,
        .2077849550078984676, 0
    };
    static const double wk[8] = {
        .0229353220105292250, .0630920926299785533, .1047900103222501838,
        .1406532597155259187, .1690047266392679028, .1903505780647854099,
        .2044329400752988924, .2094821410847278280
    };
    static const double wg[4] = {
        .1294849661688696933, .2797053914892766679,
        .3818300505051189450, .4179591836734693878
    };
    const double h = .5*(hi-lo), mid = lo+h;
    double a[8], b[8], ea, eb, g, k, norm, noise, asc, delta;
    int i;
    if (!(lo < mid && mid < hi))
        return fail(s->err, "积分区间已达到浮点分辨率，无法进一步细分。");
    if (!sample(s, axis, mid, atol, rtol, &a[7], &ea)) return 0;
    g = wg[3]*a[7];
    k = wk[7]*a[7];
    noise = wk[7]*ea;
    norm = fabs(k);
    for (i = 0; i < 7; ++i) {
        double offset = h*node[i];
        if (!sample(s, axis, mid-offset, atol, rtol, &a[i], &ea) ||
            !sample(s, axis, mid+offset, atol, rtol, &b[i], &eb)) return 0;
        k += wk[i]*(a[i]+b[i]);
        if (i & 1) g += wg[i/2]*(a[i]+b[i]);
        norm += wk[i]*(fabs(a[i])+fabs(b[i]));
        noise += wk[i]*(ea+eb);
    }
    asc = wk[7]*fabs(a[7]-.5*k);
    for (i = 0; i < 7; ++i)
        asc += wk[i]*(fabs(a[i]-.5*k) + fabs(b[i]-.5*k));
    delta = fabs(k-g);
    if (asc > 0 && delta > 0) {
        double scale = 200*delta/asc;
        delta = scale >= 1 ? asc : asc*scale*sqrt(scale);
    }
    p->lo = lo;
    p->hi = hi;
    p->value = h*k;
    p->quad_err = h*fmax(delta, 50*DBL_EPSILON*norm);
    p->inner_err = h*noise;
    if (!isfinite(p->value) || !isfinite(p->quad_err) || !isfinite(p->inner_err))
        return fail(s->err, "积分计算溢出，请调整区间或对函数进行缩放。");
    if (s->log && ++s->panels[axis] == 1) {
        StepLog *log = s->log;
        step(log, "\n对 %c 的首个非空子区间 [%.12g, %.12g]\n",
             'x'+axis, lo, hi);
        step(log, "  中点 m = %.12g，半宽 h = %.12g。\n", mid, h);
        if (axis+1 == s->dim) {
            step(log, "  用 t = m + h u 将积分变为 h 乘以区间 [-1,1] 上的积分。\n"
                 "  记 F 为当前被积函数。中点 F(m) = %.12g。\n"
                 "  为减少计算，两套权重共用采样点。每一行对应一对对称点。\n"
                 "     u            F(m-hu)         F(m+hu)         K 权重        G 权重\n");
            for (i = 0; i < 7; ++i)
                step(log, "  %11.8f   %14.8g  %14.8g  %12.8g  %12.8g\n",
                     node[i], a[i], b[i], wk[i], (i&1) ? wg[i/2] : 0.);
            step(log, "  S(u) = F(m-hu) + F(m+hu)。分别用 K、G 权重求和。\n"
                 "  K15 = h [%.10g F(m) + Σ wK S(u)]\n"
                 "  G7  = h [%.10g F(m) + Σ wG S(u)]\n", wk[7], wg[3]);
        } else {
            step(log, "  %c = %.12g 时，内层积分为 %.12g。\n"
                 "  把各采样点的内层积分值代入本层的两套求积公式。\n",
                 'x'+axis, mid, a[7]);
        }
        step(log, "  K15 ≈ %.14g，G7 ≈ %.14g，两者之差的绝对值约 %.5g。\n"
             "  结合加权绝对偏差 %.5g 和舍入误差下限 %.5g，\n"
             "  本段求积误差估计为 %.5g。",
             p->value, h*g, h*fabs(k-g), h*asc, h*(50*DBL_EPSILON*norm), p->quad_err);
        if (axis+1 < s->dim)
            step(log, "内层误差加权贡献约 %.5g。", p->inner_err);
        step(log, "\n");
    }
    return 1;
}

static int axis_integral(Integrator *s, int axis, double atol, double rtol,
                         double *value, double *error)
{
    double lo = expr_eval(s->bounds[2*axis], s->point[0], s->point[1], 0);
    double hi = expr_eval(s->bounds[2*axis+1], s->point[0], s->point[1], 0);
    double sign = 1, inner_atol, inner_rtol = rtol*.125, width;
    Panel *heap = s->pool + MAX_PANELS*axis;
    int i, count = 0, stagnant = 0;
    int initial = s->dim == 1 ? 4 : (s->dim == 2 ? 2 : 1);
    int show = s->log && s->panels[axis] == 0;
    long double sum = 0, noise = 0, trunc = 0;
    if (!isfinite(lo) || !isfinite(hi) || !isfinite(hi-lo))
        return fail(s->err, "积分上下限或区间长度无效，请使用有限实数。");
    if (s->log) {
        unsigned n = ++s->axes[axis];
        if (n == 1 || (show && lo != hi)) {
            if (axis >= 1) step(s->log, "  固定 x = %.12g，", s->point[0]);
            if (axis >= 2) step(s->log, "y = %.12g，", s->point[1]);
            step(s->log, "%c 从 %.12g 到 %.12g。", 'x'+axis, lo, hi);
            if (lo == hi) step(s->log, "上下限相同，此处积分为 0。\n");
            else {
                if (lo > hi) step(s->log, "交换上下限计算，最后取反。");
                step(s->log, "初始分成 %d 段。\n", initial);
                step(s->log, "  %c 层绝对容差 %.5g，相对容差 %.5g。\n",
                     'x'+axis, atol, rtol);
            }
        }
    }
    if (lo == hi) {
        *value = *error = 0;
        return 1;
    }
    if (lo > hi) {
        double t = hi;
        hi = lo;
        lo = t;
        sign = -1;
    }
    width = hi-lo;
    inner_atol = .125*atol/fmax(1.0, width);
    for (i = 0; i < initial; ++i) {
        Panel p;
        double a = lo + width*((double)i/initial);
        double b = i+1 == initial ? hi : lo + width*((double)(i+1)/initial);
        if (!panel(s, axis, a, b, inner_atol, inner_rtol, &p)) return 0;
        sum += p.value;
        trunc += p.quad_err;
        noise += p.inner_err;
        if (show && initial > 1)
            step(s->log, "  第 %d 段 [%.10g, %.10g] 积分约 %.13g，累计 %.13g。\n",
                 i+1, a, b, p.value, (double)sum);
        push_panel(heap, &count, p);
    }
    for (;;) {
        Panel p, l, r;
        double mid, goal, est;
        if (!isfinite((double)sum) || !isfinite((double)(trunc+noise)))
            return fail(s->err, "积分累加溢出。");
        goal = fmax(atol, rtol*fabs((double)sum));
        est = fmax(0, (double)trunc) + fmax(0, (double)noise);
        if (est <= goal) {
            *value = sign*(double)sum;
            *error = est;
            if (show) {
                step(s->log, "  %c 层本次积分共 %d 段，合计 %.14g%s。\n",
                     'x'+axis, count, *value, sign < 0 ? "（已取反）" : "");
                step(s->log, "  误差估计 %.5g ≤ max(%.5g, %.5g × |积分值|) = %.5g，停止细分。\n",
                     est, atol, rtol, goal);
            }
            return 1;
        }
        if (count >= MAX_PANELS || stagnant > 80)
            return fail(s->err, "积分未达到要求的精度，可能发散、振荡过快或存在奇点。");
        p = pop_panel(heap, &count);
        mid = p.lo + (p.hi-p.lo)*.5;
        if (!panel(s, axis, p.lo, mid, inner_atol, inner_rtol, &l) ||
            !panel(s, axis, mid, p.hi, inner_atol, inner_rtol, &r)) return 0;
        if (s->log && ++s->splits[axis] <= 2) {
            if (axis == 1)
                step(s->log, "  固定 x = %.10g。\n", s->point[0]);
            else if (axis == 2)
                step(s->log, "  固定 x = %.10g，y = %.10g。\n",
                     s->point[0], s->point[1]);
            step(s->log, "  %c 层当前误差估计 %.5g > 目标 %.5g。\n",
                 'x'+axis, est, goal);
            step(s->log, "  将本层求积误差最大的区间 [%.10g, %.10g] 在 %.10g 二分。\n"
                 "  两段积分分别约 %.12g 和 %.12g，局部求积误差从 %.5g 变为 %.5g。\n",
                 p.lo, p.hi, mid, l.value, r.value, p.quad_err, l.quad_err+r.quad_err);
        }
        sum += (long double)l.value + r.value - p.value;
        trunc += (long double)l.quad_err + r.quad_err - p.quad_err;
        noise += (long double)l.inner_err + r.inner_err - p.inner_err;
        if (l.quad_err + r.quad_err >= .999*p.quad_err &&
            fabs(l.value + r.value - p.value) <= 1e-8*fabs(p.value)) ++stagnant;
        push_panel(heap, &count, l);
        push_panel(heap, &count, r);
    }
}

int integrate_steps(const Expr *f, int dim, const Expr *bounds[6], double tol,
                    Integral *res, char *err, StepLog *log)
{
    Integrator s;
    int i, ok;
    err[0] = 0;
    if (!res || !bounds || !f || dim < 1 || dim > 3)
        return fail(err, "积分维数必须为 1、2 或 3。");
    memset(res, 0, sizeof *res);
    if (!(tol >= 1e-12 && tol <= .1))
        return fail(err, "积分容差范围为 1e-12 到 0.1。");
    if (expr_vars(f) & ~((1 << dim)-1))
        return fail(err, "被积函数含有积分变量以外的未知量。");
    for (i = 0; i < 2*dim; ++i) {
        if (!bounds[i] || (expr_vars(bounds[i]) & ~((1 << (i/2))-1)))
            return fail(err, "积分限只能使用外层变量。x 限为常数，y 限可用 x，z 限可用 x、y。");
    }
    memset(&s, 0, sizeof s);
    s.f = f;
    s.dim = dim;
    s.bounds = bounds;
    s.err = err;
    s.log = log;
    s.pool = malloc((size_t)dim * MAX_PANELS * sizeof *s.pool);
    if (!s.pool) return fail(err, "积分工作区内存不足。");
    if (log) {
        step(log, "\n数值求积  ·  Gauss–Kronrod 7/15\n");
        if (dim == 1) step(log, "沿 x 积分，绝对容差和相对容差均为 %.5g。\n", tol);
        else {
            step(log, "按 %s 的顺序从内向外积分，外层容差 %.5g。\n",
                 dim == 2 ? "y → x" : "z → y → x", tol);
            step(log, "每个外层采样点都重新计算内层积分限，逐层收紧误差预算。\n"
                 "下文展示各层首次计算的细节和最多两次细分。\n");
        }
        step(log, "用 15 点公式估计积分，用嵌入的 7 点公式帮助估计误差。\n");
    }
    ok = axis_integral(&s, 0, tol, tol, &res->value, &res->error);
    res->evals = s.calls;
    if (log) {
        step(log, "\n数值求积汇总\n");
        for (i = dim-1; i >= 0; --i)
            step(log, "  %c 层共积分 %u 次，完成 %u 次区间求积，二分 %u 次。\n",
                 'x'+i, s.axes[i], s.panels[i], s.splits[i]);
        step(log, "  被积函数共求值 %d 次。\n", res->evals);
        if (ok)
            step(log, "  积分值 ≈ %.14g，估计绝对误差 %.5g。\n"
                 "  误差来自采样估计，窄峰或强振荡可能需要拆分区间复核。\n",
                 res->value, res->error);
        else step(log, "  本次积分未完成。%s\n", err);
    }
    free(s.pool);
    return ok;
}

int integrate(const Expr *f, int dim, const Expr *bounds[6], double tol,
              Integral *res, char *err)
{
    return integrate_steps(f, dim, bounds, tol, res, err, NULL);
}

/* Nested five-point differences with Richardson correction. Compare the
   forward and backward formulas separately, so a centered stencil alone
   cannot accept the spurious value 0 for abs(x) at the cusp. */
int derivative_steps(const Expr *f, int var, int order, const double point[3],
                     double *out, char *err, StepLog *log)
{
    int i, j, prev_ok = 0, found = 0;
    double p[3], x, spacing, center, prev = 0, best = 0, score = DBL_MAX;
    /* Keep only the most stable pair of consecutive stencils. */
    double values[7] = {0}, picked[7] = {0}, prev_h = 0;
    double coarse = 0, fine = 0, coarse_h = 0, fine_h = 0, best_corr = 0;
    double mismatch_best = 0, rounding_best = 0;
    int candidates = 0;
    err[0] = 0;
    if (!f || !point || !out || var < 0 || var > 2 || (order != 1 && order != 2))
        return fail(err, "请选择 x、y 或 z 的一阶或二阶导数。");
    for (i = 0; i < 3; ++i) {
        if (!isfinite(point[i])) return fail(err, "求导点必须为有限实数。");
        p[i] = point[i];
    }
    x = point[var];
    center = expr_eval(f, p[0], p[1], p[2]);
    if (!isfinite(center)) return fail(err, "求导点不在实数定义域内或函数值溢出。");
    values[3] = center;
    if (log) {
        step(log, "\n数值微分  ·  对 %c 求 %d 阶导数\n", 'x'+var, order);
        step(log, "点 P = (%.12g, %.12g, %.12g)，f(P) = %.15g。\n",
             point[0], point[1], point[2], center);
    }
    if (!(expr_vars(f) & (1 << var))) {
        if (log) step(log, "函数不含 %c，固定其他坐标后为常量，导数等于 0。\n", 'x'+var);
        *out = 0;
        return 1;
    }
    /* Non-dyadic spacing avoids repeatedly sampling the same phase of
       oscillatory functions with frequencies such as 2^k*pi. */
    const double ratio = .45;
    const double r4 = ratio*ratio*ratio*ratio;
    spacing = .03*fmax(1, fabs(x));
    if (log) {
        step(log, "固定其余坐标，记 F(j) 为把 %c 换成 %.12g + j h 后的函数值。\n",
             'x'+var, x);
        if (order == 1)
            step(log, "五点中心差分 D(h) = [8(F(1)-F(-1)) - F(2) + F(-2)] / (12h)。\n");
        else
            step(log, "五点中心差分 D(h) = [16(F(1)+F(-1)) - F(2) - F(-2) - 30F(0)] / (12h^2)。\n");
        step(log, "初始 h = %.9g，按比例 r = %.2g 缩小。另用左右单边差分检查光滑性。\n",
             spacing, ratio);
    }
    for (i = 0; i < 42; ++i, spacing *= ratio) {
        double u[4], v[4], h = (x+spacing)-x, scale = fabs(center);
        double a, b, raw, factor, mismatch, roundoff;
        if (!(h > 0) || x-h == x) break;
        for (j = 1; j <= 3; ++j) {
            p[var] = x+j*h;
            u[j] = expr_eval(f, p[0], p[1], p[2]);
            p[var] = x-j*h;
            v[j] = expr_eval(f, p[0], p[1], p[2]);
            if (!isfinite(u[j]) || !isfinite(v[j])) break;
            if (log) {
                values[3+j] = u[j];
                values[3-j] = v[j];
            }
            scale = fmax(scale, fmax(fabs(u[j]), fabs(v[j])));
            u[j] -= center;
            v[j] -= center;
        }
        if (j <= 3) {
            prev_ok = 0;
            continue;
        }
        factor = order == 1 ? h : h*h;
        if (!isfinite(factor)) {
            prev_ok = 0;
            continue;
        }
        if (order == 1) {
            raw = (8*(u[1]-v[1]) - (u[2]-v[2]))/12;
            a = (4*u[1]-u[2])*.5;
            b = (v[2]-4*v[1])*.5;
        } else {
            raw = (16*(u[1]+v[1]) - (u[2]+v[2]))/12;
            a = -5*u[1]+4*u[2]-u[3];
            b = -5*v[1]+4*v[2]-v[3];
        }
        raw /= factor;
        mismatch = fabs(a-b)/factor;
        roundoff = 4*DBL_EPSILON*scale/factor;
        if (prev_ok && isfinite(raw) && isfinite(mismatch)) {
            double correction = (raw-prev)*r4/(1-r4);
            double refined = raw+correction;
            double err_est = fmax(fabs(correction), fmax(.125*mismatch, roundoff));
            double quality = err_est/fmax(1, fabs(refined));
            ++candidates;
            if (isfinite(refined) && quality < score) {
                score = quality;
                best = refined;
                found = 1;
                if (log) {
                    coarse = prev;
                    fine = raw;
                    coarse_h = prev_h;
                    fine_h = h;
                    best_corr = correction;
                    mismatch_best = mismatch;
                    rounding_best = roundoff;
                    memcpy(picked, values, sizeof picked);
                }
            }
        }
        prev = raw;
        prev_h = h;
        prev_ok = isfinite(prev);
        if (found && roundoff > 100*score*fmax(1, fabs(best)) && i > 12) break;
    }
    if (log && found) {
        int edge = order == 1 ? 2 : 3;
        step(log, "共比较 %d 对步长。下列样本来自评分最低的一对中的细步长。\n"
             "  h = %.12g\n"
             "  j       %c 坐标              F(j)\n", candidates, fine_h, 'x'+var);
        for (j = -edge; j <= edge; ++j)
            step(log, "  %2d  %19.13g  %19.13g\n", j, x+j*fine_h, picked[3+j]);
        step(log, "粗步长 H = %.12g，D(H) ≈ %.15g。\n"
             "代入中心差分公式得到 D(h) ≈ %.15g。\n", coarse_h, coarse, fine);
        step(log, "对足够光滑的函数，五点公式的主截断误差与 h^4 成正比。\n"
             "Richardson 外推修正量 = [D(h)-D(H)] r^4 / (1-r^4) ≈ %.8g。\n"
             "D(h) 加上修正量得到 %.15g。\n", best_corr, best);
        step(log, "左右单边差分之差的绝对值为 %.5g，舍入误差估计 %.5g。\n"
             "将修正量绝对值、左右差的 1/8 和舍入误差中最大的一个\n"
             "除以 max(1, |外推值|)，稳定性评分为 %.5g，阈值 %.5g。\n",
             mismatch_best, rounding_best, score, order == 1 ? 1e-6 : 1e-4);
    }
    if (!found || score > (order == 1 ? 1e-6 : 1e-4)) {
        if (log) step(log, "%s，无法可靠估算导数。\n",
                      found ? "稳定性评分超出阈值" : "未找到连续可用的两组采样");
        return fail(err, "导数不稳定。该点可能不可导、位于定义域边界或受舍入误差影响。");
    }
    *out = best;
    if (log) step(log, "通过稳定性检查，%c 方向 %d 阶导数 ≈ %.14g。\n",
                  'x'+var, order, best);
    return 1;
}

int derivative(const Expr *f, int var, int order, const double point[3],
               double *out, char *err)
{
    return derivative_steps(f, var, order, point, out, err, NULL);
}

/* Interval root search. A sign change proposes a bracket but does not
   certify a zero: residual reduction is also required to reject poles.
   Searching sampled extrema catches many roots of even multiplicity. */
#define SEARCH_STEPS 4096

typedef struct {
    const Expr *f;
    double *roots, scale;
    int count, cap;
    char *err;
} Search;

static double fx(const Search *s, double x)
{
    return expr_eval(s->f, x, 0, 0);
}

static int insert_root(Search *s, double x)
{
    double eps = 32*DBL_EPSILON*fmax(s->scale, fabs(x));
    int i = s->count;
    while (i && s->roots[i-1] > x) --i;
    if ((i > 0 && x-s->roots[i-1] <= eps) ||
        (i < s->count && s->roots[i]-x <= eps)) return 1;
    if (s->count >= s->cap)
        return fail(s->err, "检测到的根太多，请缩小搜索区间。");
    memmove(s->roots+i+1, s->roots+i, (size_t)(s->count-i)*sizeof(double));
    s->roots[i] = x;
    ++s->count;
    return 1;
}

static int opposite(double a, double b)
{
    return (a < 0 && b > 0) || (a > 0 && b < 0);
}

static int bracket(Search *s, double a, double b, double fa, double fb)
{
    int iter;
    double start = fmax(fabs(fa), fabs(fb));
    for (iter = 0; iter < 100; ++iter) {
        double x = a + .5*(b-a), y;
        if (x == a || x == b) break;
        y = fx(s, x);
        if (!isfinite(y)) return 1;
        if (y == 0) return insert_root(s, x);
        if (opposite(fa, y)) {
            b = x;
            fb = y;
        } else {
            a = x;
            fa = y;
        }
    }
    if (fmin(fabs(fa), fabs(fb)) <= 1e-7*start)
        return insert_root(s, fabs(fa) < fabs(fb) ? a : b);
    return 1;
}

/* Golden-section minimization of signed f over a candidate valley.
   A valley that crosses the axis can resolve a pair of nearby roots. */
static int valley(Search *s, double a, double b, double fa, double fb)
{
    const double t = .3819660112501051518;
    double u = a, v = b, sign = fa < 0 ? -1 : 1;
    double p = u+t*(v-u), q = v-t*(v-u);
    double fp = sign*fx(s, p), fq = sign*fx(s, q);
    double x, y;
    int iter;
    for (iter = 0; iter < 88 && u < p && p < q && q < v; ++iter) {
        if (!isfinite(fp) || !isfinite(fq)) return 1;
        if (fp < fq) {
            v = q; q = p; fq = fp;
            p = u + t*(v-u);
            fp = sign*fx(s, p);
        } else if (fq < fp) {
            u = p; p = q; fp = fq;
            q = v - t*(v-u);
            fq = sign*fx(s, q);
        } else {
            u = p; v = q;
            p = u+t*(v-u); q = v-t*(v-u);
            fp = sign*fx(s, p); fq = sign*fx(s, q);
        }
    }
    x = fp <= fq ? p : q;
    y = sign*(fp <= fq ? fp : fq);
    if (!isfinite(y) || x <= a || x >= b) return 1;
    if (opposite(y, fa))
        return bracket(s, a, x, fa, y) && bracket(s, x, b, y, fb);
    if (y == 0) return insert_root(s, x);
    /* A small but strictly positive minimum is not a root. Require that
       moving a few representable steps changes the residual appreciably. */
    if (fabs(y) < fmin(fabs(fa), fabs(fb)) &&
        fabs(y) <= 1e-7*fmax(fabs(fa), fabs(fb))) {
        double h = 8*DBL_EPSILON*fmax(fabs(x), b-a);
        double left = fx(s, fmax(a,x-h));
        double right = fx(s, fmin(b,x+h));
        if (isfinite(left) && isfinite(right) &&
            fabs(y) <= .5*fmax(fabs(left-y),fabs(right-y)))
            return insert_root(s, x);
    }
    return 1;
}

static int domain_edge(Search *s, double good, double bad)
{
    int i;
    for (i = 0; i < 100; ++i) {
        double x = good + .5*(bad-good), y;
        if (x == good || x == bad) break;
        y = fx(s, x);
        if (y == 0) return insert_root(s, x);
        if (isfinite(y)) good = x;
        else bad = x;
    }
    return 1;
}

static int end_test(Search *s, double x, double y, double step, double near)
{
    double d, z;
    if (y == 0 || !isfinite(y) || !isfinite(near) || near == 0 || opposite(y, near))
        return 1;
    d = fmin(fabs(step), 16*DBL_EPSILON*fabs(x));
    z = fx(s, step > 0 ? x+d : x-d);
    if (d > 0 && isfinite(z) && isfinite(z-y) &&
        fabs(y) <= .5*fabs(z-y) && fabs(y) <= 1e-7*fabs(near))
        return insert_root(s, x);
    if (fabs(near) > fabs(y)) {
        if (step > 0) return valley(s, x, x+step, y, near);
        return valley(s, x+step, x, near, y);
    }
    return 1;
}

int solve(const Expr *f, double a, double b, double *roots, int cap, int *n, char *err)
{
    Search s;
    double x0, x1, y0, y1;
    int i, valid;
    err[0] = 0;
    if (!f || !roots || cap <= 0 || !n || !isfinite(a) || !isfinite(b) ||
        !(a < b) || !isfinite(b-a))
        return fail(err, "请输入有限的求根区间，且左端点必须小于右端点。");
    *n = 0;
    if (expr_vars(f) & ~1) return fail(err, "一元方程只能含变量 x。");
    s.f = f;
    s.roots = roots;
    s.scale = fmin(1, b-a);
    s.count = 0;
    s.cap = cap;
    s.err = err;
    x0 = x1 = a;
    y0 = y1 = fx(&s, a);
    valid = isfinite(y1) ? 1 : 0;
    if (y1 == 0 && !insert_root(&s, x1)) return 0;
    for (i = 1; i <= SEARCH_STEPS; ++i) {
        double x2 = i == SEARCH_STEPS ? b : a+(b-a)*((double)i/SEARCH_STEPS);
        double y2;
        if (x2 <= x1) continue;
        y2 = fx(&s, x2);
        if (isfinite(y2)) ++valid;
        if (isfinite(y1) && isfinite(y2)) {
            if (x1 == a && !end_test(&s, a, y1, x2-a, y2)) return 0;
            if (x2 == b && !end_test(&s, b, y2, x1-b, y1)) return 0;
            if (y1 == 0 && y2 == 0 && fx(&s, x1+.43717*(x2-x1)) == 0)
                return fail(err, "检测到连续零值，可能有无穷多解或发生数值下溢。");
            if (opposite(y1, y2) && !bracket(&s, x1, x2, y1, y2)) return 0;
            if (x0 < x1 && isfinite(y0) && y0 != 0 && y1 != 0 && y2 != 0 &&
                !opposite(y0, y1) && !opposite(y1, y2) &&
                fabs(y1) < fabs(y0) && fabs(y1) <= fabs(y2) &&
                !valley(&s, x0, x2, y0, y2)) return 0;
        } else if (isfinite(y1) && y1 != 0) {
            if (!domain_edge(&s, x1, x2)) return 0;
        } else if (isfinite(y2) && y2 != 0) {
            if (!domain_edge(&s, x2, x1)) return 0;
        }
        if (y2 == 0 && !insert_root(&s, x2)) return 0;
        x0 = x1; x1 = x2;
        y0 = y1; y1 = y2;
    }
    if (!valid) return fail(err, "区间内未采样到有限实数值，请检查公式和定义域。");
    *n = s.count;
    return 1;
}
