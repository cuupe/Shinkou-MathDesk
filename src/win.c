/* Shinkou MathDesk 3.0 — Minimalist Split-Column Workbench with Direct 2D WYSIWYG Formula Input
   & Complete Dual-Zone Scientific Keypad (5x5 Math/Func/Special/Prob + 4x5 Always-Visible Numpad). */
#include "ui.h"
#include "mathfmt.h"
#include "mathview.h"
#include "mathedit.h"
#include "matedit.h"
#include "statchart.h"
#include "matrix.h"
#include <windowsx.h>
#include <process.h>
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define WM_DONE      (WM_APP + 1)
#define TIMER_CHECK  1
#define TIMER_TOAST  2
#ifndef WM_DPICHANGED
#define WM_DPICHANGED 0x02E0
#endif

enum {
    ID_MATHEDIT = 200,
    ID_MATHVIEW,
    ID_GRAPH,
    ID_STATCHART,
    ID_RAW_OUT,
    ID_STEPS_BOX,
    ID_MATEDIT_A,
    ID_MATEDIT_B,
    ID_FIELD = 240
};

/* ==================== 6 Natural Domains -> 16 Tasks -> All 29 Engine Modes ==================== */

typedef struct { const char *name; int mode_id; } TaskVariant;
typedef struct { const char *name; int nvar; TaskVariant vars[5]; } TaskGroup;
typedef struct { const char *name; int ntasks; TaskGroup tasks[4]; } DomainDef;

static const DomainDef domains[6] = {
    { "计算", 3, {
        { "科学计算", 1, { { "常规求值与等式校验", EVAL } } },
        { "复数运算", 1, { { "复数与虚数表达式", M_CPLX } } },
        { "大数精密", 1, { { "万位大整数与高精度", M_BIG } } }
    }},
    { "微积分", 4, {
        { "不定积分", 3, {
            { "Risch 严格初等积分", RISCH },
            { "含特殊函数与级数",   ANTI },
            { "含参批量积分 (t)",   FAMILY }
        }},
        { "定积分", 5, {
            { "一重定积分",         INT1 },
            { "二重积分",           INT2 },
            { "三重积分",           INT3 },
            { "含参变限积分",       PARAM },
            { "复平面线段积分",     LINEINT }
        }},
        { "求导", 5, {
            { "高阶符号求导",       DIFF },
            { "混合偏导",           MIXED },
            { "隐函数求导",         IMPLICIT },
            { "数值偏导",           DVAL },
            { "复数高阶泰勒导数",   JET }
        }},
        { "多元向量", 3, {
            { "梯度与全微分",       GRAD },
            { "海森 / 拉普拉斯 / 泰勒", MULTI },
            { "散度 / 旋度 / 雅可比",   VECTOR }
        }}
    }},
    { "极限级数", 3, {
        { "求极限",   1, { { "函数单双侧与无穷极限", LIMIT } } },
        { "数列",     1, { { "通项与递推数列分析",   SEQ } } },
        { "无穷级数", 1, { { "数项级数求和与泰勒展开", SERIES } } }
    }},
    { "图像与方程", 2, {
        { "函数图像", 1, { { "多曲线交互绘图", PLOT } } },
        { "方程求解", 2, {
            { "区间实根搜索",       SOLVE },
            { "复数 / 实数牛顿求根",NEWTON }
        }}
    }},
    { "矩阵多项式", 2, {
        { "矩阵运算", 1, { { "矩阵代数与方程组", MATRIX } } },
        { "多项式",   1, { { "多项式运算与全复根", POLY } } }
    }},
    { "统计概率", 2, {
        { "描述统计", 1, { { "样本数据统计分析", STATS } } },
        { "概率分布", 1, { { "概率密度与分布函数", PROB } } }
    }}
};

/* ==================== Complete Dual-Zone Keypad (4x25 Math + 4x5 Numpad) ==================== */

typedef enum {
    KG_TEXT = 0,
    KG_FRAC,
    KG_SQ,
    KG_CUBE,
    KG_POW,
    KG_INV,
    KG_SQRT,
    KG_CBRT,
    KG_NROOT,
    KG_EXP,
    KG_POW10,
    KG_ABS,
    KG_PAREN,
    KG_SIN2,
    KG_COS2,
    KG_BACK
} KeyGlyph;

typedef enum {
    KS_NORMAL = 0,
    KS_NUM,    /* crisp white numeric digit key */
    KS_OP,     /* soft tinted arithmetic operator */
    KS_DANGER, /* subtle clear / backspace key */
    KS_CTA     /* primary teal calculate button */
} KeyStyle;

typedef struct {
    const char *label;
    const char *tip;
    MathTplKind tpl;
    const char *arg;
    KeyGlyph glyph;
    KeyStyle style;
} KeyDef;

static const char *const kp_tab_names[4] = { "基础", "三角", "特殊", "概率" };

/* 4 Tabs x 25 Keys (5x5 left math grid) — 100% of engine functions covered! */
static const KeyDef kp_math[4][25] = {
    /* Tab 0: 基础 */
    {
        { "a/b",  "插入上下分式 (快捷键: /)",          MTPL_FRAC,  NULL,   KG_FRAC,  KS_NORMAL },
        { "x2",   "平方 x² (自动回到基线)",            MTPL_SQ,    NULL,   KG_SQ,    KS_NORMAL },
        { "x3",   "立方 x³ (自动回到基线)",            MTPL_CUBE,  NULL,   KG_CUBE,  KS_NORMAL },
        { "xn",   "任意上标 xⁿ (快捷键: ^)",           MTPL_POW,   NULL,   KG_POW,   KS_NORMAL },
        { "sqrt", "平方根 √□ (快捷键: sqrt()",         MTPL_SQRT,  NULL,   KG_SQRT,  KS_NORMAL },

        { "cbrt", "立方根 ∛□ (快捷键: cbrt()",         MTPL_CBRT,  NULL,   KG_CBRT,  KS_NORMAL },
        { "nrt",  "n 次根 ⁿ√□ (快捷键: nroot+空格)",   MTPL_NROOT, NULL,   KG_NROOT, KS_NORMAL },
        { "ex",   "自然指数 eˣ (快捷键: exp()",        MTPL_EXP,   NULL,   KG_EXP,   KS_NORMAL },
        { "10x",  "十的幂 10ˣ",                        MTPL_POW10, NULL,   KG_POW10, KS_NORMAL },
        { "x-1",  "倒数幂 x⁻¹",                        MTPL_INV,   NULL,   KG_INV,   KS_NORMAL },

        { "ln",   "自然对数 ln(x)",                    MTPL_FUNC,  "ln",   KG_TEXT,  KS_NORMAL },
        { "log\xE2\x82\x81\xE2\x82\x80", "常用对数 log₁₀(x)", MTPL_FUNC, "log10", KG_TEXT, KS_NORMAL },
        { "log\xE2\x82\x82", "二进制对数 log₂(x)",     MTPL_FUNC,  "log2", KG_TEXT,  KS_NORMAL },
        { "|x|",  "绝对值 |x| (快捷键: |)",            MTPL_ABS,   NULL,   KG_ABS,   KS_NORMAL },
        { "( )",  "伸缩括号 ( ) (快捷键: ()",          MTPL_PAREN, NULL,   KG_PAREN, KS_NORMAL },

        { "sin",  "正弦 sin(x)",                       MTPL_FUNC,  "sin",  KG_TEXT,  KS_NORMAL },
        { "cos",  "余弦 cos(x)",                       MTPL_FUNC,  "cos",  KG_TEXT,  KS_NORMAL },
        { "tan",  "正切 tan(x)",                       MTPL_FUNC,  "tan",  KG_TEXT,  KS_NORMAL },
        { "atan", "反正切 arctan(x)",                  MTPL_FUNC,  "atan", KG_TEXT,  KS_NORMAL },
        { "n!",   "阶乘 !",                            MTPL_FACT,  NULL,   KG_TEXT,  KS_NORMAL },

        { "x",    "主变量 x",                          MTPL_TEXT,  "x",    KG_TEXT,  KS_NORMAL },
        { "y",    "变量 / 参数 y",                     MTPL_TEXT,  "y",    KG_TEXT,  KS_NORMAL },
        { "z",    "变量 / 复变量 z",                   MTPL_TEXT,  "z",    KG_TEXT,  KS_NORMAL },
        { "\xCF\x80", "圆周率 π (快捷键: pi)",         MTPL_PI,    NULL,   KG_TEXT,  KS_NORMAL },
        { "i",    "虚数单位 i",                        MTPL_TEXT,  "i",    KG_TEXT,  KS_NORMAL }
    },
    /* Tab 1: 三角与双曲 */
    {
        { "sin",  "正弦 sin(x)",                       MTPL_FUNC, "sin",  KG_TEXT, KS_NORMAL },
        { "cos",  "余弦 cos(x)",                       MTPL_FUNC, "cos",  KG_TEXT, KS_NORMAL },
        { "tan",  "正切 tan(x)",                       MTPL_FUNC, "tan",  KG_TEXT, KS_NORMAL },
        { "cot",  "余切 cot(x)",                       MTPL_FUNC, "cot",  KG_TEXT, KS_NORMAL },
        { "rad",  "角度转弧度 rad(θ)",                 MTPL_FUNC, "rad",  KG_TEXT, KS_NORMAL },

        { "asin", "反正弦 arcsin(x)",                  MTPL_FUNC, "asin", KG_TEXT, KS_NORMAL },
        { "acos", "反余弦 arccos(x)",                  MTPL_FUNC, "acos", KG_TEXT, KS_NORMAL },
        { "atan", "反正切 arctan(x)",                  MTPL_FUNC, "atan", KG_TEXT, KS_NORMAL },
        { "atan2","二元反正切 atan2(y,x)",             MTPL_FUNC, "atan2",KG_TEXT, KS_NORMAL },
        { "deg",  "弧度转角度 deg(x)",                 MTPL_FUNC, "deg",  KG_TEXT, KS_NORMAL },

        { "sinh", "双曲正弦 sinh(x)",                  MTPL_FUNC, "sinh", KG_TEXT, KS_NORMAL },
        { "cosh", "双曲余弦 cosh(x)",                  MTPL_FUNC, "cosh", KG_TEXT, KS_NORMAL },
        { "tanh", "双曲正切 tanh(x)",                  MTPL_FUNC, "tanh", KG_TEXT, KS_NORMAL },
        { "sin2", "正弦平方 sin²(x)",                  MTPL_FUNC_POW2, "sin", KG_SIN2, KS_NORMAL },
        { "cos2", "余弦平方 cos²(x)",                  MTPL_FUNC_POW2, "cos", KG_COS2, KS_NORMAL },

        { "e",    "自然常数 e",                        MTPL_TEXT, "e",    KG_TEXT, KS_NORMAL },
        { "\xCF\x84", "圆周常数 τ = 2π",               MTPL_TEXT, "tau",  KG_TEXT, KS_NORMAL },
        { "\xE2\x88\x9E", "无穷大 ∞",                  MTPL_TEXT, "inf",  KG_TEXT, KS_NORMAL },
        { "t",    "参数变量 t",                        MTPL_TEXT, "t",    KG_TEXT, KS_NORMAL },
        { "%",    "浮点取余 %",                        MTPL_TEXT, "%",    KG_TEXT, KS_NORMAL },

        { ",",    "多参函数逗号分隔符",                MTPL_TEXT, ",",    KG_TEXT, KS_NORMAL },
        { "|x|",  "绝对值 |x|",                        MTPL_ABS,  NULL,   KG_ABS,  KS_NORMAL },
        { "( )",  "括号 ( )",                          MTPL_PAREN,NULL,   KG_PAREN,KS_NORMAL },
        { "x",    "变量 x",                            MTPL_TEXT, "x",    KG_TEXT, KS_NORMAL },
        { "y",    "变量 y",                            MTPL_TEXT, "y",    KG_TEXT, KS_NORMAL }
    },
    /* Tab 2: 特殊函数与速填 */
    {
        { "erf",  "误差函数 erf(x)",                   MTPL_FUNC, "erf",  KG_TEXT, KS_NORMAL },
        { "erfc", "互补误差函数 erfc(x)",              MTPL_FUNC, "erfc", KG_TEXT, KS_NORMAL },
        { "erfi", "虚误差函数 erfi(x)",                MTPL_FUNC, "erfi", KG_TEXT, KS_NORMAL },
        { "Ei",   "指数积分 Ei(x)",                    MTPL_FUNC, "ei",   KG_TEXT, KS_NORMAL },
        { "Si",   "正弦积分 Si(x)",                    MTPL_FUNC, "si",   KG_TEXT, KS_NORMAL },

        { "Ci",   "余弦积分 Ci(x)",                    MTPL_FUNC, "ci",   KG_TEXT, KS_NORMAL },
        { "Li\xE2\x82\x82", "双对数 Li₂(x)",           MTPL_FUNC, "li2",  KG_TEXT, KS_NORMAL },
        { "Ti\xE2\x82\x82", "反正切积分 Ti₂(x)",       MTPL_FUNC, "ti2",  KG_TEXT, KS_NORMAL },
        { "Cl\xE2\x82\x82", "克劳森函数 Cl₂(x)",       MTPL_FUNC, "cl2",  KG_TEXT, KS_NORMAL },
        { "S(x)", "菲涅耳正弦积分 S(x)",               MTPL_FUNC, "fresnels", KG_TEXT, KS_NORMAL },

        { "C(x)", "菲涅耳余弦积分 C(x)",               MTPL_FUNC, "fresnelc", KG_TEXT, KS_NORMAL },
        { "floor","向下取整 floor(x)",                 MTPL_FUNC, "floor",KG_TEXT, KS_NORMAL },
        { "ceil", "向上取整 ceil(x)",                  MTPL_FUNC, "ceil", KG_TEXT, KS_NORMAL },
        { "round","四舍五入 round(x)",                 MTPL_FUNC, "round",KG_TEXT, KS_NORMAL },
        { "sign", "符号函数 sign(x)",                  MTPL_FUNC, "sign", KG_TEXT, KS_NORMAL },

        { "min",  "最小值 min(a,b)",                   MTPL_FUNC, "min",  KG_TEXT, KS_NORMAL },
        { "max",  "最大值 max(a,b)",                   MTPL_FUNC, "max",  KG_TEXT, KS_NORMAL },
        { "hypot","欧几里得斜边 hypot(a,b)",           MTPL_FUNC, "hypot",KG_TEXT, KS_NORMAL },
        { "pow",  "幂函数 pow(a,b)",                   MTPL_FUNC, "pow",  KG_TEXT, KS_NORMAL },
        { ",",    "参数分隔逗号",                      MTPL_TEXT, ",",    KG_TEXT, KS_NORMAL },

        { "1/(1+x\xC2\xB2)", "插入 2D 分式 1/(1+x²)",  MTPL_EXPR, "1/(1+x^2)",     KG_TEXT, KS_NORMAL },
        { "e^(x\xC2\xB2)",   "插入高斯指数 e^(x²)",    MTPL_EXPR, "exp(x^2)",      KG_TEXT, KS_NORMAL },
        { "\xE2\x88\x9A(x\xC2\xB2+1)","插入 √(x²+1)",  MTPL_EXPR, "sqrt(x^2+1)",   KG_TEXT, KS_NORMAL },
        { "x\xCB\xA3",       "插入幂指 xˣ",            MTPL_EXPR, "x^x",           KG_TEXT, KS_NORMAL },
        { "1/\xE2\x88\x9A",  "插入椭圆被积式 1/√(x³+1)",MTPL_EXPR,"1/sqrt(x^3+1)", KG_TEXT, KS_NORMAL }
    },
    /* Tab 3: 概率与组合 */
    {
        { "comb",   "组合数 comb(n,k)",                MTPL_FUNC, "comb",     KG_TEXT, KS_NORMAL },
        { "perm",   "排列数 perm(n,k)",                MTPL_FUNC, "perm",     KG_TEXT, KS_NORMAL },
        { "n!",     "阶乘 !",                          MTPL_FACT, NULL,       KG_TEXT, KS_NORMAL },
        { "phi",    "标准正态分布 Φ(x)",               MTPL_FUNC, "phi",      KG_TEXT, KS_NORMAL },
        { "inv\xCE\xA6", "标准正态分位 invphi(p)",     MTPL_FUNC, "invphi",   KG_TEXT, KS_NORMAL },

        { "N pdf",  "正态密度 normpdf(x,μ,σ)",         MTPL_FUNC, "normpdf",  KG_TEXT, KS_NORMAL },
        { "N cdf",  "正态分布 normcdf(x,μ,σ)",         MTPL_FUNC, "normcdf",  KG_TEXT, KS_NORMAL },
        { "N inv",  "正态分位 norminv(p,μ,σ)",         MTPL_FUNC, "norminv",  KG_TEXT, KS_NORMAL },
        { "tcdf",   "t 分布 tcdf(x,ν)",                MTPL_FUNC, "tcdf",     KG_TEXT, KS_NORMAL },
        { "\xCF\x87\xC2\xB2", "卡方分布 chi2cdf(x,ν)", MTPL_FUNC, "chi2cdf",  KG_TEXT, KS_NORMAL },

        { "binom",  "二项分布点概率 binom(n,k,p)",     MTPL_FUNC, "binom",    KG_TEXT, KS_NORMAL },
        { "B cdf",  "二项累积分布 binomcdf(n,k,p)",    MTPL_FUNC, "binomcdf", KG_TEXT, KS_NORMAL },
        { "pois",   "泊松分布点概率 poisson(λ,k)",     MTPL_FUNC, "poisson",  KG_TEXT, KS_NORMAL },
        { "P cdf",  "泊松累积分布 poissoncdf(λ,k)",    MTPL_FUNC, "poissoncdf",KG_TEXT,KS_NORMAL },
        { "E pdf",  "指数分布密度 expdf(x,λ)",         MTPL_FUNC, "expdf",    KG_TEXT, KS_NORMAL },

        { "E cdf",  "指数分布累积 expcdf(x,λ)",        MTPL_FUNC, "expcdf",   KG_TEXT, KS_NORMAL },
        { "x",      "变量 x",                          MTPL_TEXT, "x",        KG_TEXT, KS_NORMAL },
        { ",",      "参数分隔逗号",                    MTPL_TEXT, ",",        KG_TEXT, KS_NORMAL },
        { "( )",    "括号 ( )",                        MTPL_PAREN,NULL,       KG_PAREN,KS_NORMAL },
        { "a/b",    "分数",                            MTPL_FRAC, NULL,       KG_FRAC, KS_NORMAL },

        { "0.5",    "插入 0.5",                        MTPL_TEXT, "0.5",      KG_TEXT, KS_NORMAL },
        { "0.95",   "插入 0.95",                       MTPL_TEXT, "0.95",     KG_TEXT, KS_NORMAL },
        { "0.975",  "插入 0.975",                      MTPL_TEXT, "0.975",    KG_TEXT, KS_NORMAL },
        { "1.96",   "插入双侧95%临界值 1.96",          MTPL_TEXT, "1.96",     KG_TEXT, KS_NORMAL },
        { "\xE2\x88\x9E", "无穷大 ∞",                  MTPL_TEXT, "inf",      KG_TEXT, KS_NORMAL }
    }
};

/* Always-visible Right 4x5 Number Pad + Arithmetic + Actions (19 keys; Calculate spans 2 cols!) */
static const KeyDef kp_num[19] = {
    /* Row 0 */
    { "7", "数字 7", MTPL_TEXT, "7", KG_TEXT, KS_NUM },
    { "8", "数字 8", MTPL_TEXT, "8", KG_TEXT, KS_NUM },
    { "9", "数字 9", MTPL_TEXT, "9", KG_TEXT, KS_NUM },
    { "\xC3\xB7", "建立上下分式 (快捷键: /)", MTPL_FRAC, NULL, KG_TEXT, KS_OP },
    /* Row 1 */
    { "4", "数字 4", MTPL_TEXT, "4", KG_TEXT, KS_NUM },
    { "5", "数字 5", MTPL_TEXT, "5", KG_TEXT, KS_NUM },
    { "6", "数字 6", MTPL_TEXT, "6", KG_TEXT, KS_NUM },
    { "\xC3\x97", "乘号 · (快捷键: *)", MTPL_TEXT, "*", KG_TEXT, KS_OP },
    /* Row 2 */
    { "1", "数字 1", MTPL_TEXT, "1", KG_TEXT, KS_NUM },
    { "2", "数字 2", MTPL_TEXT, "2", KG_TEXT, KS_NUM },
    { "3", "数字 3", MTPL_TEXT, "3", KG_TEXT, KS_NUM },
    { "\xE2\x88\x92", "减号 − (快捷键: -)", MTPL_TEXT, "-", KG_TEXT, KS_OP },
    /* Row 3 */
    { "0", "数字 0", MTPL_TEXT, "0", KG_TEXT, KS_NUM },
    { ".", "小数点 .", MTPL_TEXT, ".", KG_TEXT, KS_NUM },
    { "=", "等号 = (方程或数值核验)", MTPL_TEXT, "=", KG_TEXT, KS_OP },
    { "+", "加号 + (快捷键: +)", MTPL_TEXT, "+", KG_TEXT, KS_OP },
    /* Row 4: AC, Backspace, Calculate (2 cols) */
    { "AC",  "清空当前公式 (可 Ctrl+Z 撤销)", MTPL_TEXT, NULL, KG_TEXT, KS_DANGER },
    { "DEL", "退格删除", MTPL_BACKSPACE, NULL, KG_BACK, KS_DANGER },
    { "计 算  ↵", "立即计算 (Enter 或 F5)", MTPL_TEXT, NULL, KG_TEXT, KS_CTA }
};

/* Matrix & Stats quick presets */
typedef struct { const char *label; const char *tip; const char *a0; const char *a1; int force_op; } QuickPreset;
static const QuickPreset mat_presets[4] = {
    { "2\xC3\x97" "2 示例",   "填入 2×2 经典矩阵",         "2 1\n5 3",                     "1 4\n2 1",             -1 },
    { "3\xC3\x97" "3 可逆",   "填入 3×3 可逆方阵",         "4 1 2\n1 3 0\n2 0 5",          "1 0 2\n0 3 1\n2 1 0",  -1 },
    { "方程 AX=b",            "载入经典三元线性方程组",    "2 1 -1\n-3 -1 2\n-2 1 2",      "8\n-11\n-3",            8 },
    { "复数矩阵",             "载入复数矩阵并求共轭转置",  "1+2i 3-i\n4i 2-5i",            NULL,                    9 }
};
static const QuickPreset stat_presets[4] = {
    { "\xE8\xAF\xBE\xE5\xA0\x82\xE6\x88\x90\xE7\xBB\xA9", "10 \xE4\xBA\xBA\xE8\xBF\x91\xE4\xBC\xBC\xE6\xAD\xA3\xE6\x80\x81\xE6\xA0\xB7\xE6\x9C\xAC", "72, 78, 81, 84, 86, 88, 91, 93, 95, 98", NULL, -1 },
    { "\xE9\x87\x8D\xE5\x8A\x9B\xE6\xB5\x8B\xE9\x87\x8F", "7 \xE6\xAC\xA1\xE7\xB2\xBE\xE5\xAF\x86\xE5\xAE\x9E\xE9\xAA\x8C\xE6\xB5\x8B\xE9\x87\x8F", "9.81, 9.79, 9.83, 9.80, 9.82, 9.78, 9.81", NULL, -1 },
    { "\xE5\x88\x86\xE6\x95\xB0\xE6\xA0\xB7\xE6\x9C\xAC", "\xE7\xB2\xBE\xE7\xA1\xAE\xE6\x9C\x89\xE7\x90\x86\xE6\x95\xB0\xE5\x88\x86\xE6\x9E\x90", "1/2, 2/3, 3/4, 5/6, 1, 7/6, 4/3", NULL, -1 },
    { "\xE5\x8F\xB3\xE5\x81\x8F\xE5\x88\x86\xE5\xB8\x83", "\xE5\x81\x8F\xE6\x80\x81\xE4\xB8\x8E\xE7\xA6\xBB\xE7\xBE\xA4\xE6\xA3\x80\xE9\xAA\x8C", "12, 14, 15, 16, 18, 21, 25, 38, 62", NULL, -1 }
};

typedef struct { const char *name; const char *expr; const char *xval; const char *tip; } ProbDistPreset;
static const ProbDistPreset prob_dists[6] = {
    { "\xE6\xAD\xA3\xE6\x80\x81 N",       "normcdf(x,0,1)",          "1.96",  "\xE6\xA0\x87\xE5\x87\x86\xE6\xAD\xA3\xE6\x80\x81\xE7\xB4\xAF\xE7\xA7\xAF\xE5\x88\x86\xE5\xB8\x83 \xCE\xA6(1.96)" },
    { "\xE4\xBA\x8C\xE9\xA1\xB9 B",       "binom(10,3,1/2)",         "0",     "\xE4\xBA\x8C\xE9\xA1\xB9\xE5\x88\x86\xE5\xB8\x83\xE7\xB2\xBE\xE7\xA1\xAE\xE5\x88\x86\xE6\x95\xB0\xE6\xA6\x82\xE7\x8E\x87 B(10, 1/2), k=3" },
    { "\xE6\xB3\x8A\xE6\x9D\xBE Pois",    "poisson(2,3)",            "0",     "\xE6\xB3\x8A\xE6\x9D\xBE\xE5\x88\x86\xE5\xB8\x83\xE7\x82\xB9\xE6\xA6\x82\xE7\x8E\x87 \xCE\xBB=2, k=3" },
    { "\xE6\x8C\x87\xE6\x95\xB0 Exp",     "expdf(x,1/2)",            "2",     "\xE6\x8C\x87\xE6\x95\xB0\xE5\x88\x86\xE5\xB8\x83\xE5\xAF\x86\xE5\xBA\xA6\xE5\x87\xBD\xE6\x95\xB0 f(x), \xCE\xBB=1/2" },
    { "t / \xCF\x87\xC2\xB2",             "tcdf(x,10)",              "2.228", "\xE8\x87\xAA\xE7\x94\xB1\xE5\xBA\xA6 \xCE\xBD=10 \xE7\x9A\x84 t \xE5\x88\x86\xE5\xB8\x83\xE7\xB4\xAF\xE7\xA7\xAF\xE6\xA6\x82\xE7\x8E\x87" },
    { "\xE7\xBB\x84\xE5\x90\x88 C/A",     "comb(10,3)/comb(20,3)",   "0",     "\xE5\x8F\xA4\xE5\x85\xB8\xE6\xA6\x82\xE5\x9E\x8B\xE7\xBB\x84\xE5\x90\x88\xE7\xB2\xBE\xE7\xA1\xAE\xE5\x88\x86\xE6\x95\xB0\xE6\xA6\x82\xE7\x8E\x87" }
};

/* Compact 2x5 pill labels for all 10 Matrix operations */
static const char *const mat_op_short[10] = {
    "A \xC3\x97 B", "A + B", "A \xE2\x88\x92 B", "A\xE2\x81\xBB\xC2\xB9", "det(A)",
    "rank",         "A\xE1\xB5\x80", "rref",     "AX = B",                 "A\xE1\xB4\xB4"
};

static const int digits_choices[] = {0, 16, 30, 50, 80, 100, 200, 500, 1000, 5000, 10000};

/* ==================== Interactive Hit Targets ==================== */

typedef enum {
    HIT_NONE = 0,
    HIT_DOMAIN,      /* top bar 5 domain tabs */
    HIT_EXAMPLES,    /* top bar examples menu */
    HIT_HISTORY,     /* top bar history menu */
    HIT_THEME,       /* top bar theme icon */
    HIT_HELP,        /* top bar help icon */
    HIT_TASK,        /* left panel task pills */
    HIT_VARIANT,     /* inline variant dropdown */
    HIT_OP_PILL,     /* inline op pill (x/y/z) */
    HIT_OP_MENU,     /* inline op dropdown */
    HIT_PREC,        /* inline precision pill */
    HIT_KP_TAB,      /* keypad math tab 0..3 */
    HIT_NAV,         /* arrow pad 0=L 1=U 2=D 3=R */
    HIT_UNDO,        /* undo */
    HIT_REDO,        /* redo */
    HIT_KP_MATH,     /* left 5x5 math key 0..24 */
    HIT_KP_NUM,      /* right 4x5 numpad key 0..18 */
    HIT_RUN,         /* plain-mode calculate button */
    HIT_CLEAR,       /* plain-mode clear button */
    HIT_MAT_SWAP,    /* swap matrix A and B */
    HIT_STAT_SORT,   /* sort stats sample ascending */
    HIT_PROB_DIST,   /* quick probability distribution preset 0..5 */
    HIT_PRESET,      /* matrix / stats quick preset */
    HIT_EXACT_TOGGLE,/* result header Exact | Approx toggle */
    HIT_RES_TAB,     /* right panel segmented tab: 0=结果, 1=步骤, 2=源码 */
    HIT_COPY_MENU,   /* right panel Copy ▾ menu */
    HIT_MV_ZOOM_OUT,
    HIT_MV_ZOOM_IN,
    HIT_EXPAND_RES,
    HIT_GRAPH_ACT
} HitKind;

typedef struct {
    RECT r;
    HitKind kind;
    int idx;
    char label[72];
    char tip[96];
    int active;
    int primary;
    int disabled;
    KeyStyle kstyle;
    KeyGlyph kglyph;
} HotItem;

#define MAX_HOT 128
static HotItem hot[MAX_HOT];
static int nhot = 0;
static int hover_hot = -1;
static int down_hot = -1;

/* ==================== Recent Calculation History ==================== */
#define MAX_HIST 12
typedef struct { int mode, op; char expr[EXPRLEN]; char display[128]; } HistItem;
static HistItem history[MAX_HIST];
static int nhist = 0;

static void push_history(int m, int o, const char *expr0) {
    if (!expr0 || !expr0[0] || strlen(expr0) > 260) return;
    for (int i = 0; i < nhist; i++) {
        if (history[i].mode == m && history[i].op == o && strcmp(history[i].expr, expr0) == 0) {
            if (i == 0) return;
            HistItem tmp = history[i];
            memmove(&history[1], &history[0], (size_t)i * sizeof(HistItem));
            history[0] = tmp;
            return;
        }
    }
    int mv = nhist < MAX_HIST ? nhist : MAX_HIST - 1;
    if (mv > 0) memmove(&history[1], &history[0], (size_t)mv * sizeof(HistItem));
    if (nhist < MAX_HIST) nhist++;
    history[0].mode = m;
    history[0].op = o;
    snprintf(history[0].expr, sizeof history[0].expr, "%s", expr0);

    char pretty[96] = {0};
    MTree mt; mtree_init(&mt);
    int ok = (m != MATRIX && m != STATS) && mtree_parse(&mt, expr0) && mtree_to_unicode(&mt, 0, pretty, sizeof pretty);
    mtree_free(&mt);
    const char *src = (ok && pretty[0]) ? pretty : expr0;
    snprintf(history[0].display, sizeof history[0].display, "[%s]  %.*s", modes[m].title, 80, src);
}

/* ==================== Global State ==================== */
static HINSTANCE app;
static HWND mainwin, med, mview, steps_view, graph, statchart, raw_out;
static HWND inputs[NARGS];
static HWND multi_in[2];
static HWND mat_in[2];
static RECT edit_frames[NARGS];
static RECT field_labs[NARGS];
static HBRUSH surf_br, soft_br;

HFONT normal, smallfont, heading, mono;
static HFONT brand_f, tab_f, pill_f, key_f, key_num_f, key_sub_f, sec_f, tiny_f;
static int dpi = 96;
static int W, H;

static int cur_domain = 1;
static int cur_task   = 0;
static int cur_var    = 0;
static int mode = RISCH;
static int op = 0;
static int precision_idx = 0;
static int res_tab = 0;
static int show_approx = 0;
static int prob_dist_sel = 0;
static int fullscreen_res = 0;
static int kp_tab = 0;

static int changing = 0;
static int working = 0;
static int invalid = 0;
static int dirty = 0;
static int accelerated = -1;
static unsigned revision = 0;

static Answer *answer = NULL;
static char *saved[MODES][NARGS];
static int saved_ops[MODES];
static char status_msg[ERRLEN + 128];
static char toast_msg[128];
static char last_val_sig[2048];
static char res_badge_text[128];
static int res_badge_kind = 0;

static RECT rc_topbar, rc_domain_track, rc_left, rc_right, rc_footer;
static RECT rc_res_card, rc_res_tabs_track, rc_exact_track, rc_graph_card;
static int graph_visible = 0;
static int statchart_visible = 0;
static int stat_tip_y = 0;
static int kp_header_y = 0;
static int kp_divider_x = 0, kp_grid_top = 0, kp_grid_bot = 0;

static HDC mbuf_dc = NULL;
static HBITMAP mbuf_bm = NULL;
static HGDIOBJ mbuf_old = NULL;
static int mbuf_w = 0, mbuf_h = 0;

/* ==================== Scaling, Fonts & Brushes ==================== */

static int S(int px) { return MulDiv(px, dpi, 96); }

static void free_main_backbuf(void) {
    if (mbuf_dc) {
        SelectObject(mbuf_dc, mbuf_old);
        DeleteObject(mbuf_bm);
        DeleteDC(mbuf_dc);
        mbuf_dc = NULL; mbuf_bm = NULL; mbuf_old = NULL;
        mbuf_w = 0; mbuf_h = 0;
    }
}

static HDC ensure_main_backbuf(HDC dc) {
    if (mbuf_dc && mbuf_w == W && mbuf_h == H) return mbuf_dc;
    free_main_backbuf();
    mbuf_dc = CreateCompatibleDC(dc);
    mbuf_bm = CreateCompatibleBitmap(dc, W, H);
    if (!mbuf_dc || !mbuf_bm) { free_main_backbuf(); return NULL; }
    mbuf_old = SelectObject(mbuf_dc, mbuf_bm);
    mbuf_w = W; mbuf_h = H;
    return mbuf_dc;
}

static HFONT make_font(const wchar_t *face, int px, int weight, int italic) {
    return CreateFontW(-S(px), 0, 0, 0, weight, italic ? TRUE : FALSE, FALSE, FALSE,
                       DEFAULT_CHARSET, OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS,
                       CLEARTYPE_QUALITY, DEFAULT_PITCH | FF_DONTCARE, face);
}

static void rebuild_fonts(void) {
    HFONT *all[] = {&normal, &smallfont, &heading, &mono, &brand_f, &tab_f, &pill_f, &key_f, &key_num_f, &key_sub_f, &sec_f, &tiny_f};
    for (size_t i = 0; i < sizeof all / sizeof *all; i++) {
        if (*all[i]) { DeleteObject(*all[i]); *all[i] = NULL; }
    }
    normal    = make_font(L"Microsoft YaHei UI", 14, FW_NORMAL, 0);
    smallfont = make_font(L"Microsoft YaHei UI", 12, FW_NORMAL, 0);
    tiny_f    = make_font(L"Microsoft YaHei UI", 11, FW_NORMAL, 0);
    heading   = make_font(L"Microsoft YaHei UI", 15, FW_SEMIBOLD, 0);
    sec_f     = make_font(L"Microsoft YaHei UI", 14, FW_SEMIBOLD, 0);
    brand_f   = make_font(L"Microsoft YaHei UI", 16, FW_BOLD, 0);
    tab_f     = make_font(L"Microsoft YaHei UI", 13, FW_SEMIBOLD, 0);
    pill_f    = make_font(L"Microsoft YaHei UI", 12, FW_SEMIBOLD, 0);
    key_f     = make_font(L"Cambria",            14, FW_NORMAL, 0);
    key_num_f = make_font(L"Microsoft YaHei UI", 15, FW_SEMIBOLD, 0);
    key_sub_f = make_font(L"Cambria",            10, FW_SEMIBOLD, 0);
    mono      = make_font(L"Consolas",           14, FW_NORMAL, 0);
}

static void rebuild_theme_brushes(void) {
    if (surf_br) DeleteObject(surf_br);
    if (soft_br) DeleteObject(soft_br);
    surf_br = CreateSolidBrush(ST_SURFACE);
    soft_br = CreateSolidBrush(ST_CARD_SOFT);
}

void fill(HDC dc, int x, int y, int w, int h, COLORREF color) {
    RECT r = {x, y, x + w, y + h};
    HBRUSH b = CreateSolidBrush(color);
    FillRect(dc, &r, b);
    DeleteObject(b);
}

void label(HDC dc, int x, int y, int w, int h, const char *s, HFONT f, COLORREF color, UINT style) {
    uid_text(dc, x, y, w, h, s, f, color, style | DT_VCENTER | (style & DT_WORDBREAK ? 0 : DT_SINGLELINE));
}

static int use_mathedit(int m) {
    return m != MATRIX && m != STATS;
}

/* Returns 1 or 2 if field i is edited DIRECTLY on the 2D formula (bounds / deriv order / limit pt / sum n0)! */
static int field_in_editor(int m, int i) {
    if (m == INT1 || m == PARAM || m == LINEINT) {
        if (i == 1) return 1;
        if (i == 2) return 2;
    }
    if (m == DIFF && i == 1) return 1;
    if (m == LIMIT && i == 1) return 1;
    if (m == SERIES && op == 0 && i == 1) return 1;
    return 0;
}

static const char *field_label(int i) {
    if (mode == SEQ) {
        if (i == 1) return op == 0 ? "起始项 n₀" : "初值 a₁";
        if (i == 2) return op == 2 ? "初值 a₂" : "展示项数";
    }
    if (mode == SERIES && op == 1) {
        if (i == 1) return "展开中心 x₀";
        if (i == 2) return "展开阶数 N (1–12)";
    }
    return modes[mode].labels[i];
}

static const KeyDef *get_math_key(int tab, int idx) {
    static const KeyDef k_n   = { "n", "序号变量 n", MTPL_TEXT, "n", KG_TEXT, KS_NORMAL };
    static const KeyDef k_x   = { "x", "变量 x", MTPL_TEXT, "x", KG_TEXT, KS_NORMAL };
    static const KeyDef k_inf = { "\xE2\x88\x9E", "无穷大 ∞（极限 / 级数）", MTPL_TEXT, "inf", KG_TEXT, KS_NORMAL };
    if (tab == 0) {
        if (mode == LIMIT && idx == 22) return &k_inf;
        if ((mode == SEQ && op == 0) || (mode == SERIES && op == 0)) {
            if (idx == 20) return &k_n;
            if (idx == 21) return &k_x;
            if (idx == 22) return &k_inf;
        }
        if (mode == SEQ && op >= 1 && idx == 22) return &k_n;
    }
    return &kp_math[tab][idx];
}

static int selected_digits(void) {
    int p = precision_mode(mode);
    if (!p) return 0;
    if (p == 2 && !precision_idx) return 50;
    return digits_choices[precision_idx];
}

static int field_used(int i) {
    if (!modes[mode].labels[i]) return 0;
    if (mode >= INT1 && mode <= INT3 && i == 3 + 2 * (mode - INT1) && selected_digits()) return 0;
    if (mode == MULTI && i >= 4) return op == 2;
    if (mode == VECTOR && i == 2) return op != 3;
    if (mode == MATRIX && i == 1) return op < 3 || op == 8;
    if (mode == POLY && i == 1) return op >= 2;
    if (mode == POLY && i == 2) return op == 0;
    if (mode == SERIES && i == 2) return op == 1;
    return 1;
}

static int op_count(int m) {
    int c = 0;
    while (c < 11 && modes[m].ops[c]) c++;
    return c;
}

static void find_mode_location(int mid, int *d_out, int *t_out, int *v_out) {
    for (int d = 0; d < 6; d++) {
        for (int t = 0; t < domains[d].ntasks; t++) {
            for (int v = 0; v < domains[d].tasks[t].nvar; v++) {
                if (domains[d].tasks[t].vars[v].mode_id == mid) {
                    *d_out = d; *t_out = t; *v_out = v;
                    return;
                }
            }
        }
    }
}

static HWND field_hwnd(int i) {
    if (!use_mathedit(mode) && i >= 0 && i < 2 && multi_in[i]) return multi_in[i];
    return inputs[i];
}

static void set_edit_text(HWND win, const char *s) {
    wchar_t *w = uid_to_wide(s ? s : "", 1);
    if (w) { SetWindowTextW(win, w); free(w); }
}

static char *read_edit_text(HWND win) {
    int n = GetWindowTextLengthW(win) + 1;
    wchar_t *w = calloc((size_t)n, sizeof *w);
    char *s = malloc((size_t)n * 4 + 8);
    if (!w || !s) { free(w); free(s); return NULL; }
    GetWindowTextW(win, w, n);
    WideCharToMultiByte(CP_UTF8, 0, w, -1, s, n * 4 + 8, NULL, NULL);
    free(w);
    return s;
}

static char *read_field_value(int i) {
    if (use_mathedit(mode)) {
        if (i == 0) {
            char *buf = calloc(1, 4096);
            if (buf) mathedit_get_expr(med, buf, 4096);
            return buf;
        }
        int aux = field_in_editor(mode, i);
        if (aux > 0) {
            char *buf = calloc(1, 512);
            if (buf) mathedit_get_aux(med, aux, buf, 512);
            return buf;
        }
    }
    if (mode == MATRIX && i >= 0 && i < 2 && mat_in[i]) {
        char *buf = calloc(1, 16384);
        if (buf) matedit_get_text(mat_in[i], buf, 16384);
        return buf;
    }
    return read_edit_text(field_hwnd(i));
}

static void write_field_value(int i, const char *val) {
    if (use_mathedit(mode)) {
        if (i == 0) { mathedit_set_expr(med, val ? val : ""); return; }
        int aux = field_in_editor(mode, i);
        if (aux > 0) { mathedit_set_aux(med, aux, val ? val : ""); return; }
    }
    if (mode == MATRIX && i >= 0 && i < 2 && mat_in[i]) {
        matedit_set_text(mat_in[i], val ? val : "");
        return;
    }
    if (inputs[i]) set_edit_text(inputs[i], val ? val : "");
    if (i >= 0 && i < 2 && multi_in[i]) {
        set_edit_text(multi_in[i], val ? val : "");
    }
}

static void sync_editor_frame(void) {
    if (!med || !use_mathedit(mode)) return;
    const char *vname = (op == 1) ? "y" : (op == 2) ? "z" : "x";
    if (mode == RISCH || mode == ANTI || mode == FAMILY) {
        mathedit_set_frame(med, MFRM_INDEF_INT, vname);
    } else if (mode == INT1 || mode == PARAM || mode == LINEINT) {
        mathedit_set_frame(med, MFRM_DEF_INT, mode == INT1 ? "x" : vname);
    } else if (mode == DIFF) {
        mathedit_set_frame(med, MFRM_DERIV, vname);
    } else if (mode == LIMIT) {
        mathedit_set_frame(med, MFRM_LIMIT, op == 1 ? "x+" : (op == 2 ? "x-" : "x"));
    } else if (mode == SERIES && op == 0) {
        mathedit_set_frame(med, MFRM_SUM, "n");
    } else if (mode == SERIES && op == 1) {
        mathedit_set_frame(med, MFRM_PREFIX, "f(x) =");
    } else if (mode == SEQ) {
        mathedit_set_frame(med, MFRM_PREFIX, "a\xE2\x82\x99 =");
    } else if (mode == PLOT) {
        mathedit_set_frame(med, MFRM_PREFIX, "f(x) =");
    } else if (mode == POLY) {
        mathedit_set_frame(med, MFRM_PREFIX, "P(x) =");
    } else if (mode == M_CPLX) {
        mathedit_set_frame(med, MFRM_PREFIX, "f(z) =");
    } else {
        mathedit_set_frame(med, MFRM_NONE, "");
    }
}

/* ==================== Async Calculation Worker ==================== */

typedef struct {
    Request r;
    Answer *a;
    int validate, ok, digits;
    unsigned serial;
    char *text[NARGS];
} Job;

static void release_job(Job *j) {
    for (int i = 0; i < NARGS; i++) free(j->text[i]);
    discard(j->a);
    free(j);
}

static unsigned __stdcall worker_thread(void *arg) {
    Job *j = (Job *)arg;
    j->ok = calculate_digits(&j->r, j->a, j->validate, j->digits);
    if (!PostMessageW(mainwin, WM_DONE, 0, (LPARAM)j)) release_job(j);
    return 0;
}

static void do_work(int validate) {
    KillTimer(mainwin, TIMER_CHECK);
    if (validate && (working || selected_digits())) return;
    Job *j = calloc(1, sizeof *j);
    if (!j) return;
    j->a = calloc(1, sizeof *j->a);
    if (!j->a) { free(j); return; }
    j->r.mode = mode;
    j->r.op = op;
    j->validate = validate;
    j->digits = selected_digits();
    j->serial = ++revision;

    char sig[2048];
    int slen = snprintf(sig, sizeof sig, "%d:%d:", mode, op);
    for (int i = 0; i < NARGS; i++) {
        if (field_used(i)) {
            j->text[i] = read_field_value(i);
            j->r.a[i] = j->text[i];
            if (!j->text[i]) { release_job(j); return; }
            if (slen < (int)sizeof sig - 2) {
                slen += snprintf(sig + slen, sizeof sig - (size_t)slen, "|%s", j->text[i]);
            }
        }
    }

    if (validate) {
        if (use_mathedit(mode) && mathedit_has_autocomplete(med)) {
            invalid = 0;
            mathedit_set_error_state(med, 0);
            strcpy(status_msg, "按 Tab 一键补全函数，或继续输入公式…");
            release_job(j);
            InvalidateRect(mainwin, &rc_footer, FALSE);
            return;
        }
        if (strcmp(sig, last_val_sig) == 0) { release_job(j); return; }
        snprintf(last_val_sig, sizeof last_val_sig, "%s", sig);
        int ok = calculate(&j->r, j->a, 1);
        invalid = !ok;
        mathedit_set_error_state(med, 0); /* calm editing: never flash red border mid-typing */
        strcpy(status_msg, ok ? "公式有效 · 按回车、F5 或点击「计算」运行" : j->a->err);
        release_job(j);
        InvalidateRect(mainwin, &rc_footer, FALSE);
        return;
    }

    snprintf(last_val_sig, sizeof last_val_sig, "%s", sig);
    uintptr_t handle = _beginthreadex(NULL, 16u * 1024u * 1024u, worker_thread, j, 0, NULL);
    if (!handle) {
        release_job(j);
        strcpy(status_msg, "无法启动计算线程。");
        invalid = 1;
        mathedit_set_error_state(med, 1);
    } else {
        CloseHandle((HANDLE)handle);
        working = 1;
        invalid = 0;
        mathedit_set_error_state(med, 0);
        strcpy(status_msg, "正在运行符号与数值计算引擎…");
    }
    InvalidateRect(mainwin, NULL, FALSE);
}

static void sync_undo_buttons(void) {
    for (int i = 0; i < nhot; i++) {
        if (hot[i].kind == HIT_UNDO) hot[i].disabled = !mathedit_can_undo(med);
        else if (hot[i].kind == HIT_REDO) hot[i].disabled = !mathedit_can_redo(med);
    }
}

static void schedule_check(void) {
    dirty = 1;
    sync_undo_buttons();
    SetTimer(mainwin, TIMER_CHECK, 380, NULL);
    InvalidateRect(mainwin, &rc_footer, FALSE);
    if (kp_header_y > 0) {
        RECT r = { rc_left.left, kp_header_y - 2, rc_left.right, kp_header_y + S(30) };
        InvalidateRect(mainwin, &r, FALSE);
    }
}

/* ==================== Exact/Approx & Stats Helpers ==================== */

static int has_exact_toggle(void) {
    if (!answer) return 0;
    if (mode == STATS) return answer->stats.valid && answer->stats.exact_avail;
    return answer->exact[0] && answer->approx[0] && strcmp(answer->exact, answer->approx) != 0;
}

static int is_const_expr_text(const char *s) {
    if (!s || !s[0]) return 0;
    char e[ERRLEN];
    Expr *ex = expr_parse(s, e);
    if (!ex) return 0;
    int m = expr_vars(ex);
    expr_free(ex);
    return m == 0;
}

static int count_sample_tokens(void) {
    if (mode != STATS || !multi_in[0]) return 0;
    char *s = read_edit_text(multi_in[0]);
    if (!s) return 0;
    int cnt = 0;
    const char *p = s;
    while (*p) {
        while (*p && (isspace((unsigned char)*p) || *p == ',' || *p == ';')) p++;
        if (!*p) break;
        cnt++;
        while (*p && !isspace((unsigned char)*p) && *p != ',' && *p != ';') p++;
    }
    free(s);
    return cnt;
}

typedef struct { double v; char tok[48]; } SortTok;
static int cmp_sort_tok(const void *a, const void *b) {
    double da = ((const SortTok *)a)->v, db = ((const SortTok *)b)->v;
    return (da > db) - (da < db);
}

static int parse_stat_tok_val(const char *tok, double *out) {
    const char *sl = strchr(tok, '/');
    if (sl) {
        char *e1 = NULL, *e2 = NULL;
        double num = strtod(tok, &e1), den = strtod(sl + 1, &e2);
        if (e1 == sl && e2 && *e2 == 0 && den != 0.0 && isfinite(num / den)) { *out = num / den; return 1; }
        return 0;
    }
    char *e = NULL;
    double v = strtod(tok, &e);
    if (e && e != tok && *e == 0 && isfinite(v)) { *out = v; return 1; }
    return 0;
}

static void sort_stats_input(void) {
    if (mode != STATS || !multi_in[0]) return;
    char *s = read_edit_text(multi_in[0]);
    if (!s) return;
    SortTok *arr = NULL;
    int n = 0, cap = 0;
    const char *p = s;
    while (*p) {
        while (*p && (isspace((unsigned char)*p) || *p == ',' || *p == ';')) p++;
        if (!*p) break;
        const char *q = p;
        while (*q && !isspace((unsigned char)*q) && *q != ',' && *q != ';') q++;
        size_t len = (size_t)(q - p);
        if (len > 0 && len < 46) {
            char t[48]; memcpy(t, p, len); t[len] = 0;
            double v = 0;
            if (parse_stat_tok_val(t, &v)) {
                if (n >= cap) {
                    int nc = cap ? cap * 2 : 32;
                    SortTok *na = realloc(arr, (size_t)nc * sizeof *na);
                    if (!na) break;
                    arr = na; cap = nc;
                }
                arr[n].v = v;
                strcpy(arr[n].tok, t);
                n++;
            }
        }
        p = q;
    }
    free(s);
    if (n <= 1) { free(arr); return; }
    qsort(arr, (size_t)n, sizeof *arr, cmp_sort_tok);
    size_t out_cap = (size_t)n * 52 + 16;
    char *buf = malloc(out_cap);
    if (buf) {
        size_t pos = 0;
        for (int i = 0; i < n; i++) {
            pos += (size_t)snprintf(buf + pos, out_cap - pos, "%s%s", i ? ", " : "", arr[i].tok);
        }
        set_edit_text(multi_in[0], buf);
        free(buf);
        do_work(0);
    }
    free(arr);
}

static void sync_raw_text(void) {
    if (!answer || !raw_out) return;
    if (mode == STATS || mode == MATRIX || mode == POLY || mode == SOLVE || mode == DVAL || mode == SEQ) {
        const char *src = (!show_approx && answer->exact[0]) ? answer->exact
                        : (answer->approx[0] ? answer->approx : answer->out);
        set_edit_text(raw_out, src);
    } else {
        set_edit_text(raw_out, answer->out);
    }
}

/* ==================== 2D Mathematical Result Presentation ==================== */

static void present_answer_2d(void) {
    res_badge_text[0] = 0;
    res_badge_kind = 0;

    if (!answer) {
        if (invalid && status_msg[0]) {
            res_badge_kind = 2; snprintf(res_badge_text, sizeof res_badge_text, "输入检查提示");
            mathview_set_text(mview, "输入检查提示", status_msg, 1);
        } else {
            mathview_set_text(mview, "准备就绪", "在左侧直接点击并编辑 2D 公式，按回车或点击「计算」查看结果。", 0);
        }
        return;
    }

    /* 0. Descriptive Statistics Visual Dashboard */
    if (mode == STATS && answer->stats.valid) {
        res_badge_kind = 1;
        snprintf(res_badge_text, sizeof res_badge_text,
                 (!show_approx && answer->stats.exact_avail) ? "✓ 精确统计分析" : "✓ 统计分析完成");
        mathview_set_stats(mview, &answer->stats, !show_approx);
        return;
    }

    char *in0 = read_field_value(0);
    const char *out = answer->out;
    const char *nl = strchr(out, '\n');
    size_t flen = nl ? (size_t)(nl - out) : strlen(out);
    char first_line[RESLEN];
    if (flen >= sizeof first_line) flen = sizeof first_line - 1;
    memcpy(first_line, out, flen);
    first_line[flen] = 0;
    const char *rest = nl ? nl + 1 : "";

    /* 1. Risch & Indefinite Integral */
    if (mode == RISCH || mode == ANTI) {
        const char *vname = (op == 1) ? "y" : (op == 2) ? "z" : "x";
        int has_plus_c = (flen >= 4 && strcmp(first_line + flen - 4, " + C") == 0);
        int is_rootsum = (strstr(first_line, "RootSum(") != NULL);
        int is_non_elem = (strstr(out, "无初等原函数") != NULL);

        if (is_non_elem && !has_plus_c && !is_rootsum) {
            res_badge_kind = 2; snprintf(res_badge_text, sizeof res_badge_text, "已证明无初等原函数");
            if (mode == RISCH) {
                MTree mt; mtree_init(&mt);
                int ok_in = in0 && in0[0] && mtree_parse(&mt, in0);
                if (ok_in) mtree_wrap_integral(&mt, mt.root, vname, 0, 0, 0, 0);
                mathview_set_math(mview, MV_BADGE_NONE, NULL, ok_in ? &mt : NULL,
                                  "由完整 Risch / Liouville / Trager / Chebyshev 定理严格证明不存在初等原函数。\n"
                                  "点击上方「步骤」可查阅完整推导证明；或左侧将方式切为「含特殊函数与级数」获取展开解。");
                mtree_free(&mt);
            } else {
                mathview_set_text(mview, "特殊函数 / 收敛级数展开", out, 0);
            }
            free(in0);
            return;
        }

        if (has_plus_c) {
            char rhs_str[RESLEN];
            memcpy(rhs_str, first_line, flen - 4);
            rhs_str[flen - 4] = 0;
            MTree mt; mtree_init(&mt);
            int lhs_nd = (in0 && in0[0] && mtree_parse(&mt, in0)) ? mt.root : 0;
            MTree rhs_tmp; mtree_init(&rhs_tmp);
            if (mtree_parse(&rhs_tmp, rhs_str)) {
                if (lhs_nd > 0) {
                    int base = mt.count - 1;
                    for (int k = 1; k < rhs_tmp.count; k++) {
                        MNode nd = rhs_tmp.nodes[k];
                        mtree_add_node(&mt, nd.kind, nd.a?nd.a+base:0, nd.b?nd.b+base:0, nd.c?nd.c+base:0, nd.text);
                    }
                    mtree_wrap_integral(&mt, lhs_nd, vname, 0, 0, rhs_tmp.root + base, 1);
                } else {
                    mtree_free(&mt); mt = rhs_tmp; rhs_tmp.nodes = NULL;
                    int cn = mtree_add_node(&mt, MN_VAR, 0, 0, 0, "C");
                    mt.root = mtree_add_node(&mt, MN_ADD, mt.root, cn, 0, NULL);
                }
                const char *note_show = rest;
                res_badge_kind = 1; snprintf(res_badge_text, sizeof res_badge_text, "原函数计算完成");
                if (is_rootsum) {
                    res_badge_kind = 3; snprintf(res_badge_text, sizeof res_badge_text, "精确有限根和 · 已核验");
                    if (strstr(rest, "精确有限根和")) note_show = NULL;
                } else if (is_non_elem) {
                    res_badge_kind = 3; snprintf(res_badge_text, sizeof res_badge_text, "特殊函数闭式解");
                    if (strstr(rest, "特殊函数")) note_show = NULL;
                } else if (strstr(rest, "精确求导验算通过")) {
                    res_badge_kind = 1; snprintf(res_badge_text, sizeof res_badge_text, "✓ 精确求导验算通过");
                    note_show = NULL;
                } else if (strstr(rest, "分步恒等式核验通过")) {
                    res_badge_kind = 1; snprintf(res_badge_text, sizeof res_badge_text, "✓ 分步恒等式核验通过");
                    note_show = NULL;
                }
                mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, note_show);
                mtree_free(&mt); mtree_free(&rhs_tmp); free(in0);
                return;
            }
            mtree_free(&mt); mtree_free(&rhs_tmp);
        }
    }

    /* 2. Higher-Order Derivative */
    if (mode == DIFF) {
        const char *vname = (op == 1) ? "y" : (op == 2) ? "z" : "x";
        char *ord_s = read_field_value(1);
        MTree mt; mtree_init(&mt);
        int lhs_nd = (in0 && in0[0] && mtree_parse(&mt, in0)) ? mt.root : 0;
        MTree rt; mtree_init(&rt);
        if (lhs_nd > 0 && mtree_parse(&rt, first_line)) {
            int base = mt.count - 1;
            for (int k = 1; k < rt.count; k++) {
                MNode nd = rt.nodes[k];
                mtree_add_node(&mt, nd.kind, nd.a?nd.a+base:0, nd.b?nd.b+base:0, nd.c?nd.c+base:0, nd.text);
            }
            mtree_wrap_deriv(&mt, lhs_nd, vname, ord_s, rt.root + base);
            res_badge_kind = 1; snprintf(res_badge_text, sizeof res_badge_text, "✓ 符号求导完成");
            mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, rest);
            mtree_free(&mt); mtree_free(&rt); free(ord_s); free(in0);
            return;
        }
        mtree_free(&mt); mtree_free(&rt); free(ord_s);
    }

    /* 3. Definite Integral (INT1) — Exact symbolic closed form OR numerical approx */
    if (mode == INT1 && in0 && in0[0]) {
        char *lo_s = read_field_value(1);
        char *hi_s = read_field_value(2);
        int use_ex = (!show_approx && answer->exact[0] != 0);
        const char *rhs_src = use_ex ? answer->exact : (answer->approx[0] ? answer->approx : first_line);
        if (!use_ex && !answer->approx[0]) {
            const char *approx_p = strstr(first_line, "\xE2\x89\x88");
            const char *eqp = strchr(first_line, '=');
            rhs_src = approx_p ? (approx_p + 3) : (eqp ? (eqp + 1) : first_line);
            while (*rhs_src == ' ') rhs_src++;
        }
        MTree mt; mtree_init(&mt);
        if (mtree_parse(&mt, in0)) {
            int f_nd = mt.root, lo_nd = 0, hi_nd = 0;
            MTree tmp;
            if (lo_s && lo_s[0]) {
                mtree_init(&tmp);
                if (mtree_parse(&tmp, lo_s)) {
                    int b = mt.count - 1;
                    for (int k = 1; k < tmp.count; k++) { MNode n = tmp.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                    lo_nd = tmp.root + b;
                }
                mtree_free(&tmp);
            }
            if (hi_s && hi_s[0]) {
                mtree_init(&tmp);
                if (mtree_parse(&tmp, hi_s)) {
                    int b = mt.count - 1;
                    for (int k = 1; k < tmp.count; k++) { MNode n = tmp.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                    hi_nd = tmp.root + b;
                }
                mtree_free(&tmp);
            }
            int r_nd = 0;
            mtree_init(&tmp);
            if (mtree_parse(&tmp, rhs_src)) {
                int b = mt.count - 1;
                for (int k = 1; k < tmp.count; k++) { MNode n = tmp.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                r_nd = tmp.root + b;
            } else {
                char vtok[128] = {0};
                sscanf(rhs_src, "%127s", vtok);
                r_nd = mtree_add_node(&mt, MN_NUM, 0, 0, 0, vtok[0] ? vtok : rhs_src);
            }
            mtree_free(&tmp);
            int lhs = mtree_add_node(&mt, MN_INT, f_nd, lo_nd, hi_nd, "dx");
            mt.root = mtree_wrap_eq(&mt, lhs, r_nd, !use_ex);
            res_badge_kind = 1;
            snprintf(res_badge_text, sizeof res_badge_text, use_ex ? "✓ 精确积分完成" : "✓ 数值定积分完成");
            char note[512];
            if (use_ex && answer->approx[0] && strcmp(answer->exact, answer->approx) != 0)
                snprintf(note, sizeof note, "十进制近似值 ≈ %.96s\n%.360s", answer->approx, rest);
            else if (!use_ex && answer->exact[0])
                snprintf(note, sizeof note, "精确闭式解 = %.160s\n%.310s", answer->exact, rest);
            else
                snprintf(note, sizeof note, "%.490s", rest[0] ? rest : out);
            mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, note);
            mtree_free(&mt); free(lo_s); free(hi_s); free(in0);
            return;
        }
        mtree_free(&mt); free(lo_s); free(hi_s);
    }

    /* 4. Matrix output (2D bracketed exact fraction matrix or decimal approx!) */
    if (mode == MATRIX) {
        static const char *const mat_done_lbl[10] = {
            "✓ 矩阵乘法完成", "✓ 矩阵加法完成", "✓ 矩阵减法完成", "✓ 逆矩阵计算完成",
            "✓ 行列式计算完成", "✓ 矩阵秩计算完成", "✓ 矩阵转置完成", "✓ 行最简形计算完成",
            "✓ 方程组求解完成", "✓ 共轭转置完成"
        };
        int use_ex = (!show_approx && answer->exact[0] != 0);
        const char *mat_src = use_ex ? answer->exact : (answer->approx[0] ? answer->approx : out);
        const char *done_b = (op >= 0 && op < 10) ? mat_done_lbl[op] : "✓ 矩阵计算完成";
        const char *step_hint = answer->steps[0] ? "点击右上角「步骤」或按 F6 查看完整分步推导与核验过程。" : NULL;
        if (op == 4 || op == 5) {
            const char *mnl = strchr(mat_src, '\n');
            char mfirst[512];
            size_t mlen = mnl ? (size_t)(mnl - mat_src) : strlen(mat_src);
            if (mlen >= sizeof mfirst) mlen = sizeof mfirst - 1;
            memcpy(mfirst, mat_src, mlen); mfirst[mlen] = 0;
            char eqbuf[560];
            if (strstr(mfirst, "=")) {
                if (strncmp(mfirst, "秩 = ", 6) == 0) snprintf(eqbuf, sizeof eqbuf, "rank(A) = %.490s", mfirst + 6);
                else snprintf(eqbuf, sizeof eqbuf, "%.540s", mfirst);
            } else {
                snprintf(eqbuf, sizeof eqbuf, "%s = %.490s", op == 4 ? "det(A)" : "rank(A)", mfirst);
            }
            MTree mt; mtree_init(&mt);
            if (mtree_parse(&mt, eqbuf)) {
                res_badge_kind = 1;
                snprintf(res_badge_text, sizeof res_badge_text, use_ex && has_exact_toggle() ? "%s · 精确" : "%s", done_b);
                mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, step_hint);
                mtree_free(&mt); free(in0);
                return;
            }
            mtree_free(&mt);
        } else {
            MTree mt; mtree_init(&mt);
            if (mtree_parse_matrix(&mt, mat_src)) {
                res_badge_kind = 1;
                snprintf(res_badge_text, sizeof res_badge_text, use_ex && has_exact_toggle() ? "%s · 精确分数" : "%s", done_b);
                mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, step_hint);
                mtree_free(&mt); free(in0);
                return;
            }
            mtree_free(&mt);
        }
    }

    /* 4b. Limits (LIMIT): textbook 2D lim_{x -> x0} f(x) = L (or ≈ approx) */
    if (mode == LIMIT && in0 && in0[0]) {
        char *pt_s = read_field_value(1);
        int is_dne = (strstr(first_line, "极限不存在") != NULL);
        int is_inf = (strstr(first_line, "\xE2\x88\x9E") != NULL);
        const char *vdir = (pt_s && strstr(pt_s, "inf")) ? "x" : (op == 1 ? "x+" : (op == 2 ? "x-" : "x"));
        int use_ex = (!show_approx && answer->exact[0] != 0);
        const char *val_src = (show_approx && answer->approx[0]) ? answer->approx
                            : (answer->exact[0] ? answer->exact : first_line);
        MTree mt; mtree_init(&mt);
        if (mtree_parse(&mt, in0)) {
            int body_nd = mt.root, pt_nd = 0;
            MTree tmp; mtree_init(&tmp);
            if (pt_s && pt_s[0] && mtree_parse(&tmp, pt_s)) {
                int b = mt.count - 1;
                for (int k = 1; k < tmp.count; k++) { MNode n = tmp.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                pt_nd = tmp.root + b;
            } else {
                pt_nd = mtree_add_node(&mt, MN_TEXT, 0, 0, 0, (pt_s && pt_s[0]) ? pt_s : "0");
            }
            mtree_free(&tmp);
            if (is_dne) {
                mtree_wrap_limit(&mt, body_nd, vdir, pt_nd, 0);
                res_badge_kind = 2; snprintf(res_badge_text, sizeof res_badge_text, "极限不存在");
                mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, out);
                mtree_free(&mt); free(pt_s); free(in0);
                return;
            }
            MTree rt; mtree_init(&rt);
            if (mtree_parse(&rt, val_src)) {
                int b = mt.count - 1;
                for (int k = 1; k < rt.count; k++) { MNode n = rt.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                if (show_approx && answer->exact[0] && !is_inf) {
                    int lim_nd = mtree_add_node(&mt, MN_LIMIT, body_nd, pt_nd, 0, vdir);
                    mt.root = mtree_wrap_eq(&mt, lim_nd, rt.root + b, 1);
                } else {
                    mtree_wrap_limit(&mt, body_nd, vdir, pt_nd, rt.root + b);
                }
                res_badge_kind = is_inf ? 3 : 1;
                snprintf(res_badge_text, sizeof res_badge_text, is_inf ? "发散至无穷大" : (use_ex ? "✓ 精确极限完成" : "✓ 极限计算完成"));
                char note[512];
                if (show_approx && answer->exact[0]) snprintf(note, sizeof note, "精确值 = %.220s\n点击右上角「步骤」或按 F6 查看洛必达 / 渐近推导过程。", answer->exact);
                else snprintf(note, sizeof note, "%.490s", rest[0] ? rest : "点击右上角「步骤」或按 F6 查看洛必达 / 渐近推导过程。");
                mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, note);
                mtree_free(&mt); mtree_free(&rt); free(pt_s); free(in0);
                return;
            }
            mtree_free(&rt);
        }
        mtree_free(&mt); free(pt_s);
    }

    /* 4c. Infinite Series (SERIES op=0) & Taylor/Maclaurin Expansion (SERIES op=1) */
    if (mode == SERIES && in0 && in0[0]) {
        if (op == 0) {
            char *n0_s = read_field_value(1);
            int is_div = (strncmp(first_line, "发散", 6) == 0);
            int is_cond = (strstr(out, "条件收敛") != NULL);
            int use_ex = (!show_approx && answer->exact[0] != 0);
            const char *val_src = (show_approx && answer->approx[0]) ? answer->approx
                                : (answer->exact[0] ? answer->exact : first_line);
            MTree mt; mtree_init(&mt);
            if (mtree_parse(&mt, in0)) {
                int body_nd = mt.root;
                int lo_nd = mtree_add_node(&mt, MN_NUM, 0, 0, 0, (n0_s && n0_s[0]) ? n0_s : "1");
                int hi_nd = mtree_add_node(&mt, MN_SYM, 0, 0, 0, "inf");
                if (is_div || strncmp(first_line, "收敛", 6) == 0 || strncmp(first_line, "未判定", 9) == 0) {
                    mtree_wrap_sum(&mt, body_nd, "n", lo_nd, hi_nd, 0);
                    res_badge_kind = is_div ? 2 : 3;
                    snprintf(res_badge_text, sizeof res_badge_text, is_div ? "级数发散" : "级数分析");
                    mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, out);
                    mtree_free(&mt); free(n0_s); free(in0);
                    return;
                }
                MTree rt; mtree_init(&rt);
                if (mtree_parse(&rt, val_src)) {
                    int b = mt.count - 1;
                    for (int k = 1; k < rt.count; k++) { MNode n = rt.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                    if (show_approx && answer->exact[0]) {
                        int sum_nd = mtree_add_node(&mt, MN_SUM, body_nd, lo_nd, hi_nd, "n");
                        mt.root = mtree_wrap_eq(&mt, sum_nd, rt.root + b, 1);
                    } else {
                        mtree_wrap_sum(&mt, body_nd, "n", lo_nd, hi_nd, rt.root + b);
                    }
                    res_badge_kind = is_cond ? 3 : 1;
                    snprintf(res_badge_text, sizeof res_badge_text, is_cond ? "✓ 条件收敛" : (use_ex ? "✓ 精确收敛求和" : "✓ 绝对收敛"));
                    char note[512];
                    if (show_approx && answer->exact[0]) snprintf(note, sizeof note, "精确级数和 = %.160s\n%.310s", answer->exact, rest);
                    else snprintf(note, sizeof note, "%.490s", rest);
                    mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, note);
                    mtree_free(&mt); mtree_free(&rt); free(n0_s); free(in0);
                    return;
                }
                mtree_free(&rt);
            }
            mtree_free(&mt); free(n0_s);
        } else {
            MTree mt; mtree_init(&mt);
            int lhs_nd = mtree_parse(&mt, in0) ? mt.root : 0;
            MTree rt; mtree_init(&rt);
            if (mtree_parse(&rt, first_line)) {
                if (lhs_nd > 0) {
                    int b = mt.count - 1;
                    for (int k = 1; k < rt.count; k++) { MNode n = rt.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                    mtree_wrap_eq(&mt, lhs_nd, rt.root + b, 1);
                } else {
                    mtree_free(&mt); mt = rt; rt.nodes = NULL;
                }
                res_badge_kind = 1; snprintf(res_badge_text, sizeof res_badge_text, "✓ 泰勒展开完成");
                mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, rest);
                mtree_free(&mt); mtree_free(&rt); free(in0);
                return;
            }
            mtree_free(&mt); mtree_free(&rt);
        }
    }

    /* 4d. Probability & Distribution (PROB): 2D equation + [0,1] Visual Gauge Bar! */
    if (mode == PROB) {
        int use_ex = (!show_approx && answer->exact[0] != 0);
        const char *val_src = use_ex ? answer->exact : (answer->approx[0] ? answer->approx : first_line);
        double pv = strtod(answer->approx[0] ? answer->approx : first_line, NULL);
        int is_prob = isfinite(pv) && pv >= 0.0 && pv <= 1.0 &&
                      (!in0 || (!strstr(in0, "invphi") && !strstr(in0, "norminv") && !strstr(in0, "perm(")));
        MTree mt; mtree_init(&mt);
        int ok_tree = 0;
        if (in0 && in0[0] && strlen(in0) < 96 && mtree_parse(&mt, in0)) {
            int lhs = mt.root;
            MTree rt; mtree_init(&rt);
            if (mtree_parse(&rt, val_src)) {
                int b = mt.count - 1;
                for (int k = 1; k < rt.count; k++) { MNode n = rt.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                mt.root = mtree_wrap_eq(&mt, lhs, rt.root + b, !use_ex);
                ok_tree = 1;
            }
            mtree_free(&rt);
        }
        if (!ok_tree) { mtree_free(&mt); mtree_init(&mt); ok_tree = mtree_parse(&mt, val_src); }
        if (ok_tree) {
            res_badge_kind = 1;
            snprintf(res_badge_text, sizeof res_badge_text, use_ex ? "✓ 精确概率完成" : "✓ 概率计算完成");
            char note[384];
            if (use_ex && answer->approx[0] && strcmp(answer->exact, answer->approx) != 0)
                snprintf(note, sizeof note, "十进制近似值 ≈ %.96s   ·   点击「步骤」查看分布推导", answer->approx);
            else if (!use_ex && answer->exact[0])
                snprintf(note, sizeof note, "精确分数 / 解析值 = %.180s   ·   点击「步骤」查看分布推导", answer->exact);
            else
                snprintf(note, sizeof note, "点击右上角「步骤」或按 F6 查看分布公式与百分比推导。");
            mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, note);
            mathview_set_prob_gauge(mview, is_prob, pv);
            mtree_free(&mt); free(in0);
            return;
        }
        mtree_free(&mt);
    }

    /* 5. Scientific Evaluation (EVAL) & Complex (M_CPLX) & General formula */
    if (mode == EVAL && !strstr(out, "在当前取值下")) {
        int use_ex = (!show_approx && answer->exact[0] != 0);
        const char *val_src = use_ex ? answer->exact : (answer->approx[0] ? answer->approx : first_line);
        MTree mt; mtree_init(&mt);
        int ok_tree = 0;
        if (in0 && in0[0] && strlen(in0) < 72 && is_const_expr_text(in0) && mtree_parse(&mt, in0)) {
            int lhs = mt.root;
            MTree rt; mtree_init(&rt);
            if (mtree_parse(&rt, val_src)) {
                int b = mt.count - 1;
                for (int k = 1; k < rt.count; k++) { MNode n = rt.nodes[k]; mtree_add_node(&mt, n.kind, n.a?n.a+b:0, n.b?n.b+b:0, n.c?n.c+b:0, n.text); }
                mt.root = mtree_wrap_eq(&mt, lhs, rt.root + b, !use_ex);
                ok_tree = 1;
            }
            mtree_free(&rt);
        }
        if (!ok_tree) { mtree_free(&mt); mtree_init(&mt); ok_tree = mtree_parse(&mt, val_src); }
        if (ok_tree) {
            res_badge_kind = 1;
            snprintf(res_badge_text, sizeof res_badge_text, use_ex ? "✓ 精确计算完成" : "✓ 数值计算完成");
            char note[384] = {0};
            if (use_ex && answer->approx[0] && strcmp(answer->exact, answer->approx) != 0)
                snprintf(note, sizeof note, "十进制近似值 ≈ %.96s", answer->approx);
            else if (!use_ex && answer->exact[0])
                snprintf(note, sizeof note, "精确值 = %.220s", answer->exact);
            mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, note[0] ? note : NULL);
            mtree_free(&mt); free(in0);
            return;
        }
        mtree_free(&mt);
    }

    if (mode == M_CPLX) {
        int use_ex = (!show_approx && answer->exact[0] != 0);
        const char *csrc = use_ex ? answer->exact : (answer->approx[0] ? answer->approx : out);
        const char *cnl = strchr(csrc, '\n');
        char cfirst[RESLEN];
        size_t clen = cnl ? (size_t)(cnl - csrc) : strlen(csrc);
        if (clen >= sizeof cfirst) clen = sizeof cfirst - 1;
        memcpy(cfirst, csrc, clen); cfirst[clen] = 0;
        const char *crest = cnl ? cnl + 1 : "";
        MTree mt; mtree_init(&mt);
        if (mtree_parse(&mt, cfirst)) {
            res_badge_kind = 1;
            snprintf(res_badge_text, sizeof res_badge_text, use_ex ? "✓ 精确复数完成" : "✓ 复数计算完成");
            mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, crest);
            mtree_free(&mt); free(in0);
            return;
        }
        mtree_free(&mt);
    }

    if (mode == PARAM || mode == IMPLICIT || mode == GRAD) {
        MTree mt; mtree_init(&mt);
        if (mtree_parse(&mt, first_line)) {
            res_badge_kind = 1; snprintf(res_badge_text, sizeof res_badge_text, "✓ 计算完成");
            mathview_set_math(mview, MV_BADGE_NONE, NULL, &mt, rest);
            mtree_free(&mt); free(in0);
            return;
        }
        mtree_free(&mt);
    }

    /* 6. Parameter Batch (FAMILY) */
    if (mode == FAMILY) {
        const char *lines[32];
        char storage[32][512];
        int nl_cnt = 0;
        const char *p = out;
        while (*p && nl_cnt < 32) {
            const char *e = strchr(p, '\n');
            size_t len = e ? (size_t)(e - p) : strlen(p);
            if (len > 4 && len < 500 && strstr(p, " + C")) {
                const char *eq = memchr(p, ':', len);
                if (eq) {
                    const char *rhs = eq + 1;
                    while (rhs < p + len && *rhs == ' ') rhs++;
                    size_t rl = (size_t)(p + len - rhs);
                    if (rl < 500) {
                        memcpy(storage[nl_cnt], rhs, rl);
                        storage[nl_cnt][rl] = 0;
                        lines[nl_cnt] = storage[nl_cnt];
                        nl_cnt++;
                    }
                }
            }
            p = e ? e + 1 : p + len;
        }
        if (nl_cnt > 0) {
            res_badge_kind = 1; snprintf(res_badge_text, sizeof res_badge_text, "✓ 批量积分完成 (%d 项)", nl_cnt);
            mathview_set_multi(mview, MV_BADGE_NONE, NULL, lines, nl_cnt, NULL);
            free(in0);
            return;
        }
    }

    res_badge_kind = 1;
    if ((mode == INT2 || mode == INT3) && answer->exact[0] && show_approx && answer->approx[0]) {
        char abuf[512];
        snprintf(abuf, sizeof abuf, "积分值 ≈ %.96s\n精确闭式解 = %.120s\n%.240s", answer->approx, answer->exact, rest);
        snprintf(res_badge_text, sizeof res_badge_text, "✓ 数值积分完成");
        mathview_set_text(mview, modes[mode].title, abuf, 0);
    } else {
        const char *txt_src = (!show_approx && answer->exact[0]) ? answer->exact
                            : (answer->approx[0] ? answer->approx : out);
        if (mode == INT2 || mode == INT3) txt_src = out;
        snprintf(res_badge_text, sizeof res_badge_text,
                 (!show_approx && answer->exact[0] && has_exact_toggle()) ? "✓ 精确计算完成" : "✓ 计算完成");
        mathview_set_text(mview, modes[mode].title, txt_src, 0);
    }
    free(in0);
}

/* ==================== Layout Computation ==================== */

static void add_hot_k(RECT r, HitKind kind, int idx, const char *lbl, const char *tip,
                      int active, int primary, int disabled, KeyStyle ks, KeyGlyph kg) {
    if (nhot >= MAX_HOT) return;
    hot[nhot].r = r;
    hot[nhot].kind = kind;
    hot[nhot].idx = idx;
    snprintf(hot[nhot].label, sizeof hot[nhot].label, "%.*s", (int)sizeof hot[nhot].label - 1, lbl ? lbl : "");
    snprintf(hot[nhot].tip, sizeof hot[nhot].tip, "%.*s", (int)sizeof hot[nhot].tip - 1, tip ? tip : "");
    hot[nhot].active = active;
    hot[nhot].primary = primary;
    hot[nhot].disabled = disabled;
    hot[nhot].kstyle = ks;
    hot[nhot].kglyph = kg;
    nhot++;
}

static void add_hot(RECT r, HitKind kind, int idx, const char *lbl, const char *tip, int active, int primary, int disabled) {
    add_hot_k(r, kind, idx, lbl, tip, active, primary, disabled, KS_NORMAL, KG_TEXT);
}

static void position_win(HWND w, int x, int y, int ww, int hh, int show) {
    if (!w) return;
    if (show && ww > 0 && hh > 0) MoveWindow(w, x, y, ww, hh, TRUE);
    ShowWindow(w, (show && ww > 0 && hh > 0) ? SW_SHOW : SW_HIDE);
}

static void layout(void) {
    if (!mainwin || W <= 0 || H <= 0) return;
    nhot = 0;

    int top_h = S(52);
    int foot_h = S(26);
    int left_w = (W * 42) / 100;
    if (left_w < S(476)) left_w = S(476);
    if (left_w > S(560)) left_w = S(560);
    if (left_w > W - S(380)) left_w = W / 2;

    SetRect(&rc_topbar, 0, 0, W, top_h);
    SetRect(&rc_left, 0, top_h, left_w, H - foot_h);
    SetRect(&rc_right, left_w, top_h, W, H - foot_h);
    SetRect(&rc_footer, 0, H - foot_h, W, H);

    /* ---- 1. Crisp Top Bar: 6-Domain Floating Segmented Track + Minimal Right Utilities ---- */
    static const int dom_w[6] = { 54, 66, 80, 90, 90, 80 };
    int track_w = S(8);
    for (int d = 0; d < 6; d++) track_w += S(dom_w[d]) + S(4);
    int track_h = S(34);
    int track_x = (W - track_w) / 2;
    if (track_x < S(215)) track_x = S(215);
    int track_y = (top_h - track_h) / 2;
    SetRect(&rc_domain_track, track_x, track_y, track_x + track_w, track_y + track_h);
    {
        int dx = track_x + S(4);
        for (int d = 0; d < 6; d++) {
            int dw = S(dom_w[d]);
            add_hot((RECT){dx, track_y + S(3), dx + dw, track_y + track_h - S(3)},
                    HIT_DOMAIN, d, domains[d].name, NULL, cur_domain == d, 0, 0);
            dx += dw + S(4);
        }
    }

    int rx = W - S(16);
    int ibh = S(30), iby = (top_h - ibh) / 2;
    {
        int w_help = S(30); rx -= w_help;
        add_hot((RECT){rx, iby, rx + w_help, iby + ibh}, HIT_HELP, 0, "?", "使用说明与快捷键 (F1)", 0, 0, 0);
        rx -= S(6);
        int w_th = S(30); rx -= w_th;
        add_hot((RECT){rx, iby, rx + w_th, iby + ibh}, HIT_THEME, 0, "", "切换浅色 / 暗夜主题 (Ctrl+D)", uid_is_dark(), 0, 0);
        rx -= S(8);
        int w_hi = S(66); rx -= w_hi;
        add_hot((RECT){rx, iby, rx + w_hi, iby + ibh}, HIT_HISTORY, 0, "历史 ▾", "回放最近计算记录", 0, 0, nhist == 0);
        rx -= S(6);
        int w_ex = S(66); rx -= w_ex;
        add_hot((RECT){rx, iby, rx + w_ex, iby + ibh}, HIT_EXAMPLES, 0, "例题 ▾", "载入当前任务的精选例题", 0, 0, 0);
    }

    /* ---- 2. Left Direct-2D Input Studio ---- */
    int lx = S(18);
    int lw = left_w - S(36);
    int ly = top_h + S(14);

    /* 2a. Clean Task Pills for Active Domain */
    const DomainDef *dom = &domains[cur_domain];
    {
        int ntasks = dom->ntasks;
        int gap = S(6);
        int tw = (lw - gap * (ntasks - 1)) / ntasks;
        int th = S(31);
        for (int t = 0; t < ntasks; t++) {
            int tx = lx + t * (tw + gap);
            add_hot((RECT){tx, ly, tx + tw, ly + th}, HIT_TASK, t, dom->tasks[t].name, NULL, cur_task == t, 0, 0);
        }
        ly += th + S(10);
    }

    /* 2b. Compact Inline Variant / Variable / Precision Row (Matrix uses dedicated 2x5 op grid!) */
    const TaskGroup *tg = &dom->tasks[cur_task];
    int nops = op_count(mode);
    int has_prec = precision_mode(mode) > 0;
    if (mode == MATRIX) {
        int gap = S(5), ow = (lw - gap * 4) / 5, oh = S(28);
        for (int k = 0; k < 10; k++) {
            int r = k / 5, c = k % 5;
            int ox = lx + c * (ow + gap);
            int oy = ly + r * (oh + gap);
            int w_use = (c == 4) ? (lx + lw - ox) : ow;
            add_hot((RECT){ox, oy, ox + w_use, oy + oh}, HIT_OP_PILL, k,
                    mat_op_short[k], modes[MATRIX].choices[k], op == k, 0, 0);
        }
        ly += oh * 2 + gap + S(10);
    } else if (tg->nvar > 1 || nops > 0 || has_prec) {
        int rh = S(27);
        int right_edge = lx + lw;
        if (has_prec) {
            int pw = S(86);
            right_edge -= pw;
            char plbl[40];
            int d = selected_digits();
            if (d > 0) snprintf(plbl, sizeof plbl, "%d 位 ▾", d);
            else strcpy(plbl, "自动精度 ▾");
            add_hot((RECT){right_edge, ly, right_edge + pw, ly + rh}, HIT_PREC, 0, plbl, "设置高精度十进制有效位数", d > 0, 0, 0);
            right_edge -= S(5);
        }
        if (nops > 0 && nops <= 3) {
            if (tg->nvar == 1 && !has_prec) {
                int gap = S(6);
                int ow = (lw - gap * (nops - 1)) / nops;
                for (int k = 0; k < nops; k++) {
                    int ox = lx + k * (ow + gap);
                    int w_use = (k == nops - 1) ? (lx + lw - ox) : ow;
                    add_hot((RECT){ox, ly, ox + w_use, ly + rh},
                            HIT_OP_PILL, k, modes[mode].choices[k], NULL, op == k, 0, 0);
                }
            } else {
                for (int k = nops - 1; k >= 0; k--) {
                    int ow = S(46);
                    right_edge -= ow;
                    add_hot((RECT){right_edge, ly, right_edge + ow, ly + rh},
                            HIT_OP_PILL, k, modes[mode].choices[k], NULL, op == k, 0, 0);
                    right_edge -= S(4);
                }
            }
        } else if (nops > 3) {
            int ow = (tg->nvar > 1) ? S(156) : (right_edge - lx);
            right_edge -= ow;
            char olbl[64];
            snprintf(olbl, sizeof olbl, "%s  ▾", modes[mode].choices[op]);
            add_hot((RECT){right_edge, ly, right_edge + ow, ly + rh}, HIT_OP_MENU, 0, olbl, "选择具体运算操作", 1, 0, 0);
            right_edge -= S(6);
        }
        if (tg->nvar > 1) {
            int vw = right_edge - lx;
            if (vw > S(100)) {
                char vlbl[64];
                snprintf(vlbl, sizeof vlbl, "%s  ▾", tg->vars[cur_var].name);
                add_hot((RECT){lx, ly, lx + vw, ly + rh}, HIT_VARIANT, 0, vlbl, "切换当前任务子类型", 0, 0, 0);
            }
        }
        ly += rh + S(10);
    }

    /* 2c. Direct-on-Formula 2D WYSIWYG Canvas OR Visual Matrix Studio OR Multi-Line Stats Editor */
    memset(edit_frames, 0, sizeof edit_frames);
    memset(field_labs, 0, sizeof field_labs);
    for (int i = 0; i < NARGS; i++) ShowWindow(inputs[i], SW_HIDE);
    for (int i = 0; i < 2; i++) if (multi_in[i]) ShowWindow(multi_in[i], SW_HIDE);
    for (int i = 0; i < 2; i++) if (mat_in[i]) ShowWindow(mat_in[i], SW_HIDE);

    int is_me = use_mathedit(mode);
    int extra_fields = 0;
    for (int i = 1; i < NARGS; i++) if (field_used(i) && !field_in_editor(mode, i)) extra_fields++;

    kp_header_y = 0;
    kp_divider_x = 0;
    kp_grid_top = 0;
    kp_grid_bot = 0;
    stat_tip_y = 0;

    if (is_me) {
        /* 2c-0. Probability Distribution Quick-Selector Bar (PROB mode) */
        if (mode == PROB) {
            int pgap = S(5), pw = (lw - pgap * 5) / 6, ph = S(27);
            for (int k = 0; k < 6; k++) {
                int px = lx + k * (pw + pgap);
                int w_use = (k == 5) ? (lx + lw - px) : pw;
                add_hot((RECT){px, ly, px + w_use, ly + ph}, HIT_PROB_DIST, k,
                        prob_dists[k].name, prob_dists[k].tip, prob_dist_sel == k, 0, 0);
            }
            ly += ph + S(8);
        }

        /* Large, spacious direct-editable 2D formula canvas! */
        int meh = (mode == PROB) ? S(92) : (extra_fields > 2 ? S(92) : (extra_fields > 0 ? S(108) : S(128)));
        position_win(med, lx, ly, lw, meh, 1);
        ly += meh + S(10);

        /* Compact remaining auxiliary parameters (bounds/order already live inside 2D formula!) */
        if (extra_fields > 0) {
            int cols = (extra_fields == 1) ? 1 : (extra_fields == 3 ? 3 : 2);
            if (extra_fields >= 4) cols = 3;
            int gap = S(7);
            int col_w = (lw - gap * (cols - 1)) / cols;
            int col_idx = 0;
            for (int i = 1; i < NARGS; i++) {
                if (!field_used(i) || field_in_editor(mode, i)) continue;
                int fx = lx + col_idx * (col_w + gap);
                SetRect(&field_labs[i], fx, ly, fx + col_w, ly + S(15));
                SetRect(&edit_frames[i], fx, ly + S(16), fx + col_w, ly + S(41));
                position_win(inputs[i], fx + S(8), ly + S(20), col_w - S(16), S(18), 1);
                col_idx++;
                if (col_idx >= cols) { col_idx = 0; ly += S(46); }
            }
            if (col_idx > 0) ly += S(46);
            ly += S(4);
        }

        /* 2d. Complete Dual-Zone Full Scientific Keypad! */
        int avail_bot = H - foot_h - S(14);
        kp_header_y = ly;
        int th = S(26);
        /* Left 4 math tabs */
        int tx = lx;
        for (int t = 0; t < 4; t++) {
            int tw = S(44);
            add_hot((RECT){tx, ly, tx + tw, ly + th}, HIT_KP_TAB, t, kp_tab_names[t], "切换数学函数按键组", kp_tab == t, 0, 0);
            tx += tw + S(4);
        }
        /* Right Navigation & Undo/Redo mini-bar: ← ↑ ↓ → ↶ ↷ */
        {
            int bx = lx + lw;
            int bw = S(28);
            bx -= bw;
            add_hot((RECT){bx, ly, bx + bw, ly + th}, HIT_REDO, 0, "\xE2\x86\xB7", "重做 (Ctrl+Y)", 0, 0, !mathedit_can_redo(med));
            bx -= S(3) + bw;
            add_hot((RECT){bx, ly, bx + bw, ly + th}, HIT_UNDO, 0, "\xE2\x86\xB6", "撤销 (Ctrl+Z)", 0, 0, !mathedit_can_undo(med));
            bx -= S(8);
            static const char *const nav_lbl[4] = { "\xE2\x86\x90", "\xE2\x86\x91", "\xE2\x86\x93", "\xE2\x86\x92" };
            static const char *const nav_tip[4] = { "光标左移", "光标上移 (分母→分子 / 下限→上限)", "光标下移 (分子→分母 / 跳出上标)", "光标右移 (跳出当前结构)" };
            for (int k = 3; k >= 0; k--) {
                bx -= bw;
                add_hot((RECT){bx, ly, bx + bw, ly + th}, HIT_NAV, k, nav_lbl[k], nav_tip[k], 0, 0, 0);
                bx -= S(3);
            }
        }
        ly += th + S(8);

        /* 5x5 Left Math Grid + 4x5 Always-Visible Numpad Grid */
        int rows = 5;
        int kgap = S(5);
        int zgap = S(12); /* clean visual gutter between Math Zone & Numpad */
        int total_key_w = lw - zgap - kgap * 7; /* 5 cols (4 gaps) + 4 cols (3 gaps) */
        int kw = total_key_w / 9;
        int left_zone_w = kw * 5 + kgap * 4;
        int right_zone_x = lx + left_zone_w + zgap;
        int kw_r = (lx + lw - right_zone_x - kgap * 3) / 4;

        int kh = (avail_bot - ly - kgap * (rows - 1)) / rows;
        if (kh > S(44)) kh = S(44);
        if (kh < S(30)) kh = S(30);

        kp_divider_x = lx + left_zone_w + zgap / 2;
        kp_grid_top = ly + S(2);
        kp_grid_bot = ly + rows * kh + (rows - 1) * kgap - S(2);

        /* Populate 5x5 Left Math Zone */
        for (int r = 0; r < 5; r++) {
            for (int c = 0; c < 5; c++) {
                int idx = r * 5 + c;
                const KeyDef *d = get_math_key(kp_tab, idx);
                int kx = lx + c * (kw + kgap);
                int ky = ly + r * (kh + kgap);
                add_hot_k((RECT){kx, ky, kx + kw, ky + kh}, HIT_KP_MATH, idx, d->label, d->tip, 0, 0, 0, d->style, d->glyph);
            }
        }
        /* Populate 4x5 Right Numpad + Operators + Calculate CTA */
        for (int r = 0; r < 4; r++) {
            for (int c = 0; c < 4; c++) {
                int idx = r * 4 + c;
                const KeyDef *d = &kp_num[idx];
                int kx = right_zone_x + c * (kw_r + kgap);
                int ky = ly + r * (kh + kgap);
                int w_use = (c == 3) ? (lx + lw - kx) : kw_r;
                add_hot_k((RECT){kx, ky, kx + w_use, ky + kh}, HIT_KP_NUM, idx, d->label, d->tip, 0, 0, 0, d->style, d->glyph);
            }
        }
        /* Row 4 of Right Numpad: AC (col 0), Backspace (col 1), Calculate CTA (col 2..3) */
        {
            int ky = ly + 4 * (kh + kgap);
            int x0 = right_zone_x;
            int x1 = x0 + kw_r + kgap;
            int x2 = x1 + kw_r + kgap;
            add_hot_k((RECT){x0, ky, x0 + kw_r, ky + kh}, HIT_KP_NUM, 16, kp_num[16].label, kp_num[16].tip, 0, 0, 0, KS_DANGER, KG_TEXT);
            add_hot_k((RECT){x1, ky, x1 + kw_r, ky + kh}, HIT_KP_NUM, 17, kp_num[17].label, kp_num[17].tip, 0, 0, 0, KS_DANGER, KG_BACK);
            add_hot_k((RECT){x2, ky, lx + lw, ky + kh},   HIT_KP_NUM, 18, kp_num[18].label, kp_num[18].tip, 0, 1, 0, KS_CTA,    KG_TEXT);
        }
    } else if (mode == MATRIX) {
        /* Visual Interactive Bracketed Matrix Studio */
        position_win(med, 0, 0, 0, 0, 0);
        int has_b = field_used(1);
        int avail_h = (H - foot_h - S(14)) - ly;
        int foot_blk = S(36 + 14 + 26 + 32 + 10); /* CTA + gap + preset header + preset row */
        int mats_h = avail_h - foot_blk;
        int mh = has_b ? ((mats_h - S(10)) / 2) : mats_h;
        if (has_b) {
            if (mh > S(210)) mh = S(210);
            if (mh < S(138)) mh = S(138);
        } else {
            if (mh > S(290)) mh = S(290);
            if (mh < S(175)) mh = S(175);
        }
        matedit_set_title(mat_in[0], "矩阵 A");
        position_win(mat_in[0], lx, ly, lw, mh, 1);
        ly += mh + S(10);
        if (has_b) {
            matedit_set_title(mat_in[1], op == 8 ? "右端项 B" : "矩阵 B");
            position_win(mat_in[1], lx, ly, lw, mh, 1);
            ly += mh + S(10);
        }

        /* Action bar: Calculate CTA + Swap A↔B (when binary) + Clear */
        int ah = S(36), clr_w = S(58), sw_w = has_b ? S(72) : 0;
        int run_w = lw - clr_w - S(7) - (has_b ? sw_w + S(7) : 0);
        add_hot_k((RECT){lx, ly, lx + run_w, ly + ah}, HIT_RUN, 0, "计  算   ↵", "立即计算并生成分步推导 (Ctrl+回车 或 F5)", 0, 1, 0, KS_CTA, KG_TEXT);
        int ax = lx + run_w + S(7);
        if (has_b) {
            add_hot((RECT){ax, ly, ax + sw_w, ly + ah}, HIT_MAT_SWAP, 0, "A \xE2\x86\x94 B", "一键交换矩阵 A 与 B", 0, 0, 0);
            ax += sw_w + S(7);
        }
        add_hot((RECT){ax, ly, lx + lw, ly + ah}, HIT_CLEAR, 0, "清空", "将当前矩阵清零", 0, 0, 0);
        ly += ah + S(14);

        /* Preset header + Right-aligned Precision selector */
        kp_header_y = ly;
        {
            int pw = S(86), ph = S(22);
            char plbl[40];
            int d = selected_digits();
            if (d > 0) snprintf(plbl, sizeof plbl, "%d 位 ▾", d);
            else strcpy(plbl, "自动精度 ▾");
            add_hot((RECT){lx + lw - pw, ly, lx + lw, ly + ph}, HIT_PREC, 0, plbl, "切换自动双精度或高精度复数矩阵引擎", d > 0, 0, 0);
        }
        ly += S(26);
        int gap = S(6), pw = (lw - gap * 3) / 4, ph = S(31);
        for (int i = 0; i < 4; i++) {
            add_hot((RECT){lx + i * (pw + gap), ly, lx + i * (pw + gap) + pw, ly + ph},
                    HIT_PRESET, i, mat_presets[i].label, mat_presets[i].tip, 0, 0, 0);
        }
    } else {
        /* Beautified Descriptive Statistics Input Studio */
        position_win(med, 0, 0, 0, 0, 0);
        int eh = S(146);
        SetRect(&field_labs[0], lx, ly, lx + lw, ly + S(20));
        SetRect(&edit_frames[0], lx, ly + S(24), lx + lw, ly + S(24) + eh + S(10));
        position_win(field_hwnd(0), lx + S(11), ly + S(30), lw - S(22), eh - S(2), 1);
        ly += eh + S(44);

        /* Action Bar: Calculate CTA + Sort Ascending + Clear */
        int ah = S(36), clr_w = S(58), srt_w = S(84);
        int run_w = lw - clr_w - srt_w - S(14);
        add_hot_k((RECT){lx, ly, lx + run_w, ly + ah}, HIT_RUN, 0, "计  算   ↵", "计算精确统计指标并绘制直方图与箱线图 (Ctrl+回车 或 F5)", 0, 1, 0, KS_CTA, KG_TEXT);
        int sx = lx + run_w + S(7);
        add_hot((RECT){sx, ly, sx + srt_w, ly + ah}, HIT_STAT_SORT, 0, "升序整理", "按数值升序排列当前样本并保留分数形式", 0, 0, 0);
        add_hot((RECT){sx + srt_w + S(7), ly, lx + lw, ly + ah}, HIT_CLEAR, 0, "清空", "清空样本数据输入", 0, 0, 0);
        ly += ah + S(18);

        /* 2x2 Curated Dataset Preset Cards */
        kp_header_y = ly;
        ly += S(28);
        int gap = S(8), pw = (lw - gap) / 2, ph = S(52);
        for (int i = 0; i < 4; i++) {
            int r = i / 2, c = i % 2;
            int px = lx + c * (pw + gap);
            int py = ly + r * (ph + gap);
            int w_use = (c == 1) ? (lx + lw - px) : pw;
            add_hot((RECT){px, py, px + w_use, py + ph},
                    HIT_PRESET, i, stat_presets[i].label, stat_presets[i].tip, 0, 0, 0);
        }
        ly += ph * 2 + gap + S(14);
        stat_tip_y = ly;
    }

    /* ---- 3. Right Spacious Output & Interactive Graph / StatChart Stage ---- */
    int rpad = S(16);
    int r_x = rc_right.left + rpad;
    int r_w = (rc_right.right - rc_right.left) - rpad * 2;
    int r_y = top_h + S(14);
    int r_avail_h = (H - foot_h) - r_y - S(14);
    int rgap = S(14);

    statchart_visible = (mode == STATS && answer && answer->stats.valid && !fullscreen_res && res_tab == 0);
    graph_visible = (!statchart_visible && answer && answer->plot.f[0] && !fullscreen_res && res_tab == 0);
    int bottom_visible = graph_visible || statchart_visible;
    int res_h = bottom_visible ? (r_avail_h * (statchart_visible ? 55 : 43)) / 100 : r_avail_h;
    if (bottom_visible && res_h < S(185)) res_h = S(185);
    if (bottom_visible && r_avail_h - res_h - rgap < S(210)) {
        res_h = r_avail_h - S(210) - rgap;
        if (res_h < S(140)) { graph_visible = 0; statchart_visible = 0; bottom_visible = 0; res_h = r_avail_h; }
    }
    SetRect(&rc_res_card, r_x, r_y, r_x + r_w, r_y + res_h);

    int hdr_y = r_y + S(10), hdr_h = S(28);
    int hrx = r_x + r_w - S(14);

    if (answer && res_tab == 0 && (answer->plot.f[0] || (mode == STATS && answer->stats.valid))) {
        int ew = S(28); hrx -= ew;
        add_hot((RECT){hrx, hdr_y, hrx + ew, hdr_y + hdr_h}, HIT_EXPAND_RES, 0,
                fullscreen_res ? "\xE2\x86\x99" : "\xE2\x86\x97",
                fullscreen_res ? "恢复结果与图表分栏" : "全屏展开结果视图", fullscreen_res, 0, 0);
        hrx -= S(6);
    }
    {
        int cpw = S(66); hrx -= cpw;
        add_hot((RECT){hrx, hdr_y, hrx + cpw, hdr_y + hdr_h}, HIT_COPY_MENU, 0, "复制 ▾",
                "复制 LaTeX / 纯文本结果 / 推导步骤", 0, 0, answer == NULL);
        hrx -= S(8);
    }
    if (res_tab == 0 || res_tab == 1) {
        int zw = S(26);
        hrx -= zw;
        add_hot((RECT){hrx, hdr_y, hrx + zw, hdr_y + hdr_h}, HIT_MV_ZOOM_IN, 0, "+", "放大视图 (Ctrl+滚轮)", 0, 0, 0);
        hrx -= S(3) + zw;
        add_hot((RECT){hrx, hdr_y, hrx + zw, hdr_y + hdr_h}, HIT_MV_ZOOM_OUT, 0, "\xE2\x88\x92", "缩小视图 (Ctrl+滚轮)", 0, 0, 0);
        hrx -= S(10);
    }
    {
        static const char *const rtabs[3] = { "结果", "步骤", "源码" };
        int tw = S(46), tot = tw * 3 + S(6);
        hrx -= tot;
        SetRect(&rc_res_tabs_track, hrx, hdr_y, hrx + tot, hdr_y + hdr_h);
        for (int k = 0; k < 3; k++) {
            int dis = (k == 1 && (!answer || !answer->steps[0]));
            add_hot((RECT){hrx + S(3) + k * tw, hdr_y + S(3), hrx + S(3) + (k + 1) * tw, hdr_y + hdr_h - S(3)},
                    HIT_RES_TAB, k, rtabs[k], k == 1 ? "查看完整推导与证明 (F6)" : NULL, res_tab == k, 0, dis);
        }
    }
    SetRectEmpty(&rc_exact_track);
    if (res_tab == 0 && has_exact_toggle()) {
        int ew = S(44), etot = ew * 2 + S(6);
        hrx -= S(8) + etot;
        SetRect(&rc_exact_track, hrx, hdr_y, hrx + etot, hdr_y + hdr_h);
        add_hot((RECT){hrx + S(3), hdr_y + S(3), hrx + S(3) + ew, hdr_y + hdr_h - S(3)},
                HIT_EXACT_TOGGLE, 0, "精确", "以精确分数 / 根式 / 符号闭式显示", !show_approx, 0, 0);
        add_hot((RECT){hrx + S(3) + ew, hdr_y + S(3), hrx + S(3) + ew * 2, hdr_y + hdr_h - S(3)},
                HIT_EXACT_TOGGLE, 1, "近似", "以十进制高精度小数显示", show_approx, 0, 0);
    }

    int body_x = r_x + S(10), body_y = r_y + S(48), body_w = r_w - S(20), body_h = res_h - S(58);
    position_win(mview, body_x, body_y, body_w, body_h, res_tab == 0);
    position_win(steps_view, body_x, body_y, body_w, body_h, res_tab == 1);
    position_win(raw_out, body_x + S(6), body_y + S(2), body_w - S(12), body_h - S(4), res_tab == 2);

    if (graph_visible) {
        int gy = r_y + res_h + rgap;
        int gh = (r_y + r_avail_h) - gy;
        SetRect(&rc_graph_card, r_x, gy, r_x + r_w, gy + gh);
        static const char *const gnames[5] = { "复位", "适配 Y", "+", "\xE2\x88\x92", "复制图" };
        static const int gwidths[5] = { 48, 58, 28, 28, 60 };
        int gx = r_x + r_w - S(14);
        int gby = gy + S(9), gbh = S(26);
        for (int i = 4; i >= 0; i--) {
            int gw = S(gwidths[i]); gx -= gw;
            add_hot((RECT){gx, gby, gx + gw, gby + gbh}, HIT_GRAPH_ACT, i, gnames[i], NULL, 0, 0, 0);
            gx -= S(5);
        }
        position_win(graph, r_x + S(6), gy + S(42), r_w - S(12), gh - S(48), 1);
        position_win(statchart, 0, 0, 0, 0, 0);
    } else if (statchart_visible) {
        int gy = r_y + res_h + rgap;
        int gh = (r_y + r_avail_h) - gy;
        SetRect(&rc_graph_card, r_x, gy, r_x + r_w, gy + gh);
        position_win(graph, 0, 0, 0, 0, 0);
        position_win(statchart, r_x + S(6), gy + S(42), r_w - S(12), gh - S(48), 1);
    } else {
        SetRectEmpty(&rc_graph_card);
        position_win(graph, 0, 0, 0, 0, 0);
        position_win(statchart, 0, 0, 0, 0, 0);
    }

    InvalidateRect(mainwin, NULL, FALSE);
}

/* ==================== Vector Mini-Glyphs for Full Math Keypad ==================== */

static void draw_keypad_glyph(HDC dc, const HotItem *it, COLORREF fg) {
    float x = (float)it->r.left, y = (float)it->r.top;
    float w = (float)(it->r.right - it->r.left), h = (float)(it->r.bottom - it->r.top);
    float cx = x + w * 0.5f, cy = y + h * 0.5f;
    float sc = (float)dpi / 96.0f;
    unsigned int col = RGB_TO_ARGB(fg);
    unsigned int box_c = RGB_ALPHA(ST_ACCENT, 195);
    unsigned int box_f = RGB_ALPHA(ST_ACCENT, 34);

    switch (it->kglyph) {
    case KG_FRAC: {
        float bw = 7.0f * sc, bh = 5.2f * sc;
        uid_fill_round(dc, cx - bw * 0.5f, cy - bh - 2.8f * sc, bw, bh, 1.5f, box_f);
        uid_stroke_round(dc, cx - bw * 0.5f, cy - bh - 2.8f * sc, bw, bh, 1.5f, box_c, 1.1f);
        uid_line(dc, cx - 8.5f * sc, cy, cx + 8.5f * sc, cy, col, 1.4f * sc);
        uid_fill_round(dc, cx - bw * 0.5f, cy + 2.8f * sc, bw, bh, 1.5f, box_f);
        uid_stroke_round(dc, cx - bw * 0.5f, cy + 2.8f * sc, bw, bh, 1.5f, box_c, 1.1f);
        return;
    }
    case KG_SQ:
        uid_text(dc, it->r.left, it->r.top + S(1), (int)w - S(6), (int)h, "x", key_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        uid_text(dc, it->r.left + S(9), it->r.top - S(4), (int)w - S(9), (int)h, "2", key_sub_f, ST_ACCENT_DARK, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    case KG_CUBE:
        uid_text(dc, it->r.left, it->r.top + S(1), (int)w - S(6), (int)h, "x", key_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        uid_text(dc, it->r.left + S(9), it->r.top - S(4), (int)w - S(9), (int)h, "3", key_sub_f, ST_ACCENT_DARK, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    case KG_INV:
        uid_text(dc, it->r.left - S(2), it->r.top + S(1), (int)w - S(6), (int)h, "x", key_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        uid_text(dc, it->r.left + S(11), it->r.top - S(4), (int)w - S(8), (int)h, "\xE2\x88\x92" "1", key_sub_f, ST_ACCENT_DARK, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    case KG_POW: {
        uid_text(dc, it->r.left, it->r.top + S(2), (int)w - S(8), (int)h, "x", key_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        float bs = 5.8f * sc;
        uid_fill_round(dc, cx + 2.2f * sc, cy - 8.0f * sc, bs, bs, 1.5f, box_f);
        uid_stroke_round(dc, cx + 2.2f * sc, cy - 8.0f * sc, bs, bs, 1.5f, box_c, 1.1f);
        return;
    }
    case KG_EXP: {
        uid_text(dc, it->r.left, it->r.top + S(2), (int)w - S(8), (int)h, "e", key_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        float bs = 5.8f * sc;
        uid_fill_round(dc, cx + 2.2f * sc, cy - 8.0f * sc, bs, bs, 1.5f, box_f);
        uid_stroke_round(dc, cx + 2.2f * sc, cy - 8.0f * sc, bs, bs, 1.5f, box_c, 1.1f);
        return;
    }
    case KG_POW10: {
        uid_text(dc, it->r.left - S(2), it->r.top + S(2), (int)w - S(7), (int)h, "10", key_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        float bs = 5.5f * sc;
        uid_fill_round(dc, cx + 5.5f * sc, cy - 8.0f * sc, bs, bs, 1.5f, box_f);
        uid_stroke_round(dc, cx + 5.5f * sc, cy - 8.0f * sc, bs, bs, 1.5f, box_c, 1.1f);
        return;
    }
    case KG_SQRT: {
        float pts[10] = { cx - 9.0f*sc, cy + 1.0f*sc, cx - 7.0f*sc, cy - 0.5f*sc, cx - 4.8f*sc, cy + 6.2f*sc, cx - 1.8f*sc, cy - 6.2f*sc, cx + 8.5f*sc, cy - 6.2f*sc };
        uid_polyline(dc, pts, 5, col, 1.3f * sc);
        float bs = 6.5f * sc;
        uid_fill_round(dc, cx + 0.5f*sc, cy - 2.8f*sc, bs, bs, 1.5f, box_f);
        uid_stroke_round(dc, cx + 0.5f*sc, cy - 2.8f*sc, bs, bs, 1.5f, box_c, 1.0f);
        return;
    }
    case KG_CBRT:
    case KG_NROOT: {
        uid_text(dc, (int)(cx - 14.5f*sc), (int)(cy - 9.0f*sc), S(10), S(11),
                 it->kglyph == KG_CBRT ? "3" : "n",
                 key_sub_f, ST_ACCENT_DARK, DT_RIGHT | DT_VCENTER | DT_SINGLELINE);
        float pts[10] = { cx - 7.0f*sc, cy + 1.5f*sc, cx - 5.2f*sc, cy, cx - 3.0f*sc, cy + 6.2f*sc, cx, cy - 6.2f*sc, cx + 9.5f*sc, cy - 6.2f*sc };
        uid_polyline(dc, pts, 5, col, 1.3f * sc);
        float bs = 6.0f * sc;
        uid_fill_round(dc, cx + 2.2f*sc, cy - 2.5f*sc, bs, bs, 1.5f, box_f);
        uid_stroke_round(dc, cx + 2.2f*sc, cy - 2.5f*sc, bs, bs, 1.5f, box_c, 1.0f);
        return;
    }
    case KG_ABS: {
        float bs = 7.0f * sc;
        uid_line(dc, cx - 7.0f*sc, cy - 6.2f*sc, cx - 7.0f*sc, cy + 6.2f*sc, col, 1.35f * sc);
        uid_fill_round(dc, cx - bs*0.5f, cy - bs*0.5f, bs, bs, 1.5f, box_f);
        uid_stroke_round(dc, cx - bs*0.5f, cy - bs*0.5f, bs, bs, 1.5f, box_c, 1.0f);
        uid_line(dc, cx + 7.0f*sc, cy - 6.2f*sc, cx + 7.0f*sc, cy + 6.2f*sc, col, 1.35f * sc);
        return;
    }
    case KG_PAREN: {
        float bs = 6.5f * sc;
        math_draw_paren(dc, cx - 9.0f*sc, cy - 6.5f*sc, 13.0f*sc, 0, fg, 1.3f * sc);
        uid_fill_round(dc, cx - bs*0.5f, cy - bs*0.5f, bs, bs, 1.5f, box_f);
        uid_stroke_round(dc, cx - bs*0.5f, cy - bs*0.5f, bs, bs, 1.5f, box_c, 1.0f);
        math_draw_paren(dc, cx + 4.8f*sc, cy - 6.5f*sc, 13.0f*sc, 1, fg, 1.3f * sc);
        return;
    }
    case KG_SIN2:
    case KG_COS2:
        uid_text(dc, it->r.left - S(2), it->r.top + S(1), (int)w - S(6), (int)h,
                 it->kglyph == KG_SIN2 ? "sin" : "cos", key_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        uid_text(dc, it->r.left + S(16), it->r.top - S(4), (int)w - S(16), (int)h, "2", key_sub_f, ST_ACCENT_DARK, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    case KG_BACK: {
        float pts[12] = { cx - 8.2f*sc, cy, cx - 3.2f*sc, cy - 5.2f*sc, cx + 7.8f*sc, cy - 5.2f*sc,
                          cx + 7.8f*sc, cy + 5.2f*sc, cx - 3.2f*sc, cy + 5.2f*sc, cx - 8.2f*sc, cy };
        uid_polyline(dc, pts, 6, col, 1.3f * sc);
        uid_line(dc, cx - 0.5f*sc, cy - 2.2f*sc, cx + 3.8f*sc, cy + 2.2f*sc, col, 1.3f * sc);
        uid_line(dc, cx + 3.8f*sc, cy - 2.2f*sc, cx - 0.5f*sc, cy + 2.2f*sc, col, 1.3f * sc);
        return;
    }
    default: {
        HFONT f = (it->kstyle == KS_NUM || it->kstyle == KS_OP) ? key_num_f
                : (strlen(it->label) > 4 ? tiny_f : key_f);
        uid_text(dc, it->r.left, it->r.top, (int)w, (int)h, it->label, f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    }
    }
}

/* ==================== Minimalist Studio Painting ==================== */

static void draw_hot_item(HDC dc, const HotItem *it, int is_hover, int is_down) {
    const UITheme *th = uid_theme();
    float x = (float)it->r.left, y = (float)it->r.top;
    float w = (float)(it->r.right - it->r.left), h = (float)(it->r.bottom - it->r.top);
    float sc = (float)dpi / 96.0f;

    if (it->kind == HIT_DOMAIN || it->kind == HIT_RES_TAB || it->kind == HIT_EXACT_TOGGLE) {
        if (it->active) {
            uid_fill_round(dc, x, y + 1.0f, w, h, (float)S(7), th->shadow2);
            uid_fill_round(dc, x, y, w, h, (float)S(7), RGB_TO_ARGB(ST_SURFACE));
        } else if (is_hover && !it->disabled) {
            uid_fill_round(dc, x, y, w, h, (float)S(7), RGB_ALPHA(ST_SURFACE, 135));
        }
        COLORREF fg = it->disabled ? ST_BORDER_HI : (it->active ? ST_ACCENT_DARK : (is_hover ? ST_INK : ST_MUTED));
        uid_text(dc, it->r.left, it->r.top, (int)w, (int)h, it->label,
                 it->kind == HIT_DOMAIN ? tab_f : pill_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    }

    if (it->kind == HIT_PROB_DIST) {
        unsigned int bg = it->active ? RGB_TO_ARGB(ST_ACCENT_SOFT)
                        : (is_down ? th->pill_down_bg : (is_hover ? th->pill_hover_bg : RGB_TO_ARGB(ST_CARD_SOFT)));
        unsigned int br = it->active ? RGB_TO_ARGB(ST_ACCENT)
                        : (is_hover ? th->pill_hover_brd : RGB_TO_ARGB(ST_BORDER));
        uid_fill_round(dc, x, y, w, h, (float)S(7), bg);
        uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, (float)S(7), br, it->active ? 1.25f : 1.0f);
        uid_text(dc, it->r.left, it->r.top, (int)w, (int)h, it->label,
                 it->active ? pill_f : tiny_f, it->active ? ST_ACCENT_DARK : ST_INK_SOFT,
                 DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    }

    if (it->kind == HIT_PRESET && mode == STATS) {
        unsigned int bg = is_down ? th->pill_down_bg : (is_hover ? th->pill_hover_bg : RGB_TO_ARGB(ST_CARD_SOFT));
        unsigned int br = is_hover ? RGB_TO_ARGB(ST_ACCENT) : RGB_TO_ARGB(ST_BORDER);
        uid_fill_round(dc, x, y, w, h, (float)S(9), bg);
        uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, (float)S(9), br, is_hover ? 1.25f : 1.0f);
        uid_fill_round(dc, x + (float)S(3), y + (float)S(10), (float)S(3), h - (float)S(20), 1.5f,
                       is_hover ? RGB_TO_ARGB(ST_ACCENT) : RGB_ALPHA(ST_ACCENT, 130));
        int tx = it->r.left + S(13), tw = (int)w - S(18);
        uid_text(dc, tx, it->r.top + S(7), tw, S(18), it->label, pill_f, ST_INK, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        uid_text(dc, tx, it->r.top + S(27), tw, S(16), it->tip, tiny_f, ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
        return;
    }

    if (it->kind == HIT_TASK) {
        unsigned int bg = it->active ? RGB_TO_ARGB(ST_ACCENT_SOFT)
                        : (is_hover ? RGB_TO_ARGB(ST_CARD_SOFT) : RGB_TO_ARGB(ST_SURFACE));
        unsigned int br = it->active ? RGB_TO_ARGB(ST_ACCENT)
                        : (is_hover ? RGB_TO_ARGB(ST_BORDER_HI) : RGB_TO_ARGB(ST_BORDER));
        uid_fill_round(dc, x, y, w, h, (float)S(8), bg);
        uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, (float)S(8), br, it->active ? 1.3f : 1.0f);
        uid_text(dc, it->r.left, it->r.top, (int)w, (int)h, it->label,
                 it->active ? tab_f : normal, it->active ? ST_ACCENT_DARK : ST_INK_SOFT,
                 DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    }

    if (it->kind == HIT_KP_TAB) {
        if (it->active) {
            uid_fill_round(dc, x, y, w, h, (float)S(7), RGB_TO_ARGB(ST_ACCENT_SOFT));
            uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, (float)S(7), RGB_TO_ARGB(ST_ACCENT), 1.1f);
        } else if (is_hover) {
            uid_fill_round(dc, x, y, w, h, (float)S(7), RGB_TO_ARGB(ST_CARD_SOFT));
        }
        uid_text(dc, it->r.left, it->r.top, (int)w, (int)h, it->label, pill_f,
                 it->active ? ST_ACCENT_DARK : ST_MUTED, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    }

    if (it->primary || it->kstyle == KS_CTA) {
        unsigned int c1 = is_down ? ARGB_MK(255, 11, 108, 100)
                        : (is_hover ? ARGB_MK(255, 16, 168, 154) : RGB_TO_ARGB(ST_ACCENT));
        unsigned int c2 = is_down ? ARGB_MK(255, 9, 92, 85) : ARGB_MK(255, 13, 122, 113);
        uid_fill_grad_round(dc, x, y, w, h, (float)S(8), c1, c2, 1);
        if (it->kstyle == KS_CTA) {
            uid_text(dc, it->r.left, it->r.top, (int)w - S(16), (int)h, "计 算", tab_f,
                     RGB(255, 255, 255), DT_CENTER | DT_VCENTER | DT_SINGLELINE);
            float ax = x + w * 0.5f + 16.0f * sc, ay = y + h * 0.5f;
            float rpts[6] = { ax + 7.5f*sc, ay - 3.5f*sc, ax + 7.5f*sc, ay + 2.0f*sc, ax - 1.5f*sc, ay + 2.0f*sc };
            uid_polyline(dc, rpts, 3, ARGB_MK(235, 255, 255, 255), 1.45f * sc);
            float hpts[6] = { ax + 1.5f*sc, ay - 0.8f*sc, ax - 1.5f*sc, ay + 2.0f*sc, ax + 1.5f*sc, ay + 4.8f*sc };
            uid_polyline(dc, hpts, 3, ARGB_MK(235, 255, 255, 255), 1.45f * sc);
        } else {
            uid_text(dc, it->r.left, it->r.top, (int)w, (int)h, it->label, tab_f,
                     RGB(255, 255, 255), DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        }
        return;
    }

    if (it->kind == HIT_THEME) {
        unsigned int bg = is_hover ? RGB_TO_ARGB(ST_CARD_SOFT) : RGB_TO_ARGB(ST_TOPBAR);
        uid_fill_round(dc, x, y, w, h, (float)S(7), bg);
        uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, (float)S(7), RGB_TO_ARGB(ST_BORDER), 1.0f);
        float icx = x + w * 0.5f, icy = y + h * 0.5f;
        if (uid_is_dark()) {
            float r = 4.0f * sc;
            uid_fill_ellipse(dc, icx - r, icy - r, r * 2.0f, r * 2.0f, ARGB_MK(255, 251, 191, 36));
            for (int k = 0; k < 8; k++) {
                static const float dx[8] = {1, 0.71f, 0, -0.71f, -1, -0.71f, 0, 0.71f};
                static const float dy[8] = {0, 0.71f, 1, 0.71f, 0, -0.71f, -1, -0.71f};
                uid_line(dc, icx + dx[k]*5.6f*sc, icy + dy[k]*5.6f*sc, icx + dx[k]*7.6f*sc, icy + dy[k]*7.6f*sc,
                         ARGB_MK(255, 251, 191, 36), 1.2f * sc);
            }
        } else {
            float r = 5.4f * sc;
            uid_fill_ellipse(dc, icx - r, icy - r, r * 2.0f, r * 2.0f, RGB_TO_ARGB(ST_INK_SOFT));
            uid_fill_ellipse(dc, icx - r * 0.32f, icy - r * 1.15f, r * 1.75f, r * 1.75f, bg);
        }
        return;
    }

    /* Keypad Buttons with Crisp Visual Hierarchy (Num / Op / Danger / Math) */
    if (it->kind == HIT_KP_MATH || it->kind == HIT_KP_NUM) {
        unsigned int bg = RGB_TO_ARGB(ST_CARD_SOFT);
        unsigned int br = RGB_TO_ARGB(ST_BORDER);
        COLORREF fg = ST_INK_SOFT;

        if (it->kstyle == KS_NUM) {
            bg = is_down ? th->pill_down_bg : (is_hover ? th->pill_hover_bg : RGB_TO_ARGB(ST_SURFACE));
            fg = ST_INK;
        } else if (it->kstyle == KS_OP) {
            bg = is_down ? RGB_TO_ARGB(ST_ACCENT_SOFT) : (is_hover ? RGB_TO_ARGB(ST_ACCENT_SOFT) : RGB_TO_ARGB(ST_TRACK));
            br = is_hover ? RGB_TO_ARGB(ST_ACCENT) : RGB_TO_ARGB(ST_BORDER);
            fg = ST_ACCENT_DARK;
        } else if (it->kstyle == KS_DANGER) {
            bg = is_down ? RGB_TO_ARGB(ST_WARN_BG) : (is_hover ? RGB_TO_ARGB(ST_WARN_BG) : RGB_TO_ARGB(ST_CARD_SOFT));
            br = is_hover ? RGB_ALPHA(ST_WARN_FG, 150) : RGB_TO_ARGB(ST_BORDER);
            fg = ST_WARN_FG;
        } else {
            bg = is_down ? th->pill_down_bg : (is_hover ? th->pill_hover_bg : RGB_TO_ARGB(ST_SURFACE));
            br = is_hover ? th->pill_hover_brd : RGB_TO_ARGB(ST_BORDER);
            fg = ST_INK_SOFT;
        }

        if (!is_down) uid_fill_round(dc, x, y + 1.0f, w, h, (float)S(8), th->shadow1);
        uid_fill_round(dc, x, y, w, h, (float)S(8), bg);
        uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, (float)S(8), br, 1.0f);
        draw_keypad_glyph(dc, it, fg);
        return;
    }

    if (it->kind == HIT_OP_PILL && mode == MATRIX && (it->idx == 3 || it->idx == 6 || it->idx == 9)) {
        unsigned int bg = it->active ? RGB_TO_ARGB(ST_ACCENT_SOFT)
                        : (is_down ? th->pill_down_bg : (is_hover ? th->pill_hover_bg : RGB_TO_ARGB(ST_CARD_SOFT)));
        unsigned int br = it->active ? RGB_TO_ARGB(ST_ACCENT) : (is_hover ? th->pill_hover_brd : RGB_TO_ARGB(ST_BORDER));
        uid_fill_round(dc, x, y, w, h, (float)S(7), bg);
        uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, (float)S(7), br, 1.0f);
        COLORREF fg = it->active ? ST_ACCENT_DARK : ST_INK_SOFT;
        const char *sup = (it->idx == 3) ? "\xE2\x88\x92" "1" : (it->idx == 6 ? "T" : "H");
        uid_text(dc, it->r.left - S(3), it->r.top + S(1), (int)w - S(6), (int)h, "A", key_f, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        uid_text(dc, it->r.left + S(10), it->r.top - S(4), (int)w - S(6), (int)h, sup, key_sub_f,
                 it->active ? ST_ACCENT_DARK : ST_ACCENT_DARK, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        return;
    }

    /* Standard Toolbar / Navigation / Variant / Utility Pills */
    unsigned int bg = it->disabled ? RGB_TO_ARGB(ST_CARD_SOFT)
                    : (it->active ? RGB_TO_ARGB(ST_ACCENT_SOFT)
                    : (is_down ? th->pill_down_bg : (is_hover ? th->pill_hover_bg : RGB_TO_ARGB(ST_CARD_SOFT))));
    unsigned int br = it->disabled ? RGB_ALPHA(ST_BORDER, 130)
                    : (it->active ? RGB_TO_ARGB(ST_ACCENT) : (is_hover ? th->pill_hover_brd : RGB_TO_ARGB(ST_BORDER)));
    uid_fill_round(dc, x, y, w, h, (float)S(7), bg);
    uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, (float)S(7), br, 1.0f);
    COLORREF dis_fg = uid_is_dark() ? RGB(78, 92, 114) : RGB(180, 190, 204);
    COLORREF fg = it->disabled ? dis_fg : (it->active ? ST_ACCENT_DARK : ST_INK_SOFT);
    HFONT f = (it->kind == HIT_UNDO || it->kind == HIT_REDO || it->kind == HIT_NAV) ? heading : smallfont;
    UINT align = (it->kind == HIT_VARIANT || it->kind == HIT_OP_MENU)
                 ? (DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS)
                 : (DT_CENTER | DT_VCENTER | DT_SINGLELINE);
    int pad_l = (it->kind == HIT_VARIANT || it->kind == HIT_OP_MENU) ? S(10) : 0;
    uid_text(dc, it->r.left + pad_l, it->r.top, (int)w - pad_l * 2, (int)h, it->label, f, fg, align);
}

static void paint(HDC dc) {
    fill(dc, rc_topbar.left, rc_topbar.top, rc_topbar.right, rc_topbar.bottom, ST_TOPBAR);
    fill(dc, rc_left.left, rc_left.top, rc_left.right - rc_left.left, rc_left.bottom - rc_left.top, ST_SURFACE);
    fill(dc, rc_right.left, rc_right.top, rc_right.right - rc_right.left, rc_right.bottom - rc_right.top, ST_BG);
    fill(dc, rc_footer.left, rc_footer.top, rc_footer.right, rc_footer.bottom - rc_footer.top, ST_TOPBAR);

    uid_begin(dc);

    uid_line(dc, 0, (float)rc_topbar.bottom - 1.0f, (float)W, (float)rc_topbar.bottom - 1.0f, RGB_TO_ARGB(ST_BORDER), 1.0f);
    uid_line(dc, (float)rc_left.right, (float)rc_left.top, (float)rc_left.right, (float)rc_left.bottom, RGB_TO_ARGB(ST_BORDER), 1.0f);
    uid_line(dc, 0, (float)rc_footer.top, (float)W, (float)rc_footer.top, RGB_TO_ARGB(ST_BORDER), 1.0f);

    /* Top Bar Brand + Segmented Track */
    float emb = (float)S(28);
    uid_draw_emblem(dc, (float)S(16), ((float)rc_topbar.bottom - emb) * 0.5f, emb);
    uid_text(dc, S(52), 0, S(162), rc_topbar.bottom, "Shinkou MathDesk", brand_f, ST_INK, DT_LEFT | DT_VCENTER | DT_SINGLELINE);

    uid_fill_round(dc, (float)rc_domain_track.left, (float)rc_domain_track.top,
                   (float)(rc_domain_track.right - rc_domain_track.left),
                   (float)(rc_domain_track.bottom - rc_domain_track.top),
                   (float)S(9), RGB_TO_ARGB(ST_TRACK));

    /* Left Studio Secondary Fields & Keypad Dividers */
    for (int i = 0; i < NARGS; i++) {
        if (field_labs[i].right > field_labs[i].left) {
            if (mode == STATS && i == 0) {
                uid_text(dc, field_labs[0].left + S(2), field_labs[0].top, S(130), field_labs[0].bottom - field_labs[0].top,
                         "样本数据序列", pill_f, ST_INK_SOFT, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
                int ncnt = count_sample_tokens();
                char cbadge[64];
                snprintf(cbadge, sizeof cbadge, "共 %d 项  ·  支持分数", ncnt);
                int bw = uid_measure_text(dc, cbadge, tiny_f) + S(18);
                uid_badge(dc, field_labs[0].right - bw, field_labs[0].top, S(20), ST_ACCENT_SOFT, ST_ACCENT_DARK, cbadge, tiny_f);
            } else {
                uid_text(dc, field_labs[i].left + S(2), field_labs[i].top,
                         field_labs[i].right - field_labs[i].left, field_labs[i].bottom - field_labs[i].top,
                         field_label(i), tiny_f, ST_MUTED, DT_LEFT | DT_SINGLELINE);
            }
        }
        if (edit_frames[i].right > edit_frames[i].left) {
            int foc = (GetFocus() == field_hwnd(i));
            uid_fill_round(dc, (float)edit_frames[i].left, (float)edit_frames[i].top,
                           (float)(edit_frames[i].right - edit_frames[i].left),
                           (float)(edit_frames[i].bottom - edit_frames[i].top),
                           (float)S(8), foc ? RGB_TO_ARGB(ST_SURFACE) : RGB_TO_ARGB(ST_CARD_SOFT));
            uid_stroke_round(dc, (float)edit_frames[i].left + 0.5f, (float)edit_frames[i].top + 0.5f,
                             (float)(edit_frames[i].right - edit_frames[i].left) - 1.0f,
                             (float)(edit_frames[i].bottom - edit_frames[i].top) - 1.0f,
                             (float)S(8), foc ? RGB_TO_ARGB(ST_ACCENT) : RGB_TO_ARGB(ST_BORDER), foc ? 1.5f : 1.0f);
        }
    }

    if (kp_header_y > 0 && !use_mathedit(mode)) {
        uid_line(dc, (float)S(18), (float)(kp_header_y - S(6)), (float)(rc_left.right - S(18)), (float)(kp_header_y - S(6)),
                 RGB_TO_ARGB(ST_BORDER), 1.0f);
        uid_text(dc, S(18), kp_header_y, S(220), S(22),
                 mode == MATRIX ? "快捷矩阵模板" : "精选样本数据集", pill_f, ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
    }
    if (mode == STATS && stat_tip_y > 0 && stat_tip_y + S(44) < rc_footer.top) {
        int tx = S(18), tw = (rc_left.right - rc_left.left) - S(36), th = S(44);
        uid_fill_round(dc, (float)tx, (float)stat_tip_y, (float)tw, (float)th, (float)S(8), RGB_TO_ARGB(ST_CARD_SOFT));
        uid_stroke_round(dc, (float)tx + 0.5f, (float)stat_tip_y + 0.5f, (float)tw - 1.0f, (float)th - 1.0f,
                         (float)S(8), RGB_TO_ARGB(ST_BORDER), 1.0f);
        uid_text(dc, tx + S(12), stat_tip_y + S(6), tw - S(24), th - S(12),
                 "支持空格、逗号或换行分隔；输入分数（如 1/2, 3/4）自动精确计算有理均值、方差与简化根式标准差。",
                 tiny_f, ST_MUTED, DT_LEFT | DT_WORDBREAK);
    }
    if (kp_divider_x > 0 && kp_grid_bot > kp_grid_top) {
        uid_line(dc, (float)kp_divider_x, (float)kp_grid_top, (float)kp_divider_x, (float)kp_grid_bot,
                 RGB_TO_ARGB(ST_BORDER), 1.0f);
    }

    /* Right Output Stage: Result Card */
    uid_card(dc, (float)rc_res_card.left, (float)rc_res_card.top,
             (float)(rc_res_card.right - rc_res_card.left),
             (float)(rc_res_card.bottom - rc_res_card.top), (float)S(12));
    {
        const char *rt = res_tab == 1 ? "推导与证明步骤" : (res_tab == 2 ? "纯文本源码" : (working ? "正在计算…" : (mode == STATS ? "统计指标总览" : "计算结果")));
        int tx = rc_res_card.left + S(16);
        int tw = uid_measure_text(dc, rt, sec_f);
        uid_text(dc, tx, rc_res_card.top + S(10), tw + S(8), S(28), rt, sec_f, ST_INK, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        if (res_tab == 0 && res_badge_kind > 0 && res_badge_text[0]) {
            COLORREF bbg = res_badge_kind == 2 ? ST_WARN_BG : (res_badge_kind == 3 ? ST_INFO_BG : ST_OK_BG);
            COLORREF bfg = res_badge_kind == 2 ? ST_WARN_FG : (res_badge_kind == 3 ? ST_INFO_FG : ST_OK_FG);
            int bx = tx + tw + S(10);
            int limit_x = (rc_exact_track.right > rc_exact_track.left) ? rc_exact_track.left : rc_res_tabs_track.left;
            if (bx + S(98) < limit_x) {
                uid_badge(dc, bx, rc_res_card.top + S(13), S(22), bbg, bfg, res_badge_text, tiny_f);
            }
        }
    }
    if (rc_exact_track.right > rc_exact_track.left) {
        uid_fill_round(dc, (float)rc_exact_track.left, (float)rc_exact_track.top,
                       (float)(rc_exact_track.right - rc_exact_track.left),
                       (float)(rc_exact_track.bottom - rc_exact_track.top),
                       (float)S(8), RGB_TO_ARGB(ST_TRACK));
    }
    uid_fill_round(dc, (float)rc_res_tabs_track.left, (float)rc_res_tabs_track.top,
                   (float)(rc_res_tabs_track.right - rc_res_tabs_track.left),
                   (float)(rc_res_tabs_track.bottom - rc_res_tabs_track.top),
                   (float)S(8), RGB_TO_ARGB(ST_TRACK));
    uid_line(dc, (float)(rc_res_card.left + S(14)), (float)(rc_res_card.top + S(44)),
             (float)(rc_res_card.right - S(14)), (float)(rc_res_card.top + S(44)), RGB_TO_ARGB(ST_BORDER), 1.0f);

    /* Right Output Stage: Graph or StatChart Card */
    if (graph_visible || statchart_visible) {
        uid_card(dc, (float)rc_graph_card.left, (float)rc_graph_card.top,
                 (float)(rc_graph_card.right - rc_graph_card.left),
                 (float)(rc_graph_card.bottom - rc_graph_card.top), (float)S(12));
        uid_text(dc, rc_graph_card.left + S(16), rc_graph_card.top + S(8), S(280), S(28),
                 statchart_visible ? "分布直方图 · 正态拟合与箱线图" : (mode == PROB ? "概率分布曲线" : "函数图像"),
                 sec_f, ST_INK, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        if (statchart_visible) {
            uid_text(dc, rc_graph_card.right - S(200), rc_graph_card.top + S(8), S(184), S(28),
                     "悬停柱体查看区间频数", tiny_f, ST_MUTED, DT_RIGHT | DT_VCENTER | DT_SINGLELINE);
        }
        uid_line(dc, (float)(rc_graph_card.left + S(14)), (float)(rc_graph_card.top + S(40)),
                 (float)(rc_graph_card.right - S(14)), (float)(rc_graph_card.top + S(40)), RGB_TO_ARGB(ST_BORDER), 1.0f);
    }

    /* Bottom Quiet Micro-Bar */
    {
        const char *htip = (hover_hot >= 0 && hover_hot < nhot && hot[hover_hot].tip[0]) ? hot[hover_hot].tip : NULL;
        const char *sline = toast_msg[0] ? toast_msg : (htip ? htip : (status_msg[0] ? status_msg : modes[mode].hint));
        COLORREF scol = toast_msg[0] ? ST_OK_FG : (htip ? ST_ACCENT_DARK : (invalid ? ST_WARN_FG : ST_MUTED));
        unsigned int dot_c = toast_msg[0] ? RGB_TO_ARGB(ST_OK_FG)
                           : (invalid ? RGB_TO_ARGB(ST_WARN_FG)
                           : (working || dirty ? ARGB_MK(255, 245, 158, 11) : RGB_TO_ARGB(ST_ACCENT)));
        int fy = rc_footer.top, fh = rc_footer.bottom - rc_footer.top;
        uid_fill_ellipse(dc, (float)S(16), (float)(fy + (fh - S(7)) / 2), (float)S(7), (float)S(7), dot_c);
        uid_text(dc, S(29), fy, W - S(250), fh, sline, tiny_f, scol, DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);

        char hw[80];
        snprintf(hw, sizeof hw, "%s  ·  %s", matrix_cpu(),
                 accelerated == 1 ? "Direct2D GPU" : (accelerated == 0 ? "GDI" : "引擎就绪"));
        uid_text(dc, W - S(210), fy, S(194), fh, hw, tiny_f, ST_MUTED, DT_RIGHT | DT_VCENTER | DT_SINGLELINE);
    }

    for (int i = 0; i < nhot; i++) {
        draw_hot_item(dc, &hot[i], i == hover_hot, i == down_hot);
    }

    uid_end();
}

/* ==================== Actions, Menus & Mode Switching ==================== */

static void show_toast(const char *msg) {
    snprintf(toast_msg, sizeof toast_msg, "%s", msg);
    SetTimer(mainwin, TIMER_TOAST, 2200, NULL);
    InvalidateRect(mainwin, &rc_footer, FALSE);
}

static void toggle_theme(void) {
    uid_set_dark(!uid_is_dark());
    rebuild_theme_brushes();
    uid_apply_titlebar_theme(mainwin, ST_TOPBAR, ST_INK, uid_is_dark());
    layout();
    if (med) mathedit_refresh_theme(med);
    if (mview) InvalidateRect(mview, NULL, FALSE);
    if (steps_view) InvalidateRect(steps_view, NULL, FALSE);
    if (graph) graph_refresh_theme(graph);
    if (statchart) statchart_refresh_theme(statchart);
    if (raw_out) InvalidateRect(raw_out, NULL, TRUE);
    for (int i = 0; i < NARGS; i++) if (inputs[i]) InvalidateRect(inputs[i], NULL, TRUE);
    for (int i = 0; i < 2; i++) if (multi_in[i]) InvalidateRect(multi_in[i], NULL, TRUE);
    for (int i = 0; i < 2; i++) if (mat_in[i]) matedit_refresh_theme(mat_in[i]);
    show_toast(uid_is_dark() ? "已切换暗夜主题" : "已切换清爽浅色主题");
}

static void copy_utf8_to_clipboard(const char *utf8) {
    if (!utf8 || !utf8[0]) return;
    wchar_t *ws = uid_to_wide(utf8, 1);
    if (!ws) return;
    size_t bytes = (wcslen(ws) + 1) * sizeof(wchar_t);
    HGLOBAL hg = GlobalAlloc(GMEM_MOVEABLE, bytes);
    if (hg) {
        void *p = GlobalLock(hg);
        if (p) { memcpy(p, ws, bytes); GlobalUnlock(hg); }
        if (OpenClipboard(mainwin)) { EmptyClipboard(); SetClipboardData(CF_UNICODETEXT, hg); CloseClipboard(); }
        else GlobalFree(hg);
    }
    free(ws);
}

static void save_current_inputs(void) {
    saved_ops[mode] = op;
    for (int i = 0; i < NARGS; i++) {
        if (field_used(i)) {
            free(saved[mode][i]);
            saved[mode][i] = read_field_value(i);
        }
    }
}

static void select_mode(int new_mode, int reset_defaults) {
    if (!reset_defaults) save_current_inputs();
    changing = 1;
    mode = new_mode;
    find_mode_location(mode, &cur_domain, &cur_task, &cur_var);
    op = reset_defaults ? 0 : saved_ops[mode];
    if (op >= op_count(mode)) op = 0;
    if (mode == PROB) { kp_tab = 3; prob_dist_sel = 0; }
    else if (kp_tab == 3) kp_tab = 0;
    res_tab = 0;
    show_approx = 0;
    fullscreen_res = 0;
    dirty = 0;
    invalid = 0;
    last_val_sig[0] = 0;
    strcpy(status_msg, modes[mode].hint);

    sync_editor_frame();
    for (int i = 0; i < NARGS; i++) {
        const char *val = (!reset_defaults && saved[mode][i]) ? saved[mode][i]
                        : (modes[mode].initial[i] ? modes[mode].initial[i] : "");
        write_field_value(i, val);
    }
    mathedit_set_error_state(med, 0);
    mathedit_set_placeholder(med, modes[mode].labels[0] ? modes[mode].labels[0] : "点击直接输入 2D 公式");

    changing = 0;
    layout();
    do_work(0);
}

static void show_variant_menu(RECT anchor) {
    const TaskGroup *tg = &domains[cur_domain].tasks[cur_task];
    HMENU m = CreatePopupMenu();
    for (int v = 0; v < tg->nvar; v++) {
        wchar_t *w = uid_to_wide(tg->vars[v].name, 0);
        if (w) { AppendMenuW(m, MF_STRING | (v == cur_var ? MF_CHECKED : 0), (UINT_PTR)(v + 1), w); free(w); }
    }
    POINT pt = {anchor.left, anchor.bottom + 4};
    ClientToScreen(mainwin, &pt);
    int sel = TrackPopupMenu(m, TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, mainwin, NULL);
    DestroyMenu(m);
    if (sel > 0 && sel - 1 != cur_var) select_mode(tg->vars[sel - 1].mode_id, 0);
}

static void show_op_menu(RECT anchor) {
    HMENU m = CreatePopupMenu();
    int n = op_count(mode);
    for (int i = 0; i < n; i++) {
        wchar_t *w = uid_to_wide(modes[mode].choices[i], 0);
        if (w) { AppendMenuW(m, MF_STRING | (i == op ? MF_CHECKED : 0), (UINT_PTR)(i + 1), w); free(w); }
    }
    POINT pt = {anchor.left, anchor.bottom + 4};
    ClientToScreen(mainwin, &pt);
    int sel = TrackPopupMenu(m, TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, mainwin, NULL);
    DestroyMenu(m);
    if (sel > 0 && sel - 1 != op) { op = sel - 1; sync_editor_frame(); layout(); do_work(0); }
}

static void show_precision_menu(RECT anchor) {
    HMENU m = CreatePopupMenu();
    for (int i = 0; i < (int)(sizeof digits_choices / sizeof *digits_choices); i++) {
        char item[48];
        if (i == 0) strcpy(item, "自动精度");
        else snprintf(item, sizeof item, "精密计算  %d 位", digits_choices[i]);
        wchar_t *w = uid_to_wide(item, 0);
        if (w) { AppendMenuW(m, MF_STRING | (i == precision_idx ? MF_CHECKED : 0), (UINT_PTR)(i + 1), w); free(w); }
    }
    POINT pt = {anchor.left, anchor.bottom + 4};
    ClientToScreen(mainwin, &pt);
    int sel = TrackPopupMenu(m, TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, mainwin, NULL);
    DestroyMenu(m);
    if (sel > 0) { precision_idx = sel - 1; layout(); do_work(0); }
}

static void show_copy_menu(RECT anchor) {
    HMENU m = CreatePopupMenu();
    AppendMenuW(m, MF_STRING | (answer ? 0 : MF_GRAYED), 1, L"复制结果 LaTeX");
    AppendMenuW(m, MF_STRING | (answer ? 0 : MF_GRAYED), 2, L"复制纯文本结果");
    AppendMenuW(m, MF_STRING | (answer && answer->steps[0] ? 0 : MF_GRAYED), 3, L"复制完整推导步骤");
    if (use_mathedit(mode)) {
        AppendMenuW(m, MF_SEPARATOR, 0, NULL);
        AppendMenuW(m, MF_STRING, 4, L"复制输入公式 LaTeX");
    }
    POINT pt = {anchor.left, anchor.bottom + 4};
    ClientToScreen(mainwin, &pt);
    int sel = TrackPopupMenu(m, TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, mainwin, NULL);
    DestroyMenu(m);
    if (sel == 1 && answer) {
        char tex[RESLEN] = {0};
        if (mathview_get_latex(mview, tex, sizeof tex) && tex[0]) { copy_utf8_to_clipboard(tex); show_toast("✓ 已复制结果 LaTeX"); }
        else { copy_utf8_to_clipboard(answer->out); show_toast("✓ 已复制纯文本结果"); }
    } else if (sel == 2 && answer) {
        const char *ptxt = (!show_approx && answer->exact[0] && (mode == MATRIX || mode == STATS || mode == POLY || mode == SOLVE || mode == DVAL || mode == SEQ))
                         ? answer->exact
                         : ((show_approx && answer->approx[0]) ? answer->approx : answer->out);
        copy_utf8_to_clipboard(ptxt);
        show_toast("✓ 已复制纯文本结果");
    }
    else if (sel == 3 && answer && answer->steps[0]) { copy_utf8_to_clipboard(answer->steps); show_toast("✓ 已复制完整推导步骤"); }
    else if (sel == 4) {
        char tex[4096] = {0};
        if (mathedit_get_latex(med, tex, sizeof tex) && tex[0]) { copy_utf8_to_clipboard(tex); show_toast("✓ 已复制输入公式 LaTeX"); }
    }
}

static void show_history_menu(RECT anchor) {
    if (nhist == 0) return;
    HMENU m = CreatePopupMenu();
    for (int i = 0; i < nhist; i++) {
        wchar_t *w = uid_to_wide(history[i].display, 0);
        if (w) { AppendMenuW(m, MF_STRING, (UINT_PTR)(i + 1), w); free(w); }
    }
    POINT pt = {anchor.right, anchor.bottom + 4};
    ClientToScreen(mainwin, &pt);
    int sel = TrackPopupMenu(m, TPM_RIGHTALIGN | TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, mainwin, NULL);
    DestroyMenu(m);
    if (sel > 0 && sel - 1 < nhist) {
        HistItem h = history[sel - 1];
        if (h.mode != mode) select_mode(h.mode, 0);
        op = h.op;
        write_field_value(0, h.expr);
        sync_editor_frame();
        layout();
        do_work(0);
    }
}

typedef struct { const char *expr; const char *tag; } ExampleEntry;

static void show_examples_menu(RECT anchor) {
    static const ExampleEntry risch_ex[] = {
        { "exp(x)/(1+exp(2*x))",                     "指数超越塔" },
        { "(2*x*ln(x)-1/x)/ln(x)^2*exp(x^2)",        "多层对数-指数 RDE" },
        { "(2*x*ln(x)+1/x)/ln(x)^2*exp(x^2)",        "RDE 严格非初等证明" },
        { "exp(y*x)*sin(z*x)",                       "含参复数实化" },
        { "ln(x)/(x+1)+ln(x+1)/x",                   "多重对数耦合" },
        { "(1+ln(x))*x^x",                           "幂指初等原函数" },
        { "x^x",                                     "xˣ 非初等证明" },
        { "(3*x+2)/sqrt(x^4+2*x^3+x^2+2*x+2)",       "Trager 超椭圆 Pell" },
        { "1/sqrt(x^3+1)",                           "椭圆积分非初等证明" },
        { "1/(1+x^4)^(1/4)",                         "Chebyshev 二项式" },
        { "sqrt((x+1)/(x-1))",                       "亏格 0 有理化" },
        { "1/(1+x+x^5)",                             "精确有限根和 RootSum" },
        { NULL, NULL }
    };
    static const ExampleEntry anti_ex[] = {
        { "1/(1+x^t)",           "参数批量族 t=1..6" },
        { "(1+x^2)/(1+x^4)",     "经典有理积分" },
        { "exp(2*x)*sin(3*x)",   "指数三角乘积" },
        { "x^2*exp(-x^2)",       "含 erf 闭式解" },
        { "sin(x^2)",            "菲涅耳积分 S(x)" },
        { "exp(x)/x",            "指数积分 Ei(x)" },
        { NULL, NULL }
    };
    static const ExampleEntry diff_ex[] = {
        { "sin(x)*exp(-x/4)",    "阻尼振荡高阶导" },
        { "ln(x+sqrt(x^2+1))",   "反双曲正弦求导" },
        { "atan(x)/(1+x^2)",     "有理-反三角求导" },
        { "x^x",                 "幂指函数求导" },
        { NULL, NULL }
    };
    static const ExampleEntry int1_ex[] = {
        { "sin(x)",              "区间 [0, π]" },
        { "exp(-x^2)",           "高斯钟形面积" },
        { "1/(1+x^2)",           "arctan 积分" },
        { "sin(x)/x",            "sinc 积分" },
        { NULL, NULL }
    };
    static const ExampleEntry solve_ex[] = {
        { "x^3-3*x=1",           "三次三实根" },
        { "cos(x)=x",            "不动点方程" },
        { "exp(-x)=x^2",         "超越方程" },
        { NULL, NULL }
    };
    static const ExampleEntry cplx_ex[] = {
        { "z^2",                 "复平方" },
        { "exp(i*pi)+1",         "欧拉恒等式" },
        { "(1+i)/(2-i)",         "复分式化简" },
        { "ln(-1)",              "主值复对数" },
        { NULL, NULL }
    };
    static const ExampleEntry big_ex[] = {
        { "1000!",               "千阶乘精确整数" },
        { "2^1024",              "高精度大幂" },
        { "pi",                  "圆周率 100 位" },
        { "sqrt(2)",             "根号 2 百位展开" },
        { NULL, NULL }
    };
    static const ExampleEntry eval_ex[] = {
        { "1/3 + 1/7",                   "精确有理分数 (= 10/21)" },
        { "sin(pi/6) + sqrt(2) + x^2",   "二次根式精确化简" },
        { "1/(1 + sqrt(2))",             "分母有理化 (= √2 − 1)" },
        { "sin(pi/4)^2 + cos(pi/4)^2",   "特殊三角恒等 (= 1)" },
        { "comb(10,3)/comb(20,3)",       "组合分数概率 (= 2/19)" },
        { "cos(1)",                      "一般无理数默认小数" },
        { NULL, NULL }
    };
    typedef struct { const char *expr, *a1, *a2; int op_set; const char *tag; } AnalysisEx;
    static const AnalysisEx prob_ex[] = {
        { "normcdf(x,0,1)",          "1.96",  NULL, 0, "标准正态 97.5% 分位 Φ(1.96)" },
        { "normcdf(x,0,1)",          "0",     NULL, 0, "正态对称中点 (= 1/2 精确)" },
        { "normpdf(x,0,1)",          "0",     NULL, 0, "标准正态峰值密度 f(0)" },
        { "binom(10,3,1/2)",         "0",     NULL, 1, "二项点概率 (= 15/128 精确)" },
        { "binomcdf(5,2,1/3)",       "0",     NULL, 1, "二项累积分布 (= 64/81 精确)" },
        { "poisson(2,3)",            "0",     NULL, 2, "泊松分布 λ=2, k=3" },
        { "expdf(x,1/2)",            "2",     NULL, 3, "指数分布密度 f(2), λ=1/2" },
        { "tcdf(x,10)",              "2.228", NULL, 4, "学生 t 分布 ν=10 累积概率" },
        { "comb(10,3)/comb(20,3)",   "0",     NULL, 5, "古典概型组合分数 (= 2/19 精确)" },
        { NULL, NULL, NULL, 0, NULL }
    };
    static const AnalysisEx limit_ex[] = {
        { "sin(x)/x",             "0",   NULL, 0, "第一重要极限 (= 1)" },
        { "(1+1/x)^x",            "inf", NULL, 0, "第二重要极限 (= e)" },
        { "(1-cos(x))/x^2",       "0",   NULL, 0, "0/0 洛必达法则 (= 1/2)" },
        { "(tan(x)-x)/x^3",       "0",   NULL, 0, "三阶洛必达 (= 1/3)" },
        { "sqrt(x^2+x)-x",        "inf", NULL, 0, "∞−∞ 有理化极限 (= 1/2)" },
        { "x^x",                  "0",   NULL, 1, "0^0 右极限 x→0⁺ (= 1)" },
        { "abs(x)/x",             "0",   NULL, 0, "左右极限不等 (不存在)" },
        { "sin(1/x)",             "0",   NULL, 0, "振荡发散极限 (不存在)" },
        { NULL, NULL, NULL, 0, NULL }
    };
    static const AnalysisEx seq_ex[] = {
        { "(1+1/n)^n",            "1", "10", 0, "自然常数极限序列 (→ e)" },
        { "1/n^2",                "1", "12", 0, "单调递减正项数列 (→ 0)" },
        { "(-1)^n/n",             "1", "12", 0, "交错收敛数列 (→ 0)" },
        { "(x+2/x)/2",            "2", "10", 1, "一阶递推 · 牛顿迭代求 √2" },
        { "x+y",                  "1", "1",  2, "二阶递推 · 斐波那契与黄金比" },
        { NULL, NULL, NULL, 0, NULL }
    };
    static const AnalysisEx series_ex[] = {
        { "1/n^2",                "1", NULL, 0, "巴塞尔问题 (= π²/6)" },
        { "(-1)^(n+1)/n",         "1", NULL, 0, "交错调和级数 (= ln 2)" },
        { "1/n!",                 "0", NULL, 0, "指数级数 (= e)" },
        { "1/2^n",                "1", NULL, 0, "几何级数 (= 1)" },
        { "(-1)^n/(2*n+1)",       "0", NULL, 0, "莱布尼茨级数 (= π/4)" },
        { "1/n^3",                "1", NULL, 0, "阿佩里常数 (= ζ(3))" },
        { "1/n",                  "1", NULL, 0, "调和级数 (发散)" },
        { "sin(x)",               "0", "7",  1, "泰勒展开 · sin(x) 七阶" },
        { "exp(x)",               "0", "6",  1, "泰勒展开 · eˣ 六阶" },
        { "ln(1+x)",              "0", "6",  1, "泰勒展开 · ln(1+x) 六阶" },
        { NULL, NULL, NULL, 0, NULL }
    };

    if (mode == LIMIT || mode == SEQ || mode == SERIES || mode == PROB) {
        const AnalysisEx *ax = (mode == LIMIT) ? limit_ex : (mode == SEQ ? seq_ex : (mode == SERIES ? series_ex : prob_ex));
        HMENU menu = CreatePopupMenu();
        for (int i = 0; ax[i].expr; i++) {
            char pretty[256] = {0}, display[384];
            MTree mt; mtree_init(&mt);
            int ok = mtree_parse(&mt, ax[i].expr) && mtree_to_unicode(&mt, 0, pretty, sizeof pretty);
            mtree_free(&mt);
            const char *txt = ok ? pretty : ax[i].expr;
            if (mode == LIMIT) {
                const char *ps = strcmp(ax[i].a1, "inf") == 0 ? "\xE2\x88\x9E" : ax[i].a1;
                const char *ds = ax[i].op_set == 1 ? "\xE2\x81\xBA" : (ax[i].op_set == 2 ? "\xE2\x81\xBB" : "");
                snprintf(display, sizeof display, "lim[x\xE2\x86\x92%s%s] %s\t%s", ps, ds, txt, ax[i].tag);
            } else if (mode == SERIES && ax[i].op_set == 0) {
                snprintf(display, sizeof display, "\xE2\x88\x91[n=%s..\xE2\x88\x9E] %s\t%s", ax[i].a1, txt, ax[i].tag);
            } else {
                snprintf(display, sizeof display, "%s\t%s", txt, ax[i].tag);
            }
            wchar_t *w = uid_to_wide(display, 0);
            if (w) { AppendMenuW(menu, MF_STRING, (UINT_PTR)(i + 1), w); free(w); }
        }
        POINT pt = {anchor.right, anchor.bottom + 4};
        ClientToScreen(mainwin, &pt);
        int sel = TrackPopupMenu(menu, TPM_RIGHTALIGN | TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, mainwin, NULL);
        DestroyMenu(menu);
        if (!sel) return;
        const AnalysisEx *e = &ax[sel - 1];
        changing = 1;
        if (mode == PROB) prob_dist_sel = e->op_set;
        else op = e->op_set;
        sync_editor_frame();
        write_field_value(0, e->expr);
        if (e->a1) write_field_value(1, e->a1);
        if (e->a2) write_field_value(2, e->a2);
        changing = 0;
        layout();
        do_work(0);
        return;
    }

    const ExampleEntry *items = (mode == RISCH) ? risch_ex
                              : (mode == ANTI || mode == FAMILY) ? anti_ex
                              : (mode == DIFF) ? diff_ex
                              : (mode == INT1) ? int1_ex
                              : (mode == SOLVE) ? solve_ex
                              : (mode == M_CPLX) ? cplx_ex
                              : (mode == EVAL) ? eval_ex
                              : (mode == M_BIG) ? big_ex : NULL;
    if (!items) { select_mode(mode, 1); return; }

    HMENU menu = CreatePopupMenu();
    for (int i = 0; items[i].expr; i++) {
        char pretty[256] = {0}, display[384];
        MTree mt; mtree_init(&mt);
        int ok = mtree_parse(&mt, items[i].expr) && mtree_to_unicode(&mt, 0, pretty, sizeof pretty);
        mtree_free(&mt);
        const char *txt = ok ? pretty : items[i].expr;
        if (mode == RISCH || mode == ANTI || mode == FAMILY)
            snprintf(display, sizeof display, "\xE2\x88\xAB  %s  dx\t%s", txt, items[i].tag);
        else
            snprintf(display, sizeof display, "%s\t%s", txt, items[i].tag);
        wchar_t *w = uid_to_wide(display, 0);
        if (w) { AppendMenuW(menu, MF_STRING, (UINT_PTR)(i + 1), w); free(w); }
    }
    POINT pt = {anchor.right, anchor.bottom + 4};
    ClientToScreen(mainwin, &pt);
    int sel = TrackPopupMenu(menu, TPM_RIGHTALIGN | TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, mainwin, NULL);
    DestroyMenu(menu);
    if (!sel) return;

    int target_mode = (items == anti_ex && sel == 1) ? FAMILY : (items == anti_ex ? ANTI : mode);
    if (target_mode != mode) select_mode(target_mode, 1);
    op = 0;
    write_field_value(0, items[sel - 1].expr);
    if (mode == M_BIG) write_field_value(1, sel <= 2 ? "0" : "100");
    sync_editor_frame();
    layout();
    do_work(0);
}

static void show_help(void) {
    MessageBoxW(mainwin,
      L"Shinkou MathDesk 3.0  ·  所见即所得 2D 公式科学计算工作台\n\n"
      L"【直接在 2D 公式上所见即所得输入】\n"
      L"· 点击公式内任意位置直接编辑真分式、根号、上标、绝对值与函数。\n"
      L"· 定积分上下限 ∫ₐᵇ、求导阶数 dⁿ/dxⁿ、极限趋近点 lim(x→x₀) 与级数起始项 Σ(n=n₀..∞) 均直接在 2D 公式上点击编辑！\n"
      L"· 键盘快捷键：/ 建分式 · ^ 建上标 · sqrt( 建根号 · exp( 建 eˣ · | 建绝对值 · 空格或 → 跳出当前层。\n"
      L"· 全面兼容中文输入法全角符号，支持 Ctrl+Z 撤销 / Ctrl+Y 重做 / 选中包裹 / 直接粘贴 LaTeX。\n\n"
      L"【全功能双区数学键盘（100+ 完整按键）】\n"
      L"· 左侧 5×5 按「基础 / 三角 / 特殊 / 概率」涵盖全部引擎函数与 2D 模板；\n"
      L"· 右侧常驻 4×5 数字键、四则运算、AC、退格与计算键；上方配 ← ↑ ↓ → 方向键与 ↶ ↷ 撤销重做。\n\n"
      L"【全局快捷键】\n"
      L"· 回车 / F5：计算    · F6：切换步骤视图    · Ctrl+L：全选公式    · Ctrl+D：浅色/暗夜主题",
      L"Shinkou MathDesk  ·  使用说明", MB_OK | MB_ICONINFORMATION);
}

static void trigger_hot(const HotItem *it) {
    if (it->disabled) return;
    int idx = it->idx;
    RECT rc = it->r;
    switch (it->kind) {
    case HIT_DOMAIN:
        if (idx >= 0 && idx < 6 && idx != cur_domain) {
            cur_domain = idx; cur_task = 0; cur_var = 0;
            select_mode(domains[cur_domain].tasks[0].vars[0].mode_id, 0);
        }
        break;
    case HIT_TASK:
        if (idx >= 0 && idx < domains[cur_domain].ntasks && idx != cur_task) {
            cur_task = idx; cur_var = 0;
            select_mode(domains[cur_domain].tasks[cur_task].vars[0].mode_id, 0);
        }
        break;
    case HIT_VARIANT: show_variant_menu(rc); break;
    case HIT_OP_PILL:
        if (idx != op) {
            changing = 1;
            op = idx;
            sync_editor_frame();
            if (mode == SERIES) {
                char *cur0 = read_field_value(0);
                if (op == 1) {
                    if (!cur0 || !cur0[0] || strcmp(cur0, "1/n^2") == 0 || (strchr(cur0, 'n') && !strchr(cur0, 'x'))) {
                        write_field_value(0, "sin(x)");
                    }
                    write_field_value(1, "0");
                    write_field_value(2, "7");
                } else {
                    if (!cur0 || !cur0[0] || strcmp(cur0, "sin(x)") == 0 || strcmp(cur0, "exp(x)") == 0 || strcmp(cur0, "ln(1+x)") == 0) {
                        write_field_value(0, "1/n^2");
                    }
                    write_field_value(1, "1");
                }
                free(cur0);
            } else if (mode == SEQ) {
                if (op == 0) { write_field_value(0, "(1+1/n)^n"); write_field_value(1, "1"); write_field_value(2, "10"); }
                else if (op == 1) { write_field_value(0, "(x+2/x)/2"); write_field_value(1, "2"); write_field_value(2, "10"); }
                else if (op == 2) { write_field_value(0, "x+y"); write_field_value(1, "1"); write_field_value(2, "1"); }
            }
            changing = 0;
            layout();
            do_work(0);
        }
        break;
    case HIT_OP_MENU:  show_op_menu(rc); break;
    case HIT_PREC:     show_precision_menu(rc); break;
    case HIT_EXAMPLES: show_examples_menu(rc); break;
    case HIT_HISTORY:  show_history_menu(rc); break;
    case HIT_THEME:    toggle_theme(); break;
    case HIT_HELP:     show_help(); break;
    case HIT_KP_TAB:
        if (idx >= 0 && idx < 4 && kp_tab != idx) { kp_tab = idx; layout(); }
        break;
    case HIT_NAV:
        if (use_mathedit(mode)) {
            static const MathNavDir dirs[4] = { MNAV_LEFT, MNAV_UP, MNAV_DOWN, MNAV_RIGHT };
            if (idx >= 0 && idx < 4) mathedit_nav(med, dirs[idx]);
        }
        break;
    case HIT_UNDO:
        if (use_mathedit(mode)) { mathedit_undo(med); SetFocus(med); sync_undo_buttons(); InvalidateRect(mainwin, &rc_left, FALSE); }
        break;
    case HIT_REDO:
        if (use_mathedit(mode)) { mathedit_redo(med); SetFocus(med); sync_undo_buttons(); InvalidateRect(mainwin, &rc_left, FALSE); }
        break;
    case HIT_KP_MATH:
        if (use_mathedit(mode) && idx >= 0 && idx < 25) {
            const KeyDef *d = get_math_key(kp_tab, idx);
            mathedit_insert_tpl(med, d->tpl, d->arg);
        }
        break;
    case HIT_KP_NUM:
        if (use_mathedit(mode) && idx >= 0 && idx < 19) {
            if (idx == 16) { mathedit_clear(med); SetFocus(med); }
            else if (idx == 18) { do_work(0); }
            else { mathedit_insert_tpl(med, kp_num[idx].tpl, kp_num[idx].arg); }
        }
        break;
    case HIT_RUN: do_work(0); break;
    case HIT_CLEAR:
        if (use_mathedit(mode)) mathedit_clear(med);
        else if (mode == MATRIX) {
            matedit_zero(mat_in[0]);
            if (field_used(1)) matedit_zero(mat_in[1]);
            SetFocus(mat_in[0]);
        } else {
            for (int i = 0; i < NARGS; i++) if (field_used(i)) set_edit_text(field_hwnd(i), "");
            SetFocus(field_hwnd(0));
        }
        schedule_check();
        break;
    case HIT_MAT_SWAP:
        if (mode == MATRIX && field_used(1)) {
            char *ta = read_field_value(0), *tb = read_field_value(1);
            if (ta && tb) {
                write_field_value(0, tb);
                write_field_value(1, ta);
                do_work(0);
                show_toast("✓ 已交换矩阵 A 与 B");
            }
            free(ta); free(tb);
        }
        break;
    case HIT_STAT_SORT:
        if (mode == STATS) {
            sort_stats_input();
            show_toast("✓ 已按升序整理样本序列");
        }
        break;
    case HIT_PROB_DIST:
        if (mode == PROB && idx >= 0 && idx < 6) {
            prob_dist_sel = idx;
            changing = 1;
            write_field_value(0, prob_dists[idx].expr);
            write_field_value(1, prob_dists[idx].xval);
            changing = 0;
            layout();
            do_work(0);
        }
        break;
    case HIT_EXACT_TOGGLE:
        if ((idx == 0 || idx == 1) && show_approx != idx) {
            show_approx = idx;
            sync_raw_text();
            present_answer_2d();
            layout();
        }
        break;
    case HIT_PRESET:
        if (mode == MATRIX && idx >= 0 && idx < 4) {
            if (mat_presets[idx].force_op >= 0) {
                op = mat_presets[idx].force_op;
                layout();
            }
            write_field_value(0, mat_presets[idx].a0);
            if (mat_presets[idx].a1) write_field_value(1, mat_presets[idx].a1);
            if (mat_presets[idx].a0[0]) do_work(0);
        } else if (mode == STATS && idx >= 0 && idx < 4) {
            set_edit_text(field_hwnd(0), stat_presets[idx].a0);
            if (stat_presets[idx].a0[0]) do_work(0);
        }
        break;
    case HIT_RES_TAB:
        if (idx >= 0 && idx < 3 && res_tab != idx) { res_tab = idx; layout(); }
        break;
    case HIT_COPY_MENU:   show_copy_menu(rc); break;
    case HIT_MV_ZOOM_IN: {
        HWND tgt = (res_tab == 1) ? steps_view : mview;
        mathview_set_zoom(tgt, mathview_get_zoom(tgt) + 15);
        break;
    }
    case HIT_MV_ZOOM_OUT: {
        HWND tgt = (res_tab == 1) ? steps_view : mview;
        mathview_set_zoom(tgt, mathview_get_zoom(tgt) - 15);
        break;
    }
    case HIT_EXPAND_RES:  fullscreen_res = !fullscreen_res; layout(); break;
    case HIT_GRAPH_ACT:
        graph_action(graph, idx);
        if (idx == COPY_PICTURE) show_toast("✓ 已复制高清函数图像");
        break;
    default: break;
    }
}

/* ==================== Lifecycle & Window Procedure ==================== */

static void finished_job(Job *j) {
    working = 0;
    if (j->serial == revision) {
        invalid = !j->ok;
        mathedit_set_error_state(med, invalid);
        if (j->ok) {
            if (j->text[0] && j->text[0][0]) push_history(j->r.mode, j->r.op, j->text[0]);
            Answer *old = answer;
            answer = j->a; j->a = NULL;
            graph_set(graph, answer->plot.f[0] ? &answer->plot : NULL);
            statchart_set_data(statchart, (mode == STATS && answer->stats.valid) ? &answer->stats : NULL);
            discard(old);
            dirty = 0;
            res_tab = 0;
            fullscreen_res = 0;
            /* Default policy: exact whenever exact value exists; decimal when irrational with no exact form */
            show_approx = (mode == STATS) ? (!answer->stats.exact_avail) : (answer->exact[0] == 0);
            sync_raw_text();
            mathview_set_steps(steps_view, answer->steps);
            present_answer_2d();
            if (selected_digits()) snprintf(status_msg, sizeof status_msg, "计算完成（%d 位有效数字） · 按 F6 查看推导过程", selected_digits());
            else if (has_exact_toggle()) strcpy(status_msg, "计算完成 · 可在右上角切换「精确 / 近似」视图，按 F6 查看推导");
            else if (answer->steps[0]) strcpy(status_msg, "计算完成 · 点击右侧「步骤」或按 F6 查看完整数学推导");
            else strcpy(status_msg, "计算完成");
        } else {
            strcpy(status_msg, j->a->err);
            res_tab = 0;
            show_approx = 0;
            graph_set(graph, NULL);
            statchart_set_data(statchart, NULL);
            discard(answer); answer = NULL;
            set_edit_text(raw_out, j->a->err);
            mathview_set_text(steps_view, "推导与证明步骤", j->a->err, 1);
            present_answer_2d();
        }
        layout();
    }
    release_job(j);
    InvalidateRect(mainwin, NULL, FALSE);
}

static void init_controls(void) {
    dpi = uid_window_dpi(mainwin);
    rebuild_fonts();
    rebuild_theme_brushes();

    med = CreateWindowW(MATHEDIT_CLASS, L"", WS_CHILD | WS_TABSTOP, 0, 0, 1, 1,
                        mainwin, (HMENU)(INT_PTR)ID_MATHEDIT, app, NULL);
    mathedit_set_dpi(med, dpi);

    mview = CreateWindowW(MATHVIEW_CLASS, L"", WS_CHILD | WS_VSCROLL | WS_HSCROLL, 0, 0, 1, 1,
                          mainwin, (HMENU)(INT_PTR)ID_MATHVIEW, app, NULL);
    mathview_set_dpi(mview, dpi);

    graph = CreateWindowW(GRAPH_CLASS, L"", WS_CHILD, 0, 0, 1, 1,
                          mainwin, (HMENU)(INT_PTR)ID_GRAPH, app, NULL);
    graph_set_dpi(graph, dpi);

    statchart = CreateWindowW(STATCHART_CLASS, L"", WS_CHILD, 0, 0, 1, 1,
                              mainwin, (HMENU)(INT_PTR)ID_STATCHART, app, NULL);
    statchart_set_dpi(statchart, dpi);

    raw_out = CreateWindowW(L"EDIT", L"", WS_CHILD | ES_MULTILINE | ES_AUTOVSCROLL | ES_AUTOHSCROLL |
                            ES_READONLY | WS_VSCROLL | WS_HSCROLL, 0, 0, 1, 1,
                            mainwin, (HMENU)(INT_PTR)ID_RAW_OUT, app, NULL);
    SendMessageW(raw_out, WM_SETFONT, (WPARAM)mono, TRUE);
    SendMessageW(raw_out, EM_SETLIMITTEXT, OUTSIZE * 2, 0);

    steps_view = CreateWindowW(MATHVIEW_CLASS, L"", WS_CHILD | WS_VSCROLL | WS_HSCROLL, 0, 0, 1, 1,
                               mainwin, (HMENU)(INT_PTR)ID_STEPS_BOX, app, NULL);
    mathview_set_dpi(steps_view, dpi);

    for (int i = 0; i < NARGS; i++) {
        inputs[i] = CreateWindowW(L"EDIT", L"", WS_CHILD | WS_TABSTOP | ES_AUTOHSCROLL, 0, 0, 1, 1,
                                  mainwin, (HMENU)(INT_PTR)(ID_FIELD + i), app, NULL);
        SendMessageW(inputs[i], WM_SETFONT, (WPARAM)normal, TRUE);
        SendMessageW(inputs[i], EM_SETLIMITTEXT, 65536, 0);
    }
    for (int i = 0; i < 2; i++) {
        multi_in[i] = CreateWindowW(L"EDIT", L"", WS_CHILD | WS_TABSTOP | ES_MULTILINE | ES_AUTOVSCROLL | ES_AUTOHSCROLL,
                                    0, 0, 1, 1, mainwin, (HMENU)(INT_PTR)(ID_FIELD + i), app, NULL);
        SendMessageW(multi_in[i], WM_SETFONT, (WPARAM)mono, TRUE);
        SendMessageW(multi_in[i], EM_SETLIMITTEXT, 65536, 0);

        mat_in[i] = CreateWindowW(MATEDIT_CLASS, L"", WS_CHILD | WS_TABSTOP, 0, 0, 1, 1,
                                  mainwin, (HMENU)(INT_PTR)(ID_MATEDIT_A + i), app, NULL);
        matedit_set_dpi(mat_in[i], dpi);
    }

    select_mode(RISCH, 1);
}

static int find_hot_at(int x, int y) {
    POINT pt = {x, y};
    for (int i = 0; i < nhot; i++) if (PtInRect(&hot[i].r, pt)) return i;
    return -1;
}

static void invalidate_hot_idx(HWND win, int idx) {
    if (idx < 0 || idx >= nhot) return;
    RECT r = hot[idx].r;
    InflateRect(&r, 3, 3);
    InvalidateRect(win, &r, FALSE);
}

static LRESULT CALLBACK window_proc(HWND win, UINT msg, WPARAM wp, LPARAM lp) {
    switch (msg) {
    case WM_CREATE:
        mainwin = win;
        uid_apply_titlebar_theme(win, ST_TOPBAR, ST_INK, uid_is_dark());
        init_controls();
        return 0;
    case WM_DPICHANGED: {
        int ndpi = HIWORD(wp);
        if (ndpi >= 72 && ndpi <= 480) {
            dpi = ndpi;
            rebuild_fonts();
            mathedit_set_dpi(med, dpi);
            mathview_set_dpi(mview, dpi);
            mathview_set_dpi(steps_view, dpi);
            graph_set_dpi(graph, dpi);
            if (statchart) statchart_set_dpi(statchart, dpi);
            SendMessageW(raw_out, WM_SETFONT, (WPARAM)mono, TRUE);
            for (int i = 0; i < NARGS; i++) SendMessageW(inputs[i], WM_SETFONT, (WPARAM)normal, TRUE);
            for (int i = 0; i < 2; i++) SendMessageW(multi_in[i], WM_SETFONT, (WPARAM)mono, TRUE);
            for (int i = 0; i < 2; i++) if (mat_in[i]) matedit_set_dpi(mat_in[i], dpi);
        }
        const RECT *nr = (const RECT *)lp;
        if (nr) SetWindowPos(win, NULL, nr->left, nr->top, nr->right - nr->left, nr->bottom - nr->top, SWP_NOZORDER | SWP_NOACTIVATE);
        layout();
        return 0;
    }
    case WM_GETMINMAXINFO: {
        MINMAXINFO *m = (MINMAXINFO *)lp;
        m->ptMinTrackSize.x = S(1000);
        m->ptMinTrackSize.y = S(640);
        return 0;
    }
    case WM_SIZE:
        if (wp != SIZE_MINIMIZED) { W = LOWORD(lp); H = HIWORD(lp); layout(); }
        return 0;
    case WM_ERASEBKGND:
        return 1;
    case WM_PAINT: {
        PAINTSTRUCT ps; HDC dc = BeginPaint(win, &ps);
        if (W > 0 && H > 0) {
            HDC mem = ensure_main_backbuf(dc);
            if (mem) {
                RECT pr = ps.rcPaint;
                HRGN cr = CreateRectRgn(pr.left, pr.top, pr.right, pr.bottom);
                SelectClipRgn(mem, cr);
                paint(mem);
                SelectClipRgn(mem, NULL);
                DeleteObject(cr);
                BitBlt(dc, pr.left, pr.top, pr.right - pr.left, pr.bottom - pr.top, mem, pr.left, pr.top, SRCCOPY);
            }
        }
        EndPaint(win, &ps);
        return 0;
    }
    case WM_MOUSEMOVE: {
        int hi = find_hot_at(GET_X_LPARAM(lp), GET_Y_LPARAM(lp));
        if (hi != hover_hot) {
            int old_hi = hover_hot;
            if (hover_hot < 0) { TRACKMOUSEEVENT t = {sizeof t, TME_LEAVE, win, 0}; TrackMouseEvent(&t); }
            hover_hot = hi;
            invalidate_hot_idx(win, old_hi);
            invalidate_hot_idx(win, hi);
            int had_tip = (old_hi >= 0 && old_hi < nhot && hot[old_hi].tip[0]);
            int has_tip = (hi >= 0 && hi < nhot && hot[hi].tip[0]);
            if (had_tip || has_tip) InvalidateRect(win, &rc_footer, FALSE);
        }
        SetCursor(LoadCursor(NULL, (hi >= 0 && !hot[hi].disabled) ? IDC_HAND : IDC_ARROW));
        return 0;
    }
    case WM_MOUSELEAVE: {
        int old_hi = hover_hot, old_dn = down_hot;
        hover_hot = -1; down_hot = -1;
        invalidate_hot_idx(win, old_hi);
        invalidate_hot_idx(win, old_dn);
        InvalidateRect(win, &rc_footer, FALSE);
        return 0;
    }
    case WM_LBUTTONDOWN: {
        int hi = find_hot_at(GET_X_LPARAM(lp), GET_Y_LPARAM(lp));
        if (hi >= 0 && !hot[hi].disabled) {
            down_hot = hi;
            SetCapture(win);
            invalidate_hot_idx(win, hi);
        }
        return 0;
    }
    case WM_LBUTTONUP: {
        int hi = find_hot_at(GET_X_LPARAM(lp), GET_Y_LPARAM(lp));
        int prev = down_hot;
        down_hot = -1;
        if (GetCapture() == win) ReleaseCapture();
        invalidate_hot_idx(win, prev);
        if (prev >= 0 && prev == hi) trigger_hot(&hot[hi]);
        return 0;
    }
    case WM_CTLCOLORSTATIC:
    case WM_CTLCOLOREDIT: {
        HWND ctrl = (HWND)lp;
        int is_soft = 0;
        for (int i = 0; i < NARGS; i++) if (ctrl == inputs[i] && GetFocus() != ctrl) is_soft = 1;
        for (int i = 0; i < 2; i++) if (ctrl == multi_in[i] && GetFocus() != ctrl) is_soft = 1;
        SetBkColor((HDC)wp, is_soft ? ST_CARD_SOFT : ST_SURFACE);
        SetTextColor((HDC)wp, ST_INK);
        return (LRESULT)(is_soft ? soft_br : surf_br);
    }
    case WM_COMMAND: {
        int id = LOWORD(wp), code = HIWORD(wp);
        if (changing) return 0;
        if (id == ID_MATHEDIT) {
            if (code == MEN_CHANGE) schedule_check();
            else if (code == MEN_SUBMIT) do_work(0);
        } else if (id == ID_MATEDIT_A || id == ID_MATEDIT_B) {
            if (code == MATEN_CHANGE) schedule_check();
            else if (code == MATEN_SUBMIT) do_work(0);
        } else if (id >= ID_FIELD && id < ID_FIELD + NARGS) {
            if (code == EN_CHANGE) {
                schedule_check();
                if (mode == STATS && field_labs[0].right > field_labs[0].left)
                    InvalidateRect(win, &field_labs[0], FALSE);
            }
            else if (code == EN_SETFOCUS || code == EN_KILLFOCUS) InvalidateRect(win, &rc_left, FALSE);
        }
        return 0;
    }
    case WM_TIMER:
        if (wp == TIMER_CHECK) do_work(1);
        else if (wp == TIMER_TOAST) { KillTimer(win, TIMER_TOAST); toast_msg[0] = 0; InvalidateRect(win, &rc_footer, FALSE); }
        return 0;
    case WM_DONE:
        finished_job((Job *)lp);
        return 0;
    case WM_ACCEL:
        accelerated = (int)wp;
        InvalidateRect(win, &rc_footer, FALSE);
        return 0;
    case WM_DESTROY:
        discard(answer); answer = NULL;
        for (int m = 0; m < MODES; m++) for (int i = 0; i < NARGS; i++) free(saved[m][i]);
        free_main_backbuf();
        if (surf_br) DeleteObject(surf_br);
        if (soft_br) DeleteObject(soft_br);
        PostQuitMessage(0);
        return 0;
    }
    return DefWindowProcW(win, msg, wp, lp);
}

int WINAPI WinMain(HINSTANCE instance, HINSTANCE prev, LPSTR args, int show) {
    (void)prev; (void)args;
    uid_enable_dpi();
    uid_init();
    app = instance;
    matrix_init();

    WNDCLASSW gcls = {0};
    gcls.hInstance = app; gcls.lpszClassName = GRAPH_CLASS; gcls.lpfnWndProc = graph_proc;
    gcls.style = CS_DBLCLKS; gcls.hCursor = LoadCursor(NULL, IDC_CROSS);
    if (!RegisterClassW(&gcls)) { uid_shutdown(); return 1; }
    if (!mathview_register(app) || !mathedit_register(app) || !matedit_register(app) || !statchart_register(app)) { uid_shutdown(); return 1; }

    HICON big_ic = (HICON)LoadImageW(app, MAKEINTRESOURCEW(IDI_APPICON), IMAGE_ICON, 48, 48, LR_DEFAULTCOLOR);
    HICON sm_ic  = (HICON)LoadImageW(app, MAKEINTRESOURCEW(IDI_APPICON), IMAGE_ICON, 16, 16, LR_DEFAULTCOLOR);
    if (!big_ic) big_ic = LoadIcon(NULL, IDI_APPLICATION);
    if (!sm_ic)  sm_ic  = big_ic;

    WNDCLASSEXW cls = {0};
    cls.cbSize = sizeof cls;
    cls.hInstance = app;
    cls.lpszClassName = L"ShinkouMathDesk";
    cls.lpfnWndProc = window_proc;
    cls.style = CS_HREDRAW | CS_VREDRAW;
    cls.hIcon = big_ic;
    cls.hIconSm = sm_ic;
    cls.hCursor = LoadCursor(NULL, IDC_ARROW);
    if (!RegisterClassExW(&cls)) { uid_shutdown(); return 1; }

    RECT area; SystemParametersInfoW(SPI_GETWORKAREA, 0, &area, 0);
    int aw = area.right - area.left, ah = area.bottom - area.top;
    int base_dpi = uid_window_dpi(NULL);
    int iw = MulDiv(1300, base_dpi, 96);
    int ih = MulDiv(820, base_dpi, 96);
    if (iw > aw - 24) iw = aw - 24;
    if (ih > ah - 24) ih = ah - 24;

    HWND win = CreateWindowW(cls.lpszClassName, L"Shinkou MathDesk",
                             WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
                             area.left + (aw - iw) / 2, area.top + (ah - ih) / 2,
                             iw, ih, NULL, NULL, app, NULL);
    if (!win) { uid_shutdown(); return 1; }
    SendMessageW(win, WM_SETICON, ICON_BIG, (LPARAM)big_ic);
    SendMessageW(win, WM_SETICON, ICON_SMALL, (LPARAM)sm_ic);

    ShowWindow(win, show);
    UpdateWindow(win);

    MSG msg;
    while (GetMessageW(&msg, NULL, 0, 0) > 0) {
        if (msg.message == WM_KEYDOWN) {
            HWND cur = GetFocus();
            int ctrl = (GetKeyState(VK_CONTROL) & 0x8000) != 0;
            if (msg.wParam == VK_F5) { do_work(0); continue; }
            if (msg.wParam == VK_F6) {
                if (answer && answer->steps[0]) { res_tab = (res_tab == 1) ? 0 : 1; layout(); }
                continue;
            }
            if (msg.wParam == VK_F1) { show_help(); continue; }
            if (ctrl && msg.wParam == 'D') { toggle_theme(); continue; }
            if (ctrl && msg.wParam == 'L' && use_mathedit(mode)) { mathedit_focus_all(med); continue; }
            int is_plain_edit = 0;
            for (int i = 0; i < NARGS; i++) if (cur == inputs[i]) is_plain_edit = 1;
            for (int i = 0; i < 2; i++) if (cur == multi_in[i]) is_plain_edit = 1;
            if (msg.wParam == 'A' && ctrl && (is_plain_edit || cur == raw_out)) {
                SendMessageW(cur, EM_SETSEL, 0, -1);
                continue;
            }
            if (msg.wParam == VK_RETURN && is_plain_edit) {
                int multi = (mode == MATRIX || mode == STATS);
                if (!multi || ctrl) { do_work(0); continue; }
            }
        }
        TranslateMessage(&msg);
        DispatchMessageW(&msg);
    }

    uid_shutdown();
    return (int)msg.wParam;
}
