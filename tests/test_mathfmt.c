#include "mathfmt.h"
#include <stdio.h>
#include <string.h>

static int fail = 0;

static void check(const char *src, const char *expect_latex_substr) {
    MTree t;
    mtree_init(&t);
    char tex[4096] = {0}, uni[4096] = {0};
    if (!mtree_parse(&t, src) || !mtree_to_latex(&t, 0, tex, sizeof tex) || !mtree_to_unicode(&t, 0, uni, sizeof uni)) {
        fprintf(stderr, "FAIL parse [%s]\n", src);
        fail++;
    } else if (expect_latex_substr && !strstr(tex, expect_latex_substr)) {
        fprintf(stderr, "FAIL latex [%s]: got [%s], expected substr [%s]\n", src, tex, expect_latex_substr);
        fail++;
    } else {
        printf("  OK: %s\n      LaTeX: %s\n      Uni  : %s\n", src, tex, uni);
    }
    mtree_free(&t);
}

int main(void) {
    check("((2*x*ln(x)-1/x)/ln(x)^2)*exp(x^2)", "e^{x^{2}}");
    check("(3*x+2)/sqrt(x^4+2*x^3+x^2+2*x+2)", "\\frac{3 x + 2}{\\sqrt{x^{4}");
    check("((1/9)*x^2+(-5/54)*x+-5/18)*sqrt(3*x^2+2*x+5)+((20/27)/sqrt(3))*ln(abs(2*sqrt(3)*sqrt(3*x^2+2*x+5)+6*x+2))",
          "\\frac{20}{27 \\sqrt{3}}");
    check("(x)*(asin(x))-((-1)*sqrt(-x^2+1))", "x \\arcsin x + \\sqrt{1 - x^{2}}");
    check("1/(1+x^4)^(1/4)", "\\sqrt[4]{1 + x^{4}}");
    check("RootSum(α | α^5+α+1=0, α*Log(x-α))", "\\sum_{\\alpha:");
    check("ln(abs((x^3+x^2+1)+(x)*sqrt(x^4+2*x^3+x^2+2*x+2)))", "\\ln \\left|");

    MTree m;
    mtree_init(&m);
    char mtex[1024] = {0};
    if (!mtree_parse_matrix(&m, "1 2; 3 4") || !mtree_to_latex(&m, 0, mtex, sizeof mtex) ||
        !strstr(mtex, "\\begin{pmatrix}")) {
        fprintf(stderr, "FAIL matrix: %s\n", mtex);
        fail++;
    } else {
        printf("  OK matrix: %s\n", mtex);
    }
    mtree_free(&m);

    printf("Math formatter & 2D AST: %s\n", fail ? "FAILED" : "passed");
    return fail ? 1 : 0;
}
