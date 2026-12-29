#include "../src/hwork.h"

static char out[OUTSIZE],detail[STEPSIZE];
static unsigned checks;
#define CHECK(c) do { ++checks; if(!(c)){fprintf(stderr, \
   "test_hfields.c:%d %s  [%s]\n%s\n%s\n",__LINE__,#c,f,out,h.err); exit(1);} }while(0)

static void test(int mode,int op,const char *f,const char *x,const char *y,const char *z,
                 const char *a,const char *b,const char *c,const char *want)
{
    HP h;CHECK(hp_init(&h,52,36));
    out[0]=detail[0]=0;
    HTree *t=ht_parse(&h,f);CHECK(t);
    const char *values[8]={f,a,b,"",a,b,c,""};
    H pt[3]={ht_const(&h,x),ht_const(&h,y),ht_const(&h,z)};
    CHECK(!*h.err);
    StepLog result={out,0,sizeof out,0},trace={detail,0,sizeof detail,0};
    hfields(&h,mode,op,values,t,pt,&result,&trace);
    if(want){
        CHECK(!*h.err && strstr(out,want));
        CHECK(!trace.full&&trace.len&&trace.len==strlen(detail));
        CHECK(!result.full&&result.len&&result.len==strlen(out));
    }else CHECK(h.err[0]);
    for(int j=0;j<3;j++)hp_drop(pt[j]);
    ht_free(t);hp_end(&h);
}
#define FIELD(mode,op,s,x,y,z,w) test(mode,op,s,x,y,z,"","","",w)
int main(void)
{
    FIELD(GRAD,0,"x^2*y+sin(z)","2","3","0","梯度 = (12, 4, 1)");
    FIELD(GRAD,0,"i*x^2+y*z","1+i","2","3i","梯度 = (-2+2i, 3i, 2)");
    FIELD(GRAD,0,"1.00000000000000000000000000000000001*x","0","0","0",
          "梯度 = (1.00000000000000000000000000000000001, 0, 0)");
    FIELD(MULTI,0,"x^2*y+sin(y*z)","1","2","0","[ 4, 2, 0 ]\n[ 2, 0, 1 ]\n[ 0, 1, 0 ]");
    FIELD(MULTI,5,"i*x*y+x^2+z*y^2","3","4","2","[ 2, i ]\n[ i, 4 ]");
    FIELD(MULTI,1,"x^2+y^2+z^2","0","0","0","Δf = 6");
    FIELD(MULTI,1,"x^2+i*y^2+z^2","1","1","1","Δf = 4+2i");
    FIELD(MULTI,3,"x^2*y+sin(y*z)","1","2","0","(2) uv + (0) uw + (1) vw");
    FIELD(MULTI,3,"exp(x+y)","0","0","0","(0.5) u^2 + (0.5) v^2");
    FIELD(MULTI,4,"i*x+y*z","1","2","3","w = (6+i) + (i) (x - (1)) + (3) (y - (2))");
    test(MULTI,2,"x+y+z","0","0","0","3","4","0","方向导数 = 1.4");
    test(MULTI,2,"i*x+y","0","0","0","3i","4","0","方向导数 = 0.2");
    test(MULTI,2,"x+y","0","0","0","3e60000","4e60000","0","方向导数 = 1.4");
    test(MULTI,2,"x+y","0","0","0","0","0","0",NULL);
    test(VECTOR,0,"x^2-y","1","2","3","x+y*z","x*z","","[ 2, -1, 0 ]\n[ 1, 3, 2 ]\n[ 3, 0, 1 ]");
    test(VECTOR,1,"x^2-y","1","2","3","x+y*z","x*z","","div F = 6");
    test(VECTOR,2,"x^2-y","1","2","3","x+y*z","x*z","","curl F = (-2, -3, 2)");
    test(VECTOR,3,"i*x+y","1","2","3","x+2i*y","bad(","","[ i, 1 ]\n[ 1, 2i ]");
    test(VECTOR,1,"x","1","2","3","y","bad(","",NULL);
    FIELD(IMPLICIT,0,"x^2+y^2-25","3","4","0","dy/dx = -0.75");
    FIELD(IMPLICIT,1,"x^2+y^2+z^2-25","0","3","4","dz/dx = 0\ndz/dy = -0.75");
    FIELD(IMPLICIT,0,"x+i*y","1","i","0","dy/dx = i");
    FIELD(IMPLICIT,0,"x^2+y^2-1","1","0","0",NULL);
    FIELD(IMPLICIT,0,"1e-100*(x+y)","0","2","0",NULL);
    FIELD(IMPLICIT,0,"x+y","1","1","0",NULL);
    FIELD(GRAD,0,"abs(x)","0","0","0",NULL);
    FIELD(MULTI,0,"1/(x*y)","1","0","0",NULL);
    FIELD(MULTI,5,"x*y+abs(z)","1","2","i","[ 0, 1 ]\n[ 1, 0 ]");
    printf("Decimal field calculus: %u checks passed.\n",checks);
    return 0;
}
