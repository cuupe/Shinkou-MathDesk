#include "../src/hp.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static HP h;
static int checks;
static char buf[25000];
#define CHECK(x) do {checks++;if(!(x)){fprintf(stderr,"hp line %d, %s, %s, %.180s\n",__LINE__,#x,h.err,buf);exit(1);}} while(0)
static void match(H value,int digits,const char *expected)
{
    CHECK(value&&hp_fmt(&h,value,digits,buf,sizeof buf));
    CHECK(!strcmp(buf,expected));
    hp_drop(value);
}
static void function(const char *name,const char *x,const char *y,int digits,const char *expected)
{
    H a=hp_str(&h,x,y);
    match(hp_fn(&h,name,a),digits,expected);
    hp_drop(a);
}
/* Independent references, rounded to 35 significant digits per component. */
static const char *const refs[][2]={
    {"sin","3.1657785132161681467407346171919055+1.9596010414216058970703520499893583i"},
    {"cos","2.0327230070196655294363434484995143-3.0518977991518000575121156868951055i"},
    {"tan","0.033812826079896690284370559725287302+1.0147936161466335681170541754179676i"},
    {"sinh","-0.48905625904129367358645456854851592+1.4031192506220405880194908597677129i"},
    {"cosh","-0.64214812471551996484480068696227879+1.0686074213827783395974400337839516i"},
    {"tanh","1.1667362572409198818100703971449842-0.2434582011857252527026103886521516i"},
    {"exp","-1.1312043837568136384312552555107947+2.4717266720048189276169308935516645i"},
    {"ln","0.80471895621705018730037966661309382+1.107148717794090503017065460178537i"},
    {"log10","0.34948500216800940239313055263775349+0.48082857878423410270394158252194894i"},
    {"sqrt","1.2720196495140689642524224617374915+0.78615137775742328606955858584295893i"},
    {"arg","1.107148717794090503017065460178537"},
    {"asin","0.42707858639247612548064688331895686+1.5285709194809981612724561847936734i"},
    {"acos","1.1437177404024204937506748083207946-1.5285709194809981612724561847936734i"},
    {"atan","1.3389725222944935611241935759091442+0.40235947810852509365018983330654691i"},
};
int main(void)
{
    CHECK(!hp_init(&h,0,32));
    CHECK(!hp_init(&h,10001,32));
    CHECK(!hp_init(&h,10000,1001));
    CHECK(hp_init(&h,100,32));
    CHECK(h.ctx.prec==132);
    H a=hp_str(&h,"3","4"),b=hp_str(&h,"-1","2");
    match(hp_add(&h,a,b),10,"2+6i");
    match(hp_sub(&h,a,b),10,"4+2i");
    match(hp_mul(&h,a,b),10,"-11+2i");
    match(hp_div(&h,a,b),10,"1-2i");
    match(hp_neg(&h,b),10,"1-2i");
    match(hp_fn(&h,"sqrt",a),10,"2+i");
    match(hp_fn(&h,"abs",a),10,"5");
    match(hp_fn(&h,"conj",a),10,"3-4i");
    match(hp_fn(&h,"re",a),10,"3");
    match(hp_fn(&h,"im",a),10,"4");
    match(hp_copy(&h,a),10,"3+4i");
    hp_drop(a);hp_drop(b);
    for(size_t j=0;j<sizeof refs/sizeof *refs;j++)
        function(refs[j][0],"1","2",35,refs[j][1]);
    function("sin","1",NULL,100,
       "0.8414709848078965066525023216302989996225630607983710656727517099919104043912396689486397435430526959");
    function("sin","1e100","0",45,"-0.372376123661276688262086695553164295719667884");
    function("atan","0.99999999999999999999","0",40,"0.7853981633974483096106608458198757210493");
    function("ln","-1",NULL,30,"3.14159265358979323846264338328i");
    function("sqrt","-4",NULL,18,"2i");
    function("sqrt","-1","1e-300",10,"5E-301+i");
    function("atan","1","-1e-300",12,"0.785398163397-5E-301i");
    function("acos","1","-1e-300",20,"1E-150+1E-150i");
    function("sin","1e-100000",NULL,20,"1E-100000");
    function("tanh","1e-1000",NULL,20,"1E-1000");
    match(hp_str(&h,"-0.000","-0"),15,"0");
    match(hp_str(&h,"1.25","0.000000000000000000000000000000001"),2,"1.2+1E-33i");
    a=hp_str(&h,"1e100000","1e100000");
    match(hp_div(&h,a,a),30,"1");
    hp_drop(a);
    H pi=hp_pi(&h),i=hp_str(&h,"0","1"),ip=hp_mul(&h,i,pi);
    match(hp_fn(&h,"exp",ip),50,"-1");
    match(hp_fn(&h,"sin",pi),50,"0");
    match(hp_pow(&h,i,i),30,"0.207879576350761908546955619835");
    H n=hp_int(&h,-3);
    match(hp_pow(&h,i,n),30,"i");
    hp_drop(n);hp_drop(i);hp_drop(ip);
    H two=hp_int(&h,2),half=hp_div(&h,pi,two),zero=hp_int(&h,0);
    match(hp_pow(&h,zero,two),10,"0");
    CHECK(!hp_fn(&h,"tan",half)&&h.err[0]);
    char err[ERRLEN];strcpy(err,h.err);
    CHECK(!hp_add(&h,zero,NULL)&&!strcmp(h.err,err));
    h.err[0]=0;
    CHECK(!hp_div(&h,two,zero)&&h.err[0]);h.err[0]=0;
    CHECK(!hp_pow(&h,zero,zero)&&h.err[0]);h.err[0]=0;
    CHECK(!hp_fn(&h,"arg",zero)&&h.err[0]);h.err[0]=0;
    CHECK(!hp_fn(&h,"ln",zero)&&h.err[0]);h.err[0]=0;
    CHECK(!hp_fmt(&h,pi,40,buf,4)&&h.err[0]);h.err[0]=0;
    CHECK(!hp_str(&h,"NaN","0")&&h.err[0]);h.err[0]=0;
    CHECK(!hp_str(&h,"1e100001","0")&&h.err[0]);
    hp_drop(half);hp_drop(pi);hp_drop(zero);hp_drop(two);hp_drop(NULL);hp_end(&h);
    CHECK(hp_init(&h,10000,32));
    a=hp_int(&h,1);b=hp_int(&h,3);H third=hp_div(&h,a,b);
    CHECK(hp_fmt(&h,third,10000,buf,sizeof buf)&&strlen(buf)==10002&&strspn(buf+2,"3")==10000);
    hp_drop(a);hp_drop(b);hp_drop(third);hp_end(&h);
    printf("Decimal complex arithmetic: %d checks passed\n",checks);
    return 0;
}
