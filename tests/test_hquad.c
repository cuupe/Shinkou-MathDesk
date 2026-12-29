#include "../src/htree.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

static void check(int digits,const char *expr,int var,const char *lo,const char *hi,const char *expected)
{
    HP h;
    int ok=hp_init(&h,digits,32);assert(ok);
    char text[8192]={0};
    StepLog log={text,0,sizeof text,0};
    HTree *tree=ht_parse(&h,expr);
    H start=ht_const(&h,lo),end=ht_const(&h,hi),pt[3]={hp_int(&h,3),hp_int(&h,4),NULL};
    assert(tree&&start&&end&&pt[0]&&pt[1]);
    H value=ht_integrate(&h,tree,pt,var,start,end,&log);
    if (!expected) {
        assert(!value && *h.err);
    } else {
        H ref=ht_const(&h,expected);
        H delta=hp_sub(&h,value,ref);
        if (!delta || (!mpd_iszero(delta->r)&&mpd_adjexp(delta->r)>-digits) ||
            (!mpd_iszero(delta->i)&&mpd_adjexp(delta->i)>-digits)) {
            char output[2048]={0};
            if (value) hp_fmt(&h,value,120,output,sizeof output);
            fprintf(stderr,"Integral %s [%s, %s] got %s. %s\n%s\n",expr,lo,hi,output,h.err,text);
            assert(0);
        }
        assert(log.len && !log.full && !*h.err);
        hp_drop(ref);hp_drop(delta);
    }
    hp_drop(value);hp_drop(start);hp_drop(end);hp_drop(pt[0]);hp_drop(pt[1]);
    ht_free(tree);hp_end(&h);
}
int main(void)
{
    check(10000,"x^2048",0,"0","1","1/2049");
    check(1000,"(1+x)^10",0,"1","0","-2047/11");
    check(300,"x^2",0,"0","1+i","(-2+2i)/3");
    check(300,"-x^2+x+1",0,"-1","1","4/3");
    check(300,"x*y+z",1,"1","2","9/2");
    check(300,"z*sin(x)/y",2,"0","2","sin(3)/2");
    check(100,"exp(-x^2)",0,"0","1",
          "0.746824132812427025399467436131853005354499686812606329027654498958605327561772831497848429822901919730618954017089471349");
    check(100,"1/(1+exp(x^2))",0,"0","1",
          "0.4194664800066907054360449352115838603224536004869244470951879596601236560384610654756803594159044237604571777961442539");
    check(80,"exp(i*x)",0,"0","pi","2i");
    check(80,"exp(x)",0,"0","i","exp(i)-1");
    check(80,"exp(i*x)",0,"0","2pi","0");
    check(80,"conj(x)",0,"0","1+i","1");
    check(80,"1/(1+x^2)",0,"-1","1","pi/2");
    check(200,"exp(x)",0,"0","1","e-1");
    check(3,"sin(x)",0,"pi","0","-2");
    check(24,"exp(x)",0,"i","i","0");
    check(24,"1/x",0,"-1","1",NULL);
    check(24,"ln(x)",0,"0","1",NULL);
    check(24,"1/(x-0.1)",0,"0","1",NULL);
    check(24,"x/z",0,"1","2",NULL);
    check(201,"exp(x)",0,"0","1",NULL);
    puts("High-precision line integration passed.");
    return 0;
}
