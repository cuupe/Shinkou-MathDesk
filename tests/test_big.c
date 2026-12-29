#include "../src/calc.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static char text[140000],err[ERRLEN];
static int count;
#define CHECK(q) do{count++;if(!(q)){fprintf(stderr,"line %d: %s, %s, %.100s\n",__LINE__,#q,err,text);exit(1);}}while(0)
#define RUN(s,p) big_calc(s,p,text,sizeof text,err)
#define EQ(s,p,x) CHECK(RUN(s,p)&&!strcmp(text,x))
int main(void)
{
    EQ("2^100",0,"1267650600228229401496703205376");
    EQ("2^3^2",0,"512");EQ("-2^2",0,"-4");
    EQ("0.1+0.2",40,"0.3");EQ("1/7",20,"0.14285714285714285714");
    EQ("6/3",0,"2");EQ("-22//5",0,"-4");EQ("-22%5",0,"-2");
    CHECK(!RUN("unknown(1)",30));
    EQ("sqrt(2)",30,"1.41421356237309504880168872421");
    EQ("pi",50,"3.1415926535897932384626433832795028841971693993751");
    EQ("exp(ln(2))",50,"2");EQ("e",30,"2.71828182845904523536028747135");
    EQ("999999999999999999999999+1",0,"1000000000000000000000000");
    EQ("abs(-10)^3",0,"1000"); EQ("sqrt(144)",0,"12");
    CHECK(RUN("1000!",0)&&strlen(text)==2568&&!strncmp(text,"402387260",9));
    CHECK(RUN("10^49999+1",0)&&strlen(text)==50000&&text[49999]=='1');
    CHECK(!RUN("10^50000",0));CHECK(!RUN("1/3",0));CHECK(!RUN("1/0",30));
    CHECK(!RUN("7.1!",0));CHECK(!RUN("sqrt(-1)",120));CHECK(!RUN("0^0",0));
    CHECK(!RUN("",12));CHECK(!RUN("10^99999999999999",0));CHECK(!RUN("pi",0));
    CHECK(!RUN("1+ ",50));CHECK(!RUN("5/(3-3)",0));CHECK(!RUN("7(",5));
    CHECK(RUN("1/3",10000)&&strlen(text)==10002);
    printf("High precision: %d checks passed\n",count);return 0;
}
