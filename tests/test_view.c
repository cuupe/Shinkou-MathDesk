#include "../src/view.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
static int count;
static void seg(void *user,int t,double x0,double y0,double x1,double y1)
{
    (void)user;
    assert(t==0&&x0>=0&&x1<=601&&x0<=x1&&y0>=0&&y1>=0&&y0<=400&&y1<=400);
    assert(!((y0<200&&y1>200)||(y1<200&&y0>200)));
    count++;
}
int main(void)
{
    Answer *a=calloc(1,sizeof *a);
    Request r={PLOT,0,{"1/(x-0.001)","","","-3","3"}};
    assert(calculate(&r,a,0));
    View v;
    assert(view_fit(&v,&a->plot,1));
    v.y=0;v.ry=5;
    trace(&v,&a->plot,601,400,seg,NULL);
    assert(count>1000);
    assert(view_move(&v,1,0,.5,0,0)&&v.x==1.5&&v.rx==1.5);
    assert(!view_move(&v,0,0,1e-18,0,0));
    assert(tick_step(12,600,80)==2);
    discard(a);
    puts("Graph: clipping, poles, zoom, grid passed");
    return 0;
}
