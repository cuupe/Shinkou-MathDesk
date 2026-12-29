#include "view.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
static int cmp(const void *a,const void *b)
{
    double x=*(const double *)a,y=*(const double *)b;
    return (x>y)-(x<y);
}
static int valid(double x,double r)
{
    return isfinite(x)&&isfinite(r)&&r>=1e-14&&r>=fabs(x)*1e-11&&r<1e100;
}
int view_fit(View *v,const Plot *p,int reset_x)
{
    double vals[513],lo=DBL_MAX,hi=-DBL_MAX;
    if(reset_x){
        v->rx=(p->xmax-p->xmin)*.5;
        v->x=p->xmin+v->rx;
        if(p->area||p->nroots)v->rx*=1.12;
        if(!valid(v->x,v->rx)){v->x=0;v->rx=6;}
    }
    for(int i=0;i<3;i++){
        if(!p->f[i])continue;
        int n=0;
        for(int j=0;j<=512;j++){
            double y=plot_at(p,i,v->x+(j/256.0-1)*v->rx);
            if(isfinite(y)&&fabs(y)<1e99)vals[n++]=y;
        }
        if(!n)continue;
        qsort(vals,n,sizeof(double),cmp);
        /* Suppress extreme outliers near poles without clipping ordinary peaks. */
        int a=n/50,b=n-1-a;
        double span=vals[b]-vals[a];
        double l=vals[0],h=vals[n-1];
        if(span>0){
            if(vals[a]-l>span*1.5)l=vals[a]-.1*span;
            if(h-vals[b]>span*1.5)h=vals[b]+.1*span;
        }
        lo=fmin(lo,l);hi=fmax(hi,h);
    }
    int found=lo<=hi;
    if(!found){lo=-1;hi=1;}
    if(p->area||p->nroots){lo=fmin(lo,0);hi=fmax(hi,0);}
    if(p->mark){
        double y=plot_at(p,0,p->point[0]);
        if(isfinite(y)&&fabs(y)<1e99){lo=fmin(lo,y);hi=fmax(hi,y);}
    }
    v->y=(hi+lo)*.5;
    v->ry=(hi-lo)*.59;
    if(!valid(v->y,v->ry))v->ry=fmax(1,fabs(v->y)*.2);
    return found;
}
int view_move(View *v,double fx,double fy,double factor,double dx,double dy)
{
    View w={v->x+v->rx*(fx*(1-factor)+dx),v->y+v->ry*(fy*(1-factor)+dy),
            v->rx*factor,v->ry*factor};
    if(!valid(w.x,w.rx)||!valid(w.y,w.ry))return 0;
    *v=w;return 1;
}
double tick_step(double span,int pixels,int min_gap)
{
    double s=span*min_gap/pixels, base=pow(10,floor(log10(s))),t=s/base;
    return base*(t<=1?1:t<=2?2:t<=5?5:10);
}
static double py(const View *v,int height,double y)
{
    return (1-(y-v->y)/v->ry)*.5*height;
}
static double limit(double y,double h){return fmax(0,fmin(h,y));}
/* Each vertical band is half a pixel wide. Clip in floating point before
   passing to GDI. Test steep jumps at the midpoint to break asymptotes. */
void trace(const View *v,const Plot *p,int width,int height,Segment line,void *user)
{
    double h=height;
    if(width<=0||height<=0)return;
    if(p->area){
        double base=limit(py(v,height,0),h);
        for(int j=0;j<=width;j++){
            double x=v->x+(2.0*j/width-1)*v->rx;
            if(x<p->xmin||x>p->xmax)continue;
            double y=plot_at(p,0,x);
            if(isfinite(y))line(user,3+(y<0),j,base,j,limit(py(v,height,y),h));
        }
    }
    for(int i=0;i<3;i++){
        if(!p->f[i])continue;
        double prev=NAN;
        for(int j=0;j<=2*width;j++){
            double x=v->x+(j/(double)width-1)*v->rx;
            double y=py(v,height,plot_at(p,i,x));
            double a=prev,b=y;prev=y;
            if(!isfinite(a)||!isfinite(b)||fmax(a,b)<0||fmin(a,b)>h)continue;
            if(fabs(a-b)>h*.16){
                double mid=py(v,height,plot_at(p,i,x-.5*v->rx/width));
                if(!isfinite(mid)||fabs(mid-(a+b)*.5)>fabs(a-b)*.24)continue;
            }
            double x0=(j-1)*.5,x1=j*.5;
            if(a<0||a>h)x0+=.5*(limit(a,h)-a)/(b-a);
            if(b<0||b>h)x1-=.5*(limit(b,h)-b)/(a-b);
            if(isfinite(x0)&&isfinite(x1))
                line(user,i,x0,limit(a,h),x1,limit(b,h));
        }
    }
}
