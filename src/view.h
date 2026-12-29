#ifndef VIEW_H
#define VIEW_H
#include "work.h"
typedef struct {double x,y,rx,ry;} View;
typedef void (*Segment)(void *user,int type,double x0,double y0,double x1,double y1);
int view_fit(View *v,const Plot *p,int reset_x);
int view_move(View *v,double focus_x,double focus_y,double factor,double dx,double dy);
double tick_step(double span,int pixels,int min_gap);
void trace(const View *v,const Plot *p,int width,int height,Segment line,void *user);
#endif
