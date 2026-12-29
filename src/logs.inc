/* Logarithmic forms that reduce to real polylogarithms. */
static int log_special(Sym *s,int k)
{
    const Node *n=s->t+k;
    int var=s->v,a=n->a,b=n->b;
    if(n->op==LN){
        int arg=s->t[a].op==ABS?s->t[a].a:a;
        int op=s->t[arg].op;
        if(op==LN){
            int t=s->t[arg].a,m=int_slope(s,t);
            if(m){
                int_trace(s,"令 t = %s，dt = (%s) d%s。",t,m,var);
                explanation(s,"分部积分  取 U = ln|ln(t)|，dV = dt，则 V dU = dt/ln(t)。");
                explanation(s,"由 Ei'(u) = exp(u)/u，令 u = ln(t)，故 ∫dt/ln(t) = Ei(ln(t))。需在原对数的定义区间内使用。");
                return quot(s,sub(s,mul(s,t,k),un(s,EIINT,arg)),m);
            }
        }
        if(op==SIN||op==COS||op==TAN){
            int t=s->t[arg].a,m=int_slope(s,t);
            if(!m)return 0;
            int twice=mul(s,s->two,t);
            int shift=sub(s,s->pi,twice);
            int l=neg(s,mul(s,t,un(s,LN,s->two)));
            int A=sub(s,l,quot(s,un(s,CLAUSEN,twice),s->two));
            int B=add(s,l,quot(s,un(s,CLAUSEN,shift),s->two));
            explanation(s,"对数正弦型  定义 Cl₂'(v) = -ln|2 sin(v/2)|。");
            int_trace(s,"令 t = %s，dt = (%s) d%s。用 ln|sin(t)| = -Cl₂'(2t) - ln(2)。",t,m,var);
            if(op!=SIN)explanation(s,"用 cos(t)=sin(pi/2-t) 得到对数余弦的原函数。");
            if(op==TAN)explanation(s,"对数正切分解为对数正弦减去对数余弦。");
            explanation(s,"不带绝对值的对数需限制在原对数有定义的区间。");
            return quot(s,op==SIN?A:op==COS?B:sub(s,A,B),m);
        }
        if((op==ADD||op==SUB)&&exact(s,s->t[arg].a,1)&&a==arg){
            int h=s->t[arg].b,q=int_exp_arg(s,h);
            if(!q)return 0;
            int m=int_slope(s,q);
            if(!m)return 0;
            explanation(s,"指数换元  利用 Li₂'(u) = -ln(1-u)/u，令 1-u 等于原对数的真数。");
            return neg(s,quot(s,un(s,DILOG,op==ADD?neg(s,h):h),m));
        }
    }
    if(n->op!=DIV)return 0;
    if(s->t[a].op==ATAN&&same(s,b,s->t[a].a)){
        int m=int_slope(s,b);
        if(m){explanation(s,"令 u 为分母，使用 Ti₂'(u) = atan(u)/u 并除以换元斜率。");
              return quot(s,un(s,ATANINT,b),m);}
    }
    if(s->t[a].op!=LN)return 0;
    int u=s->t[a].a;
    double p[3],q[3];
    int dp=coefficients(s->t,u,s->var,p,2,NULL);
    int dq=coefficients(s->t,b,s->var,q,2,NULL);
    if(dp==1&&p[0]==1&&dq==1&&q[0]==0){
        explanation(s,"二重对数  令 t 为真数的一次项的相反数。由 Li₂'(t) = -ln(1-t)/t 得到原函数。");
        return neg(s,quot(s,un(s,DILOG,mul(s,num(s,-p[1]),var)),num(s,q[1])));
    }
    if(!same(s,u,var))return 0;
    if(dq==2&&q[0]==1&&q[1]==0&&q[2]==1){
        explanation(s,"分部积分  取 U = ln(x)，dV = dx/(1+x²)，于是 V = atan(x)。");
        explanation(s,"剩余积分为 ∫atan(x)/x dx = Ti₂(x)。这里 x 代表当前积分变量。");
        return sub(s,mul(s,a,un(s,ATAN,var)),un(s,ATANINT,var));
    }
    if(dq==1&&q[0]==1&&q[1]==1){
        explanation(s,"分部积分  取对数为第一因子，第二因子的原函数为 ln(1+t)，t 表示积分变量。");
        explanation(s,"由 Li₂'(u) = -ln(1-u)/u，余下的 ∫ln(1+t)/t dt 为 -Li₂(-t)。");
        return add(s,mul(s,a,un(s,LN,b)),un(s,DILOG,neg(s,var)));
    }
    if(dq==1&&q[0]==1&&q[1]==-1){
        explanation(s,"令 t 为分母，利用 d Li₂(t)/dt = -ln(1-t)/t。");
        return un(s,DILOG,b);
    }
    return 0;
}
