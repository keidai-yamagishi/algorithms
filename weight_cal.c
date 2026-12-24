#include <stdio.h>
#include <math.h>

double model[5]= {0.3, 0.21, 0.2, 0.19, 0.18}; //w* = 0.417, 0.390, 0.136, 0.057
static int K = 5;



double kldiv(double a, double b){
    if(a < 0.0 || 1.0 < a ||
       b < 0.0 || 1.0 < b ||
       isnan(a) || isnan(b)){
        return NAN;
    }else if( a == b ){
        return 0.0;
    }else if( b == 0.0 || b == 1.0){
        return INFINITY;
    }else if( a == 0.0){
        return -log(1-b);
    }else if (a == 1.0){
        return -log(b);
    }else{
        return a * log(a / b) + (1.0-a) * log( (1.0-a) / (1-b) );
    }
}
/*
double weighted_mean(int arm_a, int arm_b){
    return (double)N[arm_a] / (N[arm_a] + N[arm_b]) * reward_mean[arm_a] + (double)N[arm_b] / ( N[arm_a] + N[arm_b]) * reward_mean[arm_b];
}
*/


/* 二分法で f(x) = 0 を解く */
static double bisect(
    double (*f)(double, void *),
    void *ctx,
    double lo,
    double hi,
    double tolsto
){
    double flo = f(lo, ctx);

    while (hi - lo > tolsto) {
        double mid = (lo + hi) / 2.0;
        double fm = f(mid, ctx);

        if (fm * flo > 0.0) {
            lo = mid;
            flo = fm;
        } else {
            hi = mid;
        }
    }

    return (lo + hi) / 2.0;
}


double m_a(double x, int arm_a, double *mu){
    return ( mu[0] + x * mu[arm_a] ) / ( 1 + x );
}



double g_a(double x, int arm_a, double *mu){
    return kldiv(mu[0], m_a(x, arm_a, mu)) + x * kldiv(mu[arm_a], m_a(x, arm_a, mu));
}




typedef struct{
    int arm_a;
    double *mu;
    double y;
} XContent;

double g_a_minus_y(double x, void *ptr){
    XContent *c = ptr;
    return g_a(x, c->arm_a, c->mu) - c->y;
}

double x_a_y(double y, int arm_a, double *mu){
    XContent ctx = {arm_a, mu, y};
    
    double hi = 1.0;

    while(g_a_minus_y(hi, &ctx)< 0){
        hi *= 2;
    }

    return bisect(g_a_minus_y, &ctx, 0.0, hi, 1e-11);
}

double F_y(double y, double *mu){
    double ret = 0.0;
    double x;
    double m;
    double numerator;
    double denominator;

    for(int i=1;i<K;i++){
        x = x_a_y(y, i, mu);

        m = m_a(x, i, mu);


        numerator = kldiv(mu[0], m);
        denominator = kldiv(mu[i], m);

        ret += numerator / denominator;

    }
        return ret;
}

double F_y_minus_one(double y, void *mu){
    return F_y(y, mu) - 1.0;
}

int main(void){
    /*
    とりあえず、平均報酬とかは秦の値を用いる。
    */
    double reward_mean[K];

    for(int i=0;i<K;i++){
        reward_mean[i] = model[i];
    }
    double weight[4];
    double tmp[4];

    //yの上限を求める。
    double y_limit = INFINITY;

    for(int i=1;i<K;i++){
        double d = kldiv(model[0], model[i]);
        if(d < y_limit){
            y_limit = d;
        }
    }

    double y_star = bisect(
        F_y_minus_one,
        &model,
        0.0,
        y_limit,
        1e-11
    );

    tmp[0] = 1;
    for(int i=1;i<K;i++){
        tmp[i] = x_a_y(y_star, i, model);
    }


    double sum_x_a_y = 0.0;
    for(int i=0;i<K;i++){
        sum_x_a_y += tmp[i];
    }
    
    for(int i=0;i<K;i++){
        weight[i] = tmp[i] / sum_x_a_y;
        printf("%12f\n", weight[i]);
    }
}