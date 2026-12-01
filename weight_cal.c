#include <stdio.h>
#include <math.h>

double model[4] = {0.5, 0.45, 0.43, 0.4} //w* = 0.417, 0.390, 0.136, 0.057
static int K = 4;

/*
とりあえず、平均報酬とかは秦の値を用いる。
*/
double reward_mean[K];

for(i=0;i++;i<K){
    reward_mean[i] = model[i];
}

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

double weighted_mean(int arm_a, int arm_b){
    return (double)N[arm_a] / (N[arm_a] + N[arm_b]) * reward_mean[arm_a] + (double)N[arm_b] / ( N[arm_a] + N[arm_b]) * reward_mean[arm_b];
}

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


double m_a(double x, int arm_a, duoble *mu){
    return ( mu[0] + x * mu[arm_a] ) / ( 1 + x );
}



double g_a(double x, int arm_a, double *mu){
    return kldiv(mu[0], m_a(x, arm_a, mu)) + x * kldiv(mu[arm_a], m_a(x, arm_a, mu));
}

func_for_inverse_gax()

double F_y(double y, double *mu){
    double ret = 0;
    
    double hi = 1.0;

    while(g_a)
    for(i=1;i++;i<K){
        ret += 
    }
}