#include <stdio.h>
#include <stdbool.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
//smapling ruleが実行時間のほとんどを占める。その中でも最適重み(optimal weights)の計算が実行時間のほとんどを占めている。
//最適重みの計算の高速化、もしくは最適重みの計算回数を減らすことができればいい？
//毎回重みを計算せずに、複数回のtrialごとに計算しても精度が保証されたら早いか？

//最適重みの計算方法



//最適重みが時間かかりすぎる

// 変数の手動設定
typedef enum{
    D_Tracking,
    RD_Tracking,
    C_Tracking
}Trackingtype;

Trackingtype trackingtype = RD_Tracking;
int iter = 3000; //繰り返し回数
float delta = 0.1; //fixed confidence
//const double model[4] = {0.5, 0.45, 0.43, 0.4}; //model 1
const double model[5] = {0.3, 0.21, 0.2, 0.19, 0.18}; //model 2
enum {K = 5}; //アームの数


// 自動決定される必要な変数
int N[K] = {0};//seleted time for each arm

int true_arm = 0;

//報酬
double reward_sum[K];
double reward_mean[K];




int  sampling_rule(int trial, Trackingtype trackingtype, int *num_weight_cal, double *projected_optimal_weight_sum); //所与の条件から次に引くべきアームを選択する。
bool stopping_rule(double threshold); //true:停止、false:続行
int  decision_rule(); //探索結果から最適腕を決定(推定)する。
double bernouii(double p); //選択されたアームの報酬を決める(二値報酬)
double optimal_weights_cal(const double *mu, double *weights); //最適重み計算
double kldiv(double a, double b);
double threshold(int trial){
    return log( ( log(trial) + 1 ) / delta);
}




int main(){
//    printf("%15s %15s\n","trial(times)", "weight_cal");
double correct_rate = 0;
double ave_spent_trial = 0;


//乱数シードの初期化
srand((unsigned int)time(NULL));

//真の最適腕を調べておく
for(int i=1;i<K;i++){
    if(model[true_arm] < model[i]){
        true_arm = i;
    }
}
//printf("%d\n", true_arm );
int num_weight_cal_sum=0;

//printf("Initialazation completed.\n");

for(int j=0;j<iter;j++){
//printf("%d times trial started.\n", j);
    //報酬の初期化
    for(int i=0 ; i<K ; i++){
    reward_sum[i] = bernouii(model[i]);
    reward_mean[i] = reward_sum[i];
    N[i] = 1;
    //printf("%3lf %3lf %3lf\n", model1[i], reward_sum[i], reward_mean[i]);
    }
    double projected_optimal_weight_sum[K] = {0.0};
    

    int selected_arm;
    int reward;
    int trial = K; //初期化段階ですでにすべてのアームを一回ずつ引いている。

    //printf("%3d", stopping_rule(threshold(trial)));
    int num_weight_cal=0;
//printf("Algorithms start.\n");
    while(stopping_rule(threshold(trial)) == false){

//printf("Sampling rule func launced.\n");
        selected_arm = sampling_rule(trial, trackingtype, &num_weight_cal, projected_optimal_weight_sum);
//printf("sampling rule func finished.\n");        
        N[selected_arm] += 1;
        reward = bernouii(model[selected_arm]);
        reward_sum[selected_arm] += reward;
        reward_mean[selected_arm] = reward_sum[selected_arm] / N[selected_arm];
        trial++;
    }
    num_weight_cal_sum += num_weight_cal;
    if(decision_rule() == true_arm){
        correct_rate ++;
    }

    ave_spent_trial += trial;

    //printf("Best arm : %d", decision_rule());
    //printf("trial time : %d", trial);
    //sampling time, execution time, trial, weight calculation time
//    printf("%15d(times), %15d\r", trial, num_weight_cal);
fprintf(stderr, "\r%5dth iteration is completed.", j+1);
fflush(stderr);
    fflush(stdout);
}
printf("\n");
    if(trackingtype == RD_Tracking){
        printf("RD-Tracking is applied.\n");
    }else if(trackingtype == D_Tracking){
        printf("D-Tracking is applied.\n");
    }else if(trackingtype == C_Tracking){
        printf("C-Tracking is applied.\n");
    }
    //model表示
    printf("model : {");
    for(int i=0;i<K;i++){
        printf("%lf ", model[i]);
        if(i == K-1) printf("}\n");
    }
    printf("number of iteration :  %d\n", iter);
    printf("fixed confidence delta : %lf", delta);
    printf("average number of weight calcuation : %d times\n", num_weight_cal_sum / iter);
    printf("Correct_rate : %3lf\n", correct_rate / iter);
    printf("Average_spent_trial : %3lf\n", ave_spent_trial / iter);

/* --------------------------------------------------------------------------------------------------------------------------------------------------------
T*を求めて、平均終了時刻との比較を行いたい。*/

double optimal_weights[K];
optimal_weights_cal(model, optimal_weights);
double T_inv = INFINITY;
double weighted_mean_mu, T_inv_tmp;
for(int a=1;a<K;a++){
    //lemma3の形に変形する際に用いる、mu_1とmu_aの重み付き平均を計算し、変数weighted_mean_muに収納。
    weighted_mean_mu = (optimal_weights[0] * model[0] + optimal_weights[a] * model[a]) / (optimal_weights[0] + optimal_weights[a]);
    
    T_inv_tmp = optimal_weights[0] * kldiv(model[0], weighted_mean_mu) + optimal_weights[a] * kldiv(model[a], weighted_mean_mu);

    if(T_inv > T_inv_tmp){
        T_inv = T_inv_tmp;
    }
}
    printf("T* : %.4lf\n", 1 / T_inv);
    printf("LB on the sample complexity : %4lf", 1 / T_inv * log(1 / delta));
    return 0;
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

    return lo;
}

//--------------------------------------------------------------------------------------------------
//optimal weight calculation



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
    double sup = kldiv(mu[0], mu[arm_a]);
    if(y > sup){
        return INFINITY;
    }

    XContent ctx = {arm_a, mu, y};
    
    double hi = 1.0;

    while(g_a_minus_y(hi, &ctx)< 0){
        hi *= 2;
        if(hi > 1e15) return INFINITY;
    }
//printf("applying bisect func. (hi = %f)\n", hi);
    return bisect(g_a_minus_y, &ctx, 0.0, hi, 1e-11);
//printf("bisect finish.\n");
}

double F_y(double y, double *mu){
    double ret = 0.0;
    double x;
    double m;
    double numerator;
    double denominator;

    for(int i=1;i<K;i++){
//printf("func x_a_y occur.\n");
        x = x_a_y(y, i, mu);
        if(isinf(x)){
            return INFINITY;
        }
//printf("func x_a_y finish and func m_a occur.\n");
        m = m_a(x, i, mu);
//printf("func m_a finish.\n");

        numerator = kldiv(mu[0], m);
        denominator = kldiv(mu[i], m);

        ret += numerator / denominator;

    }
        return ret;
}

double F_y_minus_one(double y, void *mu){
//printf("fy minus 1 func occur.\n");
    return F_y(y, mu) - 1.0;
//printf("fy minus 1 func finish.\n");
}

double optimal_weights_cal(
    const double *mu,
    double *weights
) {
    const double tol = 1e-11;

    if (mu == NULL || weights == NULL || K <= 0)
        return NAN;

    /* 平均報酬の範囲を確かめる */
    for (int i = 0; i < K; i++) {
        if (!isfinite(mu[i]) || mu[i] < 0.0 || mu[i] > 1.0)
            return NAN;
    }

    /* 最大平均報酬を持つアームを数える */
    double max_mu = mu[0];
    int best_count = 0;

    for (int i = 1; i < K; i++) {
        if (mu[i] > max_mu)
            max_mu = mu[i];
    }

    for (int i = 0; i < K; i++) {
        if (mu[i] == max_mu)
            best_count++;
    }

    /* 最大平均報酬が同率の場合 */
    if (best_count > 1) {
        for (int i = 0; i < K; i++)
            weights[i] = (mu[i] == max_mu)
                       ? 1.0 / best_count : 0.0;
        return 0.0;
    }
    if (K == 1) {
        weights[0] = 1.0;
        return 0.0;
    }

    /*
     * 平均報酬を降順に並べる。
     * index は元の配列におけるアーム番号。
     */
    double *sorted = malloc((size_t)K * sizeof(double));
    double *nu = malloc((size_t)K * sizeof(double));
    int *index = malloc((size_t)K * sizeof(int));

    if (sorted == NULL || nu == NULL || index == NULL) {
        free(sorted);
        free(nu);
        free(index);
        return NAN;
    }

    for (int i = 0; i < K; i++) {
        sorted[i] = mu[i];
        index[i] = i;
    }

    for (int i = 0; i < K - 1; i++) {
        for (int j = i + 1; j < K; j++) {
            if (sorted[j] > sorted[i]) {
                double tmp = sorted[i];
                sorted[i] = sorted[j];
                sorted[j] = tmp;

                int itmp = index[i];
                index[i] = index[j];
                index[j] = itmp;
            }
        }
    }
    double yhi = 0.5;

    if(isinf(kldiv(sorted[0], sorted[1]))){
        while(F_y_minus_one(yhi, sorted) < 0){
            yhi += 2;
        }
    }else{
        yhi = kldiv(sorted[0], sorted[1]);
    }

//printf("applying bisect, (yhi = %f)\n", yhi);
    double y_star = bisect(
        F_y_minus_one, sorted, 0.0, yhi, tol
    );
//printf("bisect finish.\n");
    /* x = [1, x_2, ..., x_K] */
    nu[0] = 1.0;

    for (int i = 1; i < K; i++)
        nu[i] = x_a_y(y_star, i, sorted);
    double total = 0.0;

    for (int i = 0; i < K; i++)
        total += nu[i];

    for (int i = 0; i < K; i++)
        nu[i] /= total;

    /* 元のアーム順に戻す */
    for (int i = 0; i < K; i++)
        weights[index[i]] = nu[i];

    double v = nu[0] * y_star;

    free(sorted);
    free(nu);
    free(index);

    return v;
}


int  sampling_rule(int trial, Trackingtype trackingtype, int *num_weight_cal, double *projected_optimal_weight_sum){
    int selected_arm = -1;
    if (trackingtype == RD_Tracking)
    {
        //forced explotrackingtypen
    double Latest = trial;  //最も遅れているアームの選択された回数

    for(int i=0;i<K;i++){
        if(N[i] < sqrt(trial) - K/2.0 && N[i] < Latest){ //強制探索候補で引いた回数も同じだったら番号の若いものしか探索されない。
            Latest = N[i];
            selected_arm = i;
        }
    }

    //direct tracking 強制探索が必要なかった場合。 

    if(selected_arm == -1){
        (*num_weight_cal)++;
            double U;
            double optimal_weights[K];
//printf("optimal_weights_cal used.\n");
            optimal_weights_cal(reward_mean, optimal_weights);
//printf("optimla_weights_cal finished.\n");            
            Latest = -1;
            for(int i=0;i<K;i++){
                U = optimal_weights[i] / N[i];
                if(Latest <= U){
                    Latest = U;
                    selected_arm = i;
                }
            }
        
        }
    }else if (trackingtype == D_Tracking)
    {
        //forced explotrackingtypen
    double Latest = trial;  //最も遅れているアームの選択された回数

    for(int i=0;i<K;i++){
        if(N[i] < sqrt(trial) - K/2.0 && N[i] < Latest){ //強制探索候補で引いた回数も同じだったら番号の若いものしか探索されない。
            Latest = N[i];
            selected_arm = i;
        }
    }

    //direct tracking 強制探索が必要なかった場合。 

    if(selected_arm == -1){
        (*num_weight_cal)++;  //d_tracking
            double U;
            double optimal_weights[K];
            optimal_weights_cal(reward_mean, optimal_weights);
            Latest = -1;
            for(int i=0;i<K;i++){
                U = trial * optimal_weights[i] - N[i];
                if(Latest <= U){
                    Latest = U;
                    selected_arm = i;
                }
            }      
        }
    }else if (trackingtype == C_Tracking)
    {
        double projected_weights[K] = {0.0};
        int projected_arm[K];
        for(int i=0;i<K;i++){
            projected_arm[i] = 0;
        }
        int num_projected_arm = 0;
        optimal_weights_cal(reward_mean, projected_weights);
        //project the optimal weights to L-infinity norm
        double epsilon = 1 / (sqrt(K * K + trial) * 2);


        bool check = true;
        while(check){
            double distributed = 0;
            for(int i=0;i<K;i++){
                if(projected_weights[i] < epsilon){
                    distributed += epsilon - projected_weights[i];
                    projected_weights[i] = epsilon;

                    projected_arm[i] = 1;

                    num_projected_arm++;
                }
            }
            double distribute = distributed / (K - num_projected_arm);
            for(int i=0;i<K;i++){
                if(projected_arm[i] == 0){
                    projected_weights[i] -= distribute;
                }
            }

            bool check_flag = false;
            for(int i=0;i<K;i++){
                if(projected_weights[i] < epsilon){
                    check_flag = true;
                    break;
                }
            }
            if(!check_flag){
                check = false;
            }
        }
        for(int i=0;i<K;i++){
            projected_optimal_weight_sum[i] += projected_weights[i];
        }
        int candidate_arm[K];
        int num_candidate = 0;
        double max_score = -INFINITY;

        double score;
        for(int i=0;i<K;i++){
            score = projected_optimal_weight_sum[i] - N[i];
            if(score > max_score){
                max_score = score;
                num_candidate = 1;
                candidate_arm[0] = i;
            }else if(score == max_score){
                num_candidate++;
                candidate_arm[num_candidate - 1] = i;
            }
        }
        selected_arm = candidate_arm[rand() % num_candidate];
    }
    
    
    return selected_arm;
} //所与の条件から次に引くべきアームを選択する。







bool stopping_rule(double threshold){
    //printf("threshold : %3lf, ", threshold);
    double Z;
    int best_arm = decision_rule();
        for(int b=0;b<K;b++){
            if( best_arm == b){
                continue;
            }
            Z = (double)N[best_arm] * kldiv(reward_mean[best_arm], weighted_mean(best_arm, b)) + (double)N[b] * kldiv(reward_mean[b], weighted_mean(best_arm, b));
            //printf("Z : %3lf\n",Z);
            if(Z <= threshold){
                return false;
            }
        }
    return true;
} //true:停止、false:続行











int  decision_rule(){
    int best_arm = 0;
    for(int i=1;i<K;i++){
        if(reward_mean[best_arm] < reward_mean[i]){
            best_arm = i;
        }
    }
    return best_arm;
} //探索結果から最適腕を決定(推定)する。










double bernouii(double p){
    double u = (double)rand() / ((double)RAND_MAX + 1);

    if (u < p){
        return 1;
    }else{
        return 0;
    }
} //選択されたアームの報酬を決める(二値報酬)