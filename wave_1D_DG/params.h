#ifndef PARAMS_H
#define PARAMS_H
typedef struct {
    double L;
    double L_inv;
    double C;
    double T;
    double sigma;
    double sigma_inv;
    double x0; 
    double CFL;
    int p; 
} Params;

#endif