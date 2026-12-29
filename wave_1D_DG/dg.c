#include<stdio.h>
#include<math.h>
#include"dg.h"

// initial condition

double gaussian(const Params *params, double x){
    const double x0 = params->x0;
    const double sigma_inv = params->sigma_inv;
    return exp(-(x-x0)*(x-x0) * sigma_inv * sigma_inv);
}

double dgaussian(const Params *params, double x){
    const double x0 = params->x0;
    const double sigma_inv = params->sigma_inv;
    return -2.0 * (x-x0) * sigma_inv * sigma_inv *  gaussian(params, x);
}

static double fixed_end(const Params *params, double x){ 
    const double L = params->L;
    const double L_inv = params->L_inv;  
    x -= 2.0 * L * floor((x+L) * 0.5 * L_inv);
    return copysign(gaussian(params, fabs(x)), x);
}

double analytical_sol(const Params *params, int n, const double *x, double t, double *u_ana){
    const double c = params->C;
    for (int i = 0; i < n; i++){
        u_ana[i] = 0.5 * (fixed_end(params, (x[i]-c*t)) + fixed_end(params, (x[i]+c*t)));
    }
}

static void make_F(const Params *params, int np, double *v, double *s, double *F_v, double *F_s){
    const double C = params->C;
    for (int i = 0; i < np; i++){
        F_v[i] = -C*C*s[i];
        F_s[i] = -v[i];
    }
}

static void upwind_flux(const Params *params, double vl, double sl, double vr, double sr, double *Fv, double *Fs){
    const double C = params->C;
    *Fv = 0.5 * (-C*C * sl - C*C * sr) - 0.5 * C * (vr - vl);
    *Fs = 0.5 * (-vl - vr) - 0.5 * C * (sr - sl);
}

static void calc_flux(const Params *params, int np, int ne, double v[ne][np], double s[ne][np], double *flux_v, double *flux_s){
    upwind_flux(params, -v[0][0], s[0][0],v[0][0], s[0][0], &flux_v[0], &flux_s[0]);
    for (int j = 1; j < ne; j++){
        upwind_flux(params, v[j-1][np-1], s[j-1][np-1], v[j][0], s[j][0], &flux_v[j], &flux_s[j]);
    }
    upwind_flux(params, v[ne-1][np-1], s[ne-1][np-1],-v[ne-1][np-1], s[ne-1][np-1], &flux_v[ne], &flux_s[ne]);
}

static void make_flux_vec(int np, int e, double *flux, double *flux_mat){
    flux_mat[0] = flux[e];
    for (int j = 1; j < np-1; j++) flux_mat[j] = 0.0;
    flux_mat[np-1] = -flux[e+1]; 
}

// matrix multipy
static void matvec(int np, double x[np][np], double y[np], double z[np]){
    for (int i = 0; i < np; i++){
        z[i] = 0.0;
        for (int j = 0; j < np; j++){
            z[i] += x[i][j] * y[j];
        }
    }
}

static void vecadd(int np, double x[np], double y[np], double z[np]){
    for (int i = 0; i < np; i++){
        z[i] = x[i] + y[i];
    }
}

static void scalarvecmul(int np, double scalar, double x[np], double y[np]){
    for (int i = 0; i < np; i++){
        y[i] = scalar * x[i];
    }
}

static void rhs_mat_calc(int np, double jacobi, double M_inv[np][np], double S[np][np], double f[np], double flux_mat[np], double dq[np]){
    double tmp1[np], tmp2[np];
    matvec(np, S, f, tmp1);
    vecadd(np, tmp1, flux_mat, tmp2);
    matvec(np, M_inv, tmp2, tmp1);
    scalarvecmul(np, jacobi, tmp1, dq);
}

void rhs(const Params *params, int np, int ne, double h[ne], double v[ne][np], double dv[ne][np], double s[ne][np], double ds[ne][np], double *flux_v, double *flux_s, double M_inv[np][np], double S[np][np]){
    calc_flux(params,np,ne,v,s,flux_v,flux_s);
    double F_v[np], F_s[np], flux_v_mat[np], flux_s_mat[np];
    for (int e = 0; e < ne; e++){
        make_F(params, np, v[e], s[e], F_v, F_s);
        make_flux_vec(np, e, flux_v, flux_v_mat);    
        rhs_mat_calc(np, 2.0/h[e], M_inv, S, F_v, flux_v_mat, dv[e]); // calc dv/dt

        make_flux_vec(np, e, flux_s, flux_s_mat);  
        rhs_mat_calc(np, 2.0/h[e], M_inv, S, F_s, flux_s_mat, ds[e]); // calc ds/dt
    }
}



