#ifndef DG_H
#define DG_H
#include"params.h"
double gaussian(const Params *params, double x);
double dgaussian(const Params *params, double x);
double analytical_sol(const Params *params, int n, const double *x, double t, double *u_ana);

void rhs(const Params *params, int np, int ne, double h[ne], double v[ne][np], double dv[ne][np], double s[ne][np], double ds[ne][np], double *flux_v, double *flux_s, double M_inv[np][np], double S[np][np]);


#endif