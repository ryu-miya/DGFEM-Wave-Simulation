#ifndef BASIS_MAT
#define BASIS_MAT
#include<stdio.h>
#include<string.h>

void set_node(int np, double *x_node);
void make_mat(int np, double *x_node, double *M, double *M_inv, double *S);
#endif