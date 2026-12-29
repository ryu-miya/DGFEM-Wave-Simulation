#ifndef BASIS_MAT
#define BASIS_MAT
#include<stdio.h>
#include<string.h>

void set_node(int np, double *x_node);
void make_mat(int np, double x_node[np], double M[np][np], double M_inv[np][np], double S[np][np]);
void kron_prod(int nx, double x[nx][nx], int ny, double y[ny][ny], double z[nx*ny][nx*ny])
#endif