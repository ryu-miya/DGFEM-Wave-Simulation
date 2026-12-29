#include<stdio.h>
#include<string.h>
#include<gsl/gsl_integration.h>
#include<gsl/gsl_errno.h>
#include<gsl/gsl_linalg.h>
#include<gsl/gsl_matrix.h>
#include<gsl/gsl_permutation.h>

void set_node(int np, double x_node[np]){
    for (int i = 0; i < np; i++){
        x_node[i] = -1 + 2.0*(double)i/(np-1);
    }
}

static double lagrange(int i, int np, double x, double x_node[np]){
    double ans = 1.0;
    for (int j = 0; j < np; j++){
        if (j == i) continue;
        ans *= (x - x_node[j])/(x_node[i] - x_node[j]);
    }

    return ans;
}

static double dlagrange(int i, int np, double x, double x_node[np]){
    double ans = 0.0;
    for (int j = 0; j < np; j++){
        if (j == i) continue;
        double tmp = 1.0;
        for (int k = 0; k < np; k++){
            if (k == i) continue;
            if (k == j) tmp *= 1.0 / (x_node[i] - x_node[k]);
            else tmp *= (x-x_node[k]) / (x_node[i] - x_node[k]);
        }
        ans += tmp;
    }
    return ans;
}

static int gauss_legendre(int n, double *qx, double *qw){
    gsl_integration_glfixed_table *table = gsl_integration_glfixed_table_alloc(n);
    if (table == NULL) return GSL_ENOMEM;
    
    int status = GSL_SUCCESS;
    for (int k = 0; k < n; k++){
        status = gsl_integration_glfixed_point(-1.0, 1.0, k, &qx[k], &qw[k], table);
        if (status != GSL_SUCCESS) break;
    }
    gsl_integration_glfixed_table_free(table);
    return status;
}

static int invert_matrix(size_t n, double *a, double *inverse){
    gsl_matrix_view lu = gsl_matrix_view_array(a, n, n);
    gsl_matrix_view inv = gsl_matrix_view_array(inverse, n, n);
    gsl_permutation *perm = gsl_permutation_alloc(n);

    if (perm == NULL){
        return GSL_ENOMEM;
    }

    int signum;
    int status = gsl_linalg_LU_decomp(&lu.matrix, perm, &signum);
    if (status == GSL_SUCCESS) {
        status = gsl_linalg_LU_invert(&lu.matrix, perm, &inv.matrix);
    }
    gsl_permutation_free(perm);
    return status;
}

void make_mat(int np, double x_node[np], double M[np][np], double M_inv[np][np], double S[np][np]){
    int qn = np;
    double qx[qn], qw[qn];
    int status = gauss_legendre(qn, qx, qw);
    if (status != GSL_SUCCESS){
        fprintf(stderr, "Gauss-Legendre quadrature failed: %s\n", gsl_strerror(status));
        return;
    }

    // Matrix should be initialized to 0
    for (int i = 0; i < np; i++){
        for (int j = 0; j < np; j++){
            M[i][j] = 0.0;
            S[i][j] = 0.0;
        }
    }    

    // gauss_legendre method
    for (int i = 0; i < np; i++){
        for (int j = 0; j < np; j++){
            for (int k = 0; k < qn; k++){
                M[i][j] += qw[k] * lagrange(i, np, qx[k], x_node) * lagrange(j, np, qx[k], x_node);
                S[i][j] += qw[k] * dlagrange(i, np, qx[k], x_node) * lagrange(j, np, qx[k], x_node);
            }
            
        }
    }

    status = invert_matrix(np, &M[0][0], &M_inv[0][0]);
    if (status != GSL_SUCCESS){
        fprintf(stderr, "Matrix inversion failed: %s\n", gsl_strerror(status));
        return;
    }

}

void kron_prod(int nx, double x[nx][nx], int ny, double y[ny][ny], double z[nx*ny][nx*ny]){
    for (int a = 0; a < nx; a++){
        for (int b = 0; b < nx; b++){
            for (int c = 0; c < ny; c++){
                for (int d = 0; d < ny; d++){
                    z[a*ny+c][b*ny+d] = x[a][b] * y[c][d];
                }
            }
        }
    }
}

// void print_mat(int n, double mat[n][n]){
//     for (int i = 0; i < n; i++){
//         for (int j = 0; j < n; j++){
//             printf("%f ", mat[i][j]);
//         }
//         printf("\n");
//     }
// }

// int main(){
//     for (int p = 1; p < 5; p++){
//         int np = p + 1;
//         double x_node[np];
//         set_node(np, x_node);

//         int qn = p + 1; 
//         double qx[qn], qw[qn];
//         int status = gauss_legendre(qn, qx, qw);
//         if (status != GSL_SUCCESS){
//             fprintf(stderr, "Gauss-Legendre quadrature failed: %s\n", gsl_strerror(status));
//             return 1;
//         }

//         double M[np][np] = {};
//         double M_inv[np][np];
//         double S[np][np] = {};
//         for (int i = 0; i < np; i++){
//             for (int j = 0; j < np; j++){
//                 for (int k = 0; k < qn; k++){
//                     M[i][j] += qw[k] * lagrange(i, np, qx[k], x_node) * lagrange(j, np, qx[k], x_node);
//                     S[i][j] += qw[k] * dlagrange(i, np, qx[k], x_node) * lagrange(j, np, qx[k], x_node);
//                 }
//             }
//         }

//         double M_cp[np][np];
//         memcpy(M_cp, M, sizeof M);
//         status = invert_matrix(np, &M_cp[0][0], &M_inv[0][0]);
//         if (status != GSL_SUCCESS){
//             fprintf(stderr, "Matrix inversion failed: %s\n", gsl_strerror(status));
//             return 1;
//         }

//         printf("p = %d\n", p);
//         printf("x_node = ");
//         for (int i = 0; i < np; i++) printf("%f ", x_node[i]); 
//         printf("M\n");
//         print_mat(np, M);
//         printf("M_inv\n");
//         print_mat(np, M_inv);
//         printf("S\n");
//         print_mat(np, S);


//     }
// }

        

        
