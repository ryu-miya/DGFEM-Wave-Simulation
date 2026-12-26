#include <stdio.h>
#include <stdlib.h>
#include <hdf5.h>
#include <math.h>

#define L 1.0 // Length

#define C 340.0 // sound speed
#define T 0.1
#define x0 (0.5*L)
#define sigma 0.05
#define CFL 0.2

int P;
int NP;
double sigma_inv = 1 / sigma;
double L_inv = 1 / L;

// initial gaussian wave
double gaussian(double x){
    return exp(-(x-x0)*(x-x0) * sigma_inv * sigma_inv);
}

// sx 
double dgaussian(double x){
    return -2.0 * (x-x0) * sigma_inv * sigma_inv *  gaussian(x);
}

// analytical solotion (D’Alembert) for fixed-end boundary 
// u = 0.5 * [gaussian]
double fixed_end(double s){
    s -= 2.0 * L * floor((s+L) * 0.5 * L_inv);
    return copysign(gaussian(fabs(s)), s);
}

void analytical_sol(int Ne, double x[Ne][NP], double t, double u[Ne][NP]){
    for (int i = 0; i < Ne; i++){
        for (int j = 0; j < NP; j++){
            u[i][j] =  0.5 * (fixed_end(x[i][j] - C * t) + fixed_end(x[i][j] + C * t));
        }
    }
}

void make_f(double *v, double *s, double *f_v, double *f_s){
    for (int i = 0; i < NP; i++){
        f_v[i] = -C*C*s[i];
        f_s[i] = -v[i];
    }
}

void upwind_flux(double vl, double sl, double vr, double sr, double *Fv, double *Fs){
    *Fv = 0.5 * (-C*C * sl - C*C* sr) - 0.5 * C * (vr - vl);
    *Fs = 0.5 * (-vl - vr) - 0.5 * C * (sr - sl);
}

void calc_flux(int Ne, double v[Ne][NP], double s[Ne][NP], double *flux_v, double *flux_s){
    // j=0のupwindをここで呼べばいい、for のなかの分岐は減らした方がいい
    upwind_flux(-v[0][0], s[0][0],v[0][0], s[0][0], &flux_v[0], &flux_s[0]);
    for (int j = 1; j < Ne; j++){
        upwind_flux(v[j-1][NP-1], s[j-1][NP-1], v[j][0], s[j][0], &flux_v[j], &flux_s[j]);
    }
    // メモリアクセス的には順番通りにした方がいい
    upwind_flux(v[Ne-1][NP-1], s[Ne-1][NP-1],-v[Ne-1][NP-1], s[Ne-1][NP-1], &flux_v[Ne], &flux_s[Ne]);
}

void make_flux_vec(double *flux, double *flux_mat, int e){
    flux_mat[0] = flux[e];
    flux_mat[NP-1] = -flux[e+1]; 
    for (int k = 1; k < NP-1; k++){
        flux_mat[k] = 0;   
    }
}

void load_mat(char *fname, double x[NP], double M_inv[NP][NP], double S[NP][NP]){
    FILE *fp = fopen(fname, "rb");
    if (fp == NULL){
        fprintf(stderr, "cannot open %s\n", fname);
        exit(1);
    }

    fread(x, sizeof(double), NP, fp);
    fread(M_inv, sizeof(double), NP*NP, fp);
    fread(S, sizeof(double), NP*NP, fp);
    fclose(fp);

    
}

// matrix * vec multipy 
void matvec(double x[NP][NP], double y[NP], double z[NP]){
    for (int i = 0; i < NP; i++){
        z[i] = 0.0;
        for (int j = 0; j < NP; j++){
            z[i] += x[i][j] * y[j];
        }
    }
}

void vecadd(double x[NP], double y[NP], double z[NP]){
    for (int i = 0; i < NP; i++){
        z[i] = x[i] + y[i];
    }
}


// M_inv * (Se * F + flux)
void rhs_mat_calc(double Me_inv[NP][NP], double Se[NP][NP], double f[NP], double flux_mat[NP], double dq[NP]){
    double tmp1[NP], tmp2[NP];
    matvec(Se, f, tmp1);
    vecadd(tmp1, flux_mat, tmp2);
    matvec(Me_inv, tmp2, dq);
}

void rhs(int Ne, double v[][NP], double dv[][NP], double s[][NP], double ds[][NP], double *flux_v, double *flux_s, double Se[NP][NP], double Me_inv[NP][NP]){
    calc_flux(Ne,v,s,flux_v,flux_s);
    double f_v[NP], f_s[NP], flux_v_mat[NP], flux_s_mat[NP];
    for (int e = 0; e < Ne; e++){
        make_f(v[e], s[e], f_v, f_s);
        make_flux_vec(flux_v, flux_v_mat, e);    
        rhs_mat_calc(Me_inv, Se, f_v, flux_v_mat, dv[e]); // calc dv/dt

        make_flux_vec(flux_s, flux_s_mat, e);  
        rhs_mat_calc(Me_inv, Se, f_s, flux_s_mat, ds[e]); // calc ds/dt
    }
}


void hdf5_dataset(hid_t group, char *name, int Ne, double data[Ne][NP]){
    hsize_t dims[2] = {Ne, NP};
    hid_t dataspace = H5Screate_simple(2, dims, NULL);
    hid_t dataset = H5Dcreate(group, name, H5T_NATIVE_DOUBLE, dataspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
    H5Dclose(dataset);
    H5Sclose(dataspace);
}

void hdf5_attr(hid_t group, char *name, double value){
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate(group, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(attr, H5T_NATIVE_DOUBLE, &value);
    H5Aclose(attr);
    H5Sclose(space);
}

void init_snapshot(hid_t file, double c, double tmax, double p, int Ne, double x[Ne][NP]){
    hid_t group1 = H5Gcreate(file, "params", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    hid_t group2 = H5Gcreate(file, "x", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    hdf5_attr(group1, "c", c);
    hdf5_attr(group1, "tmax", tmax);
    hdf5_attr(group1, "p", p);
    hdf5_attr(group1, "ne", Ne);
    hdf5_dataset(group2, "x", Ne, x);
    H5Gclose(group1);
    H5Gclose(group2);
}

// write hdf5 file for time loop
void snapshot(hid_t file, int Ne, double u[Ne][NP], double u_ana[Ne][NP], int step, double t){
    char gname[32];
    snprintf(gname, sizeof gname, "step_%06d", step);
    hid_t group = H5Gcreate(file, gname, H5P_DEFAULT,H5P_DEFAULT,H5P_DEFAULT);

    // dataspace (u, u_ana)
    hdf5_dataset(group, "u", Ne, u);
    hdf5_dataset(group, "u_analytical", Ne, u_ana);

    // attribute (t)
    hdf5_attr(group, "t", t);
    H5Gclose(group);
}

int main(int argc, char **argv){
    int ne = (argc > 1) ? atoi(argv[1]) : 32;
    P = (argc > 2) ? atoi(argv[2]) : 1;
    NP = P + 1;
    
    double (*v)[NP] = calloc(ne, sizeof *v);
    double (*v1)[NP] = calloc(ne, sizeof *v1);
    double (*v2)[NP] = calloc(ne, sizeof *v2);

    double (*s)[NP] = calloc(ne, sizeof *s);
    double (*s1)[NP] = calloc(ne, sizeof *s1);
    double (*s2)[NP] = calloc(ne, sizeof *s2);

    double *flux_v = calloc(ne+1, sizeof *flux_v);
    double *flux_s = calloc(ne+1, sizeof *flux_s);

    double (*vk1)[NP] = calloc(ne, sizeof *vk1);
    double (*vk2)[NP] = calloc(ne, sizeof *vk2);
    double (*vk3)[NP] = calloc(ne, sizeof *vk3);

    double (*sk1)[NP] = calloc(ne, sizeof *sk1);
    double (*sk2)[NP] = calloc(ne, sizeof *sk2);
    double (*sk3)[NP] = calloc(ne, sizeof *sk3);

    double (*x)[NP] = calloc(ne, sizeof *x);
    double (*u)[NP] = calloc(ne, sizeof *u);
    double (*u_ana)[NP] = calloc(ne, sizeof *u_ana);

    double h = L / ne; // the wise of each element    
    // make Mass Matrix and Stiffness Matrix
    
    double x_node[NP];
    double Me_inv[NP][NP], Se[NP][NP];
    char fname[64];
    snprintf(fname, sizeof(fname), "basis/basis_p%d.bin", P);
    load_mat(fname, x_node, Me_inv, Se);
    for (int i = 0; i < NP; i++){
        for (int j = 0; j < NP; j++){
            Me_inv[i][j] *= 2.0 / h;
        }
    }

    double dt = (h / C) * CFL / (P*P); // CFL condition もう少し精度よくする

    double t = 0.0;
    double t_out = 0.0;
    double dt_out = T / 500;
    int step = 0;


    // initial condition u(0)
    for (int i = 0; i < ne ; i++){
        for (int k = 0; k < NP; k++){
            double xk = (i + 0.5*(1.0 + x_node[k]))*h;
            x[i][k] = xk;
            u[i][k] = gaussian(xk);
            s[i][k] = dgaussian(xk); 
        }
    }
    
    hid_t file = H5Fcreate("wave.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    // initialize attribute
    init_snapshot(file, C, T, P, ne, x);
    analytical_sol(ne, x, t, u_ana);
    snapshot(file, ne, u, u_ana, step, t);

    // runge-kutta stage3 
    // 時間方向は三次精度、ＤＧ法は理論的に空間は無限精度になるけど倍精度じゃ足りなくなる可能性がある。時間と空間精度はそろえるようにしてね
    // 時間精度はsemi-ラグランジアン法とかがあったりする、DG法と組み合わせると積分精度を改善できる可能性がある。
    while (t < T){
        // stage 1 (calc k1)
        rhs(ne,v,vk1,s,sk1,flux_v, flux_s, Se, Me_inv);
        for (int e = 0; e < ne; e++)
            for (int i = 0; i < NP; i++){
                    v1[e][i] = v[e][i] + dt * vk1[e][i];
                    s1[e][i] = s[e][i] + dt * sk1[e][i];
            }
        
        // stage 2 (calc k2)
        rhs(ne,v1,vk2,s1,sk2,flux_v, flux_s,Se, Me_inv);
        for (int e = 0; e < ne; e++)
            for (int i = 0; i < NP; i++){
                    v2[e][i] = v[e][i] + 0.25 * dt * (vk1[e][i] + vk2[e][i]);
                    s2[e][i] = s[e][i] + 0.25 * dt * (sk1[e][i] + sk2[e][i]);
            }
        // stage 3 (calc k3)
        rhs(ne,v2,vk3,s2,sk3,flux_v, flux_s,Se, Me_inv);

        // update u(du/dt = v)
        for (int e = 0; e < ne; e++)
            for (int i = 0; i < NP; i++)
                u[e][i] += dt * (v[e][i] / 6.0 + v1[e][i] / 6.0 + 2.0 * v2[e][i] / 3.0);
        
        // update  v, s
        for (int e = 0; e < ne; e++)
            for (int i = 0; i < NP; i++){
                v[e][i] += dt * (vk1[e][i] / 6.0 + vk2[e][i]/ 6.0 + 2.0 * vk3[e][i] / 3.0);
                s[e][i] += dt * (sk1[e][i] / 6.0 + sk2[e][i]/ 6.0 + 2.0 * sk3[e][i] / 3.0);

            }
        t += dt;
        step += 1;

        if (t >= t_out && t < T){
            analytical_sol(ne, x, t, u_ana);
            snapshot(file, ne, u, u_ana, step, t);
            t_out += dt_out;
        }

    }

    // Root-Mean-Square (RMS) Error
    analytical_sol(ne, x, t, u_ana);
    double sum = 0.0;
    for (int e = 0; e < ne; e++){
        for (int k = 0; k < NP; k++){
            double d = u[e][k] - u_ana[e][k];
            sum += d * d;
        }
    }

    double rms_err = sqrt(sum / (ne*NP));
    printf("%d,%d,%.6e\n", P, ne, rms_err);
    H5Fclose(file);
}