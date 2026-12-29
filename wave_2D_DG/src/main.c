#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"params.h"
#include"basis_mat.h"
#include"dg.h"
#include"mesh.h"
#include"io.h"

int main(int argc, char **argv){
    int ne = (argc > 1) ? atoi(argv[1]) : 32;
    int p = (argc > 2) ? atoi(argv[2]) : 1;
    char h5_filename[256];
    if (argc > 3) snprintf(h5_filename, sizeof h5_filename, "%s", argv[3]);
    else snprintf(h5_filename, sizeof h5_filename, "wave_p%d_ne%d.h5", p, ne);
    int np = p + 1;

    Params params = {.L = 1.0, .C = 340.0, .T = 0.2, .sigma = 0.05, .CFL = 0.2, .p = p};
    params.L_inv = 1.0 / params.L;
    params.sigma_inv = 1.0 / params.sigma;
    params.x0 = 0.5 * params.L;

    // mesh: ne elements * np nodes
    double (*v)[np] = calloc(ne, sizeof *v);
    double (*v1)[np] = calloc(ne, sizeof *v1);
    double (*v2)[np] = calloc(ne, sizeof *v2);

    double (*s)[np] = calloc(ne, sizeof *s);
    double (*s1)[np] = calloc(ne, sizeof *s1);
    double (*s2)[np] = calloc(ne, sizeof *s2);

    double *flux_v = calloc(ne+1, sizeof *flux_v);
    double *flux_s = calloc(ne+1, sizeof *flux_s);

    double (*vk1)[np] = calloc(ne, sizeof *vk1);
    double (*vk2)[np] = calloc(ne, sizeof *vk2);
    double (*vk3)[np] = calloc(ne, sizeof *vk3);

    double (*sk1)[np] = calloc(ne, sizeof *sk1);
    double (*sk2)[np] = calloc(ne, sizeof *sk2);
    double (*sk3)[np] = calloc(ne, sizeof *sk3);

    double (*x)[np] = calloc(ne, sizeof *x);
    double (*u)[np] = calloc(ne, sizeof *u);
    double (*u_ana)[np] = calloc(ne, sizeof *u_ana);

    double x_node[np];
    set_node(np, x_node);
    double M[np][np], M_inv[np][np], S[np][np];
    make_mat(np, x_node, M, M_inv, S);

    Mesh *mesh = create_mesh(np, ne, params.L, MESH_CUSTOM);

    double dt = params.CFL * mesh->hmin / (params.C * (p+1) * (p+1));
    double t = 0.0;
    int step = 0;
    double t_out = 0.0;
    double dt_out = params.T / 500;

    // initial condition 
    for (int i = 0; i < ne ; i++){
        for (int k = 0; k < np; k++){
            double xk = mesh->xe[i] + mesh->h[i] * (x_node[k] + 1) * 0.5;           
            x[i][k] = xk;
            u[i][k] = gaussian(&params, xk);
            s[i][k] = dgaussian(&params, xk); 
        }
    }

    hid_t file = hdf_open(h5_filename);
    setup_snapshot(file, &params, mesh, x);
    analytical_sol(&params, ne*np, &x[0][0], t, &u_ana[0][0]);
    snapshot(file, mesh, step, t, u, u_ana);

    while (t < params.T){
        // stage 1 (calc k1)
        rhs(&params,np,ne,mesh->h,v,vk1,s,sk1,flux_v, flux_s, M_inv,S);
        for (int e = 0; e < ne; e++)
            for (int i = 0; i < np; i++){
                    v1[e][i] = v[e][i] + dt * vk1[e][i];
                    s1[e][i] = s[e][i] + dt * sk1[e][i];
            }
        
        // stage 2 (calc k2)
        rhs(&params,np,ne,mesh->h,v1,vk2,s1,sk2,flux_v, flux_s, M_inv, S);
        for (int e = 0; e < ne; e++)
            for (int i = 0; i < np; i++){
                    v2[e][i] = v[e][i] + 0.25 * dt * (vk1[e][i] + vk2[e][i]);
                    s2[e][i] = s[e][i] + 0.25 * dt * (sk1[e][i] + sk2[e][i]);
            }
        // stage 3 (calc k3)
        rhs(&params,np,ne,mesh->h,v2,vk3,s2,sk3,flux_v, flux_s,M_inv,S);

        // update u(du/dt = v)
        for (int e = 0; e < ne; e++)
            for (int i = 0; i < np; i++)
                u[e][i] += dt * (v[e][i] / 6.0 + v1[e][i] / 6.0 + 2.0 * v2[e][i] / 3.0);
        
        // update  v, s
        for (int e = 0; e < ne; e++)
            for (int i = 0; i < np; i++){
                v[e][i] += dt * (vk1[e][i] / 6.0 + vk2[e][i]/ 6.0 + 2.0 * vk3[e][i] / 3.0);
                s[e][i] += dt * (sk1[e][i] / 6.0 + sk2[e][i]/ 6.0 + 2.0 * sk3[e][i] / 3.0);

            }
        t += dt;
        step += 1;

        if (t >= t_out && t < params.T){
            analytical_sol(&params, ne*np, &x[0][0], t, &u_ana[0][0]);
            snapshot(file, mesh, step, t, u, u_ana);
            t_out += dt_out;
        }

    }

    analytical_sol(&params,ne*np,&x[0][0], t, &u_ana[0][0]);
    double sum = 0.0;
    for (int e = 0; e < ne; e++){
        for (int k = 0; k < np; k++){
            double d = u[e][k] - u_ana[e][k];
            sum += d * d;
        }
    }

    double rms_err = sqrt(sum / (ne*np));
    printf("%d,%d,%.6e\n", p, ne, rms_err);
    free_mesh(mesh);
    H5Fclose(file);




    

    



    
}