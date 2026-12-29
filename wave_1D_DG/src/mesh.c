#include<stdio.h>
#include<stdlib.h>
#include"mesh.h"

Mesh *create_mesh(int np, int ne, double L, MeshType type){
    Mesh *mesh = malloc(sizeof *mesh);
    mesh->np = np;
    mesh->ne = ne;
    mesh->L = L;
    mesh->xe = malloc((ne+1)*sizeof *mesh->xe);
    mesh->h = malloc(ne * sizeof *mesh->h);
    if (mesh->xe == NULL || mesh->h == NULL){
        fprintf(stderr, "mesh: out of memory\n");
        exit(1);
    }

    mesh->xe[0] = 0.0;
    switch (type){
    case MESH_UNIFORM:
        for (int e = 0; e < ne; e++){
            mesh->xe[e+1] = mesh->xe[e] + 1.0;
        }
        break;
    case MESH_CUSTOM:
        for (int e = 0; e < ne; e++){
            if (e >= ne/4 && e < 3*ne/4){
                mesh->xe[e+1] = mesh->xe[e] + 2.0;
            } else{
                mesh->xe[e+1] = mesh->xe[e] + 1.0;
            }
        }
    }

    mesh->hmin = mesh->L;
    double ratio = L / mesh->xe[ne];
    for (int e = 0; e < ne; e++){
        mesh->xe[e+1] *= ratio;
        mesh->h[e] = mesh->xe[e+1] - mesh->xe[e];
        if (mesh->h[e] < mesh->hmin) mesh->hmin = mesh->h[e];
    } 
    mesh->xe[ne] = L;

    return mesh;
}

void calc_coordinate(const Mesh *mesh, const double *x_node, double *x){
    for (int e = 0; e < mesh->ne; e++){
        for (int k = 0; k < mesh->np; k++){
            x[e*mesh->np + k] = mesh->xe[e] + mesh->h[e] * (x_node[k] + 1) * 0.5;        
        }
    }
}

void free_mesh(Mesh *mesh){
    if (mesh == NULL) return;
    free(mesh->xe);
    free(mesh->h);
    free(mesh);
}
