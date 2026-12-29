#ifndef MESH_H
#define MESH_H
typedef struct {
    int ne;
    int np; 
    double L;
    double *xe;
    double *h;
    double hmin;
} Mesh;

typedef enum {MESH_UNIFORM, MESH_CUSTOM, MESH_RANDOM} MeshType;

Mesh *create_mesh(int ne, double L, MeshType type);
void calc_coordinate(const Mesh *mesh, const double *x_node, double *x);
void free_mesh(Mesh *mesh);

#endif
