#include<stdio.h>
#include<stdlib.h>
#include<hdf5.h>
#include"io.h"
#include"params.h"
#include"mesh.h"

static void write_1d(hid_t loc, const char *name, int n, const void *data){
    hsize_t dims[1] = {(hsize_t)n};
    hid_t dataspace = H5Screate_simple(1, dims, NULL);
    hid_t dataset = H5Dcreate(loc, name, H5T_NATIVE_DOUBLE, dataspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
    H5Dclose(dataset);
    H5Sclose(dataspace);
}

static void write_2d(hid_t loc, const char *name, int rows, int cols, const void *data){
    hsize_t dims[2] = {(hsize_t)rows, (hsize_t)cols};
    hid_t dataspace = H5Screate_simple(2, dims, NULL);
    hid_t dataset = H5Dcreate(loc, name, H5T_NATIVE_DOUBLE, dataspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);
    H5Dclose(dataset);
    H5Sclose(dataspace);
}

static void write_attr(hid_t loc, char *name, double value){
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t attr = H5Acreate(loc, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT);
    H5Awrite(attr, H5T_NATIVE_DOUBLE, &value);
    H5Aclose(attr);
    H5Sclose(space);
}

void setup_snapshot(hid_t file, const Params *params, const Mesh *mesh, const void *x){
    hid_t g = H5Gcreate(file, "params", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    write_attr(g, "C", params->C);
    write_attr(g, "L", params->L);
    write_attr(g, "T", params->T);
    write_attr(g, "sigma", params->sigma);
    write_attr(g, "x0", params->x0);
    write_attr(g, "CFL", params->CFL);
    write_attr(g, "p", params->p);
    write_attr(g, "np", mesh->np);
    write_attr(g, "ne", mesh->ne);
    H5Gclose(g);

    g = H5Gcreate(file, "mesh", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    write_1d(g, "xe", mesh->ne + 1, mesh->xe);
    write_1d(g, "h",  mesh->ne,     mesh->h);
    H5Gclose(g);
    write_2d(file, "x", mesh->ne, mesh->np, x);
}

void snapshot(hid_t file, const Mesh *mesh, int step, double t, const void *u, const void *u_ana){
    char gname[32];
    snprintf(gname, sizeof gname, "step_%06d", step);
    hid_t g = H5Gcreate(file, gname, H5P_DEFAULT,H5P_DEFAULT,H5P_DEFAULT);
    write_attr(g, "t", t);
    write_2d(g, "u", mesh->ne, mesh->np, u);
    write_2d(g, "u_ana", mesh->ne, mesh->np, u_ana);

    H5Gclose(g);
}

hid_t hdf_open(const char *fname){
    hid_t file = H5Fcreate(fname, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0){
        fprintf(stderr, "cannot create %s\n", fname);
        exit(1);
    }
    return file;
}

void hdf_close(hid_t file){
    H5Fclose(file);
}