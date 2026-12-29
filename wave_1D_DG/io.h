#ifndef IO_H
#define IO_H
#include<hdf5.h>
#include"params.h"
#include"mesh.h"

void setup_snapshot(hid_t file, const Params *params, const Mesh *mesh, const void *x);
void snapshot(hid_t file, const Mesh *mesh, int step, double t, const void *u, const void *u_ana);
hid_t hdf_open(const char *fname);
void hdf_close(hid_t file);

#endif