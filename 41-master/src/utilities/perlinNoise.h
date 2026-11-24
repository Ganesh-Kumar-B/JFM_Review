#ifndef _PERLINNOISE_H_
#define _PERLINNOISE_H_

#include<time.h>
#include<mpi.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../communication/procInfo3D.h"


double noise3(double x1, double x2, double x3);
static void normalize3(double v[3]);
static void init(void);


#endif
