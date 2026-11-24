#ifndef _MARKER_H_
#define _MARKER_H_

#include<mpi.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include"../communication/procInfo3D.h"
#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../etc/simdHelper.h"

void initializeMarker(gridBCC3D<1, 1, int> &marker, PANINI_INT FLUID);
void markSphereIntParallel(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, double XCENTER,double YCENTER, double ZCENTER, double RADIUS, int *coord);
void markPipe(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, double XCENTER,double YCENTER, double ZCENTER, double RADIUS, int *coord);
void markTopAndBottomWalls(gridBCC3D<1, 1, int> &marker, PANINI_INT FLUID, PANINI_INT SOLID, int *coord,int nP1,int nP2,int nP3);
#endif
