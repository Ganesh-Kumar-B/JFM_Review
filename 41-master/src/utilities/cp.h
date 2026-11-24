#ifndef _CP_H_
#define _CP_H_

#include<mpi.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../etc/simdHelper.h"
#include"../equilibrium/equilibrium41.h"
#include"../boundaryConditions/boundaryCondition.h"
#include"../geometry/marker_list.h"
#include"../io/pvts.h"



template <int N,int numblock, typename dataType1>
void getCp(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker, int FLUID, int SOLID, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius,double dr,dataType1 P0);

template <int N,int numblock, typename dataType1>
void getCpNormal(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker, int FLUID, int SOLID, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius,double dr,dataType1 P0);

template <int N,int numblock, typename dataType1>
  void getCp_3pt(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker, int FLUID, int SOLID, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius);

template <int N,int numblock, typename dataType1>
  void printCPsphere(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker, int FLUID, int SOLID, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius,double dr);

template <int N,int numblock, typename dataType1>
void getInletPressure(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int *coord, dataType1 &P0);

template <int N,int numblock, typename dataType1>
void getCp_markerList(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius,double dr,dataType1 P0);


#endif
