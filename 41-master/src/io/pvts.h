#ifndef _PVTS_H
#define _PVTS_H

#include<mpi.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<vector>
#include <sys/stat.h>
#include <sys/types.h>

#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../etc/simdHelper.h"
#include"../equilibrium/equilibrium41.h"
#include"../boundaryConditions/boundaryCondition.h"
#include"../communication/procInfo3D.h"
#include"../geometry/marker_list.h"

template<typename dataType1>
void getHydroMomentSinglePoint(lbmRD3Q41<dataType1> &lbModel, dataType1 &rho, dataType1 &uX, dataType1 &uY, dataType1 &uZ, dataType1 &theta);

template <int N,int numblock, typename dataType1>
void dumpResultsNodeToPVTI(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<1, 1, int> &marker, gridBCC3D<N, numblock, dataType1> &myGrid,procInfo3D  CartersianGrid3D,int myRank,int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter,dataType1 F1, dataType1 F2, dataType1 F3, const std::string &folderName);

template <int N,int numblock, typename dataType1>
void dumpResultsCellToPVTI(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<1, 1, int> &marker, gridBCC3D<N, numblock, dataType1> &myGrid,procInfo3D  CartersianGrid3D,int myRank,int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter,dataType1 F1, dataType1 F2, dataType1 F3);

void writeResultsNodeMasterPVTI(int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter, const std::string &folderName);

void writeResultsCellMasterPVTI(int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter);

template <typename dataType1>
void dumpMarkerNodeToPVTI(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<1, 1, int> &marker,procInfo3D  CartersianGrid3D,int myRank,int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter);

void writeResultsNodeMarkerPVTI(int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter);

template<typename dataType1>
  void getHydroMomentSinglePointWithForce(lbmRD3Q41<dataType1> &lbModel, dataType1 &rho, dataType1 &uX, dataType1 &uY, dataType1 &uZ, dataType1 &theta,dataType1 F1, dataType1 F2, dataType1 F3 );
  
template <int N,int numblock, typename dataType1>
void dumpMarkerListNodeToPVTI(lbmRD3Q41<dataType1> &lbModel,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, gridBCC3D<N, numblock, dataType1> &myGrid,procInfo3D  CartersianGrid3D,int myRank,int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter);

template <int N,int numblock, typename dataType1>
void averageVelocity(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step,int size,int myRank,dataType1 F1,dataType1 F2,dataType1 F3,dataType1 uRef,dataType1 &averageVelocity1);

template <int N,int numblock, typename dataType1>
void planarVelocity(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step,int size,int myRank,dataType1 F1,dataType1 F2,dataType1 F3,dataType1 uRef,dataType1 &averageVelocity1, int *coord, int nP2);


#endif
