#ifndef _BOUNCEBACK_LIST_H_
#define _BOUNCEBACK_LIST_H_

#include<mpi.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<vector>
#include"../../../src/communication/procInfo3D.h"
#include"../../../src/grid/gridBCC3DBasic.h"
#include"../../../src/etc/paniniAliases.h"
#include"../../../src/lattice/D3RQ41.h"
#include"../../../src/etc/simdHelper.h"
#include"../../../src/geometry/marker_list.h"
#include"../../../src/boundaryConditions/bounceback/diffuseBounceBack41_withForce.h"

template <int N,int numblock, typename dataType1>
inline void copyFromNodeToMarker(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &nodeMarker,int i1,int i2,int i3,int k);

template <int N,int numblock, typename dataType1>
inline void copyFromCellToMarker(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &cellMarker,int i1,int i2,int i3,int k);

template <int N,int numblock, typename dataType1>
void prepareForBounceBack(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker);

template <int N,int numblock, typename dataType1>
void forceFromLists(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,dataType1 &forceX,dataType1 &forceY, dataType1 &forceZ);

template <typename dataType1>
void getFEqSinglePointStationaryIsothermal(lbmRD3Q41<dataType1> &lbModel,dataType1 rho);

template <int N,int numblock, typename dataType1>
void diffuseBounceBack(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker);

template <int N,int numblock, typename dataType1>
void classicalDiffuse(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,int procRank,int step);

template <int N,int numblock, typename dataType1>
void swapMag2Populations(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &diffuseListNode, std::vector< markerList<N,numblock,dataType1> > &diffuseListCell);

template <int N,int numblock, typename dataType1>
void classicalDiffuseWallPerspective(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker);

#endif
