#ifndef _DIFFUSE_H_
#define _DIFFUSE_H_

#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<mpi.h>

#include"../../../src/equilibrium/equilibrium41.h"
#include"../../../src/boundaryConditions/boundaryCondition.h"
#include"../../../src/communication/procInfo3D.h"
#include"../../../src/grid/gridBCC3DBasic.h"
#include"../../../src/etc/paniniAliases.h"
#include"../../../src/lattice/D3RQ41.h"
#include"../../../src/etc/simdHelper.h"


template <int N,int numblock, typename dataType1>
void prepareDiffuseTopWall(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid);

template<typename dataType1>
void getTopWallFlux(lbmRD3Q41<dataType1> &lbModel,
                    int VECT_LENGTH,
                    dataType1 tempTop,
                    double uRef,
                    dataType1 &wallFluxEq_node,
                    dataType1 &wallFluxEq_node_2,
                    dataType1 &wallFluxEq_cell,
                    dataType1 &wallFluxEq_cell_2);

template<int N, int numblock, typename dataType1>
void correctDiffuseF0massManipTopWall(lbmRD3Q41<dataType1> &lbModel,
                                      gridBCC3D<N, numblock, dataType1> &myGrid,
                                      int VECT_LENGTH,
                                      dataType1 wallFluxEq_node,
                                      dataType1 wallFluxEq_node_2,
                                      dataType1 wallFluxEq_cell,
                                      dataType1 wallFluxEq_cell_2);

template <int N,int numblock, typename dataType1>
void prepareDiffuseBottomWall(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid)   ;

template<typename dataType1>
void getBottomWallFlux(lbmRD3Q41<dataType1> &lbModel,
                       int VECT_LENGTH,
                       dataType1 tempBottom,
                       double uRef,
                       dataType1 &wallFluxEq_node,
                       dataType1 &wallFluxEq_node_2,
                       dataType1 &wallFluxEq_cell,
                       dataType1 &wallFluxEq_cell_2);

template<int N, int numblock, typename dataType1>
void correctDiffuseF0massManipBottomWall(lbmRD3Q41<dataType1> &lbModel,
                                         gridBCC3D<N, numblock, dataType1>
                                         &myGrid,
                                         int VECT_LENGTH,
                                         dataType1 wallFluxEq_node,
                                         dataType1 wallFluxEq_node_2,
                                         dataType1 wallFluxEq_cell,
                                         dataType1 wallFluxEq_cell_2);

template<typename dataType1>
void getHydroMomentSinglePoint(lbmRD3Q41<dataType1> &lbModel, dataType1 &rho, dataType1 &uX, dataType1 &uY, dataType1 &uZ, dataType1 &theta);
 
 
template <int N,int numblock, typename dataType1>
void getTempProfile(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int step, double visc, double delT,  int myRank,  double time);

template <int N,int numblock, typename dataType1>
void globalMass(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int step, int myRank);



#endif
