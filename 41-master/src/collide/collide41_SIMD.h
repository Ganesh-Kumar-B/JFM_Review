#ifndef _COLLIDE41_SIMD_H_
#define _COLLIDE41_SIMD_H_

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
#include"./collide41_helper.h"



template <int N,int numblock, typename dataType1>
void collide(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,dataType1 twoBeta,dataType1 oneMinustwoBeta);

template <typename dataType1,int numblock>
void getfTempFSIMD(lbmRD3Q41<dataType1> &lbModel, dataType1 *rho, dataType1 F1, dataType1 F2, dataType1 F3);

template <int N,int numblock, typename dataType1>
void collideWithForceSIMD(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH, dataType1 twoBeta, dataType1 tau , dataType1 F1, dataType1 F2, dataType1 F3, dataType1 dt);

template<int N, int numblock, typename dataType1>
void get_xi_SIMD_Node(lbmRD3Q41<dataType1> &lbModel,
                      gridBCC3D<N, numblock, dataType1> &myGrid,
                      int i1, int i2, int i3,
                      int VECT_LENGTH,
                      dataType1 x_SIMD_i[][4]);

template<int N, int numblock, typename dataType1>
void get_xi_SIMD_Cell(lbmRD3Q41<dataType1> &lbModel,
                      gridBCC3D<N, numblock, dataType1> &myGrid,
                      int VECT_LENGTH,
                      int i1, int i2, int i3,
                      dataType1 x_SIMD_i[][4]);

template <int N,int numblock, typename dataType1>
void collideWithForceEntropicSIMD(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH, dataType1 twoBeta, dataType1 tau , dataType1 F1, dataType1 F2, dataType1 F3,dataType1 dt,int step,int procRank);

#endif
