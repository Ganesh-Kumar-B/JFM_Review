#ifndef _COLLIDE41_H_
#define _COLLIDE41_H_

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



void timestamp ( void );

template <int N,int numblock, typename dataType1>
void collideWithForce(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH, dataType1 twoBeta, dataType1 tau , dataType1 F1, dataType1 F2, dataType1 F3, dataType1 dt);

template <int N,int numblock, typename dataType1>
void collideWithForceEntropic(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH, dataType1 beta, dataType1 tau , dataType1 F1, dataType1 F2, dataType1 F3,int step,int procRank, dataType1 dt);

#endif
