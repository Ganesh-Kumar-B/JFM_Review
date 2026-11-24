#ifndef _EQUILIBRIUM41_H_
#define _EQUILIBRIUM41_H_

#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<mpi.h>
#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../etc/simdHelper.h"

template<typename dataType1>
void getFEq(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta);

template<typename dataType1>
void getFEqSIMD(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta);

template<typename dataType1>
void getFEqSIMD4Pt41Array(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta,dataType1 feq[][41]);
#endif
