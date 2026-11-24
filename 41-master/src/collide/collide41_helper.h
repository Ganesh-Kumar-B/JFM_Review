#ifndef _COLLIDE41_HELPER_H_
#define _COLLIDE41_HELPER_H_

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


void timestamp ( void );

template <typename dataType1>
void getMomentsWithForce(lbmRD3Q41<dataType1> &lbModel,dataType1 *f, double F1, double F2, double F3);

template <typename dataType1>
void copyFrom4To41Array(lbmRD3Q41<dataType1> &lbModel,double feq[][41]);

template <int N,int numblock, typename dataType1>
void copyFromNodeTo4Pt41Array(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3, dataType1 feq[][4]);

template <int N,int numblock, typename dataType1>
void copyFromCellTo4Pt41Array(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3, dataType1 feq[][4]);

template <int N,int numblock, typename dataType1>
void copyFromNodeToArray(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3);

template <int N,int numblock, typename dataType1>
void copyFromCellToArray(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3);

template <typename dataType1>
void copyFeqToArray(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad,int index);

template<typename dataType1>
void calculateAlpha(lbmRD3Q41<dataType1> &lbModel,dataType1* x_i,dataType1* f_i,dataType1 beta,int index,dataType1& alpha);

template<typename dataType1>
void calculateAlphaSIMD(lbmRD3Q41<dataType1> &lbModel,
                        dataType1 x_i[][4],
                        dataType1 f_i[][4],
                        dataType1 beta,
                        dataType1* alpha);
#endif

