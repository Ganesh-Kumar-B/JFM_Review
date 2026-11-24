#ifndef _INLETOUTLET_H_
#define _INLETOUTLET_H_

#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<mpi.h>
#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../etc/simdHelper.h"
#include"../equilibrium/equilibrium41.h"
#include"../boundaryConditions/boundaryCondition.h"

template <int N,int numblock, typename dataType1>
void X1BeginInlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid, dataType1 u_inlet, dataType1 cs,int step,int VECT_LENGTH,dataType1  *rho,dataType1 *uX,dataType1 *uY,dataType1 *uZ,dataType1 *theta,dataType1 *Pxx,dataType1 *Pyy,dataType1 *Pzz,dataType1 *Pxy,dataType1 *Pyz,dataType1 *Pzx,
dataType1  *rhoI,dataType1 *uXI,dataType1 *uYI,dataType1 *uZI,dataType1 *thetaI,dataType1 *PxxI,dataType1 *PyyI,dataType1 *PzzI,dataType1 *PxyI,dataType1 *PyzI,dataType1 *PzxI,dataType1 *grad)  ; 

template <int N,int numblock, typename dataType1>
void X1EndOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,dataType1  *rho,dataType1 *uX,dataType1 *uY,dataType1 *uZ,dataType1 *theta,dataType1 *Pxx,dataType1 *Pyy,dataType1 *Pzz,dataType1 *Pxy,dataType1 *Pyz,dataType1 *Pzx,dataType1 *grad)  ;


  template <int N,int numblock, typename dataType1>
  void X2BeginOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH);

  template <int N,int numblock, typename dataType1>
  void X2EndOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH);

  template <int N,int numblock, typename dataType1>
  void X3BeginOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH);

  template <int N,int numblock, typename dataType1>
  void X3EndOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH);

  #endif
