#ifndef _INITIALCONDITIONS_H_
#define _INITIALCONDITIONS_H_

/** @file */

#include<mpi.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>

#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../etc/simdHelper.h"
#include"../communication/procInfo3D.h"
#include"../equilibrium/equilibrium41.h"

      template <int N,int numblock, typename dataType1>
  void initialConditions(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,dataType1 u_inlet,int FLUID,int nP2, int *coord);
  
//   template <int N,int numblock, typename dataType1>
//   void initialConditions(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,dataType1 u_inlet,int FLUID,dataType1  *rho,dataType1 *uX,dataType1 *uY,dataType1 *uZ,dataType1 *theta);
  
  template <int N,int numblock, typename dataType1>
  void initializeVortexRing(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,dataType1 u_inlet,dataType1 gamma0, dataType1 sigma0, dataType1 vortexRadius, dataType1 distanceBetweenRingsByR0, int *coord,int nP1,int nP2,int nP3);


  template <int N,int numblock, typename dataType1>
  void initializeVortexRingWithPerturbation(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,
                                            dataType1 u_inlet,dataType1 gamma0, dataType1 sigma0,dataType1 vortexCoreRatio, dataType1 vortexRadius, dataType1 distanceBetweenRingsByR0, dataType1 perturbationAmplitude, dataType1 perturbationWaveNumber , dataType1 axialDistance,
                                            int *coord,int nP1,int nP2,int nP3);



#endif
