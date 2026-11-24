#ifndef _BOUNDARYCONDITION_H_
#define _BOUNDARYCONDITION_H_

#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<mpi.h>
#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../etc/simdHelper.h"

    template <int N,int numblock, typename dataType1>
    void copyToNodeSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3,int point);

    template <int N,int numblock, typename dataType1>
    void copyToCellSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3,int point);
 
    template <int N,int numblock, typename dataType1>
    void copyFromNodeSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3,int point);

    template <int N,int numblock, typename dataType1>
    void copyFromCellSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3,int point);

    template <int N,int numblock, typename dataType1>
    void topWall(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid);

    template <int N,int numblock, typename dataType1>
    void bottomWall(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid);

    template<typename dataType1>
    void getGradThermalSinglePoint(lbmRD3Q41<dataType1> &lbModel , dataType1 rho, dataType1 uX, dataType1 uY, dataType1 uZ, dataType1 theta, dataType1 pXX, dataType1 pYY, dataType1 pZZ, dataType1 pXY, dataType1 pYZ, dataType1 pZX ,dataType1 *grad);

    template <int N,int numblock, typename dataType1>
    void copyFromArrayToNode(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3);

    template <int N,int numblock, typename dataType1>
    void copyFromArrayToCell(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3);


 
    
#endif
