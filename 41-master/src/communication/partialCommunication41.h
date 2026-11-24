//
// Created by praveen on 02/06/20.
//
#ifndef _PARTIAL_COMMUNICATION41_H_
#define _PARTIAL_COMMUNICATION41_H_

#include<stdio.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<mpi.h>
#include"../../src/grid/gridBCC3DBasic.h"
#include"../../src/etc/paniniAliases.h"
#include"../../src/lattice/D3RQ41.h"
#include"../../src/etc/simdHelper.h"
#include"../../src/communication/ioStreamGrid.h"
#include"../../src/communication/partial_send_recv_41.h"
#include"../../src/communication/partial_pack41.h"

template<int N, int numblock, typename dataType1>
void partial_communicate_Dir1(lbmRD3Q41<dataType1> &lbModel,
                              gridBCC3D<N, numblock, dataType1> &myGrid,
                              int m1, int m2, int m3,
                              int myRank, procInfo3D CartersianGrid3D,
                              MPI_Request *requestF1, MPI_Status *statusF1,
                              PANINI_REAL *partial_temp1Mrec,
                              PANINI_REAL *partial_temp1Prec,
                              PANINI_REAL *partial_temp1Psend,
                              PANINI_REAL *partial_temp1Msend);

template<int N, int numblock, typename dataType1>
void partial_communicate_Dir2(lbmRD3Q41<dataType1> &lbModel,
                              gridBCC3D<N, numblock, dataType1> &myGrid,
                              int m1, int m2, int m3,
                              int myRank, procInfo3D CartersianGrid3D,
                              MPI_Request *requestF2, MPI_Status *statusF2,
                              PANINI_REAL *partial_temp2Mrec,
                              PANINI_REAL *partial_temp2Prec,
                              PANINI_REAL *partial_temp2Psend,
                              PANINI_REAL *partial_temp2Msend);

template<int N, int numblock, typename dataType1>
void partial_communicate_Dir3(lbmRD3Q41<dataType1> &lbModel,
                              gridBCC3D<N, numblock, dataType1> &myGrid,
                              int m1, int m2, int m3,
                              int myRank, procInfo3D CartersianGrid3D,
                              MPI_Request *requestF3, MPI_Status *statusF3,
                              PANINI_REAL *partial_temp3Mrec,
                              PANINI_REAL *partial_temp3Prec,
                              PANINI_REAL *partial_temp3Psend,
                              PANINI_REAL *partial_temp3Msend);

#endif
