#ifndef _SEND_RECV_41_H_
#define _SEND_RECV_41_H_

#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<mpi.h>
#include"../../src/grid/gridBCC3DBasic.h"
#include"../../src/etc/paniniAliases.h"
#include"../../src/lattice/D3RQ41.h"
#include"../../src/etc/simdHelper.h"
#include"../../src/communication/procInfo3D.h"

void recvCommunicate3DFace1(int myRank,
                            int *myneighbours,
                            MPI_Request *request,
                            PANINI_REAL *tmpDataReceive1M,
                            PANINI_REAL *tmpDataReceive1P,
                            int m1,
                            int m2,
                            int m3,
                            procInfo3D CartersianGrid3D);

void sendCommunicateFace1(int myRank,
                          int *myneighbours,
                          MPI_Request *request,
                          PANINI_REAL *tmpDataSend1P,
                          PANINI_REAL *tmpDataSend1M,
                          int m1,
                          int m2,
                          int m3,
                          procInfo3D CartersianGrid3D);

void recvCommunicate3DFace2(int myRank,
                            int *myneighbours,
                            MPI_Request *request,
                            PANINI_REAL *tmpDataReceive2M,
                            PANINI_REAL *tmpDataReceive2P,
                            int m1,
                            int m2,
                            int m3,
                            procInfo3D CartersianGrid3D);

void sendCommunicateFace2(int myRank,
                          int *myneighbours,
                          MPI_Request *request,
                          PANINI_REAL *tmpDataSend2P,
                          PANINI_REAL *tmpDataSend2M,
                          int m1,
                          int m2,
                          int m3,
                          procInfo3D CartersianGrid3D);

void recvCommunicate3DFace3(int myRank,
                            int *myneighbours,
                            MPI_Request *request,
                            PANINI_REAL *tmpDataReceive3M,
                            PANINI_REAL *tmpDataReceive3P,
                            int m1,
                            int m2,
                            int m3,
                            procInfo3D CartersianGrid3D);

void sendCommunicateFace3(int myRank,
                          int *myneighbours,
                          MPI_Request *request,
                          PANINI_REAL *tmpDataSend3P,
                          PANINI_REAL *tmpDataSend3M,
                          int m1,
                          int m2,
                          int m3,
                          procInfo3D CartersianGrid3D);

#endif
