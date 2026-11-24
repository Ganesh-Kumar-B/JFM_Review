#include "communication41.h"

template<int N, int numblock, typename dataType1>
void communicate_Dir1(lbmRD3Q41<dataType1> &lbModel,
                      gridBCC3D<N, numblock, dataType1> &myGrid,
                      int m1, int m2, int m3,
                      int myRank, procInfo3D CartersianGrid3D,
                      MPI_Request *requestF1, MPI_Status *statusF1,
                      PANINI_REAL *temp1Mrec,
                      PANINI_REAL *temp1Prec,
                      PANINI_REAL *temp1Psend,
                      PANINI_REAL *temp1Msend)
                      
{
  recvCommunicate3DFace1(myRank, CartersianGrid3D.nList, requestF1,
                                 temp1Mrec, temp1Prec,
                                 m1, m2, m3, CartersianGrid3D);
  packMSgTo1Neb(lbModel,myGrid,
                        temp1Psend, temp1Msend);
  sendCommunicateFace1(myRank, CartersianGrid3D.nList, requestF1+2,
                               temp1Psend, temp1Msend,
                               m1, m2, m3, CartersianGrid3D);
  MPI_Waitall(4, requestF1, statusF1);
  recvMSgFrom1Neb(lbModel, myGrid,
                          temp1Prec, temp1Mrec);
}

template<int N, int numblock, typename dataType1>
void communicate_Dir2(lbmRD3Q41<dataType1> &lbModel,
                      gridBCC3D<N, numblock, dataType1> &myGrid,
                      int m1, int m2, int m3,
                      int myRank, procInfo3D CartersianGrid3D,
                      MPI_Request *requestF2, MPI_Status *statusF2,
                      PANINI_REAL *temp2Mrec,
                      PANINI_REAL *temp2Prec,
                      PANINI_REAL *temp2Psend,
                      PANINI_REAL *temp2Msend)
{
  recvCommunicate3DFace2(myRank, CartersianGrid3D.nList, requestF2,
                                 temp2Mrec, temp2Prec,
                                 m1, m2, m3, CartersianGrid3D);
  packMSgTo2Neb(lbModel,myGrid, temp2Psend, temp2Msend);
  sendCommunicateFace2(myRank, CartersianGrid3D.nList, requestF2+2,
                               temp2Psend, temp2Msend,
                               m1, m2, m3, CartersianGrid3D);
  MPI_Waitall(4, requestF2, statusF2);
  recvMSgFrom2Neb(lbModel, myGrid, temp2Prec, temp2Mrec);
}

template<int N, int numblock, typename dataType1>
void communicate_Dir3(lbmRD3Q41<dataType1> &lbModel,
                      gridBCC3D<N, numblock, dataType1> &myGrid,
                      int m1, int m2, int m3,
                      int myRank, procInfo3D CartersianGrid3D,
                      MPI_Request *requestF3, MPI_Status *statusF3,
                      PANINI_REAL *temp3Mrec,
                      PANINI_REAL *temp3Prec,
                      PANINI_REAL *temp3Psend,
                      PANINI_REAL *temp3Msend)
{
  recvCommunicate3DFace3(myRank, CartersianGrid3D.nList, requestF3,
                                 temp3Mrec, temp3Prec,
                                 m1, m2, m3, CartersianGrid3D);
  packMSgTo3Neb(lbModel,myGrid, temp3Psend, temp3Msend);
  sendCommunicateFace3(myRank, CartersianGrid3D.nList, requestF3+2,
                               temp3Psend, temp3Msend,
                               m1, m2, m3, CartersianGrid3D);
  MPI_Waitall(4, requestF3, statusF3);
  recvMSgFrom3Neb(lbModel, myGrid, temp3Prec, temp3Mrec);
}

template void communicate_Dir1<4, 11, double>(lbmRD3Q41<double>&,
                      gridBCC3D<4, 11, double>&, int, int, int, int, procInfo3D,
                      MPI_Request*, MPI_Status*,
                      double*, double*, double*, double*);

template void communicate_Dir2<4, 11, double>(lbmRD3Q41<double>&,
                      gridBCC3D<4, 11, double>&, int, int, int, int, procInfo3D,
                      MPI_Request*, MPI_Status*,
                      double*, double*, double*, double*);

template void communicate_Dir3<4, 11, double>(lbmRD3Q41<double>&,
                      gridBCC3D<4, 11, double>&, int, int, int, int, procInfo3D,
                      MPI_Request*, MPI_Status*,
                      double*, double*, double*, double*);