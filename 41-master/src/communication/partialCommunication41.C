#include "partialCommunication41.h"

template<int N, int numblock, typename dataType1>
void partial_communicate_Dir1(lbmRD3Q41<dataType1> &lbModel,
                              gridBCC3D<N, numblock, dataType1> &myGrid,
                              int m1, int m2, int m3,
                              int myRank, procInfo3D CartersianGrid3D,
                              MPI_Request *requestF1, MPI_Status *statusF1,
                              PANINI_REAL *partial_temp1Mrec,
                              PANINI_REAL *partial_temp1Prec,
                              PANINI_REAL *partial_temp1Psend,
                              PANINI_REAL *partial_temp1Msend)
{
  partial_recvCommunicate3DFace1(myRank, CartersianGrid3D.nList, requestF1,
                                 partial_temp1Mrec, partial_temp1Prec,
                                 m1, m2, m3, CartersianGrid3D);
  partial_packMSgTo1Neb(lbModel,myGrid,
                        partial_temp1Psend, partial_temp1Msend);
  partial_sendCommunicateFace1(myRank, CartersianGrid3D.nList, requestF1+2,
                               partial_temp1Psend, partial_temp1Msend,
                               m1, m2, m3, CartersianGrid3D);
  MPI_Waitall(4, requestF1, statusF1);
  partial_recvMSgFrom1Neb(lbModel, myGrid,
                          partial_temp1Prec, partial_temp1Mrec);
}

template<int N, int numblock, typename dataType1>
void partial_communicate_Dir2(lbmRD3Q41<dataType1> &lbModel,
                              gridBCC3D<N, numblock, dataType1> &myGrid,
                              int m1, int m2, int m3,
                              int myRank, procInfo3D CartersianGrid3D,
                              MPI_Request *requestF2, MPI_Status *statusF2,
                              PANINI_REAL *partial_temp2Mrec,
                              PANINI_REAL *partial_temp2Prec,
                              PANINI_REAL *partial_temp2Psend,
                              PANINI_REAL *partial_temp2Msend)
{
  partial_recvCommunicate3DFace2(myRank, CartersianGrid3D.nList, requestF2,
                                 partial_temp2Mrec, partial_temp2Prec,
                                 m1, m2, m3, CartersianGrid3D);
  partial_packMSgTo2Neb(lbModel,myGrid,
                        partial_temp2Psend, partial_temp2Msend);
  partial_sendCommunicateFace2(myRank, CartersianGrid3D.nList, requestF2+2,
                               partial_temp2Psend, partial_temp2Msend,
                               m1, m2, m3, CartersianGrid3D);
  MPI_Waitall(4, requestF2, statusF2);
  partial_recvMSgFrom2Neb(lbModel, myGrid,
                          partial_temp2Prec, partial_temp2Mrec);
}

template<int N, int numblock, typename dataType1>
void partial_communicate_Dir3(lbmRD3Q41<dataType1> &lbModel,
                              gridBCC3D<N, numblock, dataType1> &myGrid,
                              int m1, int m2, int m3,
                              int myRank, procInfo3D CartersianGrid3D,
                              MPI_Request *requestF3, MPI_Status *statusF3,
                              PANINI_REAL *partial_temp3Mrec,
                              PANINI_REAL *partial_temp3Prec,
                              PANINI_REAL *partial_temp3Psend,
                              PANINI_REAL *partial_temp3Msend)
{
  partial_recvCommunicate3DFace3(myRank, CartersianGrid3D.nList, requestF3,
                                 partial_temp3Mrec, partial_temp3Prec,
                                 m1, m2, m3, CartersianGrid3D);
  partial_packMSgTo3Neb(lbModel,myGrid,
                        partial_temp3Psend, partial_temp3Msend);
  partial_sendCommunicateFace3(myRank, CartersianGrid3D.nList, requestF3+2,
                               partial_temp3Psend, partial_temp3Msend,
                               m1, m2, m3, CartersianGrid3D);
  MPI_Waitall(4, requestF3, statusF3);
  partial_recvMSgFrom3Neb(lbModel, myGrid,
                          partial_temp3Prec, partial_temp3Mrec);
}

template void partial_communicate_Dir1<4, 11, double>(lbmRD3Q41<double>&,
                      gridBCC3D<4, 11, double>&, int, int, int, int, procInfo3D,
                      MPI_Request*, MPI_Status*,
                      double*, double*, double*, double*);

template void partial_communicate_Dir2<4, 11, double>(lbmRD3Q41<double>&,
                      gridBCC3D<4, 11, double>&, int, int, int, int, procInfo3D,
                      MPI_Request*, MPI_Status*,
                      double*, double*, double*, double*);

template void partial_communicate_Dir3<4, 11, double>(lbmRD3Q41<double>&,
                      gridBCC3D<4, 11, double>&, int, int, int, int, procInfo3D,
                      MPI_Request*, MPI_Status*,
                      double*, double*, double*, double*);