/* Copyright (C) Praveen Kumar Kolluru <praveen@jncasr.ac.in> - All Rights Reserved
 * Unauthorized copying of this file, via any medium is strictly prohibited
 * Proprietary and confidential
 * Written by Praveen Kumar Kolluru <praveen@jncasr.ac.in>, April 2020
 */
#include<mpi.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<vector>
#include"../src/grid/latticeDescriptor.h"
#include"../src/grid/gridBCC3DBasic.h"
#include"../src/communication/procInfo3D.h"
#include"../src/lattice/D3RQ41.h"
#include"../src/communication/pack41.h"
#include"../src/communication/communication41.h"
#include"../src/communication/partial_pack41.h"
#include"../src/communication/partialCommunication41.h"
#include"../src/geometry/marker.h"
#include"../src/geometry/marker_list.h"
#include"../src/initialConditions/initialConditions.h"
#include"../src/advection//advection41.h"
#include"../src/collide/collide41.h"
#include"../src/collide/collide41_SIMD.h"
#include"../src/boundaryConditions/gridBCC3DPeriodic.h"
#include"../src/boundaryConditions/bounceback/diffuse41.h"
#include"../src/boundaryConditions/bounceback/bounceBack41_withForce.h"
#include"../src/boundaryConditions/bounceback/diffuseBounceBack41_withForce.h"
#include"../src/io/pvts.h"
#include"../src/io/restart.h"
#include"../src/utilities/noiseFunctions.h"

int main(int argc, char *argv[]) {
  int myRank, size;

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  int VECT_LENGTH = 4;
  int SOLID = 1;
  int FLUID = 2;

  std::ofstream file1;
  file1.open("massTotalFluid.txt");

  latticeInfo simParam(64,32,32,4,8,8,2,2,2);

  lbmRD3Q41<PANINI_REAL> lbModel41(1.0);
  setModelParameters(lbModel41);
  getLatticeParameter(lbModel41);

  gridBCC3D<4, 11, PANINI_REAL> gridLBM41(simParam.n1, simParam.n2, simParam.n3,
                                          simParam.nGhost1,
                                          simParam.nGhost2,
                                          simParam.nGhost3);
  gridBCC3D<1, 1, int> marker(simParam.n1, simParam.n2, simParam.n3,
                              simParam.nGhost1,
                              simParam.nGhost2,
                              simParam.nGhost3);

  int m1 = gridLBM41.n1;
  int m2 = gridLBM41.n2;
  int m3 = gridLBM41.n3;

  procInfo3D CartersianGrid3D(simParam.nP1, simParam.nP2, simParam.nP3,
                              true, true, true, true);
  CartersianGrid3D.getnList();

  int procRank = CartersianGrid3D.coordinates[2] * simParam.nP1 * simParam.nP2
      + CartersianGrid3D.coordinates[1] * simParam.nP1
      + CartersianGrid3D.coordinates[0];

  PANINI_REAL gamma = 5.0 / 3.0;
  PANINI_REAL cs2 = gamma * lbModel41.theta0;
  PANINI_REAL cs = sqrt(cs2);
  PANINI_REAL Ma = 0.05;
  PANINI_REAL refLen = 1.0;
  PANINI_REAL u_inlet = Ma * cs;
  PANINI_REAL uRef = u_inlet;
  const PANINI_REAL Re = 1000.0;
  PANINI_REAL kinVisc = uRef * refLen / Re;
  PANINI_REAL tau = kinVisc / lbModel41.theta0;
  PANINI_REAL dt = 2.0*M_PI/(simParam.n1 * simParam.nP1 );
  PANINI_REAL tauNdim = tau / dt;
  PANINI_REAL beta = 1.0 / (2.0 * tauNdim + 1.0);
  PANINI_REAL twoBeta = 2.0 * beta;
  PANINI_REAL betaTau = beta * tau;
  PANINI_REAL oneMinustwoBeta = 1.0 - twoBeta;
  PANINI_REAL f2gFactor = 2 * tau / (2 * tau + dt);
  PANINI_REAL convectionTime = (simParam.n1 * simParam.nP1) /(2.0*M_PI*u_inlet);

  PANINI_REAL bodyForceX = 0.0;
  PANINI_REAL bodyForceY = 0.0;
  PANINI_REAL bodyForceZ = 0.0;

  char restartFile[502];
  int Rcount = 0;

  if (myRank == 0) {
    std::cout << "Dimensions         : " << gridLBM41.m1 * simParam.nP1 << "x"
              << gridLBM41.m2 * simParam.nP2 << "x"
              << gridLBM41.m3 * simParam.nP3 << "\n";
    std::cout << "Dimensions         : " << gridLBM41.m1 << "*" << simParam.nP1
              << "x" << gridLBM41.m2 << "*" << simParam.nP2
              << "x" << gridLBM41.m3 << "*" << simParam.nP3
              << "\n";
    std::cout << "Re                  : " << Re << "\n";
    std::cout << "U_O                 : " << u_inlet << "\n";
    std::cout << "Ma                  : " << Ma << "\n";
    std::cout << "beta                : " << beta << "\n";
    std::cout << "dt                  : " << dt << "\n";
    std::cout << "convectionTime      : " << convectionTime << "\n";
    std::cout << "f2gFactor           : " << f2gFactor << "\n\n";
    std::cout << "visc                : " << kinVisc << "\n";
    std::cout << "body force          : " << bodyForceX << std::endl;
  }

  const int PLANE1_SIZE_PARTIAL = m2 * m3 * 30;
  const int PLANE2_SIZE_PARTIAL = m3 * m1 * 30;
  const int PLANE3_SIZE_PARTIAL = m1 * m2 * 30;
  PANINI_REAL *partial_temp1Psend = new PANINI_REAL[PLANE1_SIZE_PARTIAL];
  PANINI_REAL *partial_temp1Prec = new PANINI_REAL[PLANE1_SIZE_PARTIAL];
  PANINI_REAL *partial_temp1Msend = new PANINI_REAL[PLANE1_SIZE_PARTIAL];
  PANINI_REAL *partial_temp1Mrec = new PANINI_REAL[PLANE1_SIZE_PARTIAL];
  PANINI_REAL *partial_temp2Psend = new PANINI_REAL[PLANE2_SIZE_PARTIAL];
  PANINI_REAL *partial_temp2Prec = new PANINI_REAL[PLANE2_SIZE_PARTIAL];
  PANINI_REAL *partial_temp2Msend = new PANINI_REAL[PLANE2_SIZE_PARTIAL];
  PANINI_REAL *partial_temp2Mrec = new PANINI_REAL[PLANE2_SIZE_PARTIAL];
  PANINI_REAL *partial_temp3Psend = new PANINI_REAL[PLANE3_SIZE_PARTIAL];
  PANINI_REAL *partial_temp3Prec = new PANINI_REAL[PLANE3_SIZE_PARTIAL];
  PANINI_REAL *partial_temp3Msend = new PANINI_REAL[PLANE3_SIZE_PARTIAL];
  PANINI_REAL *partial_temp3Mrec = new PANINI_REAL[PLANE3_SIZE_PARTIAL];

  const int PLANE1_SIZE_FULL = m2 * m3 * 84;
  const int PLANE2_SIZE_FULL = m3 * m1 * 84;
  const int PLANE3_SIZE_FULL = m1 * m2 * 84;
  PANINI_REAL *temp1Psend = new PANINI_REAL[PLANE1_SIZE_FULL];
  PANINI_REAL *temp1Prec = new PANINI_REAL[PLANE1_SIZE_FULL];
  PANINI_REAL *temp1Msend = new PANINI_REAL[PLANE1_SIZE_FULL];
  PANINI_REAL *temp1Mrec = new PANINI_REAL[PLANE1_SIZE_FULL];
  PANINI_REAL *temp2Psend = new PANINI_REAL[PLANE2_SIZE_FULL];
  PANINI_REAL *temp2Prec = new PANINI_REAL[PLANE2_SIZE_FULL];
  PANINI_REAL *temp2Msend = new PANINI_REAL[PLANE2_SIZE_FULL];
  PANINI_REAL *temp2Mrec = new PANINI_REAL[PLANE2_SIZE_FULL];
  PANINI_REAL *temp3Psend = new PANINI_REAL[PLANE3_SIZE_FULL];
  PANINI_REAL *temp3Prec = new PANINI_REAL[PLANE3_SIZE_FULL];
  PANINI_REAL *temp3Msend = new PANINI_REAL[PLANE3_SIZE_FULL];
  PANINI_REAL *temp3Mrec = new PANINI_REAL[PLANE3_SIZE_FULL];

  MPI_Request requestF1[4];
  MPI_Request requestF2[4];
  MPI_Request requestF3[4];

  MPI_Status statusF1[4];
  MPI_Status statusF2[4];
  MPI_Status statusF3[4];

  PANINI_REAL ForceX(0.0), ForceY(0.0),  ForceZ(0.0);
  PANINI_REAL uXBody(0.0), uYBody(0.0),  uZBody(0.0);

  initializeMarker(marker, FLUID);
  initializeKidaParallel(lbModel41,gridLBM41,VECT_LENGTH,u_inlet,CartersianGrid3D.coordinates,simParam.nP1,simParam.nP2,simParam.nP3);

  if (myRank == 0) {
    timestamp();
  }

  communicate_Dir1(lbModel41, gridLBM41, m1, m2, m3,
                   myRank, CartersianGrid3D,
                   requestF1, statusF1,
                   temp1Mrec, temp1Prec,
                   temp1Psend, temp1Msend);

  communicate_Dir2(lbModel41, gridLBM41, m1, m2, m3,
                   myRank, CartersianGrid3D,
                   requestF2, statusF2,
                   temp2Mrec, temp2Prec,
                   temp2Psend, temp2Msend);

  communicate_Dir3(lbModel41, gridLBM41, m1, m2, m3,
                   myRank, CartersianGrid3D,
                   requestF3, statusF3,
                   temp3Mrec, temp3Prec,
                   temp3Psend, temp3Msend);

  globalMassTotalFluid(lbModel41, gridLBM41, marker, VECT_LENGTH,
                       SOLID, FLUID, 0, file1, size, myRank);

  int simulation_time = int(10.0 * convectionTime);
  int restart_timeint = (int)(10 * convectionTime);
  int count_r(0);

  PANINI_REAL rhoSum(0.0), thetasum(0.0), internalEnergy(0.0),
  kineticEnergy(0.0), totalEnergy(0.0), enstrophySum(0.0), enstrophyMax(0.0),
  sum_EnstrophyMax(0.0), sum_rho(0.0), sum_theta(0.0), sum_KE(0.0),
  sum_IE(0.0), sum_TE(0.0), sum_Enstrophy(0.0);

  printEnstrophy(lbModel41, gridLBM41, VECT_LENGTH, u_inlet, dt, beta,
                 0, convectionTime, size, myRank, rhoSum, thetasum,
                 kineticEnergy, internalEnergy, totalEnergy, enstrophySum,
                 enstrophyMax);


  MPI_Reduce(&rhoSum, &sum_rho, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&thetasum, &sum_theta, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&kineticEnergy, &sum_KE, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&internalEnergy, &sum_IE, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&totalEnergy, &sum_TE, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
  MPI_Reduce(&enstrophySum, &sum_Enstrophy, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

  int space(16);

  if(myRank==0)
  {
   timestamp();
   std::cout << "0" <<
   std::setw(space) << sum_rho/size << std::setw(space) << sum_theta/size <<
   std::setw(space) << sum_KE/size <<  std::setw(space) << sum_IE/size <<
   std::setw(space) << sum_TE/size <<  std::setw(space) << sum_Enstrophy/size <<
   std::setw(space) << sum_EnstrophyMax << std::endl;
  }

  for (int step = 1; step <= simulation_time; step++) {
//    collideWithForceSIMD(lbModel41, gridLBM41, VECT_LENGTH,
//                         twoBeta, tau,
//                         bodyForceX, bodyForceY, bodyForceZ, dt);

//     collideWithForceEntropic(lbModel41, gridLBM41, VECT_LENGTH, beta, tau,
//                              bodyForceX, bodyForceY, bodyForceZ, step,
//                              procRank,dt);

    collideWithForceEntropicSIMD(lbModel41, gridLBM41, VECT_LENGTH, beta,
                                 betaTau, bodyForceX, bodyForceY, bodyForceZ,
                                 dt, step, procRank);


    partial_communicate_Dir1(lbModel41, gridLBM41, m1, m2, m3,
                             myRank, CartersianGrid3D,
                             requestF1, statusF1,
                             partial_temp1Mrec, partial_temp1Prec,
                             partial_temp1Psend, partial_temp1Msend);

    partial_communicate_Dir2(lbModel41, gridLBM41, m1, m2, m3,
                             myRank, CartersianGrid3D,
                             requestF2, statusF2,
                             partial_temp2Mrec, partial_temp2Prec,
                             partial_temp2Psend, partial_temp2Msend);

    partial_communicate_Dir3(lbModel41, gridLBM41, m1, m2, m3,
                             myRank, CartersianGrid3D,
                             requestF3, statusF3,
                             partial_temp3Mrec, partial_temp3Prec,
                             partial_temp3Psend, partial_temp3Msend);

    advection(lbModel41, gridLBM41);

    if (step % 100 == 0) {
      if (myRank == 0) {
       timestamp();
      }
      globalMassTotalFluid(lbModel41, gridLBM41, marker,
                           VECT_LENGTH, SOLID, FLUID, step,
                           file1, size, myRank);
    }

    if(step%100==0) {
      int len; char name[MPI_MAX_PROCESSOR_NAME];     
      MPI_Get_processor_name(name, &len);
//       printf("Running %d  %s\n", myRank, name);

      rhoSum = 0.0;
      thetasum = 0.0;
      internalEnergy = 0.0;
      kineticEnergy = 0.0;
      totalEnergy=0.0;
      enstrophySum = 0.0;
      enstrophyMax = 0.0;
      sum_EnstrophyMax = 0.0;

      printEnstrophy(lbModel41, gridLBM41, VECT_LENGTH, u_inlet, dt, beta,
                     step, convectionTime, size, myRank, rhoSum, thetasum,
                     kineticEnergy, internalEnergy, totalEnergy, enstrophySum,
                     enstrophyMax);

      MPI_Reduce(&rhoSum, &sum_rho, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
      MPI_Reduce(&thetasum, &sum_theta, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
      MPI_Reduce(&kineticEnergy, &sum_KE, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
      MPI_Reduce(&internalEnergy, &sum_IE, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
      MPI_Reduce(&totalEnergy, &sum_TE, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
      MPI_Reduce(&enstrophySum, &sum_Enstrophy, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

      int space(16);

      if(myRank==0){
        timestamp();
        std::cout << step/convectionTime <<
        std::setw(space) << sum_rho/size <<
        std::setw(space) << sum_theta/size <<
        std::setw(space) << sum_KE/size <<
        std::setw(space) << sum_IE/size <<
        std::setw(space) << sum_TE/size <<
        std::setw(space) << sum_Enstrophy/size <<
        std::setw(space) << sum_EnstrophyMax << std::endl;
      }
    }

    if ((step % (int) (0.25 * convectionTime) == 0)) {

      communicate_Dir1(lbModel41, gridLBM41, m1, m2, m3,
                       myRank, CartersianGrid3D,
                       requestF1, statusF1,
                       temp1Mrec, temp1Prec,
                       temp1Psend, temp1Msend);

      communicate_Dir2(lbModel41, gridLBM41, m1, m2, m3,
                       myRank, CartersianGrid3D,
                       requestF2, statusF2,
                       temp2Mrec, temp2Prec,
                       temp2Psend, temp2Msend);

      communicate_Dir3(lbModel41, gridLBM41, m1, m2, m3,
                       myRank, CartersianGrid3D,
                       requestF3, statusF3,
                       temp3Mrec, temp3Prec,
                       temp3Psend, temp3Msend);

      dumpResultsNodeToPVTI(lbModel41, marker, gridLBM41,
                            CartersianGrid3D, procRank,
                            simParam.n1, simParam.n2, simParam.n3,
                            simParam.nP1, simParam.nP2, simParam.nP3,
                            step, bodyForceX, bodyForceY, bodyForceZ);
      if (myRank == 0) {
        writeResultsNodeMasterPVTI(simParam.n1, simParam.n2, simParam.n3,
                                   simParam.nP1, simParam.nP2, simParam.nP3,
                                   step);
      }
    }

  }

  if (myRank == 0)
    std::cout << "Executed" << std::endl;

  MPI_Finalize();
}
