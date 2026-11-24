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
  std::ofstream file5;
  file5.open("force.txt");
  std::ofstream file4;
  file4.open("velocityAtCenter.txt");
  std::ofstream planeFile;
  planeFile.open("planarAverage.txt");

  latticeInfo simParam(28,12,18,6,4,8, 2, 2, 2);
  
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
  gridBCC3D<1,1 ,PANINI_REAL > rhoGrid(simParam.n1,simParam.n2,simParam.n3,
                                       simParam.nGhost1,simParam.nGhost2,
                                       simParam.nGhost3);
  

  std::vector<markerList<4, 11, double> > nodeMarker;
  std::vector<markerList<4, 11, double> > cellMarker;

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
  PANINI_REAL channelHeight = (simParam.nP2 * simParam.n2);
  PANINI_REAL refLen = channelHeight * 0.5;
  PANINI_REAL u_inlet = Ma * cs;
  PANINI_REAL uRef = u_inlet;
  const PANINI_REAL Re = 3300.0;
  PANINI_REAL kinVisc = uRef * refLen / Re;
  PANINI_REAL tau = kinVisc / lbModel41.theta0;
  PANINI_REAL dt = 1.0;
  PANINI_REAL tauNdim = tau / dt;
  PANINI_REAL beta = 1.0 / (2.0 * tauNdim + 1.0);
  PANINI_REAL twoBeta = 2.0 * beta;
  PANINI_REAL betaTau = beta * tau;
  PANINI_REAL oneMinustwoBeta = 1.0 - twoBeta;
  PANINI_REAL f2gFactor = 2 * tau / (2 * tau + dt);
  PANINI_REAL convectionTime = (simParam.n1 * simParam.nP1) / (u_inlet);
  PANINI_REAL bodyConvectionTime = refLen / u_inlet;

  PANINI_REAL ReTau = 180.0;
  PANINI_REAL bodyForceX =
      ReTau * ReTau * kinVisc * kinVisc / (refLen * refLen * refLen);
  PANINI_REAL bodyForceY = 0.0;
  PANINI_REAL bodyForceZ = 0.0;

  PANINI_REAL imposedForce = bodyForceX;
  PANINI_REAL uAvg = uRef;
  PANINI_REAL uTau = kinVisc * ReTau / refLen;

  int centerX = (int) (0.5 * simParam.n1 * simParam.nP1) + gridLBM41.nB1;
  int centerY = (int) (0.5 * simParam.n2 * simParam.nP2) + gridLBM41.nB2;
  int centerZ = (int) (0.5 * simParam.n3 * simParam.nP3) + gridLBM41.nB3;

//   int restart_timeint = (int)(100.0*convectionTime);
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
    std::cout << "convectionTime Body : " << bodyConvectionTime << "\n";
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
  markTopAndBottomWalls(marker,FLUID,SOLID,CartersianGrid3D.coordinates,simParam.nP1,simParam.nP2,simParam.nP3);
//   markTopAndBottomWalls(gridBCC3D<1, 1, int> &marker, PANINI_INT FLUID, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord,int nP1,int nP2,int nP3)
  
  initialConditions(lbModel41, gridLBM41, marker, VECT_LENGTH,
                    u_inlet * 0.99, FLUID, simParam.nP2,
                    CartersianGrid3D.coordinates);

  PANINI_REAL top_wall_flux_node(0.0), top_wall_flux_node_2(0.0);
  PANINI_REAL top_wall_flux_cell(0.0), top_wall_flux_cell_2(0.0);
  getTopWallFlux(lbModel41, VECT_LENGTH, lbModel41.theta0, 0.0,
                 top_wall_flux_node, top_wall_flux_node_2,
                 top_wall_flux_cell, top_wall_flux_cell_2);

  PANINI_REAL bottom_wall_flux_node(0.0), bottom_wall_flux_node_2(0.0);
  PANINI_REAL bottom_wall_flux_cell(0.0), bottom_wall_flux_cell_2(0.0);
  getBottomWallFlux(lbModel41, VECT_LENGTH, lbModel41.theta0, 0.0,
                    bottom_wall_flux_node, bottom_wall_flux_node_2,
                    bottom_wall_flux_cell, bottom_wall_flux_cell_2);

  PANINI_REAL normg;
  curl_noise(lbModel41, gridLBM41, simParam.nP1, simParam.nP2, simParam.nP3,
             normg, CartersianGrid3D.coordinates, VECT_LENGTH);
  perturb_parab(CartersianGrid3D.coordinates, lbModel41, gridLBM41,
                simParam.nP1, simParam.nP2, simParam.nP3, normg, 1.5 * u_inlet,
                VECT_LENGTH);

//  printEnstrophy(lbModel41,gridLBM41,VECT_LENGTH,u_inlet,dt, beta,0.0 ,convectionTime,size,myRank);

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

  int simulation_time = int(3000.0 * convectionTime);
  int restart_timeint = (int)(10 * convectionTime);
  int count_r(0);
  int force_increment(0), force_decrement(0);
  int skip_force_increment(0), skip_force_decrement(0);
  int increment_for_number_of_steps(1), decrement_for_number_of_steps(1);
  int dont_increment_for = 8;
  double bodyForceOld = imposedForce;

  for (int step = 1; step <= simulation_time; step++) {
//    collideWithForceSIMD(lbModel41, gridLBM41, VECT_LENGTH,
//                         twoBeta, tau,
//                         bodyForceX, bodyForceY, bodyForceZ, dt);
//      collide(lbModel41,gridLBM41,VECT_LENGTH,twoBeta,oneMinustwoBeta);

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

    bounceBackWithForces(lbModel41, gridLBM41,marker,FLUID,ForceX,ForceY,ForceZ,step);
    diffusebounceBackSolid(lbModel41,gridLBM41,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);            

//     if (CartersianGrid3D.coordinates[1] == 0) {
//       prepareDiffuseBottomWall(lbModel41, gridLBM41);
//     }
// 
//     if (CartersianGrid3D.coordinates[1] == simParam.nP2 - 1) {
//       prepareDiffuseTopWall(lbModel41, gridLBM41);
//     }
// 
//     advection(lbModel41, gridLBM41);
// 
//     if (CartersianGrid3D.coordinates[1] == 0) {
//       correctDiffuseF0massManipBottomWall(lbModel41, gridLBM41, VECT_LENGTH,
//                                           bottom_wall_flux_node,
//                                           bottom_wall_flux_node_2,
//                                           bottom_wall_flux_cell,
//                                           bottom_wall_flux_cell_2);
//     }
// 
//     if (CartersianGrid3D.coordinates[1] == simParam.nP2 - 1) {
//       correctDiffuseF0massManipTopWall(lbModel41, gridLBM41, VECT_LENGTH,
//                                        top_wall_flux_node,
//                                        top_wall_flux_node_2,
//                                        top_wall_flux_cell,
//                                        top_wall_flux_cell_2);
//     }

//prepareForBounceBack(lbModel41,gridLBM41,nodeMarker,cellMarker);

//     forceFromLists(lbModel41,gridLBM41,nodeMarker,cellMarker,forceX,forceY,forceZ);
//     timeBB += (MPI_Wtime()-startTime) ;
//     startTime = MPI_Wtime();

//     diffuseBounceBack(lbModel41,gridLBM41,nodeMarker,cellMarker);
//     forceFromLists(lbModel41,gridLBM41,nodeMarker,cellMarker,forceX1,forceY1,forceZ1);


    if (step % 5000 == 0) {
      if (myRank == 0) {
       timestamp();
      }
      printVelocityAtTheCenterOfDomain(lbModel41, gridLBM41,
                                       CartersianGrid3D.coordinates,
                                       bodyForceX, bodyForceY, bodyForceZ,
                                       centerX, centerY, centerZ,
                                       file4, step, convectionTime);
      globalMassTotalFluid(lbModel41, gridLBM41, marker,
                           VECT_LENGTH, SOLID, FLUID, step,
                           file1, size, myRank);

      if(myRank == 0) {
        file5 << step/convectionTime << "  " << bodyForceX << std::endl;
      }
    }

    if (step > (int) (3.0 * convectionTime)) {
      if (step % (int) (0.25 * bodyConvectionTime) == 0) {
        double plane_average = 0.0;
        planarVelocity(lbModel41, gridLBM41, marker,
                       VECT_LENGTH, SOLID, FLUID, step, size, myRank,
                       bodyForceX, bodyForceY, bodyForceZ,
                       uRef, plane_average,
                       CartersianGrid3D.coordinates, simParam.nP2);

        if (myRank == 0) {
          planeFile << step << " " << plane_average << "  " << uRef << "  "
                    << plane_average << "  "
                    << uRef / plane_average << "\n";
        }

        if (std::fabs((plane_average / uAvg) - 1.0) > 0.005) {
          if (plane_average < uAvg) {
            if (force_increment == increment_for_number_of_steps) {
              skip_force_increment++;
              if (myRank == 0) {
                std::cout << "\n" << "force not added " << step << "  "
                          << skip_force_increment << "  "
                          << force_increment << "\n";
              }
            }
            if (force_increment == increment_for_number_of_steps
                && skip_force_increment == dont_increment_for) {
              force_increment = 0;
              skip_force_increment = 0;
              if (myRank == 0) {
                std::cout << "\n" << "force not added " << step << "  "
                          << skip_force_increment << "  "
                          << force_increment << std::endl << "\n";
              }
            }
            if (force_increment < increment_for_number_of_steps) {
              bodyForceOld = bodyForceX;
              bodyForceX = bodyForceX * (uAvg / plane_average);
              if (myRank == 0) {
                std::cout << "\n" << step << std::setw(24)
                          << std::setprecision(14) << bodyForceX
                          << std::setw(24)
                          << plane_average << " Grep Force changed by : "
                          << bodyForceX / bodyForceOld << "  "
                          << force_increment << "\n \n";
              }
              force_increment++;
            }
          } else if (plane_average > uAvg) {
            if (force_decrement == decrement_for_number_of_steps) {
              skip_force_decrement++;
              if (myRank == 0) {
                std::cout << "\n" << "force not added " << step << "  "
                          << skip_force_decrement << "  "
                          << force_decrement << "\n \n";
              }
            }
            if (force_decrement == decrement_for_number_of_steps
                && skip_force_decrement == dont_increment_for) {
              force_decrement = 0;
              skip_force_decrement = 0;
              if (myRank == 0) {
                std::cout << "\n" << "force not added " << step << "  "
                          << skip_force_decrement << "  "
                          << force_decrement << "\n \n";
              }
            }
            if (force_decrement < decrement_for_number_of_steps) {


              bodyForceX = bodyForceX * (uAvg / plane_average);

              if (myRank == 0)
                std::cout << "\n"<< step << std::setw(24)
                          << std::setprecision(14) << bodyForceX
                          << std::setw(24)
                          << plane_average << " Grep Force decreased by : "
                          << bodyForceX / bodyForceOld <<  "\n \n";
              force_decrement++;
            }
          }
        } else {
          double temp = bodyForceX;
          bodyForceX = 0.5*bodyForceOld + 0.5*bodyForceX;
          bodyForceOld = temp;

          if (myRank == 0)
            std::cout << "\n" << step << std::setw(24)
                      << std::setprecision(14) << bodyForceX << std::setw(24)
                      << plane_average << " Grep Force Averaged by : "
                      << bodyForceX / bodyForceOld <<  "\n \n";
          force_decrement = -2;
          skip_force_decrement = -2;
          force_increment = -2;
          skip_force_increment = -2;
        }
      }
    }

//    if (step % restart_timeint == 0) {
////      //////////////////////////
////       // WRITE A RESTART FILE
////       //////////////////////////
//      sprintf(restartFile, "./results/restart_%d_%d.dat", Rcount, procRank);
//      dumpRestart(lbModel41, gridLBM41, restartFile);
//      Rcount++;
//    }

    if (step > (int)(8*convectionTime)) {
      if ((step % (int) (50 * bodyConvectionTime) == 0)) {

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
                              step, 0.0, 0.0, 0.0);
        if (myRank == 0) {
          writeResultsNodeMasterPVTI(simParam.n1, simParam.n2, simParam.n3,
                                     simParam.nP1, simParam.nP2, simParam.nP3,
                                     step);
        }
      }
    }

  }
// }

  if (myRank == 0)
    std::cout << "Executed" << std::endl;

  MPI_Finalize();
}
