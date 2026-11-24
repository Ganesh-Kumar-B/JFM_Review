#include"bounceback_list.h"

template<int N, int numblock, typename dataType1>
void copyFromNodeToMarker(lbmRD3Q41<dataType1> &lbModel,
                gridBCC3D<N, numblock, dataType1> &myGrid,
                std::vector<markerList<N, numblock, dataType1> > &nodeMarker,
                int i1, int i2, int i3, int k) {
  nodeMarker[k].f[0][0] =
      myGrid(i1, i2, i3, lbModel.G0, myGrid.node[lbModel.G0],
             lbModel.CENTER_DV_ZERO_ZERO_ZERO);

  int idx = myGrid.getIndex(i1, i2, i3, lbModel.G1, myGrid.node[lbModel.G1], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G1][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G2, myGrid.node[lbModel.G2], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G2][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G3, myGrid.node[lbModel.G3], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G3][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G4, myGrid.node[lbModel.G4], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G4][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G5, myGrid.node[lbModel.G5], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G5][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G6, myGrid.node[lbModel.G6], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G6][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G7, myGrid.node[lbModel.G7], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G7][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G8, myGrid.node[lbModel.G8], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G8][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G9, myGrid.node[lbModel.G9], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G9][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G10, myGrid.node[lbModel.G10], 0);
  for (int dv = 0; dv < 4; dv++) {
    nodeMarker[k].f[lbModel.G10][dv] = myGrid.value(idx + dv);
  }
}

template<int N, int numblock, typename dataType1>
void copyFromCellToMarker(lbmRD3Q41<dataType1> &lbModel,
                gridBCC3D<N, numblock, dataType1> &myGrid,
                std::vector<markerList<N, numblock, dataType1> > &cellMarker,
                int i1, int i2, int i3, int k) {
  cellMarker[k].f[0][0] =
      myGrid(i1, i2, i3, lbModel.G0, myGrid.cell[lbModel.G0],
             lbModel.CENTER_DV_ZERO_ZERO_ZERO);

  int idx = myGrid.getIndex(i1, i2, i3, lbModel.G1, myGrid.cell[lbModel.G1], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G1][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G2, myGrid.cell[lbModel.G2], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G2][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G3, myGrid.cell[lbModel.G3], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G3][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G4, myGrid.cell[lbModel.G4], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G4][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G5, myGrid.cell[lbModel.G5], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G5][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G6, myGrid.cell[lbModel.G6], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G6][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G7, myGrid.cell[lbModel.G7], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G7][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G8, myGrid.cell[lbModel.G8], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G8][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G9, myGrid.cell[lbModel.G9], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G9][dv] = myGrid.value(idx + dv);
  }

  idx = myGrid.getIndex(i1, i2, i3, lbModel.G10, myGrid.cell[lbModel.G10], 0);
  for (int dv = 0; dv < 4; dv++) {
    cellMarker[k].f[lbModel.G10][dv] = myGrid.value(idx + dv);
  }
}

template<typename dataType1>
void getFEqSinglePoint(lbmRD3Q41<dataType1> &lbModel,
                       dataType1 rho,
                       dataType1 uX, dataType1 uY, dataType1 uZ,
                       dataType1 theta) {
  dataType1 delThetaBy2 = 0.5 * (theta - lbModel.theta0) * lbModel.oneByTheta0;
  dataType1 delSqTheta0p125 = 0.5 * delThetaBy2 * delThetaBy2;

  dataType1 oneByTheta = 1.0 / (theta);
  uX *= oneByTheta;
  uY *= oneByTheta;
  uZ *= oneByTheta;
  rho *= 0.5;

  dataType1 twoMinusU2 = 2.0 - (uX * uX + uY * uY + uZ * uZ) * theta;


  // CENTER
  dataType1 order1 = delThetaBy2 * lbModel.yMinus3_CENTER;
  dataType1 order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_CENTER;
  dataType1 f0V =
      rho * lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO] * (1.0 + order1 + order2);
  lbModel.fTemp0[0][lbModel.CENTER_DV_ZERO_ZERO_ZERO] = f0V * twoMinusU2;

  // G1 and G2
  // ZZP1 and ZZM1
  order1 = delThetaBy2 * lbModel.yMinus3_SC1;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_SC1;
  f0V = rho * lbModel.wt[lbModel.DV_ZERO_ZERO_P1] * (1.0 + order1 + order2);
  dataType1 uDotC = uZ;
  lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));

  order1 = delThetaBy2 * lbModel.yMinus3_SC2;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_SC2;
  f0V = rho * lbModel.wt[lbModel.DV_ZERO_ZERO_P2] * (1.0 + order1 + order2);
  // ZZP2 and ZZM2
  uDotC = 2.0 * uZ;
  lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));
  // ZP2Z and ZM2Z
  uDotC = 2.0 * uY;
  lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));
  // P2ZZ and M2ZZ
  uDotC = 2.0 * uX;
  lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));


  // G3 and G4
  order1 = delThetaBy2 * lbModel.yMinus3_FCC;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_FCC;
  f0V = rho * lbModel.wt[lbModel.DV_ZERO_P1_P1] * (1.0 + order1 + order2);
  //ZPP and ZMM
  uDotC = (uY + uZ);
  lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));
  //ZMP and ZPM
  uDotC = (uZ - uY);
  lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));
  //PZP and MZM
  uDotC = (uX + uZ);
  lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));
  //MZP and PZM
  uDotC = (uZ - uX);
  lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));

  order1 = delThetaBy2 * lbModel.yMinus3_FCC;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_FCC;
  f0V = rho * lbModel.wt[lbModel.DV_P1_P1_ZERO] * (1.0 + order1 + order2);
  //PPZ and MMZ
  uDotC = uX + uY;
  lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));
  //MPZ and PMZ
  uDotC = (uY - uX);
  lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));
  //ZPZ and ZMZ
  order1 = delThetaBy2 * lbModel.yMinus3_SC1;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_SC1;
  f0V = rho * lbModel.wt[lbModel.DV_ZERO_P1_ZERO] * (1.0 + order1 + order2);
  uDotC = uY;
  lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));
  //PZZ aqnd MZZ
  uDotC = uX;
  lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO] =
      f0V * (twoMinusU2 + uDotC * (2.0 + uDotC));
  lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO] =
      f0V * (twoMinusU2 - uDotC * (2.0 - uDotC));

  order1 = 1.0 + delThetaBy2 * lbModel.yMinus3_BCC
      + delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_BCC;
  f0V = rho * lbModel.wt[lbModel.DV_P_P_P] * (order1);
  order2 = 1.0 + delThetaBy2 * lbModel.yMinus3_BCC1
      + delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_BCC1;
  dataType1 f0V1 = rho * lbModel.wt[lbModel.DV_P1_P1_P1] * (order2);
  //PPP1 and MMM1
  uDotC = (uX + uY + uZ);
  dataType1 uDotCSq = uDotC * uDotC;
  lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1] =
      f0V1 * (twoMinusU2 + uDotC * 2.0 + uDotCSq);
  lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1] =
      f0V1 * (twoMinusU2 - uDotC * 2.0 + uDotCSq);
  //PPP and MMM
  lbModel.fTemp7[0][lbModel.G7_DV_P_P_P] =
      f0V * (twoMinusU2 + uDotC + 0.25 * uDotCSq);
  lbModel.fTemp8[0][lbModel.G8_DV_M_M_M] =
      f0V * (twoMinusU2 - uDotC + 0.25 * uDotCSq);

  //MPP1 and PMM1
  uDotC = (uY - uX + uZ);
  uDotCSq = uDotC * uDotC;
  lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1] =
      f0V1 * (twoMinusU2 + uDotC * 2.0 + uDotCSq);
  lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1] =
      f0V1 * (twoMinusU2 - uDotC * 2.0 + uDotCSq);
  //MPP and PMM
  lbModel.fTemp7[0][lbModel.G7_DV_M_P_P] =
      f0V * (twoMinusU2 + uDotC + 0.25 * uDotCSq);
  lbModel.fTemp8[0][lbModel.G8_DV_P_M_M] =
      f0V * (twoMinusU2 - uDotC + 0.25 * uDotCSq);

  //MMP1 and PPM 1
  uDotC = (uZ - uX - uY);
  uDotCSq = uDotC * uDotC;
  lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1] =
      f0V1 * (twoMinusU2 + uDotC * 2.0 + uDotCSq);
  lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1] =
      f0V1 * (twoMinusU2 - uDotC * 2.0 + uDotCSq);
  //MMP and PPM
  lbModel.fTemp7[0][lbModel.G7_DV_M_M_P] =
      f0V * (twoMinusU2 + uDotC + 0.25 * uDotCSq);
  lbModel.fTemp8[0][lbModel.G8_DV_P_P_M] =
      f0V * (twoMinusU2 - uDotC + 0.25 * uDotCSq);

  //PMP and MPM
  uDotC = (uX - uY + uZ);
  uDotCSq = uDotC * uDotC;
  lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1] =
      f0V1 * (twoMinusU2 + uDotC * 2.0 + uDotCSq);
  lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1] =
      f0V1 * (twoMinusU2 - uDotC * 2.0 + uDotCSq);
  //PMP and MPM
  lbModel.fTemp7[0][lbModel.G7_DV_P_M_P] =
      f0V * (twoMinusU2 + uDotC + 0.25 * uDotCSq);
  lbModel.fTemp8[0][lbModel.G8_DV_M_P_M] =
      f0V * (twoMinusU2 - uDotC + 0.25 * uDotCSq);
}

template<typename dataType1>
void getFEqSinglePointStationary(lbmRD3Q41<dataType1> &lbModel,
                                 dataType1 rho,
                                 dataType1 uX, dataType1 uY, dataType1 uZ,
                                 dataType1 theta) {
  dataType1 delThetaBy2 = 0.5 * (theta - lbModel.theta0) * lbModel.oneByTheta0;
  dataType1 delSqTheta0p125 = 0.5 * delThetaBy2 * delThetaBy2;

  // CENTER
  dataType1 order1 = delThetaBy2 * lbModel.yMinus3_CENTER;
  dataType1 order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_CENTER;
  dataType1 f0V =
      rho * lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO] * (1.0 + order1 + order2);
  lbModel.fTemp0[0][lbModel.CENTER_DV_ZERO_ZERO_ZERO] = f0V;

  // G1 and G2
  // ZZP1 and ZZM1
  order1 = delThetaBy2 * lbModel.yMinus3_SC1;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_SC1;
  f0V = rho * lbModel.wt[lbModel.DV_ZERO_ZERO_P1] * (1.0 + order1 + order2);
  //     dataType1  uDotC        =  uZ;
  lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1] = f0V;
  lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1] = f0V;

  order1 = delThetaBy2 * lbModel.yMinus3_SC2;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_SC2;
  f0V = rho * lbModel.wt[lbModel.DV_ZERO_ZERO_P2] * (1.0 + order1 + order2);
  // ZZP2 and ZZM2
  //     uDotC        =  2.0*uZ;
  lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2] = f0V;
  lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2] = f0V;
  // ZP2Z and ZM2Z
  //     uDotC        =  2.0*uY;
  lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO] = f0V;
  lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO] = f0V;
  // P2ZZ and M2ZZ
  //     uDotC        =  2.0*uX;
  lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO] = f0V;
  lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO] = f0V;


  // G3 and G4
  order1 = delThetaBy2 * lbModel.yMinus3_FCC;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_FCC;
  f0V = rho * lbModel.wt[lbModel.DV_ZERO_P1_P1] * (1.0 + order1 + order2);
  //ZPP and ZMM
  //     uDotC     =  (uY + uZ);        
  lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1] = f0V;
  lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1] = f0V;
  //ZMP and ZPM
  //     uDotC     =  (uZ - uY);                        
  lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1] = f0V;
  lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1] = f0V;
  //PZP and MZM
  //     uDotC     =  (uX + uZ);                        
  lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1] = f0V;
  lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1] = f0V;
  //MZP and PZM
  //     uDotC     =  (uZ - uX);                        
  lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1] = f0V;
  lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1] = f0V;

  order1 = delThetaBy2 * lbModel.yMinus3_FCC;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_FCC;
  f0V = rho * lbModel.wt[lbModel.DV_P1_P1_ZERO] * (1.0 + order1 + order2);
  //PPZ and MMZ
  //     uDotC     =  uX + uY;
  lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO] = f0V;
  lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO] = f0V;
  //MPZ and PMZ
  //     uDotC     =  (uY - uX);                        
  lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO] = f0V;
  lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO] = f0V;
  //ZPZ and ZMZ
  order1 = delThetaBy2 * lbModel.yMinus3_SC1;
  order2 = delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_SC1;
  f0V = rho * lbModel.wt[lbModel.DV_ZERO_P1_ZERO] * (1.0 + order1 + order2);
  //     uDotC     =  uY;
  lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO] = f0V;
  lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO] = f0V;
  //PZZ aqnd MZZ
  //     uDotC     =   uX;                                
  lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO] = f0V;
  lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO] = f0V;

  order1 = 1.0 + delThetaBy2 * lbModel.yMinus3_BCC
      + delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_BCC;
  f0V = rho * lbModel.wt[lbModel.DV_P_P_P] * (order1);
  order2 = 1.0 + delThetaBy2 * lbModel.yMinus3_BCC1
      + delSqTheta0p125 * lbModel.yTenMinusYSqrPlus15_BCC1;
  dataType1 f0V1 = rho * lbModel.wt[lbModel.DV_P1_P1_P1] * (order2);
  //PPP1 and MMM1
  //     uDotC     = (uX + uY + uZ);      
  //     uDotCSq   = uDotC*uDotC;        
  lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1] = f0V1;
  lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1] = f0V1;
  //PPP and MMM
  lbModel.fTemp7[0][lbModel.G7_DV_P_P_P] = f0V;
  lbModel.fTemp8[0][lbModel.G8_DV_M_M_M] = f0V;

  //MPP1 and PMM1
  //     uDotC     = (uY - uX + uZ); 
  //     uDotCSq   = uDotC*uDotC;
  lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1] = f0V1;
  lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1] = f0V1;
  //MPP and PMM
  lbModel.fTemp7[0][lbModel.G7_DV_M_P_P] = f0V;
  lbModel.fTemp8[0][lbModel.G8_DV_P_M_M] = f0V;

  //MMP1 and PPM 1
  //     uDotC     = (uZ - uX - uY);           
  //     uDotCSq   = uDotC*uDotC;       
  lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1] = f0V1;
  lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1] = f0V1;
  //MMP and PPM
  lbModel.fTemp7[0][lbModel.G7_DV_M_M_P] = f0V;
  lbModel.fTemp8[0][lbModel.G8_DV_P_P_M] = f0V;

  //PMP and MPM
  //     uDotC     = (uX - uY + uZ);        
  //     uDotCSq   = uDotC*uDotC;       
  lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1] = f0V1;
  lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1] = f0V1;
  //PMP and MPM
  lbModel.fTemp7[0][lbModel.G7_DV_P_M_P] = f0V;
  lbModel.fTemp8[0][lbModel.G8_DV_M_P_M] = f0V;
}

template<typename dataType1>
void getFEqSinglePointStationaryIsothermal(lbmRD3Q41<dataType1> &lbModel,
                                           dataType1 rho) {
  for (int index = 0; index < 41; index++)
    lbModel.f[index] = lbModel.wt[index] * rho;
}

template<int N, int numblock, typename dataType1>
void diffuseBounceBack(lbmRD3Q41<dataType1> &lbModel,
                gridBCC3D<N, numblock, dataType1> &myGrid,
                std::vector<markerList<N, numblock, dataType1> > &nodeMarker,
                std::vector<markerList<N, numblock, dataType1> > &cellMarker) {
  dataType1 rho;

  for (int i = 0; i < nodeMarker.size(); i++) {
    getRhoNodeSinglePoint(lbModel, myGrid, rho,
                          nodeMarker[i].x, nodeMarker[i].y, nodeMarker[i].z);
    getFEqSinglePointStationaryIsothermal(lbModel, rho);

    for (int group = 1; group < numblock; group++) {
      if (nodeMarker[i].groupFtoS[group] == 0) {
        continue;
      } else {
        for (int dv = 0; dv < N; dv++) {
          if (nodeMarker[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;
            myGrid(nodeMarker[i].x, nodeMarker[i].y, nodeMarker[i].z,
                   lbModel.opp[group], myGrid.node[lbModel.opp[group]], dv)
                = lbModel.f[dv41];
          }
        }
      }
    }
  }

  for (int i = 0; i < cellMarker.size(); i++) {
    getRhoCellSinglePoint(lbModel, myGrid, rho,
                          cellMarker[i].x, cellMarker[i].y, cellMarker[i].z);
    getFEqSinglePointStationaryIsothermal(lbModel, rho);

    for (int group = 1; group < numblock; group++) {
      if (cellMarker[i].groupFtoS[group] == 0) {
        continue;
      } else {
        for (int dv = 0; dv < N; dv++) {
          if (cellMarker[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;
            myGrid(cellMarker[i].x, cellMarker[i].y, cellMarker[i].z,
                   lbModel.opp[group], myGrid.cell[lbModel.opp[group]], dv)
                = lbModel.f[dv41];
          }
        }
      }
    }
  }

}

template<int N, int numblock, typename dataType1>
void prepareForBounceBack(lbmRD3Q41<dataType1> &lbModel,
                  gridBCC3D<N, numblock, dataType1> &myGrid,
                  std::vector<markerList<N, numblock, dataType1> > &nodeMarker,
                  std::vector<markerList<N, numblock, dataType1> > &cellMarker) {

  // Node marker
  for (int i = 0; i < nodeMarker.size(); i++) {
    for (int group = 1; group < numblock; group++) {
      if (nodeMarker[i].groupFtoS[group] == 0 ||
          group == lbModel.G7 || group == lbModel.G8){
        continue;
      } else {
        for (int dv = 0; dv < N; dv++) {
          if (nodeMarker[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;
            double temp = myGrid(nodeMarker[i].x,
                                 nodeMarker[i].y,
                                 nodeMarker[i].z,
                                 lbModel.opp[group],
                                 myGrid.node[lbModel.opp[group]], dv);
            myGrid(nodeMarker[i].x, nodeMarker[i].y, nodeMarker[i].z,
                   lbModel.opp[group], myGrid.node[lbModel.opp[group]], dv)
                = myGrid((int) (nodeMarker[i].x + lbModel.cx[dv41]),
                         (int) (nodeMarker[i].y + lbModel.cy[dv41]),
                         (int) (nodeMarker[i].z + lbModel.cz[dv41]),
                         group, myGrid.node[group], dv);
            myGrid((int) (nodeMarker[i].x + lbModel.cx[dv41]),
                   (int) (nodeMarker[i].y + lbModel.cy[dv41]),
                   (int) (nodeMarker[i].z + lbModel.cz[dv41]),
                   group, myGrid.node[group], dv) = temp;
          }
        }
      }
    }
    for (int group = lbModel.G7; group <= lbModel.G8; group++) {
      if (nodeMarker[i].groupFtoS[group] == 0){
        continue;
      } else {
        for (int dv = 0; dv < N; dv++) {
          if (nodeMarker[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;
            double temp = myGrid(nodeMarker[i].x,
                                 nodeMarker[i].y,
                                 nodeMarker[i].z,
                                 lbModel.opp[group],
                                 myGrid.node[lbModel.opp[group]], dv);
            myGrid(nodeMarker[i].x, nodeMarker[i].y, nodeMarker[i].z,
                   lbModel.opp[group], myGrid.node[lbModel.opp[group]], dv) =
                myGrid((int) (nodeMarker[i].x + lbModel.cx[dv41] - 0.5),
                       (int) (nodeMarker[i].y + lbModel.cy[dv41] - 0.5),
                       (int) (nodeMarker[i].z + lbModel.cz[dv41] - 0.5),
                       group, myGrid.cell[group], dv);
            myGrid((int) (nodeMarker[i].x + lbModel.cx[dv41] - 0.5),
                   (int) (nodeMarker[i].y + lbModel.cy[dv41] - 0.5),
                   (int) (nodeMarker[i].z + lbModel.cz[dv41] - 0.5),
                   group, myGrid.cell[group], dv) = temp;
          }
        }
      } // else ends
    }
  }

  // Cell marker
  for (int i = 0; i < cellMarker.size(); i++) {
    for (int group = 1; group < numblock; group++) {
      if (cellMarker[i].groupFtoS[group] == 0 ||
          group == lbModel.G7 || group == lbModel.G8) {
        continue;
      } else {
        for (int dv = 0; dv < N; dv++) {
          if (cellMarker[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;
            double temp = myGrid(cellMarker[i].x,
                                 cellMarker[i].y,
                                 cellMarker[i].z,
                                 lbModel.opp[group],
                                 myGrid.cell[lbModel.opp[group]], dv);
            myGrid(cellMarker[i].x,
                   cellMarker[i].y,
                   cellMarker[i].z,
                   lbModel.opp[group],
                   myGrid.cell[lbModel.opp[group]],
                   dv) = myGrid((int) (cellMarker[i].x + lbModel.cx[dv41]),
                                (int) (cellMarker[i].y + lbModel.cy[dv41]),
                                (int) (cellMarker[i].z + lbModel.cz[dv41]),
                                group, myGrid.cell[group], dv);
            myGrid((int) (cellMarker[i].x + lbModel.cx[dv41]),
                   (int) (cellMarker[i].y + lbModel.cy[dv41]),
                   (int) (cellMarker[i].z + lbModel.cz[dv41]),
                   group, myGrid.cell[group], dv) = temp;
          }
        }
      }
    }
    for (int group = lbModel.G7; group <= lbModel.G8; group++) {
      if (cellMarker[i].groupFtoS[group] == 0) {
        continue;
      } else {
        for (int dv = 0; dv < N; dv++) {
          if (cellMarker[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;
            double temp = myGrid(cellMarker[i].x,
                                 cellMarker[i].y,
                                 cellMarker[i].z,
                                 lbModel.opp[group],
                                 myGrid.cell[lbModel.opp[group]], dv);
            myGrid(cellMarker[i].x,
                   cellMarker[i].y,
                   cellMarker[i].z,
                   lbModel.opp[group],
                   myGrid.cell[lbModel.opp[group]],
                   dv) =
                myGrid((int) (cellMarker[i].x + lbModel.cx[dv41] + 0.5),
                       (int) (cellMarker[i].y + lbModel.cy[dv41] + 0.5),
                       (int) (cellMarker[i].z + lbModel.cz[dv41] + 0.5),
                       group, myGrid.node[group], dv);
            myGrid((int) (cellMarker[i].x + lbModel.cx[dv41] + 0.5),
                   (int) (cellMarker[i].y + lbModel.cy[dv41] + 0.5),
                   (int) (cellMarker[i].z + lbModel.cz[dv41] + 0.5),
                   group, myGrid.node[group], dv) = temp;
          }
        }
      }
    }
  }
}

template<int N, int numblock, typename dataType1>
void swapMag2Populations(lbmRD3Q41<dataType1> &lbModel,
            gridBCC3D<N, numblock, dataType1> &myGrid,
            std::vector<markerList<N, numblock, dataType1> > &diffuseListNode,
            std::vector<markerList<N, numblock, dataType1> > &diffuseListCell) {

  for (int i = 0; i < diffuseListNode.size(); i++) {
    for (int group = 1; group < 3; group++) {
      if (diffuseListNode[i].velFtoS[group] == 0)
        continue;
      else {
        for (int dv = 1; dv < N; dv++) {
          if (diffuseListNode[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;
            double temp = myGrid(diffuseListNode[i].x,
                                 diffuseListNode[i].y,
                                 diffuseListNode[i].z,
                                 lbModel.opp[group],
                                 myGrid.node[lbModel.opp[group]],
                                 dv);
            myGrid(diffuseListNode[i].x,
                   diffuseListNode[i].y,
                   diffuseListNode[i].z,
                   lbModel.opp[group],
                   myGrid.node[lbModel.opp[group]],
                   dv) = myGrid((int) ((double) diffuseListNode[i].x
                                    - lbModel.cx[dv41] * 0.5),
                                (int) ((double) diffuseListNode[i].y
                                    - lbModel.cy[dv41] * 0.5),
                                (int) ((double) diffuseListNode[i].z
                                    - lbModel.cz[dv41] * 0.5),
                                lbModel.opp[group],
                                myGrid.node[lbModel.opp[group]],
                                dv);
            myGrid((int) ((double) diffuseListNode[i].x
                       - lbModel.cx[dv41] * 0.5),
                   (int) ((double) diffuseListNode[i].y
                       - lbModel.cy[dv41] * 0.5),
                   (int) ((double) diffuseListNode[i].z
                       - lbModel.cz[dv41] * 0.5),
                   lbModel.opp[group],
                   myGrid.node[lbModel.opp[group]],
                   dv) = temp;
          }
        }
      }
    }
  }

  for (int i = 0; i < diffuseListCell.size(); i++) {
    for (int group = 1; group < 3; group++) {
      if (diffuseListCell[i].velFtoS[group] == 0)
        continue;
      else {
        for (int dv = 1; dv < N; dv++) {
          if (diffuseListCell[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;
            double temp = myGrid(diffuseListCell[i].x,
                                 diffuseListCell[i].y,
                                 diffuseListCell[i].z,
                                 lbModel.opp[group],
                                 myGrid.cell[lbModel.opp[group]],
                                 dv);
            myGrid(diffuseListCell[i].x,
                   diffuseListCell[i].y,
                   diffuseListCell[i].z,
                   lbModel.opp[group],
                   myGrid.cell[lbModel.opp[group]],
                   dv) = myGrid((int) ((double) diffuseListCell[i].x
                                    - lbModel.cx[dv41] * 0.5),
                                (int) ((double) diffuseListCell[i].y
                                    - lbModel.cy[dv41] * 0.5),
                                (int) ((double) diffuseListCell[i].z
                                    - lbModel.cz[dv41] * 0.5),
                                lbModel.opp[group],
                                myGrid.cell[lbModel.opp[group]],
                                dv);
            myGrid((int) ((double) diffuseListCell[i].x
                       - lbModel.cx[dv41] * 0.5),
                   (int) ((double) diffuseListCell[i].y
                       - lbModel.cy[dv41] * 0.5),
                   (int) ((double) diffuseListCell[i].z
                       - lbModel.cz[dv41] * 0.5),
                   lbModel.opp[group],
                   myGrid.cell[lbModel.opp[group]],
                   dv) = temp;
          }
        }
      }
    }
  }

}

template<int N, int numblock, typename dataType1>
void forceFromLists(lbmRD3Q41<dataType1> &lbModel,
                  gridBCC3D<N, numblock, dataType1> &myGrid,
                  std::vector<markerList<N, numblock, dataType1> > &nodeMarker,
                  std::vector<markerList<N, numblock, dataType1> > &cellMarker,
                  dataType1 &forceX,
                  dataType1 &forceY,
                  dataType1 &forceZ) {
  forceX = 0.0;
  forceY = 0.0;
  forceZ = 0.0;

  for (int i = 0; i < nodeMarker.size(); i++) {
    for (int group = 1; group < numblock; group++) {
      if (nodeMarker[i].velFtoS[group] == 0)
        continue;
      else {
        for (int dv = 0; dv < N; dv++) {
          if (nodeMarker[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;

            forceX += (myGrid(nodeMarker[i].x,
                              nodeMarker[i].y,
                              nodeMarker[i].z,
                              lbModel.opp[group],
                              myGrid.node[lbModel.opp[group]],
                              dv) * lbModel.cx[dv41]);
            forceY += (myGrid(nodeMarker[i].x,
                              nodeMarker[i].y,
                              nodeMarker[i].z,
                              lbModel.opp[group],
                              myGrid.node[lbModel.opp[group]],
                              dv) * lbModel.cy[dv41]);
            forceZ += (myGrid(nodeMarker[i].x,
                              nodeMarker[i].y,
                              nodeMarker[i].z,
                              lbModel.opp[group],
                              myGrid.node[lbModel.opp[group]],
                              dv) * lbModel.cz[dv41]);
          }
        }
      }
    }
  }

  for (int i = 0; i < cellMarker.size(); i++) {
    for (int group = 1; group < numblock; group++) {
      if (cellMarker[i].velFtoS[group] == 0)
        continue;
      else {
        for (int dv = 0; dv < N; dv++) {
          if (cellMarker[i].velFtoS[group][dv] != 0) {
            int dv41 = 4 * (group - 1) + dv + 1;

            forceX += (myGrid(cellMarker[i].x,
                              cellMarker[i].y,
                              cellMarker[i].z,
                              lbModel.opp[group],
                              myGrid.cell[lbModel.opp[group]],
                              dv) * lbModel.cx[dv41]);
            forceY += (myGrid(cellMarker[i].x,
                              cellMarker[i].y,
                              cellMarker[i].z,
                              lbModel.opp[group],
                              myGrid.cell[lbModel.opp[group]],
                              dv) * lbModel.cy[dv41]);
            forceZ += (myGrid(cellMarker[i].x,
                              cellMarker[i].y,
                              cellMarker[i].z,
                              lbModel.opp[group],
                              myGrid.cell[lbModel.opp[group]],
                              dv) * lbModel.cz[dv41]);
          }
        }
      }
    }
  }

}

template<int N, int numblock, typename dataType1>
void classicalDiffuse(lbmRD3Q41<dataType1> &lbModel,
                  gridBCC3D<N, numblock, dataType1> &myGrid,
                  std::vector<markerList<N, numblock, dataType1> > &nodeMarker,
                  std::vector<markerList<N, numblock, dataType1> > &cellMarker,
                  int procRank, int step) {
  getFEqSinglePointStationaryIsothermal(lbModel, 1.0);

  for (int i = 0; i < nodeMarker.size(); i++) {
    double wallFlux = 0.0;
    double fluxFeq = 0.0;

    for (int group = 1; group < numblock; group++) {

      if (nodeMarker[i].groupFtoS[group] == 0)
        continue;

      if ((nodeMarker[i].groupFtoS[group] == 1)
          && (group != lbModel.G7 || group != lbModel.G8)) {
        for (int dv = 0; dv < N; dv++) {
          int dv41 = 4 * (group - 1) + dv + 1;
          if (nodeMarker[i].velFtoS[group][dv] == 1) {
            double cdotn = lbModel.cx[dv41] * nodeMarker[i].normx
                + lbModel.cy[dv41] * nodeMarker[i].normy
                + lbModel.cz[dv41] * nodeMarker[i].normz;
            cdotn = std::fabs(cdotn);

            int iX = (int) ((double) (nodeMarker[i].x) + lbModel.cx[dv41]);
            int iY = (int) ((double) (nodeMarker[i].y) + lbModel.cy[dv41]);
            int iZ = (int) ((double) (nodeMarker[i].z) + lbModel.cz[dv41]);

            wallFlux +=
                cdotn * myGrid(iX, iY, iZ, group, myGrid.node[group], dv);
            fluxFeq += cdotn * lbModel.f[dv41];
          }
        }
      }

      if ((nodeMarker[i].groupFtoS[group] == 1)
          && (group == lbModel.G7 || group == lbModel.G8)) {
        for (int dv = 0; dv < N; dv++) {
          int dv41 = 4 * (group - 1) + dv + 1;
          if (nodeMarker[i].velFtoS[group][dv] == 1) {
            double cdotn = lbModel.cx[dv41] * nodeMarker[i].normx
                + lbModel.cy[dv41] * nodeMarker[i].normy
                + lbModel.cz[dv41] * nodeMarker[i].normz;
            cdotn = std::fabs(cdotn);

            int iX =
                (int) ((double) (nodeMarker[i].x) + lbModel.cx[dv41] - 0.5);
            int iY =
                (int) ((double) (nodeMarker[i].y) + lbModel.cy[dv41] - 0.5);
            int iZ =
                (int) ((double) (nodeMarker[i].z) + lbModel.cz[dv41] - 0.5);

            wallFlux +=
                cdotn * myGrid(iX, iY, iZ, group, myGrid.cell[group], dv);
            fluxFeq += cdotn * lbModel.f[dv41];
          }
        }
      }

    }

    double probability = wallFlux / fluxFeq;

    for (int group = 1; group < numblock; group++) {
      if (nodeMarker[i].groupFtoS[group] == 0)
        continue;

      else {
        for (int dv = 0; dv < N; dv++) {
          int dv41 = 4 * (group - 1) + dv + 1;
          if (nodeMarker[i].velFtoS[group][dv] == 1) {
            myGrid(nodeMarker[i].x,
                   nodeMarker[i].y,
                   nodeMarker[i].z,
                   lbModel.opp[group],
                   myGrid.node[lbModel.opp[group]],
                   dv) = probability * lbModel.f[dv41];
          }
        }
      }
    }
  }

  for (int i = 0; i < cellMarker.size(); i++) {
    double wallFlux = 0.0;
    double fluxFeq = 0.0;

    for (int group = 1; group < numblock; group++) {

      if (cellMarker[i].groupFtoS[group] == 0)
        continue;

      if ((cellMarker[i].groupFtoS[group] == 1)
          && (group != lbModel.G7 || group != lbModel.G8)) {
        for (int dv = 0; dv < N; dv++) {
          int dv41 = 4 * (group - 1) + dv + 1;
          if (cellMarker[i].velFtoS[group][dv] == 1) {
            double cdotn = lbModel.cx[dv41] * cellMarker[i].normx
                + lbModel.cy[dv41] * cellMarker[i].normy
                + lbModel.cz[dv41] * cellMarker[i].normz;
            cdotn = std::fabs(cdotn);

            int iX = (int) ((double) (cellMarker[i].x) + lbModel.cx[dv41]);
            int iY = (int) ((double) (cellMarker[i].y) + lbModel.cy[dv41]);
            int iZ = (int) ((double) (cellMarker[i].z) + lbModel.cz[dv41]);

            wallFlux +=
                cdotn * myGrid(iX, iY, iZ, group, myGrid.cell[group], dv);
            fluxFeq += cdotn * lbModel.f[dv41];
          }
        }
      }

      if ((cellMarker[i].groupFtoS[group] == 1)
          && (group == lbModel.G7 || group == lbModel.G8)) {
        for (int dv = 0; dv < N; dv++) {
          int dv41 = 4 * (group - 1) + dv + 1;
          if (cellMarker[i].velFtoS[group][dv] == 1) {
            double cdotn = lbModel.cx[dv41] * cellMarker[i].normx
                + lbModel.cy[dv41] * cellMarker[i].normy
                + lbModel.cz[dv41] * cellMarker[i].normz;
            cdotn = std::fabs(cdotn);

            int iX =
                (int) ((double) (cellMarker[i].x) + lbModel.cx[dv41] + 0.5);
            int iY =
                (int) ((double) (cellMarker[i].y) + lbModel.cy[dv41] + 0.5);
            int iZ =
                (int) ((double) (cellMarker[i].z) + lbModel.cz[dv41] + 0.5);

            wallFlux +=
                cdotn * myGrid(iX, iY, iZ, group, myGrid.node[group], dv);
            fluxFeq += cdotn * lbModel.f[dv41];
          }
        }
      }

    }

    double probability = wallFlux / fluxFeq;

    for (int group = 1; group < numblock; group++) {
      if (cellMarker[i].groupFtoS[group] == 0)
        continue;

      else {
        for (int dv = 0; dv < N; dv++) {
          int dv41 = 4 * (group - 1) + dv + 1;
          if (cellMarker[i].velFtoS[group][dv] == 1) {
            myGrid(cellMarker[i].x,
                   cellMarker[i].y,
                   cellMarker[i].z,
                   lbModel.opp[group],
                   myGrid.cell[lbModel.opp[group]],
                   dv) = probability * lbModel.f[dv41];
          }
        }
      }
    }
  }
}

template void copyFromNodeToMarker(lbmRD3Q41<double> &,
                                   gridBCC3D<4, 11, double> &,
                                   std::vector<markerList<4, 11, double> > &,
                                   int, int, int, int);

template void copyFromCellToMarker<4, 11, double>(lbmRD3Q41<double> &,
                                   gridBCC3D<4, 11, double> &,
                                   std::vector<markerList<4, 11, double> > &,
                                   int, int, int, int);

template void prepareForBounceBack<4, 11, double>(lbmRD3Q41<double> &,
                                   gridBCC3D<4, 11, double> &,
                                   std::vector<markerList<4, 11, double> > &,
                                   std::vector<markerList<4, 11, double> > &);

template void swapMag2Populations<4, 11, double>(lbmRD3Q41<double> &,
                                                 gridBCC3D<4, 11, double> &,
                                   std::vector<markerList<4, 11, double> > &,
                                   std::vector<markerList<4, 11, double> > &);

template void forceFromLists<4, 11, double>(lbmRD3Q41<double> &,
                                   gridBCC3D<4, 11, double> &,
                                   std::vector<markerList<4, 11, double> > &,
                                   std::vector<markerList<4, 11, double> > &,
                                   double &, double &, double &);

template void getFEqSinglePointStationaryIsothermal<double>(lbmRD3Q41<double> &,
                                                            double rho);

template void diffuseBounceBack<4, 11, double>(lbmRD3Q41<double> &,
                                               gridBCC3D<4, 11, double> &,
                                   std::vector<markerList<4, 11, double> > &,
                                   std::vector<markerList<4, 11, double> > &);

template void classicalDiffuse<4, 11, double>(lbmRD3Q41<double> &,
                                   gridBCC3D<4, 11, double> &,
                                   std::vector<markerList<4, 11, double> > &,
                                   std::vector<markerList<4, 11, double> > &,
                                   int, int);
