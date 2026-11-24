#include"collide41_SIMD.h"

template<int N, int numblock, typename dataType1>
void collide(lbmRD3Q41<dataType1> &lbModel,
             gridBCC3D<N, numblock, dataType1> &myGrid,
             int VECT_LENGTH,
             dataType1 twoBeta,
             dataType1 oneMinustwoBeta) {
  dataType1 *rho, *uX, *uY, *uZ, *theta;
  rho = (dataType1 *) _mm_malloc(VECT_LENGTH * sizeof(dataType1), 32);
  uX = (dataType1 *) _mm_malloc(VECT_LENGTH * sizeof(dataType1), 32);
  uY = (dataType1 *) _mm_malloc(VECT_LENGTH * sizeof(dataType1), 32);
  uZ = (dataType1 *) _mm_malloc(VECT_LENGTH * sizeof(dataType1), 32);
  theta = (dataType1 *) _mm_malloc(VECT_LENGTH * sizeof(dataType1), 32);

  dataType1 *pointer1, *pointer2;

  SIMD_REG _temp1, _temp2, _temp3, _temp4;
  _temp3 = SET1_PD(oneMinustwoBeta);// oneMinustwoBeta
  _temp4 = SET1_PD(twoBeta);       // twoBeta


  for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++)
    for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++)
      for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1 = i1 + 4) {
        getHydroMomentsFromNode(lbModel,
                                myGrid,
                                i1,
                                i2,
                                i3,
                                rho,
                                uX,
                                uY,
                                uZ,
                                theta);

        pointer1 = &rho[0];
        _temp1 = LOAD_PD(pointer1);
        _temp1 =
            MUL_PD(_temp1, _temp4);           // Multiplying rho by two Beta
        STORE_PD(rho, _temp1);                     // write it back to rho
        getFEqSIMD(lbModel, VECT_LENGTH, rho, uX, uY, uZ, theta);

        for (int i = 0; i < VECT_LENGTH; i++)
          myGrid(i1 + i,
                 i2,
                 i3,
                 lbModel.G0,
                 myGrid.node[lbModel.G0],
                 lbModel.CENTER_DV_ZERO_ZERO_ZERO) = oneMinustwoBeta
              * myGrid(i1 + i,
                       i2,
                       i3,
                       lbModel.G0,
                       myGrid.node[lbModel.G0],
                       lbModel.CENTER_DV_ZERO_ZERO_ZERO)
              + lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO];

        /////////
        // SC1 //
        /////////
        //SC1 - i
        pointer1 = &lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G1,
                           myGrid.node[lbModel.G1],
                           lbModel.G1_DV_ZERO_ZERO_P1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //SC1 - i+1
        pointer1 = &lbModel.fTemp1[1][lbModel.G1_DV_ZERO_ZERO_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //SC1 - i+2
        pointer1 = &lbModel.fTemp1[2][lbModel.G1_DV_ZERO_ZERO_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //SC1 - i+3
        pointer1 = &lbModel.fTemp1[3][lbModel.G1_DV_ZERO_ZERO_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);


        /////////
        // SC2 //
        /////////
        //SC2 - i
        pointer1 = &lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G2,
                           myGrid.node[lbModel.G2],
                           lbModel.G2_DV_ZERO_ZERO_M1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //SC2 - i+1
        pointer1 = &lbModel.fTemp2[1][lbModel.G2_DV_ZERO_ZERO_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //SC2 - i+2
        pointer1 = &lbModel.fTemp2[2][lbModel.G2_DV_ZERO_ZERO_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //SC2 - i+3
        pointer1 = &lbModel.fTemp2[3][lbModel.G2_DV_ZERO_ZERO_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);



        /////////
        // G3 //
        /////////
        //G3 - i
        pointer1 = &lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G3,
                           myGrid.node[lbModel.G3],
                           lbModel.G3_DV_ZERO_P1_P1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G3 - i+1
        pointer1 = &lbModel.fTemp3[1][lbModel.G3_DV_ZERO_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G3 - i+2
        pointer1 = &lbModel.fTemp3[2][lbModel.G3_DV_ZERO_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G3 - i+3
        pointer1 = &lbModel.fTemp3[3][lbModel.G3_DV_ZERO_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);


        /////////
        // G4 //
        /////////
        //G4 - i
        pointer1 = &lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G4,
                           myGrid.node[lbModel.G4],
                           lbModel.G4_DV_ZERO_M1_M1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G4 - i+1
        pointer1 = &lbModel.fTemp4[1][lbModel.G4_DV_ZERO_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G4 - i+2
        pointer1 = &lbModel.fTemp4[2][lbModel.G4_DV_ZERO_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G4 - i+3
        pointer1 = &lbModel.fTemp4[3][lbModel.G4_DV_ZERO_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);



        /////////
        // G5 //
        /////////
        //G5 - i
        pointer1 = &lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G5,
                           myGrid.node[lbModel.G5],
                           lbModel.G5_DV_P1_P1_ZERO);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G5 - i+1
        pointer1 = &lbModel.fTemp5[1][lbModel.G5_DV_P1_P1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G5 - i+2
        pointer1 = &lbModel.fTemp5[2][lbModel.G5_DV_P1_P1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G5 - i+3
        pointer1 = &lbModel.fTemp5[3][lbModel.G5_DV_P1_P1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);





        /////////
        // G6 //
        /////////
        //G6 - i
        pointer1 = &lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G6,
                           myGrid.node[lbModel.G6],
                           lbModel.G6_DV_M1_M1_ZERO);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G6 - i+1
        pointer1 = &lbModel.fTemp6[1][lbModel.G6_DV_M1_M1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G6 - i+2
        pointer1 = &lbModel.fTemp6[2][lbModel.G6_DV_M1_M1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G6 - i+3
        pointer1 = &lbModel.fTemp6[3][lbModel.G6_DV_M1_M1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);






        /////////
        // G7 //
        /////////
        //G7 - i
        pointer1 = &lbModel.fTemp7[0][lbModel.G7_DV_P_P_P];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G7,
                           myGrid.node[lbModel.G7],
                           lbModel.G7_DV_P_P_P);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G7 - i+1
        pointer1 = &lbModel.fTemp7[1][lbModel.G7_DV_P_P_P];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G7 - i+2
        pointer1 = &lbModel.fTemp7[2][lbModel.G7_DV_P_P_P];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G7 - i+3
        pointer1 = &lbModel.fTemp7[3][lbModel.G7_DV_P_P_P];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);


        /////////
        // G8 //
        /////////
        //G8 - i
        pointer1 = &lbModel.fTemp8[0][lbModel.G8_DV_M_M_M];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G8,
                           myGrid.node[lbModel.G8],
                           lbModel.G8_DV_M_M_M);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G8 - i+1
        pointer1 = &lbModel.fTemp8[1][lbModel.G8_DV_M_M_M];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G8 - i+2
        pointer1 = &lbModel.fTemp8[2][lbModel.G8_DV_M_M_M];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G8 - i+3
        pointer1 = &lbModel.fTemp8[3][lbModel.G8_DV_M_M_M];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);




        /////////
        // G9 //
        /////////
        //G9 - i
        pointer1 = &lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G9,
                           myGrid.node[lbModel.G9],
                           lbModel.G9_DV_P1_P1_P1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G9 - i+1
        pointer1 = &lbModel.fTemp9[1][lbModel.G9_DV_P1_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G9 - i+2
        pointer1 = &lbModel.fTemp9[2][lbModel.G9_DV_P1_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G9 - i+3
        pointer1 = &lbModel.fTemp9[3][lbModel.G9_DV_P1_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);



        /////////
        // G10 //
        /////////
        //G10 - i
        pointer1 = &lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G10,
                           myGrid.node[lbModel.G10],
                           lbModel.G10_DV_M1_M1_M1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G10 - i+1
        pointer1 = &lbModel.fTemp10[1][lbModel.G10_DV_M1_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G10 - i+2
        pointer1 = &lbModel.fTemp10[2][lbModel.G10_DV_M1_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G10 - i+3
        pointer1 = &lbModel.fTemp10[3][lbModel.G10_DV_M1_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);
      }

  for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++)
    for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++)
      for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1 = i1 + 4) {
        getHydroMomentsFromCell(lbModel,
                                myGrid,
                                i1,
                                i2,
                                i3,
                                rho,
                                uX,
                                uY,
                                uZ,
                                theta);

        pointer1 = &rho[0];
        _temp1 = LOAD_PD(pointer1);
        _temp1 =
            MUL_PD(_temp1, _temp4);           // Multiplying rho by two Beta
        STORE_PD(rho, _temp1);                     // write it back to rho  */

        getFEqSIMD(lbModel, VECT_LENGTH, rho, uX, uY, uZ, theta);

        for (int i = 0; i < VECT_LENGTH; i++)
          myGrid(i1 + i,
                 i2,
                 i3,
                 lbModel.G0,
                 myGrid.cell[lbModel.G0],
                 lbModel.CENTER_DV_ZERO_ZERO_ZERO) = oneMinustwoBeta
              * myGrid(i1 + i,
                       i2,
                       i3,
                       lbModel.G0,
                       myGrid.cell[lbModel.G0],
                       lbModel.CENTER_DV_ZERO_ZERO_ZERO)
              + lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO];

        /////////
        // SC1 //
        /////////
        //SC1 - i
        pointer1 = &lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G1,
                           myGrid.cell[lbModel.G1],
                           lbModel.G1_DV_ZERO_ZERO_P1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //SC1 - i+1
        pointer1 = &lbModel.fTemp1[1][lbModel.G1_DV_ZERO_ZERO_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //SC1 - i+2
        pointer1 = &lbModel.fTemp1[2][lbModel.G1_DV_ZERO_ZERO_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //SC1 - i+3
        pointer1 = &lbModel.fTemp1[3][lbModel.G1_DV_ZERO_ZERO_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);


        /////////
        // SC2 //
        /////////
        //SC2 - i
        pointer1 = &lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G2,
                           myGrid.cell[lbModel.G2],
                           lbModel.G2_DV_ZERO_ZERO_M1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //SC2 - i+1
        pointer1 = &lbModel.fTemp2[1][lbModel.G2_DV_ZERO_ZERO_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //SC2 - i+2
        pointer1 = &lbModel.fTemp2[2][lbModel.G2_DV_ZERO_ZERO_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //SC2 - i+3
        pointer1 = &lbModel.fTemp2[3][lbModel.G2_DV_ZERO_ZERO_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);



        /////////
        // G3 //
        /////////
        //G3 - i
        pointer1 = &lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G3,
                           myGrid.cell[lbModel.G3],
                           lbModel.G3_DV_ZERO_P1_P1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G3 - i+1
        pointer1 = &lbModel.fTemp3[1][lbModel.G3_DV_ZERO_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G3 - i+2
        pointer1 = &lbModel.fTemp3[2][lbModel.G3_DV_ZERO_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G3 - i+3
        pointer1 = &lbModel.fTemp3[3][lbModel.G3_DV_ZERO_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);


        /////////
        // G4 //
        /////////
        //G4 - i
        pointer1 = &lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G4,
                           myGrid.cell[lbModel.G4],
                           lbModel.G4_DV_ZERO_M1_M1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G4 - i+1
        pointer1 = &lbModel.fTemp4[1][lbModel.G4_DV_ZERO_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G4 - i+2
        pointer1 = &lbModel.fTemp4[2][lbModel.G4_DV_ZERO_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G4 - i+3
        pointer1 = &lbModel.fTemp4[3][lbModel.G4_DV_ZERO_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);



        /////////
        // G5 //
        /////////
        //G5 - i
        pointer1 = &lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G5,
                           myGrid.cell[lbModel.G5],
                           lbModel.G5_DV_P1_P1_ZERO);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);    // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);    // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G5 - i+1
        pointer1 = &lbModel.fTemp5[1][lbModel.G5_DV_P1_P1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G5 - i+2
        pointer1 = &lbModel.fTemp5[2][lbModel.G5_DV_P1_P1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G5 - i+3
        pointer1 = &lbModel.fTemp5[3][lbModel.G5_DV_P1_P1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);





        /////////
        // G6 //
        /////////
        //G6 - i
        pointer1 = &lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G6,
                           myGrid.cell[lbModel.G6],
                           lbModel.G6_DV_M1_M1_ZERO);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G6 - i+1
        pointer1 = &lbModel.fTemp6[1][lbModel.G6_DV_M1_M1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G6 - i+2
        pointer1 = &lbModel.fTemp6[2][lbModel.G6_DV_M1_M1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G6 - i+3
        pointer1 = &lbModel.fTemp6[3][lbModel.G6_DV_M1_M1_ZERO];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);






        /////////
        // G7 //
        /////////
        //G7 - i
        pointer1 = &lbModel.fTemp7[0][lbModel.G7_DV_P_P_P];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G7,
                           myGrid.cell[lbModel.G7],
                           lbModel.G7_DV_P_P_P);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G7 - i+1
        pointer1 = &lbModel.fTemp7[1][lbModel.G7_DV_P_P_P];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G7 - i+2
        pointer1 = &lbModel.fTemp7[2][lbModel.G7_DV_P_P_P];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G7 - i+3
        pointer1 = &lbModel.fTemp7[3][lbModel.G7_DV_P_P_P];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);


        /////////
        // G8 //
        /////////
        //G8 - i
        pointer1 = &lbModel.fTemp8[0][lbModel.G8_DV_M_M_M];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G8,
                           myGrid.cell[lbModel.G8],
                           lbModel.G8_DV_M_M_M);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G8 - i+1
        pointer1 = &lbModel.fTemp8[1][lbModel.G8_DV_M_M_M];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G8 - i+2
        pointer1 = &lbModel.fTemp8[2][lbModel.G8_DV_M_M_M];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G8 - i+3
        pointer1 = &lbModel.fTemp8[3][lbModel.G8_DV_M_M_M];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);




        /////////
        // G9 //
        /////////
        //G9 - i
        pointer1 = &lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G9,
                           myGrid.cell[lbModel.G9],
                           lbModel.G9_DV_P1_P1_P1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G9 - i+1
        pointer1 = &lbModel.fTemp9[1][lbModel.G9_DV_P1_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G9 - i+2
        pointer1 = &lbModel.fTemp9[2][lbModel.G9_DV_P1_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G9 - i+3
        pointer1 = &lbModel.fTemp9[3][lbModel.G9_DV_P1_P1_P1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);



        /////////
        // G10 //
        /////////
        //G10 - i
        pointer1 = &lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1];
        pointer2 = &myGrid(i1,
                           i2,
                           i3,
                           lbModel.G10,
                           myGrid.cell[lbModel.G10],
                           lbModel.G10_DV_M1_M1_M1);

        _temp1 = LOAD_PD(pointer1);      // fEq
        _temp2 = LOAD_PD(pointer2);      // G1
        _temp2 = MUL_PD(_temp2, _temp3);  // oneMinustwoBeta*SC1
        _temp1 = ADD_PD(_temp1, _temp2);  // oneMinustwoBeta*SC1 + fEq
        STORE_PD(pointer2, _temp1);       // write it back to SC1

        //G10 - i+1
        pointer1 = &lbModel.fTemp10[1][lbModel.G10_DV_M1_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G10 - i+2
        pointer1 = &lbModel.fTemp10[2][lbModel.G10_DV_M1_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

        //G10 - i+3
        pointer1 = &lbModel.fTemp10[3][lbModel.G10_DV_M1_M1_M1];
        pointer2 += 4;
        _temp1 = LOAD_PD(pointer1);
        _temp2 = LOAD_PD(pointer2);
        _temp2 = MUL_PD(_temp2, _temp3);
        _temp1 = ADD_PD(_temp1, _temp2);
        STORE_PD(pointer2, _temp1);

      }

}

template<typename dataType1>
void getfTempFSIMD(lbmRD3Q41<dataType1> &lbModel,
                   dataType1 *rho,
                   dataType1 F1,
                   dataType1 F2,
                   dataType1 F3) {
  SIMD_REG _RHOTHETA0, _temp1, _temp2, _temp3;
  SIMD_REG _F1, _F2, _F3, _twoReg, _temp4, _temp5;
  SIMD_REG _temp6;
  dataType1 *pointer1;
  alignas(32) dataType1 tempArray[4];

  pointer1 = &rho[0];
  _RHOTHETA0 = LOAD_PD(pointer1);
  _temp1 = SET1_PD(lbModel.oneByTheta0);
  _RHOTHETA0 = MUL_PD(_RHOTHETA0, _temp1);

  _F1 = SET1_PD(F1);
  _F2 = SET1_PD(F2);
  _F3 = SET1_PD(F3);
  _twoReg = SET1_PD(2.0);

  lbModel.forceTemp0[0][0] = 0.0;
  lbModel.forceTemp0[1][0] = 0.0;
  lbModel.forceTemp0[2][0] = 0.0;
  lbModel.forceTemp0[3][0] = 0.0;

// 1 Mag P and 1 Mag M
  _temp1 = SET1_PD(lbModel.wt[lbModel.DV_ZERO_ZERO_P1]);
  _temp1 = MUL_PD(_RHOTHETA0, _temp1);    // wt*rho*oneByTheta0

  pointer1 = &tempArray[0];

  _temp2 = MUL_PD(_temp1, _F3);
  STORE_PD(pointer1, _temp2);
  lbModel.forceTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1] = tempArray[0];
  lbModel.forceTemp1[1][lbModel.G1_DV_ZERO_ZERO_P1] = tempArray[1];
  lbModel.forceTemp1[2][lbModel.G1_DV_ZERO_ZERO_P1] = tempArray[2];
  lbModel.forceTemp1[3][lbModel.G1_DV_ZERO_ZERO_P1] = tempArray[3];

  _temp2 = MUL_PD(_temp1, _F2);
  STORE_PD(pointer1, _temp2);
  lbModel.forceTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO] = tempArray[0];
  lbModel.forceTemp5[1][lbModel.G5_DV_ZERO_P1_ZERO] = tempArray[1];
  lbModel.forceTemp5[2][lbModel.G5_DV_ZERO_P1_ZERO] = tempArray[2];
  lbModel.forceTemp5[3][lbModel.G5_DV_ZERO_P1_ZERO] = tempArray[3];

  _temp2 = MUL_PD(_temp1, _F1);
  STORE_PD(pointer1, _temp2);
  lbModel.forceTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO] = tempArray[0];
  lbModel.forceTemp5[1][lbModel.G5_DV_P1_ZERO_ZERO] = tempArray[1];
  lbModel.forceTemp5[2][lbModel.G5_DV_P1_ZERO_ZERO] = tempArray[2];
  lbModel.forceTemp5[3][lbModel.G5_DV_P1_ZERO_ZERO] = tempArray[3];

  _temp3 = SET1_PD(-1.0);
  _temp1 = MUL_PD(_temp3, _temp1);     // -1.0 * wt*rho*oneByTheta0

  _temp2 = MUL_PD(_temp1, _F3);
  STORE_PD(pointer1, _temp2);// G2_DV_ZERO_ZERO_M1
  lbModel.forceTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1] = tempArray[0];
  lbModel.forceTemp2[1][lbModel.G2_DV_ZERO_ZERO_M1] = tempArray[1];
  lbModel.forceTemp2[2][lbModel.G2_DV_ZERO_ZERO_M1] = tempArray[2];
  lbModel.forceTemp2[3][lbModel.G2_DV_ZERO_ZERO_M1] = tempArray[3];

  _temp2 = MUL_PD(_temp1, _F2);
  STORE_PD(pointer1, _temp2);//G6_DV_ZERO_M1_ZERO
  lbModel.forceTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO] = tempArray[0];
  lbModel.forceTemp6[1][lbModel.G6_DV_ZERO_M1_ZERO] = tempArray[1];
  lbModel.forceTemp6[2][lbModel.G6_DV_ZERO_M1_ZERO] = tempArray[2];
  lbModel.forceTemp6[3][lbModel.G6_DV_ZERO_M1_ZERO] = tempArray[3];

  _temp2 = MUL_PD(_temp1, _F1);
  STORE_PD(pointer1, _temp2);//G6_DV_M1_ZERO_ZERO
  lbModel.forceTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO] = tempArray[0];
  lbModel.forceTemp6[1][lbModel.G6_DV_M1_ZERO_ZERO] = tempArray[1];
  lbModel.forceTemp6[2][lbModel.G6_DV_M1_ZERO_ZERO] = tempArray[2];
  lbModel.forceTemp6[3][lbModel.G6_DV_M1_ZERO_ZERO] = tempArray[3];

// 2 Mag P and 2 Mag M
  _temp1 = SET1_PD(lbModel.wt[lbModel.DV_ZERO_ZERO_P2]);
  _temp1 = MUL_PD(_RHOTHETA0, _temp1);    // wt*rho*oneByTheta0
  _temp1 = MUL_PD(_twoReg, _temp1);       // 2.0*wt*rho*oneByTheta0

  _temp2 = MUL_PD(_temp1, _F3);
  STORE_PD(pointer1, _temp2);
  lbModel.forceTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2] = tempArray[0];
  lbModel.forceTemp1[1][lbModel.G1_DV_ZERO_ZERO_P2] = tempArray[1];
  lbModel.forceTemp1[2][lbModel.G1_DV_ZERO_ZERO_P2] = tempArray[2];
  lbModel.forceTemp1[3][lbModel.G1_DV_ZERO_ZERO_P2] = tempArray[3];

  _temp2 = MUL_PD(_temp1, _F2);
  STORE_PD(pointer1, _temp2);
  lbModel.forceTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO] = tempArray[0];
  lbModel.forceTemp1[1][lbModel.G1_DV_ZERO_P2_ZERO] = tempArray[1];
  lbModel.forceTemp1[2][lbModel.G1_DV_ZERO_P2_ZERO] = tempArray[2];
  lbModel.forceTemp1[3][lbModel.G1_DV_ZERO_P2_ZERO] = tempArray[3];

  _temp2 = MUL_PD(_temp1, _F1);
  STORE_PD(pointer1, _temp2);
  lbModel.forceTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO] = tempArray[0];
  lbModel.forceTemp1[1][lbModel.G1_DV_P2_ZERO_ZERO] = tempArray[1];
  lbModel.forceTemp1[2][lbModel.G1_DV_P2_ZERO_ZERO] = tempArray[2];
  lbModel.forceTemp1[3][lbModel.G1_DV_P2_ZERO_ZERO] = tempArray[3];

  _temp3 = SET1_PD(-1.0);
  _temp1 = MUL_PD(_temp3, _temp1);     // -2.0 * wt*rho*oneByTheta0

  _temp2 = MUL_PD(_temp1, _F3);
  STORE_PD(pointer1, _temp2); //G2_DV_ZERO_ZERO_M2
  lbModel.forceTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2] = tempArray[0];
  lbModel.forceTemp2[1][lbModel.G2_DV_ZERO_ZERO_M2] = tempArray[1];
  lbModel.forceTemp2[2][lbModel.G2_DV_ZERO_ZERO_M2] = tempArray[2];
  lbModel.forceTemp2[3][lbModel.G2_DV_ZERO_ZERO_M2] = tempArray[3];

  _temp2 = MUL_PD(_temp1, _F2);
  STORE_PD(pointer1, _temp2); // G2_DV_ZERO_M2_ZERO
  lbModel.forceTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO] = tempArray[0];
  lbModel.forceTemp2[1][lbModel.G2_DV_ZERO_M2_ZERO] = tempArray[1];
  lbModel.forceTemp2[2][lbModel.G2_DV_ZERO_M2_ZERO] = tempArray[2];
  lbModel.forceTemp2[3][lbModel.G2_DV_ZERO_M2_ZERO] = tempArray[3];

  _temp2 = MUL_PD(_temp1, _F1);
  STORE_PD(pointer1, _temp2); // G2_DV_M2_ZERO_ZERO
  lbModel.forceTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO] = tempArray[0];
  lbModel.forceTemp2[1][lbModel.G2_DV_M2_ZERO_ZERO] = tempArray[1];
  lbModel.forceTemp2[2][lbModel.G2_DV_M2_ZERO_ZERO] = tempArray[2];
  lbModel.forceTemp2[3][lbModel.G2_DV_M2_ZERO_ZERO] = tempArray[3];

  // FCC
  _temp1 = SET1_PD(lbModel.wt[lbModel.DV_ZERO_P1_P1]);
  _temp1 = MUL_PD(_RHOTHETA0, _temp1);    // wt*rho*oneByTheta0

  _temp2 = ADD_PD(_F2, _F3);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); //G3_DV_ZERO_P1_P1
  lbModel.forceTemp3[0][lbModel.G3_DV_ZERO_P1_P1] = tempArray[0];
  lbModel.forceTemp3[1][lbModel.G3_DV_ZERO_P1_P1] = tempArray[1];
  lbModel.forceTemp3[2][lbModel.G3_DV_ZERO_P1_P1] = tempArray[2];
  lbModel.forceTemp3[3][lbModel.G3_DV_ZERO_P1_P1] = tempArray[3];

  _temp2 = SUB_PD(_F3, _F2);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); //G3_DV_ZERO_M1_P1
  lbModel.forceTemp3[0][lbModel.G3_DV_ZERO_M1_P1] = tempArray[0];
  lbModel.forceTemp3[1][lbModel.G3_DV_ZERO_M1_P1] = tempArray[1];
  lbModel.forceTemp3[2][lbModel.G3_DV_ZERO_M1_P1] = tempArray[2];
  lbModel.forceTemp3[3][lbModel.G3_DV_ZERO_M1_P1] = tempArray[3];

  _temp2 = ADD_PD(_F1, _F3);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); // G3_DV_P1_ZERO_P1
  lbModel.forceTemp3[0][lbModel.G3_DV_P1_ZERO_P1] = tempArray[0];
  lbModel.forceTemp3[1][lbModel.G3_DV_P1_ZERO_P1] = tempArray[1];
  lbModel.forceTemp3[2][lbModel.G3_DV_P1_ZERO_P1] = tempArray[2];
  lbModel.forceTemp3[3][lbModel.G3_DV_P1_ZERO_P1] = tempArray[3];

  _temp2 = SUB_PD(_F3, _F1);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); // G3_DV_M1_ZERO_P1
  lbModel.forceTemp3[0][lbModel.G3_DV_M1_ZERO_P1] = tempArray[0];
  lbModel.forceTemp3[1][lbModel.G3_DV_M1_ZERO_P1] = tempArray[1];
  lbModel.forceTemp3[2][lbModel.G3_DV_M1_ZERO_P1] = tempArray[2];
  lbModel.forceTemp3[3][lbModel.G3_DV_M1_ZERO_P1] = tempArray[3];

  _temp2 = ADD_PD(_F1, _F2);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); // G5_DV_P1_P1_ZERO
  lbModel.forceTemp5[0][lbModel.G5_DV_P1_P1_ZERO] = tempArray[0];
  lbModel.forceTemp5[1][lbModel.G5_DV_P1_P1_ZERO] = tempArray[1];
  lbModel.forceTemp5[2][lbModel.G5_DV_P1_P1_ZERO] = tempArray[2];
  lbModel.forceTemp5[3][lbModel.G5_DV_P1_P1_ZERO] = tempArray[3];

  _temp2 = SUB_PD(_F2, _F1);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); // G5_DV_M1_P1_ZERO
  lbModel.forceTemp5[0][lbModel.G5_DV_M1_P1_ZERO] = tempArray[0];
  lbModel.forceTemp5[1][lbModel.G5_DV_M1_P1_ZERO] = tempArray[1];
  lbModel.forceTemp5[2][lbModel.G5_DV_M1_P1_ZERO] = tempArray[2];
  lbModel.forceTemp5[3][lbModel.G5_DV_M1_P1_ZERO] = tempArray[3];

  _temp1 = MUL_PD(_temp3, _temp1);     // -1.0 * wt*rho*oneByTheta0

  _temp2 = ADD_PD(_F2, _F3);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); //G4_DV_ZERO_M1_M1
  lbModel.forceTemp4[0][lbModel.G4_DV_ZERO_M1_M1] = tempArray[0];
  lbModel.forceTemp4[1][lbModel.G4_DV_ZERO_M1_M1] = tempArray[1];
  lbModel.forceTemp4[2][lbModel.G4_DV_ZERO_M1_M1] = tempArray[2];
  lbModel.forceTemp4[3][lbModel.G4_DV_ZERO_M1_M1] = tempArray[3];

  _temp2 = SUB_PD(_F3, _F2);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); //G4_DV_ZERO_P1_M1
  lbModel.forceTemp4[0][lbModel.G4_DV_ZERO_P1_M1] = tempArray[0];
  lbModel.forceTemp4[1][lbModel.G4_DV_ZERO_P1_M1] = tempArray[1];
  lbModel.forceTemp4[2][lbModel.G4_DV_ZERO_P1_M1] = tempArray[2];
  lbModel.forceTemp4[3][lbModel.G4_DV_ZERO_P1_M1] = tempArray[3];

  _temp2 = ADD_PD(_F1, _F3);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); // G4_DV_M1_ZERO_M1
  lbModel.forceTemp4[0][lbModel.G4_DV_M1_ZERO_M1] = tempArray[0];
  lbModel.forceTemp4[1][lbModel.G4_DV_M1_ZERO_M1] = tempArray[1];
  lbModel.forceTemp4[2][lbModel.G4_DV_M1_ZERO_M1] = tempArray[2];
  lbModel.forceTemp4[3][lbModel.G4_DV_M1_ZERO_M1] = tempArray[3];

  _temp2 = SUB_PD(_F3, _F1);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); // G4_DV_P1_ZERO_M1
  lbModel.forceTemp4[0][lbModel.G4_DV_P1_ZERO_M1] = tempArray[0];
  lbModel.forceTemp4[1][lbModel.G4_DV_P1_ZERO_M1] = tempArray[1];
  lbModel.forceTemp4[2][lbModel.G4_DV_P1_ZERO_M1] = tempArray[2];
  lbModel.forceTemp4[3][lbModel.G4_DV_P1_ZERO_M1] = tempArray[3];

  _temp2 = ADD_PD(_F1, _F2);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); // G6_DV_M1_M1_ZERO
  lbModel.forceTemp6[0][lbModel.G6_DV_M1_M1_ZERO] = tempArray[0];
  lbModel.forceTemp6[1][lbModel.G6_DV_M1_M1_ZERO] = tempArray[1];
  lbModel.forceTemp6[2][lbModel.G6_DV_M1_M1_ZERO] = tempArray[2];
  lbModel.forceTemp6[3][lbModel.G6_DV_M1_M1_ZERO] = tempArray[3];

  _temp2 = SUB_PD(_F2, _F1);
  _temp2 = MUL_PD(_temp1, _temp2);
  STORE_PD(pointer1, _temp2); // G6_DV_P1_M1_ZERO
  lbModel.forceTemp6[0][lbModel.G6_DV_P1_M1_ZERO] = tempArray[0];
  lbModel.forceTemp6[1][lbModel.G6_DV_P1_M1_ZERO] = tempArray[1];
  lbModel.forceTemp6[2][lbModel.G6_DV_P1_M1_ZERO] = tempArray[2];
  lbModel.forceTemp6[3][lbModel.G6_DV_P1_M1_ZERO] = tempArray[3];

  // BCC and BCC1
  _temp5 = SET1_PD(0.5);
  _temp1 = SET1_PD(lbModel.wt[lbModel.DV_P_P_P]);
  _temp1 = MUL_PD(_RHOTHETA0, _temp1);//  wt*rho*oneByTheta0 - BCC
  _temp1 = MUL_PD(_temp5, _temp1);//  0.5*wt*rho*oneByTheta0 - BCC

  _temp4 = SET1_PD(lbModel.wt[lbModel.DV_P1_P1_P1]);
  _temp4 = MUL_PD(_RHOTHETA0, _temp4);//  wt*rho*oneByTheta0 - BCC1

  _temp2 = ADD_PD(_F1, _F2);
  _temp2 = ADD_PD(_temp2, _F3);

  _temp6 = MUL_PD(_temp2, _temp4);
  STORE_PD(pointer1, _temp6); // G9_DV_P1_P1_P1
  lbModel.forceTemp9[0][lbModel.G9_DV_P1_P1_P1] = tempArray[0];
  lbModel.forceTemp9[1][lbModel.G9_DV_P1_P1_P1] = tempArray[1];
  lbModel.forceTemp9[2][lbModel.G9_DV_P1_P1_P1] = tempArray[2];
  lbModel.forceTemp9[3][lbModel.G9_DV_P1_P1_P1] = tempArray[3];

  _temp2 = MUL_PD(_temp2, _temp1);
  STORE_PD(pointer1, _temp2); // G7_DV_P_P_P
  lbModel.forceTemp7[0][lbModel.G7_DV_P_P_P] = tempArray[0];
  lbModel.forceTemp7[1][lbModel.G7_DV_P_P_P] = tempArray[1];
  lbModel.forceTemp7[2][lbModel.G7_DV_P_P_P] = tempArray[2];
  lbModel.forceTemp7[3][lbModel.G7_DV_P_P_P] = tempArray[3];

  _temp2 = SUB_PD(_F2, _F1);
  _temp2 = ADD_PD(_temp2, _F3);

  _temp6 = MUL_PD(_temp2, _temp4);
  STORE_PD(pointer1, _temp6); // G9_DV_M1_P1_P1
  lbModel.forceTemp9[0][lbModel.G9_DV_M1_P1_P1] = tempArray[0];
  lbModel.forceTemp9[1][lbModel.G9_DV_M1_P1_P1] = tempArray[1];
  lbModel.forceTemp9[2][lbModel.G9_DV_M1_P1_P1] = tempArray[2];
  lbModel.forceTemp9[3][lbModel.G9_DV_M1_P1_P1] = tempArray[3];

  _temp2 = MUL_PD(_temp2, _temp1);
  STORE_PD(pointer1, _temp2); //  G7_DV_M_P_P
  lbModel.forceTemp7[0][lbModel.G7_DV_M_P_P] = tempArray[0];
  lbModel.forceTemp7[1][lbModel.G7_DV_M_P_P] = tempArray[1];
  lbModel.forceTemp7[2][lbModel.G7_DV_M_P_P] = tempArray[2];
  lbModel.forceTemp7[3][lbModel.G7_DV_M_P_P] = tempArray[3];

  _temp2 = SUB_PD(_F3, _F2);
  _temp2 = SUB_PD(_temp2, _F1);

  _temp6 = MUL_PD(_temp2, _temp4);
  STORE_PD(pointer1, _temp6); // G9_DV_M1_M1_P1
  lbModel.forceTemp9[0][lbModel.G9_DV_M1_M1_P1] = tempArray[0];
  lbModel.forceTemp9[1][lbModel.G9_DV_M1_M1_P1] = tempArray[1];
  lbModel.forceTemp9[2][lbModel.G9_DV_M1_M1_P1] = tempArray[2];
  lbModel.forceTemp9[3][lbModel.G9_DV_M1_M1_P1] = tempArray[3];

  _temp2 = MUL_PD(_temp2, _temp1);
  STORE_PD(pointer1, _temp2); // G7_DV_M_M_P
  lbModel.forceTemp7[0][lbModel.G7_DV_M_M_P] = tempArray[0];
  lbModel.forceTemp7[1][lbModel.G7_DV_M_M_P] = tempArray[1];
  lbModel.forceTemp7[2][lbModel.G7_DV_M_M_P] = tempArray[2];
  lbModel.forceTemp7[3][lbModel.G7_DV_M_M_P] = tempArray[3];

  _temp2 = SUB_PD(_F1, _F2);
  _temp2 = ADD_PD(_temp2, _F3);

  _temp6 = MUL_PD(_temp2, _temp4);
  STORE_PD(pointer1, _temp6);  // G9_DV_P1_M1_P1
  lbModel.forceTemp9[0][lbModel.G9_DV_P1_M1_P1] = tempArray[0];
  lbModel.forceTemp9[1][lbModel.G9_DV_P1_M1_P1] = tempArray[1];
  lbModel.forceTemp9[2][lbModel.G9_DV_P1_M1_P1] = tempArray[2];
  lbModel.forceTemp9[3][lbModel.G9_DV_P1_M1_P1] = tempArray[3];

  _temp2 = MUL_PD(_temp2, _temp1);
  STORE_PD(pointer1, _temp2);   // G7_DV_P_M_P
  lbModel.forceTemp7[0][lbModel.G7_DV_P_M_P] = tempArray[0];
  lbModel.forceTemp7[1][lbModel.G7_DV_P_M_P] = tempArray[1];
  lbModel.forceTemp7[2][lbModel.G7_DV_P_M_P] = tempArray[2];
  lbModel.forceTemp7[3][lbModel.G7_DV_P_M_P] = tempArray[3];

  _temp1 = MUL_PD(_temp3, _temp1);     // -0.5 * wt*rho*oneByTheta0
  _temp4 = MUL_PD(_temp3, _temp4);     // -1.0 * wt*rho*oneByTheta0

  _temp2 = ADD_PD(_F1, _F2);
  _temp2 = ADD_PD(_temp2, _F3);

  _temp6 = MUL_PD(_temp2, _temp4);
  STORE_PD(pointer1, _temp6);    //G10_DV_M1_M1_M1
  lbModel.forceTemp10[0][lbModel.G10_DV_M1_M1_M1] = tempArray[0];
  lbModel.forceTemp10[1][lbModel.G10_DV_M1_M1_M1] = tempArray[1];
  lbModel.forceTemp10[2][lbModel.G10_DV_M1_M1_M1] = tempArray[2];
  lbModel.forceTemp10[3][lbModel.G10_DV_M1_M1_M1] = tempArray[3];

  _temp2 = MUL_PD(_temp2, _temp1);
  STORE_PD(pointer1, _temp2);  // G8_DV_M_M_M
  lbModel.forceTemp8[0][lbModel.G8_DV_M_M_M] = tempArray[0];
  lbModel.forceTemp8[1][lbModel.G8_DV_M_M_M] = tempArray[1];
  lbModel.forceTemp8[2][lbModel.G8_DV_M_M_M] = tempArray[2];
  lbModel.forceTemp8[3][lbModel.G8_DV_M_M_M] = tempArray[3];

  _temp2 = SUB_PD(_F2, _F1);
  _temp2 = ADD_PD(_temp2, _F3);

  _temp6 = MUL_PD(_temp2, _temp4);
  STORE_PD(pointer1, _temp6); // G10_DV_P1_M1_M1
  lbModel.forceTemp10[0][lbModel.G10_DV_P1_M1_M1] = tempArray[0];
  lbModel.forceTemp10[1][lbModel.G10_DV_P1_M1_M1] = tempArray[1];
  lbModel.forceTemp10[2][lbModel.G10_DV_P1_M1_M1] = tempArray[2];
  lbModel.forceTemp10[3][lbModel.G10_DV_P1_M1_M1] = tempArray[3];

  _temp2 = MUL_PD(_temp2, _temp1);
  STORE_PD(pointer1, _temp2); // G8_DV_P_M_M
  lbModel.forceTemp8[0][lbModel.G8_DV_P_M_M] = tempArray[0];
  lbModel.forceTemp8[1][lbModel.G8_DV_P_M_M] = tempArray[1];
  lbModel.forceTemp8[2][lbModel.G8_DV_P_M_M] = tempArray[2];
  lbModel.forceTemp8[3][lbModel.G8_DV_P_M_M] = tempArray[3];

  _temp2 = SUB_PD(_F3, _F2);
  _temp2 = SUB_PD(_temp2, _F1);

  _temp6 = MUL_PD(_temp2, _temp4);
  STORE_PD(pointer1, _temp6); // G10_DV_P1_P1_M1
  lbModel.forceTemp10[0][lbModel.G10_DV_P1_P1_M1] = tempArray[0];
  lbModel.forceTemp10[1][lbModel.G10_DV_P1_P1_M1] = tempArray[1];
  lbModel.forceTemp10[2][lbModel.G10_DV_P1_P1_M1] = tempArray[2];
  lbModel.forceTemp10[3][lbModel.G10_DV_P1_P1_M1] = tempArray[3];

  _temp2 = MUL_PD(_temp2, _temp1);
  STORE_PD(pointer1, _temp2);  // G8_DV_P_P_M
  lbModel.forceTemp8[0][lbModel.G8_DV_P_P_M] = tempArray[0];
  lbModel.forceTemp8[1][lbModel.G8_DV_P_P_M] = tempArray[1];
  lbModel.forceTemp8[2][lbModel.G8_DV_P_P_M] = tempArray[2];
  lbModel.forceTemp8[3][lbModel.G8_DV_P_P_M] = tempArray[3];

  _temp2 = SUB_PD(_F1, _F2);
  _temp2 = ADD_PD(_temp2, _F3);

  _temp6 = MUL_PD(_temp2, _temp4);
  STORE_PD(pointer1, _temp6); // G10_DV_M1_P1_M1
  lbModel.forceTemp10[0][lbModel.G10_DV_M1_P1_M1] = tempArray[0];
  lbModel.forceTemp10[1][lbModel.G10_DV_M1_P1_M1] = tempArray[1];
  lbModel.forceTemp10[2][lbModel.G10_DV_M1_P1_M1] = tempArray[2];
  lbModel.forceTemp10[3][lbModel.G10_DV_M1_P1_M1] = tempArray[3];

  _temp2 = MUL_PD(_temp2, _temp1);
  STORE_PD(pointer1, _temp2); // G8_DV_M_P_M
  lbModel.forceTemp8[0][lbModel.G8_DV_M_P_M] = tempArray[0];
  lbModel.forceTemp8[1][lbModel.G8_DV_M_P_M] = tempArray[1];
  lbModel.forceTemp8[2][lbModel.G8_DV_M_P_M] = tempArray[2];
  lbModel.forceTemp8[3][lbModel.G8_DV_M_P_M] = tempArray[3];
}

template<int N, int numblock, typename dataType1>
void collideWithForceSIMD(lbmRD3Q41<dataType1> &lbModel,
                          gridBCC3D<N, numblock, dataType1> &myGrid,
                          int VECT_LENGTH,
                          dataType1 twoBeta,
                          dataType1 tau,
                          dataType1 F1,
                          dataType1 F2,
                          dataType1 F3,
                          dataType1 dt) {
  alignas(32) dataType1 rho[VECT_LENGTH];
  alignas(32) dataType1 uX[VECT_LENGTH];
  alignas(32) dataType1 uY[VECT_LENGTH];
  alignas(32) dataType1 uZ[VECT_LENGTH];
  alignas(32) dataType1 theta[VECT_LENGTH];

  dataType1 twoBetaTau = twoBeta * tau;
  dataType1 oneByTheta0 = 1.0 / lbModel.theta0;

  SIMD_REG _temp1, _temp2, _temp3;
  SIMD_REG _temp4, _temp5, _temp6;
  SIMD_REG _temp7, _temp8;

  dataType1 oneMinustwoBeta = 1.0 - twoBeta;

  _temp1 = SET1_PD(twoBetaTau);    // twoBetaTau
  _temp2 = SET1_PD(twoBeta);       // twoBeta
  _temp3 = SET1_PD(oneMinustwoBeta);// oneMinustwoBeta

  dataType1 *pointer1, *pointer2, *pointer3;

  for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++) {
    for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++) {
      for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1 = i1 + 4) {
        getHydroMomentsFromNodeWithForce(lbModel, myGrid,
                                         VECT_LENGTH,
                                         i1, i2, i3, rho,
                                         uX, uY, uZ, theta,
                                         F1, F2, F3, dt);

//        for (int index = 0; index < VECT_LENGTH; index++)
//          theta[index] = lbModel.theta0;

        getFEqSIMD(lbModel, VECT_LENGTH, rho, uX, uY, uZ, theta);
        getfTempFSIMD(lbModel, rho, F1, F2, F3);

        ///////////
        // CENTER /
        ///////////

        for (int index = 0; index < VECT_LENGTH; index++) {
          myGrid(i1 + index, i2, i3, lbModel.G0, myGrid.node[lbModel.G0],
                 lbModel.CENTER_DV_ZERO_ZERO_ZERO)
              = oneMinustwoBeta *
              myGrid(i1 + index, i2, i3, lbModel.G0, myGrid.node[lbModel.G0],
                     lbModel.CENTER_DV_ZERO_ZERO_ZERO)
              + twoBeta
                  * lbModel.fTemp0[index][lbModel.CENTER_DV_ZERO_ZERO_ZERO];

          /////////
          // G1 //
          /////////
          //G1 - i
          pointer1 = &lbModel.fTemp1[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G1,
                             myGrid.node[lbModel.G1], 0);
          pointer3 = &lbModel.forceTemp1[index][0];
          _temp5 = LOAD_PD(pointer1);      // fEq
          _temp6 = LOAD_PD(pointer2);      // G1
          _temp7 = LOAD_PD(pointer3);      // fTempF
          // twoBeta*fEq
          _temp5 = MUL_PD(_temp2, _temp5);
          // oneMinustwoBeta*SC1
          _temp6 = MUL_PD(_temp3, _temp6);
          // twoBetaTau*fTempF
          _temp7 = MUL_PD(_temp1, _temp7);
          // oneMinustwoBeta*SC1+twoBeta*fEq
          _temp8 = ADD_PD(_temp5, _temp6);
          // oneMinustwoBeta*SC1+twoBeta*fEq +twoBetaTau*fTempF
          _temp8 = ADD_PD(_temp7, _temp8);
          // write it back to G1
          STORE_PD(pointer2, _temp8);

          /////////
          // G2 //
          /////////
          //G2 - i
          pointer1 = &lbModel.fTemp2[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G2,
                             myGrid.node[lbModel.G2], 0);
          pointer3 = &lbModel.forceTemp2[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          // G3 //
          /////////
          //G3 - i
          pointer1 = &lbModel.fTemp3[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G3,
                             myGrid.node[lbModel.G3], 0);
          pointer3 = &lbModel.forceTemp3[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G4 //
          /////////
          //G4 - i
          pointer1 = &lbModel.fTemp4[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G4,
                             myGrid.node[lbModel.G4], 0);
          pointer3 = &lbModel.forceTemp4[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G5 //
          /////////
          //G5 - i
          pointer1 = &lbModel.fTemp5[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G5,
                             myGrid.node[lbModel.G5], 0);
          pointer3 = &lbModel.forceTemp5[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G6 //
          /////////
          //G6 - i
          pointer1 = &lbModel.fTemp6[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G6,
                             myGrid.node[lbModel.G6], 0);
          pointer3 = &lbModel.forceTemp6[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G7 //
          /////////
          //G7 - i
          pointer1 = &lbModel.fTemp7[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G7,
                             myGrid.node[lbModel.G7], 0);
          pointer3 = &lbModel.forceTemp7[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G8 //
          /////////
          //G8 - i
          pointer1 = &lbModel.fTemp8[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G8,
                             myGrid.node[lbModel.G8], 0);
          pointer3 = &lbModel.forceTemp8[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G9 //
          /////////
          //G9 - i
          pointer1 = &lbModel.fTemp9[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G9,
                             myGrid.node[lbModel.G9], 0);
          pointer3 = &lbModel.forceTemp9[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G10 //
          /////////
          //G10 - i
          pointer1 = &lbModel.fTemp10[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G10,
                             myGrid.node[lbModel.G10], 0);
          pointer3 = &lbModel.forceTemp10[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
        }
      }
    }
  }

  for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++) {
    for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++) {
      for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1 = i1 + 4) {
        getHydroMomentsFromCellWithForce(lbModel, myGrid,
                                         VECT_LENGTH,
                                         i1, i2, i3, rho,
                                         uX, uY, uZ, theta,
                                         F1, F2, F3, dt);

//        for (int index = 0; index < VECT_LENGTH; index++)
//          theta[index] = lbModel.theta0;

        getFEqSIMD(lbModel, VECT_LENGTH, rho, uX, uY, uZ, theta);
        getfTempFSIMD(lbModel, rho, F1, F2, F3);

        ///////////
        // CENTER /
        ///////////

        for (int index = 0; index < VECT_LENGTH; index++) {
          myGrid(i1 + index, i2, i3, lbModel.G0, myGrid.cell[lbModel.G0],
                 lbModel.CENTER_DV_ZERO_ZERO_ZERO)
              = oneMinustwoBeta *
              myGrid(i1 + index, i2, i3, lbModel.G0, myGrid.cell[lbModel.G0],
                     lbModel.CENTER_DV_ZERO_ZERO_ZERO)
              + twoBeta
                  * lbModel.fTemp0[index][lbModel.CENTER_DV_ZERO_ZERO_ZERO];

          /////////
          // G1 //
          /////////
          //G1 - i
          pointer1 = &lbModel.fTemp1[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G1,
                             myGrid.cell[lbModel.G1], 0);
          pointer3 = &lbModel.forceTemp1[index][0];
          _temp5 = LOAD_PD(pointer1);      // fEq
          _temp6 = LOAD_PD(pointer2);      // G1
          _temp7 = LOAD_PD(pointer3);      // fTempF
          // twoBeta*fEq
          _temp5 = MUL_PD(_temp2, _temp5);
          // oneMinustwoBeta*SC1
          _temp6 = MUL_PD(_temp3, _temp6);
          // twoBetaTau*fTempF
          _temp7 = MUL_PD(_temp1, _temp7);
          // oneMinustwoBeta*SC1+twoBeta*fEq
          _temp8 = ADD_PD(_temp5, _temp6);
          // oneMinustwoBeta*SC1+twoBeta*fEq +twoBetaTau*fTempF
          _temp8 = ADD_PD(_temp7, _temp8);
          // write it back to G1
          STORE_PD(pointer2, _temp8);

          /////////
          // G2 //
          /////////
          //G2 - i
          pointer1 = &lbModel.fTemp2[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G2,
                             myGrid.cell[lbModel.G2], 0);
          pointer3 = &lbModel.forceTemp2[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          // G3 //
          /////////
          //G3 - i
          pointer1 = &lbModel.fTemp3[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G3,
                             myGrid.cell[lbModel.G3], 0);
          pointer3 = &lbModel.forceTemp3[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G4 //
          /////////
          //G4 - i
          pointer1 = &lbModel.fTemp4[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G4,
                             myGrid.cell[lbModel.G4], 0);
          pointer3 = &lbModel.forceTemp4[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G5 //
          /////////
          //G5 - i
          pointer1 = &lbModel.fTemp5[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G5,
                             myGrid.cell[lbModel.G5], 0);
          pointer3 = &lbModel.forceTemp5[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G6 //
          /////////
          //G6 - i
          pointer1 = &lbModel.fTemp6[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G6,
                             myGrid.cell[lbModel.G6], 0);
          pointer3 = &lbModel.forceTemp6[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G7 //
          /////////
          //G7 - i
          pointer1 = &lbModel.fTemp7[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G7,
                             myGrid.cell[lbModel.G7], 0);
          pointer3 = &lbModel.forceTemp7[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G8 //
          /////////
          //G8 - i
          pointer1 = &lbModel.fTemp8[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G8,
                             myGrid.cell[lbModel.G8], 0);
          pointer3 = &lbModel.forceTemp8[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G9 //
          /////////
          //G9 - i
          pointer1 = &lbModel.fTemp9[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G9,
                             myGrid.cell[lbModel.G9], 0);
          pointer3 = &lbModel.forceTemp9[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
          /////////
          // G10 //
          /////////
          //G10 - i
          pointer1 = &lbModel.fTemp10[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G10,
                             myGrid.cell[lbModel.G10], 0);
          pointer3 = &lbModel.forceTemp10[index][0];
          _temp5 = LOAD_PD(pointer1);
          _temp6 = LOAD_PD(pointer2);
          _temp7 = LOAD_PD(pointer3);
          _temp5 = MUL_PD(_temp2, _temp5);
          _temp6 = MUL_PD(_temp3, _temp6);
          _temp7 = MUL_PD(_temp1, _temp7);
          _temp8 = ADD_PD(_temp5, _temp6);
          _temp8 = ADD_PD(_temp7, _temp8);
          STORE_PD(pointer2, _temp8);
        }
      }
    }
  }

}


template<int N, int numblock, typename dataType1>
void get_xi_SIMD_Node(lbmRD3Q41<dataType1> &lbModel,
                      gridBCC3D<N, numblock, dataType1> &myGrid,
                      int VECT_LENGTH,
                      int i1, int i2, int i3,
                      dataType1 x_SIMD_i[][4]
){
  for (int index = 0; index < VECT_LENGTH; index++) {
    x_SIMD_i[lbModel.DV_ZERO_ZERO_ZERO][index] =
      lbModel.fTemp0 [index][lbModel.CENTER_DV_ZERO_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G0, myGrid.node[lbModel.G0],
             lbModel.CENTER_DV_ZERO_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_ZERO_P1][index] =
      lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_ZERO_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G1, myGrid.node[lbModel.G1],
             lbModel.G1_DV_ZERO_ZERO_P1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_ZERO_P2][index] =
      lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_ZERO_P2]/
      myGrid(i1 + index, i2, i3, lbModel.G1, myGrid.node[lbModel.G1],
             lbModel.G1_DV_ZERO_ZERO_P2)  - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_P2_ZERO  ][index] =
      lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_P2_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G1, myGrid.node[lbModel.G1],
             lbModel.G1_DV_ZERO_P2_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_P2_ZERO_ZERO  ][index] =
      lbModel.fTemp1 [index][lbModel.G1_DV_P2_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G1, myGrid.node[lbModel.G1],
             lbModel.G1_DV_P2_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_ZERO_M1][index] =
      lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_ZERO_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G2, myGrid.node[lbModel.G2],
             lbModel.G2_DV_ZERO_ZERO_M1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_ZERO_M2][index] =
      lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_ZERO_M2]/
      myGrid(i1 + index, i2, i3, lbModel.G2, myGrid.node[lbModel.G2],
             lbModel.G2_DV_ZERO_ZERO_M2) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_M2_ZERO][index] =
      lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_M2_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G2, myGrid.node[lbModel.G2],
             lbModel.G2_DV_ZERO_M2_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_M2_ZERO_ZERO][index] =
      lbModel.fTemp2 [index][lbModel.G2_DV_M2_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G2, myGrid.node[lbModel.G2],
             lbModel.G2_DV_M2_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_P1_P1][index] =
      lbModel.fTemp3 [index][lbModel.G3_DV_ZERO_P1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G3, myGrid.node[lbModel.G3],
             lbModel.G3_DV_ZERO_P1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_M1_P1][index] =
      lbModel.fTemp3 [index][lbModel.G3_DV_ZERO_M1_P1]/
       myGrid(i1 + index, i2, i3, lbModel.G3, myGrid.node[lbModel.G3],
             lbModel.G3_DV_ZERO_M1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_ZERO_P1][index] =
      lbModel.fTemp3 [index][lbModel.G3_DV_P1_ZERO_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G3, myGrid.node[lbModel.G3],
             lbModel.G3_DV_P1_ZERO_P1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_ZERO_P1][index] =
      lbModel.fTemp3 [index][lbModel.G3_DV_M1_ZERO_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G3, myGrid.node[lbModel.G3],
             lbModel.G3_DV_M1_ZERO_P1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_M1_M1][index] =
      lbModel.fTemp4 [index][lbModel.G4_DV_ZERO_M1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G4, myGrid.node[lbModel.G4],
             lbModel.G4_DV_ZERO_M1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_P1_M1][index] =
      lbModel.fTemp4 [index][lbModel.G4_DV_ZERO_P1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G4, myGrid.node[lbModel.G4],
             lbModel.G4_DV_ZERO_P1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_ZERO_M1][index] =
      lbModel.fTemp4 [index][lbModel.G4_DV_M1_ZERO_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G4, myGrid.node[lbModel.G4],
             lbModel.G4_DV_M1_ZERO_M1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_ZERO_M1][index] =
      lbModel.fTemp4 [index][lbModel.G4_DV_P1_ZERO_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G4, myGrid.node[lbModel.G4],
             lbModel.G4_DV_P1_ZERO_M1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_P1_ZERO][index] =
      lbModel.fTemp5 [index][lbModel.G5_DV_P1_P1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G5, myGrid.node[lbModel.G5],
             lbModel.G5_DV_P1_P1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_M1_P1_ZERO][index] =
      lbModel.fTemp5 [index][lbModel.G5_DV_M1_P1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G5, myGrid.node[lbModel.G5],
             lbModel.G5_DV_M1_P1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_P1_ZERO][index] =
      lbModel.fTemp5 [index][lbModel.G5_DV_ZERO_P1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G5, myGrid.node[lbModel.G5],
             lbModel.G5_DV_ZERO_P1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_P1_ZERO_ZERO][index] =
      lbModel.fTemp5 [index][lbModel.G5_DV_P1_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G5, myGrid.node[lbModel.G5],
             lbModel.G5_DV_P1_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_M1_M1_ZERO][index] =
      lbModel.fTemp6 [index][lbModel.G6_DV_M1_M1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G6, myGrid.node[lbModel.G6],
             lbModel.G6_DV_M1_M1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_P1_M1_ZERO][index] =
      lbModel.fTemp6 [index][lbModel.G6_DV_P1_M1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G6, myGrid.node[lbModel.G6],
             lbModel.G6_DV_P1_M1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_M1_ZERO][index] =
      lbModel.fTemp6 [index][lbModel.G6_DV_ZERO_M1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G6, myGrid.node[lbModel.G6],
             lbModel.G6_DV_ZERO_M1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_M1_ZERO_ZERO][index] =
      lbModel.fTemp6 [index][lbModel.G6_DV_M1_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G6, myGrid.node[lbModel.G6],
             lbModel.G6_DV_M1_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_P_P_P][index] =
      lbModel.fTemp7 [index][lbModel.G7_DV_P_P_P]/
      myGrid(i1 + index, i2, i3, lbModel.G7, myGrid.node[lbModel.G7],
             lbModel.G7_DV_P_P_P) - 1.0;

    x_SIMD_i[lbModel.DV_M_P_P][index] =
      lbModel.fTemp7 [index][lbModel.G7_DV_M_P_P]/
      myGrid(i1 + index, i2, i3, lbModel.G7, myGrid.node[lbModel.G7],
             lbModel.G7_DV_M_P_P) - 1.0;

    x_SIMD_i[lbModel.DV_M_M_P][index] =
      lbModel.fTemp7 [index][lbModel.G7_DV_M_M_P]/
      myGrid(i1 + index, i2, i3, lbModel.G7, myGrid.node[lbModel.G7],
             lbModel.G7_DV_M_M_P) - 1.0;

    x_SIMD_i[lbModel.DV_P_M_P][index] =
      lbModel.fTemp7 [index][lbModel.G7_DV_P_M_P]/
      myGrid(i1 + index, i2, i3, lbModel.G7, myGrid.node[lbModel.G7],
             lbModel.G7_DV_P_M_P) - 1.0;

    x_SIMD_i[lbModel.DV_M_M_M][index] =
      lbModel.fTemp8 [index][lbModel.G8_DV_M_M_M]/
      myGrid(i1 + index, i2, i3, lbModel.G8, myGrid.node[lbModel.G8],
             lbModel.G8_DV_M_M_M) - 1.0;

    x_SIMD_i[lbModel.DV_P_M_M][index] =
      lbModel.fTemp8 [index][lbModel.G8_DV_P_M_M]/
      myGrid(i1 + index, i2, i3, lbModel.G8, myGrid.node[lbModel.G8],
             lbModel.G8_DV_P_M_M) - 1.0;

    x_SIMD_i[lbModel.DV_P_P_M][index] =
      lbModel.fTemp8 [index][lbModel.G8_DV_P_P_M]/
      myGrid(i1 + index, i2, i3, lbModel.G8, myGrid.node[lbModel.G8],
             lbModel.G8_DV_P_P_M) - 1.0;

    x_SIMD_i[lbModel.DV_M_P_M][index] =
      lbModel.fTemp8 [index][lbModel.G8_DV_M_P_M]/
      myGrid(i1 + index, i2, i3, lbModel.G8, myGrid.node[lbModel.G8],
             lbModel.G8_DV_M_P_M) - 1.0;

    x_SIMD_i[lbModel.DV_P1_P1_P1][index] =
      lbModel.fTemp9 [index][lbModel.G9_DV_P1_P1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G9, myGrid.node[lbModel.G9],
             lbModel.G9_DV_P1_P1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_P1_P1][index] =
      lbModel.fTemp9 [index][lbModel.G9_DV_M1_P1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G9, myGrid.node[lbModel.G9],
             lbModel.G9_DV_M1_P1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_M1_P1][index] =
      lbModel.fTemp9 [index][lbModel.G9_DV_M1_M1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G9, myGrid.node[lbModel.G9],
             lbModel.G9_DV_M1_M1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_M1_P1][index] =
      lbModel.fTemp9 [index][lbModel.G9_DV_P1_M1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G9, myGrid.node[lbModel.G9],
             lbModel.G9_DV_P1_M1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_M1_M1][index] =
      lbModel.fTemp10[index][lbModel.G10_DV_M1_M1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G10, myGrid.node[lbModel.G10],
             lbModel.G10_DV_M1_M1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_M1_M1][index] =
      lbModel.fTemp10[index][lbModel.G10_DV_P1_M1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G10, myGrid.node[lbModel.G10],
             lbModel.G10_DV_P1_M1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_P1_M1][index] =
      lbModel.fTemp10[index][lbModel.G10_DV_P1_P1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G10, myGrid.node[lbModel.G10],
             lbModel.G10_DV_P1_P1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_P1_M1][index] =
      lbModel.fTemp10[index][lbModel.G10_DV_M1_P1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G10, myGrid.node[lbModel.G10],
             lbModel.G10_DV_M1_P1_M1) - 1.0;

  }

}

template<int N, int numblock, typename dataType1>
void get_xi_SIMD_Cell(lbmRD3Q41<dataType1> &lbModel,
                      gridBCC3D<N, numblock, dataType1> &myGrid,
                      int VECT_LENGTH,
                      int i1, int i2, int i3,
                      dataType1 x_SIMD_i[][4]){
  for (int index = 0; index < VECT_LENGTH; index++) {
    x_SIMD_i[lbModel.DV_ZERO_ZERO_ZERO][index] =
      lbModel.fTemp0 [index][lbModel.CENTER_DV_ZERO_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G0, myGrid.cell[lbModel.G0],
             lbModel.CENTER_DV_ZERO_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_ZERO_P1][index] =
      lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_ZERO_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G1, myGrid.cell[lbModel.G1],
             lbModel.G1_DV_ZERO_ZERO_P1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_ZERO_P2][index] =
      lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_ZERO_P2]/
      myGrid(i1 + index, i2, i3, lbModel.G1, myGrid.cell[lbModel.G1],
             lbModel.G1_DV_ZERO_ZERO_P2)  - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_P2_ZERO  ][index] =
      lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_P2_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G1, myGrid.cell[lbModel.G1],
             lbModel.G1_DV_ZERO_P2_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_P2_ZERO_ZERO  ][index] =
      lbModel.fTemp1 [index][lbModel.G1_DV_P2_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G1, myGrid.cell[lbModel.G1],
             lbModel.G1_DV_P2_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_ZERO_M1][index] =
      lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_ZERO_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G2, myGrid.cell[lbModel.G2],
             lbModel.G2_DV_ZERO_ZERO_M1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_ZERO_M2][index] =
      lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_ZERO_M2]/
      myGrid(i1 + index, i2, i3, lbModel.G2, myGrid.cell[lbModel.G2],
             lbModel.G2_DV_ZERO_ZERO_M2) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_M2_ZERO][index] =
      lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_M2_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G2, myGrid.cell[lbModel.G2],
             lbModel.G2_DV_ZERO_M2_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_M2_ZERO_ZERO][index] =
      lbModel.fTemp2 [index][lbModel.G2_DV_M2_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G2, myGrid.cell[lbModel.G2],
             lbModel.G2_DV_M2_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_P1_P1][index] =
      lbModel.fTemp3 [index][lbModel.G3_DV_ZERO_P1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G3, myGrid.cell[lbModel.G3],
             lbModel.G3_DV_ZERO_P1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_M1_P1][index] =
      lbModel.fTemp3 [index][lbModel.G3_DV_ZERO_M1_P1]/
       myGrid(i1 + index, i2, i3, lbModel.G3, myGrid.cell[lbModel.G3],
             lbModel.G3_DV_ZERO_M1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_ZERO_P1][index] =
      lbModel.fTemp3 [index][lbModel.G3_DV_P1_ZERO_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G3, myGrid.cell[lbModel.G3],
             lbModel.G3_DV_P1_ZERO_P1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_ZERO_P1][index] =
      lbModel.fTemp3 [index][lbModel.G3_DV_M1_ZERO_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G3, myGrid.cell[lbModel.G3],
             lbModel.G3_DV_M1_ZERO_P1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_M1_M1][index] =
      lbModel.fTemp4 [index][lbModel.G4_DV_ZERO_M1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G4, myGrid.cell[lbModel.G4],
             lbModel.G4_DV_ZERO_M1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_P1_M1][index] =
      lbModel.fTemp4 [index][lbModel.G4_DV_ZERO_P1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G4, myGrid.cell[lbModel.G4],
             lbModel.G4_DV_ZERO_P1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_ZERO_M1][index] =
      lbModel.fTemp4 [index][lbModel.G4_DV_M1_ZERO_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G4, myGrid.cell[lbModel.G4],
             lbModel.G4_DV_M1_ZERO_M1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_ZERO_M1][index] =
      lbModel.fTemp4 [index][lbModel.G4_DV_P1_ZERO_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G4, myGrid.cell[lbModel.G4],
             lbModel.G4_DV_P1_ZERO_M1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_P1_ZERO][index] =
      lbModel.fTemp5 [index][lbModel.G5_DV_P1_P1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G5, myGrid.cell[lbModel.G5],
             lbModel.G5_DV_P1_P1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_M1_P1_ZERO][index] =
      lbModel.fTemp5 [index][lbModel.G5_DV_M1_P1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G5, myGrid.cell[lbModel.G5],
             lbModel.G5_DV_M1_P1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_P1_ZERO][index] =
      lbModel.fTemp5 [index][lbModel.G5_DV_ZERO_P1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G5, myGrid.cell[lbModel.G5],
             lbModel.G5_DV_ZERO_P1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_P1_ZERO_ZERO][index] =
      lbModel.fTemp5 [index][lbModel.G5_DV_P1_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G5, myGrid.cell[lbModel.G5],
             lbModel.G5_DV_P1_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_M1_M1_ZERO][index] =
      lbModel.fTemp6 [index][lbModel.G6_DV_M1_M1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G6, myGrid.cell[lbModel.G6],
             lbModel.G6_DV_M1_M1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_P1_M1_ZERO][index] =
      lbModel.fTemp6 [index][lbModel.G6_DV_P1_M1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G6, myGrid.cell[lbModel.G6],
             lbModel.G6_DV_P1_M1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_ZERO_M1_ZERO][index] =
      lbModel.fTemp6 [index][lbModel.G6_DV_ZERO_M1_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G6, myGrid.cell[lbModel.G6],
             lbModel.G6_DV_ZERO_M1_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_M1_ZERO_ZERO][index] =
      lbModel.fTemp6 [index][lbModel.G6_DV_M1_ZERO_ZERO]/
      myGrid(i1 + index, i2, i3, lbModel.G6, myGrid.cell[lbModel.G6],
             lbModel.G6_DV_M1_ZERO_ZERO) - 1.0;

    x_SIMD_i[lbModel.DV_P_P_P][index] =
      lbModel.fTemp7 [index][lbModel.G7_DV_P_P_P]/
      myGrid(i1 + index, i2, i3, lbModel.G7, myGrid.cell[lbModel.G7],
             lbModel.G7_DV_P_P_P) - 1.0;

    x_SIMD_i[lbModel.DV_M_P_P][index] =
      lbModel.fTemp7 [index][lbModel.G7_DV_M_P_P]/
      myGrid(i1 + index, i2, i3, lbModel.G7, myGrid.cell[lbModel.G7],
             lbModel.G7_DV_M_P_P) - 1.0;

    x_SIMD_i[lbModel.DV_M_M_P][index] =
      lbModel.fTemp7 [index][lbModel.G7_DV_M_M_P]/
      myGrid(i1 + index, i2, i3, lbModel.G7, myGrid.cell[lbModel.G7],
             lbModel.G7_DV_M_M_P) - 1.0;

    x_SIMD_i[lbModel.DV_P_M_P][index] =
      lbModel.fTemp7 [index][lbModel.G7_DV_P_M_P]/
      myGrid(i1 + index, i2, i3, lbModel.G7, myGrid.cell[lbModel.G7],
             lbModel.G7_DV_P_M_P) - 1.0;

    x_SIMD_i[lbModel.DV_M_M_M][index] =
      lbModel.fTemp8 [index][lbModel.G8_DV_M_M_M]/
      myGrid(i1 + index, i2, i3, lbModel.G8, myGrid.cell[lbModel.G8],
             lbModel.G8_DV_M_M_M) - 1.0;

    x_SIMD_i[lbModel.DV_P_M_M][index] =
      lbModel.fTemp8 [index][lbModel.G8_DV_P_M_M]/
      myGrid(i1 + index, i2, i3, lbModel.G8, myGrid.cell[lbModel.G8],
             lbModel.G8_DV_P_M_M) - 1.0;

    x_SIMD_i[lbModel.DV_P_P_M][index] =
      lbModel.fTemp8 [index][lbModel.G8_DV_P_P_M]/
      myGrid(i1 + index, i2, i3, lbModel.G8, myGrid.cell[lbModel.G8],
             lbModel.G8_DV_P_P_M) - 1.0;

    x_SIMD_i[lbModel.DV_M_P_M][index] =
      lbModel.fTemp8 [index][lbModel.G8_DV_M_P_M]/
      myGrid(i1 + index, i2, i3, lbModel.G8, myGrid.cell[lbModel.G8],
             lbModel.G8_DV_M_P_M) - 1.0;

    x_SIMD_i[lbModel.DV_P1_P1_P1][index] =
      lbModel.fTemp9 [index][lbModel.G9_DV_P1_P1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G9, myGrid.cell[lbModel.G9],
             lbModel.G9_DV_P1_P1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_P1_P1][index] =
      lbModel.fTemp9 [index][lbModel.G9_DV_M1_P1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G9, myGrid.cell[lbModel.G9],
             lbModel.G9_DV_M1_P1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_M1_P1][index] =
      lbModel.fTemp9 [index][lbModel.G9_DV_M1_M1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G9, myGrid.cell[lbModel.G9],
             lbModel.G9_DV_M1_M1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_M1_P1][index] =
      lbModel.fTemp9 [index][lbModel.G9_DV_P1_M1_P1]/
      myGrid(i1 + index, i2, i3, lbModel.G9, myGrid.cell[lbModel.G9],
             lbModel.G9_DV_P1_M1_P1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_M1_M1][index] =
      lbModel.fTemp10[index][lbModel.G10_DV_M1_M1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G10, myGrid.cell[lbModel.G10],
             lbModel.G10_DV_M1_M1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_M1_M1][index] =
      lbModel.fTemp10[index][lbModel.G10_DV_P1_M1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G10, myGrid.cell[lbModel.G10],
             lbModel.G10_DV_P1_M1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_P1_P1_M1][index] =
      lbModel.fTemp10[index][lbModel.G10_DV_P1_P1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G10, myGrid.cell[lbModel.G10],
             lbModel.G10_DV_P1_P1_M1) - 1.0;

    x_SIMD_i[lbModel.DV_M1_P1_M1][index] =
      lbModel.fTemp10[index][lbModel.G10_DV_M1_P1_M1]/
      myGrid(i1 + index, i2, i3, lbModel.G10, myGrid.cell[lbModel.G10],
             lbModel.G10_DV_M1_P1_M1) - 1.0;

  }

}

template<int N, int numblock, typename dataType1>
void collideWithForceEntropicSIMD(lbmRD3Q41<dataType1> &lbModel,
                                  gridBCC3D<N, numblock, dataType1> &myGrid,
                                  int VECT_LENGTH,
                                  dataType1 beta,
                                  dataType1 betaTau,
                                  dataType1 F1,
                                  dataType1 F2,
                                  dataType1 F3,
                                  dataType1 dt,
                                  int step,
                                  int procRank) {
  alignas(32) dataType1 f_i[4][41];
  dataType1 x_i[41];
  dataType1 f[41];
  dataType1 f_eq[41];

  alignas(32) dataType1 rho[4];
  alignas(32) dataType1 uX[4];
  alignas(32) dataType1 uY[4];
  alignas(32) dataType1 uZ[4];
  alignas(32) dataType1 theta[4];
  alignas(32) dataType1 alpha[4];
  alignas(32) dataType1 oneMinusalphaBeta[4];
  alignas(32) dataType1 alphaBeta[4];
  alignas(32) dataType1 rhoByTheta0[4];
  alignas(32) dataType1 x_SIMD_i[41][4];
  alignas(32) dataType1 f_SIMD_i[41][4];

  SIMD_REG _temp1, _temp2, _temp3;
  SIMD_REG _temp4, _temp5, _temp6;
  SIMD_REG _temp7, _temp8;

  dataType1 *pointer1, *pointer2, *pointer3;
  dataType1 bodyForceFactor = dt;
  dataType1 oneByTheta0 = 1.0 / lbModel.theta0;

  for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++) {
    for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++) {
      for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1 = i1 + 4) {
        getHydroMomentsFromNodeWithForce(lbModel, myGrid, VECT_LENGTH,
                                         i1, i2, i3, rho, uX, uY, uZ, theta,
                                         F1, F2, F3, dt);

        for(int index=0; index<VECT_LENGTH;index++)
          theta[index] = lbModel.theta0;

        getFEqSIMD(lbModel, VECT_LENGTH, rho, uX, uY, uZ, theta);

        copyFromNodeTo4Pt41Array(lbModel, myGrid, VECT_LENGTH,
                                 i1, i2, i3, f_SIMD_i);

        getfTempFSIMD(lbModel, rho, F1, F2, F3);

        get_xi_SIMD_Node(lbModel, myGrid, VECT_LENGTH, i1, i2, i3, x_SIMD_i);

        for (int index = 0; index < VECT_LENGTH; index++) {
         alpha[index] = 2.0;
        }

        bool entropic = false;
        for (int index = 0; index < VECT_LENGTH; index++) {
          for( int dv = 0; dv < 41; dv++){
            if(std::fabs(x_SIMD_i[dv][index]) > 0.0001){
              entropic = true;
              break;
            }
            if(entropic)
              break;
          }
        }

        if(entropic){
          calculateAlphaSIMD(lbModel,x_SIMD_i,f_SIMD_i,beta,alpha);
        }

        for (int index = 0; index < VECT_LENGTH; index++) {
          alphaBeta[index] = alpha[index] * beta;
          oneMinusalphaBeta[index] = 1.0 - alphaBeta[index];
        }

        _temp1 = SET1_PD(bodyForceFactor); // dt


        for (int index = 0; index < VECT_LENGTH; index++) {
          myGrid(i1 + index, i2, i3, lbModel.G0,
                 myGrid.node[lbModel.G0], 0)
          = myGrid(i1 + index, i2, i3, lbModel.G0, myGrid.node[lbModel.G0], 0)
                  * oneMinusalphaBeta[index]
            + alphaBeta[index] * lbModel.fTemp0[index][0];

          _temp2 = SET1_PD(alphaBeta[index]);
          _temp3 = SET1_PD(oneMinusalphaBeta[index]);
          /////////
          // index //
          /////////
          ////////
          //G1
          ////////
          pointer1 = &lbModel.fTemp1[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G1,
                             myGrid.node[lbModel.G1], 0);
          pointer3 = &lbModel.forceTemp1[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G2
          ////////
          pointer1 = &lbModel.fTemp2[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G2,
                             myGrid.node[lbModel.G2], 0);
          pointer3 = &lbModel.forceTemp2[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G3
          ////////
          pointer1 = &lbModel.fTemp3[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G3,
                             myGrid.node[lbModel.G3], 0);
          pointer3 = &lbModel.forceTemp3[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G4
          ////////
          pointer1 = &lbModel.fTemp4[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G4,
                             myGrid.node[lbModel.G4], 0);
          pointer3 = &lbModel.forceTemp4[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G5
          ////////
          pointer1 = &lbModel.fTemp5[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G5,
                             myGrid.node[lbModel.G5], 0);
          pointer3 = &lbModel.forceTemp5[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G6
          ////////
          pointer1 = &lbModel.fTemp6[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G6,
                             myGrid.node[lbModel.G6], 0);
          pointer3 = &lbModel.forceTemp6[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G7
          ////////
          pointer1 = &lbModel.fTemp7[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G7,
                             myGrid.node[lbModel.G7], 0);
          pointer3 = &lbModel.forceTemp7[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G8
          ////////
          pointer1 = &lbModel.fTemp8[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G8,
                             myGrid.node[lbModel.G8], 0);
          pointer3 = &lbModel.forceTemp8[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G9
          ////////
          pointer1 = &lbModel.fTemp9[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G9,
                             myGrid.node[lbModel.G9], 0);
          pointer3 = &lbModel.forceTemp9[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G10
          ////////
          pointer1 = &lbModel.fTemp10[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G10,
                             myGrid.node[lbModel.G10], 0);
          pointer3 = &lbModel.forceTemp10[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
        }
      }
    }
  }

  for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++) {
    for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++) {
      for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1 = i1 + 4) {
        getHydroMomentsFromCellWithForce(lbModel, myGrid, VECT_LENGTH,
                                         i1, i2, i3, rho, uX, uY, uZ, theta,
                                         F1, F2, F3, dt);
        for(int index=0; index<VECT_LENGTH;index++)
          theta[index] = lbModel.theta0;

        getFEqSIMD(lbModel, VECT_LENGTH, rho, uX, uY, uZ, theta);

        copyFromCellTo4Pt41Array(lbModel, myGrid, VECT_LENGTH,
                                 i1, i2, i3, f_SIMD_i);

        getfTempFSIMD(lbModel, rho, F1, F2, F3);

        get_xi_SIMD_Cell(lbModel,myGrid, VECT_LENGTH, i1, i2, i3, x_SIMD_i);

        for (int index = 0; index < VECT_LENGTH; index++) {
         alpha[index] = 2.0;
        }

        bool entropic = false;
        for (int index = 0; index < VECT_LENGTH; index++) {
          for( int dv = 0; dv < 41; dv++){
            if(std::fabs(x_SIMD_i[dv][index]) > 0.0001){
              entropic = true;
              break;
            }
            if(entropic)
              break;
          }
        }

        if(entropic){
          calculateAlphaSIMD(lbModel,x_SIMD_i,f_SIMD_i,beta,alpha);
        }

        for (int index = 0; index < VECT_LENGTH; index++) {
          alphaBeta[index] = alpha[index] * beta;
          oneMinusalphaBeta[index] = 1.0 - alphaBeta[index];
        }

        _temp1 = SET1_PD(bodyForceFactor);           // to dt

        for (int index = 0; index < VECT_LENGTH; index++) {
          myGrid(i1 + index, i2, i3, lbModel.G0,
                 myGrid.cell[lbModel.G0], 0)
          = myGrid(i1 + index, i2, i3, lbModel.G0, myGrid.cell[lbModel.G0], 0)
          * oneMinusalphaBeta[index]
          + alphaBeta[index] * lbModel.fTemp0[index][0];

          _temp2 = SET1_PD(alphaBeta[index]);
          _temp3 = SET1_PD(oneMinusalphaBeta[index]);

          ////////
          //G1
          ////////
          pointer1 = &lbModel.fTemp1[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G1,
                             myGrid.cell[lbModel.G1], 0);
          pointer3 = &lbModel.forceTemp1[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G2
          ////////
          pointer1 = &lbModel.fTemp2[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G2,
                             myGrid.cell[lbModel.G2], 0);
          pointer3 = &lbModel.forceTemp2[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G3
          ////////
          pointer1 = &lbModel.fTemp3[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G3,
                             myGrid.cell[lbModel.G3], 0);
          pointer3 = &lbModel.forceTemp3[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G4
          ////////
          pointer1 = &lbModel.fTemp4[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G4,
                             myGrid.cell[lbModel.G4], 0);
          pointer3 = &lbModel.forceTemp4[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G5
          ////////
          pointer1 = &lbModel.fTemp5[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G5,
                             myGrid.cell[lbModel.G5], 0);
          pointer3 = &lbModel.forceTemp5[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G6
          ////////
          pointer1 = &lbModel.fTemp6[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G6,
                             myGrid.cell[lbModel.G6], 0);
          pointer3 = &lbModel.forceTemp6[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G7
          ////////
          pointer1 = &lbModel.fTemp7[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G7,
                             myGrid.cell[lbModel.G7], 0);
          pointer3 = &lbModel.forceTemp7[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G8
          ////////
          pointer1 = &lbModel.fTemp8[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G8,
                             myGrid.cell[lbModel.G8], 0);
          pointer3 = &lbModel.forceTemp8[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G9
          ////////
          pointer1 = &lbModel.fTemp9[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G9,
                             myGrid.cell[lbModel.G9], 0);
          pointer3 = &lbModel.forceTemp9[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
          ////////
          //G10
          ////////
          pointer1 = &lbModel.fTemp10[index][0];
          pointer2 = &myGrid(i1 + index, i2, i3, lbModel.G10,
                             myGrid.cell[lbModel.G10], 0);
          pointer3 = &lbModel.forceTemp10[index][0];
          _temp5 = LOAD_PD(pointer1);      // feq - i dv-0-3
          _temp6 = LOAD_PD(pointer2);      // SC1 - i dv-0-3
          _temp7 = LOAD_PD(pointer3);      // fTempF
          _temp5 = MUL_PD(_temp2, _temp5);  // ab*fEq
          _temp6 = MUL_PD(_temp3, _temp6);  // (1-ab)*SC1
          _temp7 = MUL_PD(_temp1, _temp7);  // dt*fTempF
          _temp8 = ADD_PD(_temp5, _temp6);  // (1-ab)*SC1 + ab*fEq
          _temp8 = ADD_PD(_temp7, _temp8);  // (1-ab)*SC1 + ab*fEq + fTempF
          STORE_PD(pointer2, _temp8);       // write it back to G1
        }
      }
    }
  }
}

// Explicit declaration
template void collide<4, 11, double>(lbmRD3Q41<double> &,
                                     gridBCC3D<4, 11, double> &,
                                     int,
                                     double,
                                     double);
template void getfTempFSIMD<double>(lbmRD3Q41<double> &,
                                    double *,
                                    double,
                                    double,
                                    double);

template void get_xi_SIMD_Node<4, 11, double>(lbmRD3Q41<double> &,
                                     gridBCC3D<4, 11, double> &,
                                     int,
                                     int, int , int,
                                     double [][4]);

template void get_xi_SIMD_Cell<4, 11, double>(lbmRD3Q41<double> &,
                                     gridBCC3D<4, 11, double> &,
                                     int,
                                     int, int , int,
                                     double [][4]);

template void collideWithForceSIMD<4, 11, double>(lbmRD3Q41<double> &,
                                                  gridBCC3D<4,
                                                            11,
                                                            double> &,
                                                  int,
                                                  double,
                                                  double,
                                                  double,
                                                  double,
                                                  double,
                                                  double);

template void collideWithForceEntropicSIMD<4, 11, double>(lbmRD3Q41<double>&, gridBCC3D<4, 11, double>&, int, double, double, double, double, double, double, int, int);
