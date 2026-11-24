#include"pvts.h"

  template<typename dataType1>
  void getHydroMomentSinglePoint(lbmRD3Q41<dataType1> &lbModel, dataType1 &rho, dataType1 &uX, dataType1 &uY, dataType1 &uZ, dataType1 &theta)
  {    
    dataType1 sum(0.0);
    rho=0.0;uX=0.0;uY=0.0;uZ=0.0;theta=0.0;

      rho = lbModel.fTemp0[0][lbModel.CENTER_DV_ZERO_ZERO_ZERO]; 

    
    // G1 and G2

      sum       = lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO]+lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO];
      rho    += sum;
      theta  = 4.0*sum;
      uX     = 2.0*(lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO]-lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO]);
      
      sum       = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO]+lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO];
      rho   += sum;
      theta += 4.0*sum;
      uY     = 2.0*(lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO]-lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO]);
      
      sum       = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2]+lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2];
      rho   += sum;
      theta += 4.0*sum;
      uZ     = 2.0*(lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2]-lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2]);
      
      sum       = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1]+lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];
      rho   += sum;
      theta += sum;
      uZ    += lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1]-lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];     
    
    // G3 and G4   
      sum       = lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1]+lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1];
      rho   += sum;
      theta += 2.0*sum; 
      uY    += (lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1]-lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1]);
      uZ    += (lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1]-lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1]);
      
      sum       = lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1 ]+lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1];
      rho   += sum;
      theta += 2.0*sum; 
      uY    -= (lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1]-lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1]);
      uZ    += (lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1]-lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1]);
      
      sum       = lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1]+lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1];
      rho   += sum;
      theta += 2.0*sum; 
      uX    += (lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1]-lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1]);
      uZ    += (lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1]-lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1]);
      
      sum       = lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1]+lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1];
      rho   += sum;
      theta += 2.0*sum; 
      uX    -= (lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1]-lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1]);
      uZ    += (lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1]-lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1]);

    
    // G5 and G6
      sum       = lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO]+lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO];
      rho   += sum;
      theta += 2.0*sum; 
      uX    += (lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO]-lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO]);
      uY    += (lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO]-lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO]);
      
      sum       = lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO]+lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO];
      rho   += sum;
      theta += 2.0*sum; 
      uX    += (lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO]-lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO]);
      uY    -= (lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO]-lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO]);
      
      sum      = lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO]+lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO];
      rho   += sum;
      theta += sum; 
      uY    += (lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO]-lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO]);
      
      sum       = lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO]+lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO];
      rho   += sum;
      theta += sum; 
      uX    += (lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO]-lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO]);

    
    // G7 and G8
    const dataType1 threeByFour=3.0/4.0;

      sum       = lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]+lbModel.fTemp8[0][lbModel.G8_DV_M_M_M];
      rho   += sum;
      theta += threeByFour*sum ; 
      uX    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_M_M]);
      uY    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_M_M]);
      uZ    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_M_M]);
      
      sum       = lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]+lbModel.fTemp8[0][lbModel.G8_DV_P_M_M];
      rho   += sum;
      theta += threeByFour*sum ; 
      uX    -= 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_M_M]);
      uY    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_M_M]);
      uZ    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_M_M]);
      
      
      sum       = lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]+lbModel.fTemp8[0][lbModel.G8_DV_P_P_M];
      rho   += sum;
      theta += threeByFour*sum ; 
      uX    -= 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_P_M]);
      uY    -= 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_P_M]);
      uZ    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_P_M]);
      
      sum       = lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]+lbModel.fTemp8[0][lbModel.G8_DV_M_P_M];
      rho   += sum;
      theta += threeByFour*sum ; 
      uX    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_P_M ]);
      uY    -= 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_P_M ]);
      uZ    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_P_M ]);
    
    // G9 and G10 

      sum       = lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]+lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1];
      rho   += sum;
      theta += 3.0*sum ; 
      uX    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1]);
      uY    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1]);
      uZ    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1]);
      
      sum       = lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]+lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1];
      rho   += sum;
      theta += 3.0*sum ; 
      uX    -= (lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1]);
      uY    += (lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1]);
      uZ    += (lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1]);
      
      
      sum       = lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]+lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1];
      rho   += sum;
      theta += 3.0*sum ; 
      uX    -= ( lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1]);
      uY    -= ( lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1]);
      uZ    += ( lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1]);
      
      sum       = lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1 ]+lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1];
      rho   += sum;
      theta += 3.0*sum ; 
      uX    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1]);
      uY    -= (lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1]);
      uZ    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1]);

      dataType1  oneByRho = 1.0/rho;
      dataType1  oneByThree = 1.0/3.0;
      uX  *= oneByRho;
      uY  *= oneByRho;
      uZ  *= oneByRho;
      theta = oneByThree * (theta - rho*(uX*uX + uY*uY + uZ*uZ)); 
      theta *= oneByRho;     
  }
  
  template<typename dataType1>
  void getHydroMomentSinglePointWithForce(lbmRD3Q41<dataType1> &lbModel, dataType1 &rho, dataType1 &uX, dataType1 &uY, dataType1 &uZ, dataType1 &theta,dataType1 F1, dataType1 F2, dataType1 F3 )
  {    
    dataType1 sum(0.0),csq(0.0),dot(0.0);
    rho=0.0;uX=0.0;uY=0.0;uZ=0.0;theta=0.0;

      rho = lbModel.fTemp0[0][lbModel.CENTER_DV_ZERO_ZERO_ZERO]; 

    
    // G1 and G2

      sum       = lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO]+lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO];
      rho    += sum;
      theta  = 4.0*sum;
      uX     = 2.0*(lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO]-lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO]);
      
      sum       = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO]+lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO];
      rho   += sum;
      theta += 4.0*sum;
      uY     = 2.0*(lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO]-lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO]);
      
      sum       = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2]+lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2];
      rho   += sum;
      theta += 4.0*sum;
      uZ     = 2.0*(lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2]-lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2]);
      
      sum       = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1]+lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];
      rho   += sum;
      theta += sum;
      uZ    += lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1]-lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];     
    
    // G3 and G4   
      sum       = lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1]+lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1];
      rho   += sum;
      theta += 2.0*sum; 
      uY    += (lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1]-lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1]);
      uZ    += (lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1]-lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1]);
      
      sum       = lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1 ]+lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1];
      rho   += sum;
      theta += 2.0*sum; 
      uY    -= (lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1]-lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1]);
      uZ    += (lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1]-lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1]);
      
      sum       = lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1]+lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1];
      rho   += sum;
      theta += 2.0*sum; 
      uX    += (lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1]-lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1]);
      uZ    += (lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1]-lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1]);
      
      sum       = lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1]+lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1];
      rho   += sum;
      theta += 2.0*sum; 
      uX    -= (lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1]-lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1]);
      uZ    += (lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1]-lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1]);

    
    // G5 and G6
      sum       = lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO]+lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO];
      rho   += sum;
      theta += 2.0*sum; 
      uX    += (lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO]-lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO]);
      uY    += (lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO]-lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO]);
      
      sum       = lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO]+lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO];
      rho   += sum;
      theta += 2.0*sum; 
      uX    += (lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO]-lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO]);
      uY    -= (lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO]-lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO]);
      
      sum      = lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO]+lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO];
      rho   += sum;
      theta += sum; 
      uY    += (lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO]-lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO]);
      
      sum       = lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO]+lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO];
      rho   += sum;
      theta += sum; 
      uX    += (lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO]-lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO]);

    
    // G7 and G8
    const dataType1 threeByFour=3.0/4.0;

      sum       = lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]+lbModel.fTemp8[0][lbModel.G8_DV_M_M_M];
      rho   += sum;
      theta += threeByFour*sum ; 
      uX    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_M_M]);
      uY    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_M_M]);
      uZ    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_M_M]);
      
      sum       = lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]+lbModel.fTemp8[0][lbModel.G8_DV_P_M_M];
      rho   += sum;
      theta += threeByFour*sum ; 
      uX    -= 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_M_M]);
      uY    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_M_M]);
      uZ    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_M_M]);
      
      
      sum       = lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]+lbModel.fTemp8[0][lbModel.G8_DV_P_P_M];
      rho   += sum;
      theta += threeByFour*sum ; 
      uX    -= 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_P_M]);
      uY    -= 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_P_M]);
      uZ    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_P_P_M]);
      
      sum       = lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]+lbModel.fTemp8[0][lbModel.G8_DV_M_P_M];
      rho   += sum;
      theta += threeByFour*sum ; 
      uX    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_P_M ]);
      uY    -= 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_P_M ]);
      uZ    += 0.5*(lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[0][lbModel.G8_DV_M_P_M ]);
    
    // G9 and G10 

      sum       = lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]+lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1];
      rho   += sum;
      theta += 3.0*sum ; 
      uX    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1]);
      uY    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1]);
      uZ    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1]);
      
      sum       = lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]+lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1];
      rho   += sum;
      theta += 3.0*sum ; 
      uX    -= (lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1]);
      uY    += (lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1]);
      uZ    += (lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1]);
      
      
      sum       = lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]+lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1];
      rho   += sum;
      theta += 3.0*sum ; 
      uX    -= ( lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1]);
      uY    -= ( lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1]);
      uZ    += ( lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1]);
      
      sum       = lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1 ]+lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1];
      rho   += sum;
      theta += 3.0*sum ; 
      uX    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1]);
      uY    -= (lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1]);
      uZ    += (lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1]);

      dataType1  oneByRho = 1.0/rho;
      dataType1  oneByThree = 1.0/3.0;
      uX  *= oneByRho;
      uY  *= oneByRho;
      uZ  *= oneByRho;
      
      uX += 0.5*F1 ;
      uY += 0.5*F2 ;
      uZ += 0.5*F3 ;
      
      
      theta = oneByThree * (theta - rho*(uX*uX + uY*uY + uZ*uZ)); 
      theta *= oneByRho;  
      
      for (int dv=0;dv<lbModel.dvN;dv++)
      {
       csq = lbModel.cx[dv]*lbModel.cx[dv] + lbModel.cy[dv]*lbModel.cy[dv] + lbModel.cz[dv]*lbModel.cz[dv];
       dot = csq*(F1*lbModel.cx[dv]+F2*lbModel.cy[dv]+F3*lbModel.cz[dv]) ;
       theta +=  (0.5*lbModel.wt[dv]*dot) ; 
      }      
      
  }
  

template <int N,int numblock, typename dataType1>
void dumpResultsNodeToPVTI(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<1, 1, int> &marker, gridBCC3D<N, numblock, dataType1> &myGrid,procInfo3D  CartersianGrid3D,int myRank,int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter,dataType1 F1, dataType1 F2, dataType1 F3, const std::string &folderName)
{
  int stride = 2;

  std::string baseString = "Spacing =";

  std::string numberStr = std::to_string(stride);

  std::string Spacing = baseString + "\"" + numberStr + " " + numberStr + " " + numberStr + "\"";


 std::ofstream file;
 char fileName[150];
 char folderNamechar[250];
 sprintf(folderNamechar,"%s",folderName.c_str());
 mkdir(folderNamechar,S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);
 sprintf(fileName,"./%s/result_node_%d_%d.vti",folderName.c_str(),counter,myRank);
 file.open(fileName);
 int point(0);
 dataType1 rho1(0.0),uX1(0.0),uY1(0.0),uZ1(0.0),theta1(0.0);

 int ix(0),jy(0),kz(0);
 int ix1(0),jy1(0),kz1(0); 
 if(CartersianGrid3D.coordinates[0]==nP1-1)
  ix = 1;
 else
  ix = 0; 
 if(CartersianGrid3D.coordinates[1]==nP2-1)
  jy = 1;
 else
  jy = 0; 
 if(CartersianGrid3D.coordinates[2]==nP3-1)
  kz = 1;
 else 
  kz = 0; 
  
  int VECT_LENGTH = 4;
 file<<"<?xml version=\"1.0\"?>   "<<std::endl;
 file<<"<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">"<<std::endl;
 
  
 file<<"  <ImageData WholeExtent=\""<<(x1*CartersianGrid3D.coordinates[0])/stride<<" "<<(x1-1+x1*CartersianGrid3D.coordinates[0]+1-ix)/stride<<" "<<(x2*CartersianGrid3D.coordinates[1])/stride<<" "<<(x2-1+x2*CartersianGrid3D.coordinates[1]+1-jy)/stride<<" "<<(x3*CartersianGrid3D.coordinates[2])/stride<<" "<<(x3-1+x3*CartersianGrid3D.coordinates[2]+1-kz)/stride<<"\" Origin=\"0 0 0\" "<<Spacing  <<">"<<std::endl;
 

 
 file<<"    <Piece Extent=\""<<(x1*CartersianGrid3D.coordinates[0])/stride<<" "<<(x1-1+x1*CartersianGrid3D.coordinates[0]+1-ix)/stride<<" "<<(x2*CartersianGrid3D.coordinates[1])/stride<<" "<<(x2-1+x2*CartersianGrid3D.coordinates[1]+1-jy)/stride<<" "<<(x3*CartersianGrid3D.coordinates[2])/stride<<" "<<(x3-1+x3*CartersianGrid3D.coordinates[2]+1-kz)/stride<<"\">"<<std::endl;

 
 file<<"       <PointData Vectors=\"Velocity\">"<<std::endl;
 file<<"        <DataArray type=\"Float32\" Name=\"Velocity\" NumberOfComponents=\"3\"  format=\"ascii\">"<<std::endl;  //Change to int
   

 for(int i3= myGrid.nB3;  i3<= myGrid.nE3+(1-kz);  i3+= stride)
  for(int i2= myGrid.nB2;  i2<= myGrid.nE2+(1-jy);  i2+= stride)
   for(int i1= myGrid.nB1;  i1<= myGrid.nE1+(1-ix);  i1+= stride)
   {
     copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
//      F1 = 0.0; F2 = 0.0; F3=0.0;
      getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3); ;//getHydroMomentSinglePoint(lbModel,rho1,uX1,uY1,uZ1,theta1);//  

     if(marker(i1,i2,i3,0,0,0) ==2)
      file<<uX1<<" "<<uY1<<" "<<uZ1<<std::endl;
     else
      file<<"0.0 0.0 0.0"<<std::endl;   
    }		
 file<<"         </DataArray>"<<std::endl; 
 
 
 file<<"        <DataArray type=\"Float32\" Name=\"Density\" NumberOfComponents=\"1\"  format=\"ascii\">"<<std::endl;  //Change to int
   
 for(int i3= myGrid.nB3;  i3<= myGrid.nE3+(1-kz);  i3+= stride)
  for(int i2= myGrid.nB2;  i2<= myGrid.nE2+(1-jy);  i2+= stride)
   for(int i1= myGrid.nB1;  i1<= myGrid.nE1+(1-ix);  i1+= stride)
   {
     copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
//      F1 = 0.0; F2 = 0.0; F3=0.0;
     getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3); //getHydroMomentSinglePoint(lbModel,rho1,uX1,uY1,uZ1,theta1);//   
     if(marker(i1,i2,i3,0,0,0) ==2)
      file<<rho1<<std::endl;
     else
      file<<"1.0"<<std::endl;   
    }		
 file<<"         </DataArray>"<<std::endl; 
 

 file<<"       </PointData>"<<std::endl; 
 
 
 
 file<<"    </Piece>"<<std::endl;
 file<<"  </ImageData>"<<std::endl;
 file<<"</VTKFile>"<<std::endl;
 file.close();
}

void writeResultsNodeMasterPVTI(int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter, const std::string &folderName)
{

 int stride = 2;

  std::string baseString = "Spacing =";

  std::string numberStr = std::to_string(stride);

  std::string Spacing = baseString + "\"" + numberStr + " " + numberStr + " " + numberStr + "\"";




 std::ofstream file;
 char fileName[150];

 char folderNamechar[250];
 sprintf(folderNamechar,"%s",folderName.c_str());
 mkdir(folderNamechar,S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);
 sprintf(fileName,"./%s/resultsNode%d.pvti",folderName.c_str(),counter);
 file.open(fileName);  
 file<<"<?xml version=\"1.0\"?>"<<std::endl;
 file<<"<VTKFile type=\"PImageData\" version=\"0.1\" byte_order=\"LittleEndian\"> "<<std::endl;
 file<<"  <PImageData WholeExtent=\""<<"0 "<<(nP1*x1-1)/stride<<" 0 "<<(nP2*x2-1)/stride<<" 0 "<<(nP3*x3-1)/stride<<"\" Origin=\"0 0 0\" "<<Spacing<<" GhostLevel=\"0\">"<<std::endl;
 
 file<<"    <PPointData Vectors=\"Velocity\" >"<<std::endl;
 file<<"      <PDataArray type=\"Float32\" Name=\"Velocity\" NumberOfComponents=\"3\"/>"<<std::endl; 
 file<<"      <PDataArray type=\"Float32\" Name=\"Density\" NumberOfComponents=\"1\"/>"<<std::endl; 
 file<<"   </PPointData>"<<std::endl;
 
 
 int count =0;
 int ix(0),jy(0),kz(0),kz1(0);
 for(int k=0;k<nP3;k++)
  for(int j=0;j<nP2;j++) 
   for(int i=0;i<nP1;i++)  
   {
    if(i==nP1-1)
     ix = 1;
    else
     ix = 0; 
    if(j==nP2-1)
     jy = 1;
    else 
     jy = 0; 
    if(k==nP3-1)
     kz = 1;
    else
     kz = 0; 
    

    file<<"    <Piece Extent=\""<<(i*x1)/stride<<" "<<((i+1)*x1-1+(1-ix))/stride<<" "<<(j*x2)/stride<<" "<<((j+1)*x2-1+(1-jy))/stride<<" "<<(k*x3)/stride<<" "<<((k+1)*x3-1+(1-kz))/stride<<" "   <<"\" Source=\"result_node_"<<counter<<"_"<<count<<".vti\"/>"<<std::endl;
    count++;
    
  
   } 
 file<<"  </PImageData>"<<std::endl;
 file<<"</VTKFile>"<<std::endl;
 file.close(); 
}


template <int N,int numblock, typename dataType1>
void dumpResultsCellToPVTI(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<1, 1, int> &marker, gridBCC3D<N, numblock, dataType1> &myGrid,procInfo3D  CartersianGrid3D,int myRank,int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter,dataType1 F1, dataType1 F2, dataType1 F3)
{
 std::ofstream file;
 char fileName[150];
 sprintf(fileName,"./results/result_cell_%d_%d.vti",counter,myRank);
 file.open(fileName);
 int point(0);
 dataType1 rho1(0.0),uX1(0.0),uY1(0.0),uZ1(0.0),theta1(0.0);

 int ix(0),jy(0),kz(0);
 int ix1(0),jy1(0),kz1(0); 
 if(CartersianGrid3D.coordinates[0]==nP1-1)
  ix = 1;
 else
  ix = 0; 
 if(CartersianGrid3D.coordinates[1]==nP2-1)
  jy = 1;
 else
  jy = 0; 
 if(CartersianGrid3D.coordinates[2]==nP3-1)
  kz = 1;
 else 
  kz = 0; 
  
  int VECT_LENGTH = 4;
 file<<"<?xml version=\"1.0\"?>   "<<std::endl;
 file<<"<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">"<<std::endl;
 
 
 file<<"  <ImageData WholeExtent=\""<<x1*CartersianGrid3D.coordinates[0]<<" "<<x1-1+x1*CartersianGrid3D.coordinates[0]+1-ix<<" "<<x2*CartersianGrid3D.coordinates[1]<<" "<<x2-1+x2*CartersianGrid3D.coordinates[1]+1-jy<<" "<<x3*CartersianGrid3D.coordinates[2]<<" "<<x3-1+x3*CartersianGrid3D.coordinates[2]+1-kz<<"\" Origin=\"0 0 0\" Spacing=\"1 1 1\">"<<std::endl;
 

 
 file<<"    <Piece Extent=\""<<x1*CartersianGrid3D.coordinates[0]<<" "<<x1-1+x1*CartersianGrid3D.coordinates[0]+1-ix<<" "<<x2*CartersianGrid3D.coordinates[1]<<" "<<x2-1+x2*CartersianGrid3D.coordinates[1]+1-jy<<" "<<x3*CartersianGrid3D.coordinates[2]<<" "<<x3-1+x3*CartersianGrid3D.coordinates[2]+1-kz<<"\">"<<std::endl;

 
 file<<"       <PointData Vectors=\"Velocity\">"<<std::endl;
 file<<"        <DataArray type=\"Float32\" Name=\"Velocity\" NumberOfComponents=\"3\"  format=\"ascii\">"<<std::endl;  //Change to int
   

 for(int i3= myGrid.nB3;  i3<= myGrid.nE3+(1-kz);  i3++)
  for(int i2= myGrid.nB2;  i2<= myGrid.nE2+(1-jy);  i2++)
   for(int i1= myGrid.nB1;  i1<= myGrid.nE1+(1-ix);  i1++)
   {
     copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
      getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3); ;//getHydroMomentSinglePoint(lbModel,rho1,uX1,uY1,uZ1,theta1);//  

     if(marker(i1,i2,i3,0,0,0) ==2)
      file<<uX1<<" "<<uY1<<" "<<uZ1<<std::endl;
     else
      file<<"0.0 0.0 0.0"<<std::endl;   
    }		
 file<<"         </DataArray>"<<std::endl; 
 
 
 file<<"        <DataArray type=\"Float32\" Name=\"Density\" NumberOfComponents=\"1\"  format=\"ascii\">"<<std::endl;  //Change to int
   
 for(int i3= myGrid.nB3;  i3<= myGrid.nE3+(1-kz);  i3++)
  for(int i2= myGrid.nB2;  i2<= myGrid.nE2+(1-jy);  i2++)
   for(int i1= myGrid.nB1;  i1<= myGrid.nE1+(1-ix);  i1++)
   {
     copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
     getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3); //getHydroMomentSinglePoint(lbModel,rho1,uX1,uY1,uZ1,theta1);//   
     if(marker(i1,i2,i3,0,0,0) ==2)
      file<<rho1<<std::endl;
     else
      file<<"1.0"<<std::endl;   
    }		
 file<<"         </DataArray>"<<std::endl; 
 

 file<<"        <DataArray type=\"Float32\" Name=\"Temperature\" NumberOfComponents=\"1\"  format=\"ascii\">"<<std::endl;  //Change to int
   
 for(int i3= myGrid.nB3;  i3<= myGrid.nE3+(1-kz);  i3++)
  for(int i2= myGrid.nB2;  i2<= myGrid.nE2+(1-jy);  i2++)
   for(int i1= myGrid.nB1;  i1<= myGrid.nE1+(1-ix);  i1++)
   {
     copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
     getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3); //getHydroMomentSinglePoint(lbModel,rho1,uX1,uY1,uZ1,theta1);//   
     if(marker(i1,i2,i3,0,0,0) ==2)
      file<<theta1<<std::endl;
     else
      file<<lbModel.theta0<<std::endl;   
    }		
 file<<"         </DataArray>"<<std::endl;  

 file<<"       </PointData>"<<std::endl; 
 
 
 
 file<<"    </Piece>"<<std::endl;
 file<<"  </ImageData>"<<std::endl;
 file<<"</VTKFile>"<<std::endl;
 file.close();
}

void writeResultsCellMasterPVTI(int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter)
{
 std::ofstream file;
 char fileName[150];
 sprintf(fileName,"./results/resultsCell%d.pvti",counter);
 file.open(fileName);  
 file<<"<?xml version=\"1.0\"?>"<<std::endl;
 file<<"<VTKFile type=\"PImageData\" version=\"0.1\" byte_order=\"LittleEndian\"> "<<std::endl;
 file<<"  <PImageData WholeExtent=\""<<"0 "<<nP1*x1-1<<" 0 "<<nP2*x2-1<<" 0 "<<nP3*x3-1<<"\" Origin=\"0 0 0\" Spacing=\"1 1 1\" GhostLevel=\"0\">"<<std::endl;
 
 file<<"    <PPointData Vectors=\"Velocity\" >"<<std::endl;
 file<<"      <PDataArray type=\"Float32\" Name=\"Velocity\" NumberOfComponents=\"3\"/>"<<std::endl; 
 file<<"      <PDataArray type=\"Float32\" Name=\"Density\" NumberOfComponents=\"1\"/>"<<std::endl; 
 file<<"      <PDataArray type=\"Float32\" Name=\"Temperature\" NumberOfComponents=\"1\"/>"<<std::endl; 
 file<<"   </PPointData>"<<std::endl;
 
 
 int count =0;
 int ix(0),jy(0),kz(0),kz1(0);
 for(int k=0;k<nP3;k++)
  for(int j=0;j<nP2;j++) 
   for(int i=0;i<nP1;i++)  
   {
    if(i==nP1-1)
     ix = 1;
    else
     ix = 0; 
    if(j==nP2-1)
     jy = 1;
    else 
     jy = 0; 
    if(k==nP3-1)
     kz = 1;
    else
     kz = 0; 
    

    file<<"    <Piece Extent=\""<<i*x1<<" "<<(i+1)*x1-1+(1-ix)<<" "<<j*x2<<" "<<(j+1)*x2-1+(1-jy)<<" "<<k*x3<<" "<<(k+1)*x3-1+(1-kz)<<" "   <<"\" Source=\"result_cell_"<<counter<<"_"<<count<<".vti\"/>"<<std::endl;
    count++;
    
  
   } 
 file<<"  </PImageData>"<<std::endl;
 file<<"</VTKFile>"<<std::endl;
 file.close(); 
}




template <int N,int numblock, typename dataType1>
void dumpMarkerListNodeToPVTI(lbmRD3Q41<dataType1> &lbModel,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, gridBCC3D<N, numblock, dataType1> &myGrid,procInfo3D  CartersianGrid3D,int myRank,int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter)
{
 std::ofstream file;
 char fileName[150];
 sprintf(fileName,"./results/marker_node_%d_%d.vti",counter,myRank);
 file.open(fileName);
 int point(0);
 dataType1 rho1(0.0),uX1(0.0),uY1(0.0),uZ1(0.0),theta1(0.0);

 int ix(0),jy(0),kz(0);
 int ix1(0),jy1(0),kz1(0); 
 if(CartersianGrid3D.coordinates[0]==nP1-1)
  ix = 1;
 else
  ix = 0; 
 if(CartersianGrid3D.coordinates[1]==nP2-1)
  jy = 1;
 else
  jy = 0; 
 if(CartersianGrid3D.coordinates[2]==nP3-1)
  kz = 1;
 else 
  kz = 0; 
  
  
 file<<"<?xml version=\"1.0\"?>   "<<std::endl;
 file<<"<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">"<<std::endl;
 
 
 file<<"  <ImageData WholeExtent=\""<<x1*CartersianGrid3D.coordinates[0]<<" "<<x1-1+x1*CartersianGrid3D.coordinates[0]+1-ix<<" "<<x2*CartersianGrid3D.coordinates[1]<<" "<<x2-1+x2*CartersianGrid3D.coordinates[1]+1-jy<<" "<<x3*CartersianGrid3D.coordinates[2]<<" "<<x3-1+x3*CartersianGrid3D.coordinates[2]+1-kz<<"\" Origin=\"0 0 0\" Spacing=\"1 1 1\">"<<std::endl;
 

 
 file<<"    <Piece Extent=\""<<x1*CartersianGrid3D.coordinates[0]<<" "<<x1-1+x1*CartersianGrid3D.coordinates[0]+1-ix<<" "<<x2*CartersianGrid3D.coordinates[1]<<" "<<x2-1+x2*CartersianGrid3D.coordinates[1]+1-jy<<" "<<x3*CartersianGrid3D.coordinates[2]<<" "<<x3-1+x3*CartersianGrid3D.coordinates[2]+1-kz<<"\">"<<std::endl;

 
 file<<"       <PointData Vectors=\"Velocity\">"<<std::endl;
 file<<"        <DataArray type=\"Float32\" Name=\"Marker\" NumberOfComponents=\"1\"  format=\"ascii\">"<<std::endl;  //Change to int
   
 for(int i3= myGrid.nB3;  i3<= myGrid.nE3+(1-kz);  i3++)
  for(int i2= myGrid.nB2;  i2<= myGrid.nE2+(1-jy);  i2++)
   for(int i1= myGrid.nB1;  i1<= myGrid.nE1+(1-ix);  i1++)
   {
     int pointFound =0;  
     for(int i=0;i<nodeMarker.size();i++)
     {
      if((i1 == nodeMarker[i].x) && (i2 == nodeMarker[i].y) && (i3 == nodeMarker[i].z) )
      {
          file<<"1"<<std::endl;
          pointFound = 1;
      }
     }
     if(pointFound==0)
      file<<"0"<<std::endl;
   }
 file<<"         </DataArray>"<<std::endl; 
 file<<"       </PointData>"<<std::endl; 
 
 
 
 file<<"    </Piece>"<<std::endl;
 file<<"  </ImageData>"<<std::endl;
 file<<"</VTKFile>"<<std::endl;
 file.close();
}

void writeResultsNodeMarkerPVTI(int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter)
{
 std::ofstream file;
 char fileName[150];
 sprintf(fileName,"./results/markerNode%d.pvti",counter);
 file.open(fileName);  
 file<<"<?xml version=\"1.0\"?>"<<std::endl;
 file<<"<VTKFile type=\"PImageData\" version=\"0.1\" byte_order=\"LittleEndian\"> "<<std::endl;
 file<<"  <PImageData WholeExtent=\""<<"0 "<<nP1*x1-1<<" 0 "<<nP2*x2-1<<" 0 "<<nP3*x3-1<<"\" Origin=\"0 0 0\" Spacing=\"1 1 1\" GhostLevel=\"0\">"<<std::endl;
 
 file<<"    <PPointData Vectors=\"Velocity\" >"<<std::endl;
 file<<"      <PDataArray type=\"Float32\" Name=\"Marker\" NumberOfComponents=\"1\"/>"<<std::endl; 
 file<<"   </PPointData>"<<std::endl;
 
 
 int count =0;
 int ix(0),jy(0),kz(0),kz1(0);
 for(int k=0;k<nP3;k++)
  for(int j=0;j<nP2;j++) 
   for(int i=0;i<nP1;i++)  
   {
    if(i==nP1-1)
     ix = 1;
    else
     ix = 0; 
    if(j==nP2-1)
     jy = 1;
    else 
     jy = 0; 
    if(k==nP3-1)
     kz = 1;
    else
     kz = 0; 
    

    file<<"    <Piece Extent=\""<<i*x1<<" "<<(i+1)*x1-1+(1-ix)<<" "<<j*x2<<" "<<(j+1)*x2-1+(1-jy)<<" "<<k*x3<<" "<<(k+1)*x3-1+(1-kz)<<" "   <<"\" Source=\"marker_node_"<<counter<<"_"<<count<<".vti\"/>"<<std::endl;
    count++;
    
  
   } 
 file<<"  </PImageData>"<<std::endl;
 file<<"</VTKFile>"<<std::endl;
 file.close(); 
}

template <typename dataType1>
void dumpMarkerNodeToPVTI(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<1, 1, int> &marker,procInfo3D  CartersianGrid3D,int myRank,int x1,int x2,int x3,int nP1, int nP2, int nP3,int counter)
{
 std::ofstream file;
 char fileName[150];
 sprintf(fileName,"./results/marker_node_%d_%d.vti",counter,myRank);
 file.open(fileName);
 int point(0);
 dataType1 rho1(0.0),uX1(0.0),uY1(0.0),uZ1(0.0),theta1(0.0);

 int ix(0),jy(0),kz(0);
 int ix1(0),jy1(0),kz1(0); 
 if(CartersianGrid3D.coordinates[0]==nP1-1)
  ix = 1;
 else
  ix = 0; 
 if(CartersianGrid3D.coordinates[1]==nP2-1)
  jy = 1;
 else
  jy = 0; 
 if(CartersianGrid3D.coordinates[2]==nP3-1)
  kz = 1;
 else 
  kz = 0; 
  
  
 file<<"<?xml version=\"1.0\"?>   "<<std::endl;
 file<<"<VTKFile type=\"ImageData\" version=\"0.1\" byte_order=\"LittleEndian\">"<<std::endl;
 
 
 file<<"  <ImageData WholeExtent=\""<<x1*CartersianGrid3D.coordinates[0]<<" "<<x1-1+x1*CartersianGrid3D.coordinates[0]+1-ix<<" "<<x2*CartersianGrid3D.coordinates[1]<<" "<<x2-1+x2*CartersianGrid3D.coordinates[1]+1-jy<<" "<<x3*CartersianGrid3D.coordinates[2]<<" "<<x3-1+x3*CartersianGrid3D.coordinates[2]+1-kz<<"\" Origin=\"0 0 0\" Spacing=\"1 1 1\">"<<std::endl;
 

 
 file<<"    <Piece Extent=\""<<x1*CartersianGrid3D.coordinates[0]<<" "<<x1-1+x1*CartersianGrid3D.coordinates[0]+1-ix<<" "<<x2*CartersianGrid3D.coordinates[1]<<" "<<x2-1+x2*CartersianGrid3D.coordinates[1]+1-jy<<" "<<x3*CartersianGrid3D.coordinates[2]<<" "<<x3-1+x3*CartersianGrid3D.coordinates[2]+1-kz<<"\">"<<std::endl;

 
 file<<"       <PointData Vectors=\"Velocity\">"<<std::endl;
 file<<"        <DataArray type=\"Float32\" Name=\"Marker\" NumberOfComponents=\"1\"  format=\"ascii\">"<<std::endl;  //Change to int
   
 for(int i3= marker.nB3;  i3<= marker.nE3+(1-kz);  i3++)
  for(int i2= marker.nB2;  i2<= marker.nE2+(1-jy);  i2++)
   for(int i1= marker.nB1;  i1<= marker.nE1+(1-ix);  i1++)
   {
     file<<marker(i1,i2,i3,0,0,0)<<std::endl;
   }
 file<<"         </DataArray>"<<std::endl; 
 file<<"       </PointData>"<<std::endl; 
 
 
 
 file<<"    </Piece>"<<std::endl;
 file<<"  </ImageData>"<<std::endl;
 file<<"</VTKFile>"<<std::endl;
 file.close();
}

template <int N,int numblock, typename dataType1>
inline void averageVelocity(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step,int size,int myRank,dataType1 F1,dataType1 F2,dataType1 F3,dataType1 uRef,dataType1 &averageVelocity1)
{
    dataType1 nodeMass(0.0),cellMass(0.0);
    int nodeCount(0),cellCount(0);
    dataType1 rho1,uX1,uY1,uZ1,theta1;
    int nodeCountGlobal(0.0);
    int cellCountGlobal(0.0);
    dataType1 nodeMassGlobal(0.0); 
    dataType1 cellMassGlobal(0.0); 
    dataType1 nodeVelocity(0.0),cellVelocity(0.0);
    int point = 0;
    dataType1 nodeVelocityGlobal(0.0);
    dataType1 cellVelocityGlobal(0.0);
    
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
        for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {
                if(marker(i1,i2,i3,0,0,0) == FLUID)
                { 
                   copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
                   getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3); 
                   nodeVelocity += uX1;
                   nodeCount++;
                }
            }
            
            for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
                for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
                    for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
                    {                 
                        if(marker(i1,i2,i3,0,1,0) == FLUID)
                        { 
                         copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
                         getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3);  
                         cellVelocity += uX1;
                         cellCount++;
                        }
                    }
                    
                    //             nodeMass = nodeMass;
                    //             cellMass = cellMass;

  MPI_Reduce(&nodeCount,&nodeCountGlobal, 1, MPI_INT, MPI_SUM,0, MPI_COMM_WORLD);
  MPI_Reduce(&cellCount,&cellCountGlobal, 1, MPI_INT, MPI_SUM,0, MPI_COMM_WORLD);
  MPI_Reduce(&nodeVelocity ,&nodeVelocityGlobal, 1, MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
  MPI_Reduce(&cellVelocity ,&cellVelocityGlobal, 1, MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);





  //             int density = 1;

                    
                    if(myRank == 0)
                    {
                        averageVelocity1 =  (cellVelocityGlobal+nodeVelocityGlobal)/((cellCountGlobal+nodeCountGlobal));
//                         std::cout<<"FLUID: "<< std::fixed<<std::setw(14)<<step<<"    "<<std::setw(16)<<averageVelocity1<<"      "<<std::setw(16)<<averageVelocity1/uRef<<std::setw(16)<< ((averageVelocity1/uRef * (3.0/2.0))-1.0)*100.0 <<std::endl;
                    }
                                            MPI_Bcast(&averageVelocity1, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);                        

}


template <int N,int numblock, typename dataType1>
void planarVelocity(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step,int size,int myRank,dataType1 F1,dataType1 F2,dataType1 F3,dataType1 uRef,dataType1 &averageVelocity1, int *coord, int nP2)
{
    dataType1 nodeMass(0.0),cellMass(0.0);
    int nodeCount(0),cellCount(0);
    dataType1 rho1,uX1,uY1,uZ1,theta1;
    int nodeCountGlobal(0.0);
    int cellCountGlobal(0.0);
    dataType1 nodeMassGlobal(0.0); 
    dataType1 cellMassGlobal(0.0); 
    dataType1 nodeVelocity(0.0),cellVelocity(0.0);
    int point = 0;
    dataType1 nodeVelocityGlobal(0.0);
    dataType1 cellVelocityGlobal(0.0);
    
    int channelCenterPlane = myGrid.nB2 + myGrid.m2*nP2/2;
    
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
        for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {
                int yLocation = i2 + myGrid.m2*coord[1];
                
                if(yLocation == channelCenterPlane)
                {                    
                   copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
                   getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3); 
                   nodeVelocity += uX1;
                   nodeCount++;
                }
            }
            
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
        for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {
                int yLocation = i2 + myGrid.m2*coord[1];
                
                if(yLocation == channelCenterPlane)
                {        
                         copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,point); 
                         getHydroMomentSinglePointWithForce(lbModel,rho1,uX1,uY1,uZ1,theta1,F1,F2,F3);  
                         cellVelocity += uX1;
                         cellCount++;
                        }
                    }
                    
                    //             nodeMass = nodeMass;
                    //             cellMass = cellMass;
                    
                    MPI_Reduce(&nodeCount,&nodeCountGlobal, 1, MPI_INT, MPI_SUM,0, MPI_COMM_WORLD);
                    MPI_Reduce(&cellCount,&cellCountGlobal, 1, MPI_INT, MPI_SUM,0, MPI_COMM_WORLD);
                    MPI_Reduce(&nodeVelocity ,&nodeVelocityGlobal, 1, MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
                    MPI_Reduce(&cellVelocity ,&cellVelocityGlobal, 1, MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
                    //             int density = 1;

                    
                    if(myRank == 0)
                    {
                        averageVelocity1 =  (cellVelocityGlobal+nodeVelocityGlobal)/((cellCountGlobal+nodeCountGlobal));
//                         std::cout<<"FLUID: "<< std::fixed<<std::setw(14)<<step<<"    "<<std::setw(16)<<averageVelocity1<<"      "<<std::setw(16)<<averageVelocity1/uRef<<std::setw(16)<< ((averageVelocity1/uRef * (3.0/2.0))-1.0)*100.0 <<std::endl;
                    }
                                            MPI_Bcast(&averageVelocity1, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);                        

}


// Explicit definitions
template void getHydroMomentSinglePoint<double>(lbmRD3Q41<double> &, double &, double &, double &, double &, double &);

template void dumpResultsNodeToPVTI<4,11,double>(lbmRD3Q41<double> &,gridBCC3D<1, 1, int> &, gridBCC3D<4,11,double> &,procInfo3D ,int ,int ,int ,int ,int , int , int ,int ,double , double , double, const std::string &);

template void dumpResultsCellToPVTI<4,11,double>(lbmRD3Q41<double> &,gridBCC3D<1, 1, int> &, gridBCC3D<4,11,double> &,procInfo3D ,int ,int ,int ,int ,int , int , int ,int ,double , double , double);

template void dumpMarkerListNodeToPVTI<4,11,double>(lbmRD3Q41<double> &,std::vector< markerList<4,11,double> > &nodeMarker, gridBCC3D<4,11,double> &myGrid,procInfo3D  ,int ,int ,int ,int ,int , int , int ,int );

template void dumpMarkerNodeToPVTI<double>(lbmRD3Q41<double> &,gridBCC3D<1, 1, int> &,procInfo3D  ,int ,int ,int ,int ,int , int , int ,int );

template void getHydroMomentSinglePointWithForce<double>(lbmRD3Q41<double> &, double &, double &, double &, double &, double &,double , double , double  );

template void averageVelocity<4,11,double>(lbmRD3Q41<double> &lbModel, gridBCC3D<4,11,double> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step,int size,int myRank,double F1,double F2,double F3,double uRef,double &averageVelocity1);

template void planarVelocity<4,11,double>(lbmRD3Q41<double> &lbModel, gridBCC3D<4,11,double> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step,int size,int myRank,double F1,double F2,double F3,double uRef,double &averageVelocity1,int *coord, int);
