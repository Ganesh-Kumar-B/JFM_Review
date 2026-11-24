#include"equilibrium41.h"


template<typename dataType1>
void getFEq(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta)
{
    alignas(32) dataType1 delThetaBy2[VECT_LENGTH];
    alignas(32) dataType1 delSqTheta0p125[VECT_LENGTH];
    dataType1 twoMinusU2,order1,order2,f0V,f0V1,uDotC,uDotCSq;
    dataType1 oneByTheta;

    for(int i=0;i<VECT_LENGTH;i++)
    {    
        delThetaBy2[i]     =  0.5*(theta[i] - lbModel.theta0)*lbModel.oneByTheta0;
        delSqTheta0p125[i] =  0.5* delThetaBy2[i] *delThetaBy2[i];   
        
        oneByTheta  = 1.0/(theta[i]);
        uX[i]      *= oneByTheta;
        uY[i]      *= oneByTheta;
        uZ[i]      *= oneByTheta;
        rho[i]     *= 0.5;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    { 
        twoMinusU2 = 2.0-(uX[i]*uX[i] + uY[i]*uY[i] + uZ[i]*uZ[i])*theta[i];
        
        // CENTER
        order1       =  delThetaBy2[i]      *lbModel.yMinus3_CENTER;     
        order2       =  delSqTheta0p125[i]  *lbModel.yTenMinusYSqrPlus15_CENTER;      
        f0V          =  rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO]*(1.0 + order1+ order2); 
        lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO]=  f0V*twoMinusU2;    
        // G1 and G2
        // ZZP1 and ZZM1
        order1       =  delThetaBy2[i]     *lbModel.yMinus3_SC1;        
        order2       =  delSqTheta0p125[i] *lbModel.yTenMinusYSqrPlus15_SC1;         
        f0V          =  rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]*(1.0 + order1+ order2);        
        uDotC        =  uZ[i];
        lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
        lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
        
        order1       =  delThetaBy2[i]     *lbModel.yMinus3_SC2;        
        order2       =  delSqTheta0p125[i] *lbModel.yTenMinusYSqrPlus15_SC2;         
        f0V          =  rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P2]*(1.0 + order1+ order2);   
        // ZZP2 and ZZM2
        uDotC        =  2.0*uZ[i];
        lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P2] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
        lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M2] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC)); 
        // ZP2Z and ZM2Z
        uDotC        =  2.0*uY[i];
        lbModel.fTemp1[i][lbModel.G1_DV_ZERO_P2_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
        lbModel.fTemp2[i][lbModel.G2_DV_ZERO_M2_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));         
        // P2ZZ and M2ZZ
        uDotC        =  2.0*uX[i];
        lbModel.fTemp1[i][lbModel.G1_DV_P2_ZERO_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
        lbModel.fTemp2[i][lbModel.G2_DV_M2_ZERO_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));   
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    { 
        twoMinusU2 = 2.0-(uX[i]*uX[i] + uY[i]*uY[i] + uZ[i]*uZ[i])*theta[i];
        
        // G3 and G4
        order1    =  delThetaBy2[i]    *lbModel.yMinus3_FCC;        
        order2    =  delSqTheta0p125[i]*lbModel.yTenMinusYSqrPlus15_FCC;         
        f0V       =  rho[i]*lbModel.wt[lbModel.DV_ZERO_P1_P1]*(1.0 + order1+ order2);        
        //ZPP and ZMM         
        uDotC     =  (uY[i] + uZ[i]);        
        lbModel.fTemp3[i][lbModel.G3_DV_ZERO_P1_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
        lbModel.fTemp4[i][lbModel.G4_DV_ZERO_M1_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
        //ZMP and ZPM                                                                                            
        uDotC     =  (uZ[i] - uY[i]);                                                                       
        lbModel.fTemp3[i][lbModel.G3_DV_ZERO_M1_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
        lbModel.fTemp4[i][lbModel.G4_DV_ZERO_P1_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
        //PZP and MZM                                                                                            
        uDotC     =  (uX[i] + uZ[i]);                                                                       
        lbModel.fTemp3[i][lbModel.G3_DV_P1_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
        lbModel.fTemp4[i][lbModel.G4_DV_M1_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
        //MZP and PZM                                                                                            
        uDotC     =  (uZ[i] - uX[i]);                                                                   
        lbModel.fTemp3[i][lbModel.G3_DV_M1_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));    
        lbModel.fTemp4[i][lbModel.G4_DV_P1_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
        
    }
    
    //G5 and G6
    for(int i=0;i<VECT_LENGTH;i++)
    { 
        twoMinusU2 = 2.0-(uX[i]*uX[i] + uY[i]*uY[i] + uZ[i]*uZ[i])*theta[i];
        
        order1    =  delThetaBy2[i]    *lbModel.yMinus3_FCC;
        order2    =  delSqTheta0p125[i]*lbModel.yTenMinusYSqrPlus15_FCC; 
        f0V       =  rho[i]*lbModel.wt[lbModel.DV_P1_P1_ZERO]*(1.0 + order1+ order2);
        //PPZ and MMZ
        uDotC     =  uX[i] + uY[i];
        lbModel.fTemp5[i][lbModel.G5_DV_P1_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
        lbModel.fTemp6[i][lbModel.G6_DV_M1_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
        //MPZ and PMZ                                                                               
        uDotC     =  (uY[i] - uX[i]);                                                             
        lbModel.fTemp5[i][lbModel.G5_DV_M1_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
        lbModel.fTemp6[i][lbModel.G6_DV_P1_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
        //ZPZ and ZMZ
        order1    =  delThetaBy2[i]    *lbModel.yMinus3_SC1;
        order2    =  delSqTheta0p125[i]*lbModel.yTenMinusYSqrPlus15_SC1; 
        f0V       =  rho[i]*lbModel.wt[lbModel.DV_ZERO_P1_ZERO]*(1.0 + order1+ order2);    
        uDotC     =  uY[i];
        lbModel.fTemp5[i][lbModel.G5_DV_ZERO_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
        lbModel.fTemp6[i][lbModel.G6_DV_ZERO_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
        //PZZ aqnd MZZ                                                                                  
        uDotC     =   uX[i];                                                                          
        lbModel.fTemp5[i][lbModel.G5_DV_P1_ZERO_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
        lbModel.fTemp6[i][lbModel.G6_DV_M1_ZERO_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
    }      
    
    // G7,G8,G9,G10
    for(int i=0;i<VECT_LENGTH;i++)
    { 
        twoMinusU2 = 2.0-(uX[i]*uX[i] + uY[i]*uY[i] + uZ[i]*uZ[i])*theta[i];
        
        order1    =  1.0 + delThetaBy2[i]*lbModel.yMinus3_BCC +  delSqTheta0p125[i]*lbModel.yTenMinusYSqrPlus15_BCC; 
        f0V       =  rho[i]*lbModel.wt[lbModel.DV_P_P_P]*(order1);
        order2    =  1.0 + delThetaBy2[i]*lbModel.yMinus3_BCC1 + delSqTheta0p125[i]*lbModel.yTenMinusYSqrPlus15_BCC1;         
        f0V1      =  rho[i]*lbModel.wt[lbModel.DV_P1_P1_P1]*(order2);        
        //PPP1 and MMM1        
        uDotC     = (uX[i] + uY[i] + uZ[i]);      
        uDotCSq   = uDotC*uDotC;        
        lbModel.fTemp9 [i][lbModel.G9_DV_P1_P1_P1]   = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);
        lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1]  = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);   
        //PPP and MMM
        //uDotC     =   uDotC*0.5 ;
        lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]   = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);
        lbModel.fTemp8[i][lbModel.G8_DV_M_M_M]   = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);
        
        //MPP1 and PMM1                                                                             
        uDotC     = (uY[i] - uX[i] + uZ[i]); 
        uDotCSq   = uDotC*uDotC;
        lbModel.fTemp9 [i][lbModel.G9_DV_M1_P1_P1]  = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);
        lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);  
        //MPP and PMM                                                                           
        // uDotC     =  uDotC*0.5 ;                                           
        lbModel.fTemp7[i][lbModel.G7_DV_M_P_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);     
        lbModel.fTemp8[i][lbModel.G8_DV_P_M_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);       
        
        //MMP1 and PPM 1                                                                                     
        uDotC     = (uZ[i] - uX[i] - uY[i]);           
        uDotCSq   = uDotC*uDotC;       
        lbModel.fTemp9 [i][lbModel.G9_DV_M1_M1_P1] = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);       
        lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);        
        //MMP and PPM                                                                                  
        // uDotC     =   uDotC*0.5 ;                                                  
        lbModel.fTemp7[i][lbModel.G7_DV_M_M_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);       
        lbModel.fTemp8[i][lbModel.G8_DV_P_P_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);       
        
        //PMP and MPM                                                                                      
        uDotC     = (uX[i] - uY[i] + uZ[i]);        
        uDotCSq   = uDotC*uDotC;       
        lbModel.fTemp9 [i][lbModel.G9_DV_P1_M1_P1]  = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);       
        lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);         
        //PMP and MPM                                                                                  
        // uDotC     =  uDotC *0.5 ;                                                  
        lbModel.fTemp7[i][lbModel.G7_DV_P_M_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);       
        lbModel.fTemp8[i][lbModel.G8_DV_M_P_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);  
        
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {    
        uX[i]      *= theta[i];
        uY[i]      *= theta[i];
        uZ[i]      *= theta[i];
        rho[i]     *= 2.0;   
    }
    
    
}


template<typename dataType1>
void getFEqSIMD(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta)
{
    SIMD_REG _RHO, _UX, _UY, _UZ, _THETA;              //4
    SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
    SIMD_REG _temp5,_temp6,_temp7,_temp8;              //4       
    SIMD_REG _UDOTC,_twoReg,_oneReg;                   //3   = 16 Registers in Total    
    
    dataType1 *pointer1;     
    dataType1 tempArray[4];

    _oneReg = SET1_PD(1.0);     
    _twoReg = SET1_PD(2.0);
    _temp8 = SET1_PD(0.5);
    _temp7 = SET1_PD(lbModel.theta0);
    _temp6 = SET1_PD(lbModel.oneByTheta0);

    pointer1 = &rho[0];
    _RHO     = LOAD_PD(pointer1);  //rho      
    pointer1 = &uX[0];
    _UX = LOAD_PD(pointer1);       //uX     
    pointer1 = &uY[0];
    _UY = LOAD_PD(pointer1);       //uY
    pointer1 = &uZ[0];
    _UZ = LOAD_PD(pointer1);       //uZ    
    pointer1 = &theta[0];
    _THETA = LOAD_PD(pointer1);     //theta 

    _temp1 = SUB_PD(_THETA,_temp7);
    _temp1 = MUL_PD(_temp1,_temp6);
    _temp1 = MUL_PD(_temp1,_temp8); // delThetaBy2
    _temp2 = MUL_PD(_temp1,_temp1);
    _temp2 = MUL_PD(_temp2,_temp8); // delSqTheta0p125
    _temp7 = DIV_PD(_oneReg,_THETA);
    
    _UX    = MUL_PD(_temp7,_UX);
    _UY    = MUL_PD(_temp7,_UY);
    _UZ    = MUL_PD(_temp7,_UZ);
    _RHO   = MUL_PD(_temp8,_RHO);
    
   // CENTER
   _temp3  = MUL_PD(_UX,_UX);                                //uX^2
   _temp4  = MUL_PD(_UY,_UY);                                //uY^2 
   _temp3  = ADD_PD(_temp3,_temp4);                          //uX^2+uY^2 
   _temp5  = MUL_PD(_UZ,_UZ);                                //uZ^2 
   _temp3  = ADD_PD(_temp3,_temp5);                          //uX^2+uY^2+uZ^2
   _temp3  = MUL_PD(_temp3,_THETA);                          //(uX^2+uY^2+uZ^2)*theta
   _temp3  = SUB_PD(_twoReg,_temp3);  //twoMinusU2           // twoMinusU2 =  2.0 - (uX^2+uY^2+uZ^2)*theta
 
   
    // _temp1,_temp2,_temp3 will be used till the end of the function 
   
   _temp4  = SET1_PD(lbModel.yMinus3_CENTER);                
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_CENTER);    
   _temp5  = MUL_PD(_temp2,_temp5);                          //order2
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO]
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V
   _temp5  = MUL_PD(_temp3,_temp5);                          // f0V*twoMinusU2

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp5); 
       
   lbModel.fTemp0[0][lbModel.CENTER_DV_ZERO_ZERO_ZERO]=  tempArray[0];    
   lbModel.fTemp0[1][lbModel.CENTER_DV_ZERO_ZERO_ZERO]=  tempArray[1];    
   lbModel.fTemp0[2][lbModel.CENTER_DV_ZERO_ZERO_ZERO]=  tempArray[2];    
   lbModel.fTemp0[3][lbModel.CENTER_DV_ZERO_ZERO_ZERO]=  tempArray[3];    

   _temp4  = SET1_PD(lbModel.yMinus3_SC1);
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1 
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_SC1);
   _temp5  = MUL_PD(_temp2,_temp5);                          // order2 
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_ZERO_ZERO_P1]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V
   _temp6  = ADD_PD(_twoReg,_UZ);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UZ);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UZ);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UZ);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1]=  tempArray[0];    
   lbModel.fTemp1[1][lbModel.G1_DV_ZERO_ZERO_P1]=  tempArray[1];    
   lbModel.fTemp1[2][lbModel.G1_DV_ZERO_ZERO_P1]=  tempArray[2];    
   lbModel.fTemp1[3][lbModel.G1_DV_ZERO_ZERO_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1]=  tempArray[0];    
   lbModel.fTemp2[1][lbModel.G2_DV_ZERO_ZERO_M1]=  tempArray[1];    
   lbModel.fTemp2[2][lbModel.G2_DV_ZERO_ZERO_M1]=  tempArray[2];    
   lbModel.fTemp2[3][lbModel.G2_DV_ZERO_ZERO_M1]=  tempArray[3];    

   _temp6  = ADD_PD(_twoReg,_UY);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UY);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UY);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UY);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO]=  tempArray[0];    
   lbModel.fTemp5[1][lbModel.G5_DV_ZERO_P1_ZERO]=  tempArray[1];    
   lbModel.fTemp5[2][lbModel.G5_DV_ZERO_P1_ZERO]=  tempArray[2];    
   lbModel.fTemp5[3][lbModel.G5_DV_ZERO_P1_ZERO]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO]=  tempArray[0];     
   lbModel.fTemp6[1][lbModel.G6_DV_ZERO_M1_ZERO]=  tempArray[1];     
   lbModel.fTemp6[2][lbModel.G6_DV_ZERO_M1_ZERO]=  tempArray[2];     
   lbModel.fTemp6[3][lbModel.G6_DV_ZERO_M1_ZERO]=  tempArray[3];     
   
   _temp6  = ADD_PD(_twoReg,_UX);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UX);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UX);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UX);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO]=  tempArray[0];    
   lbModel.fTemp5[1][lbModel.G5_DV_P1_ZERO_ZERO]=  tempArray[1];    
   lbModel.fTemp5[2][lbModel.G5_DV_P1_ZERO_ZERO]=  tempArray[2];    
   lbModel.fTemp5[3][lbModel.G5_DV_P1_ZERO_ZERO]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO]=  tempArray[0];     
   lbModel.fTemp6[1][lbModel.G6_DV_M1_ZERO_ZERO]=  tempArray[1];     
   lbModel.fTemp6[2][lbModel.G6_DV_M1_ZERO_ZERO]=  tempArray[2];     
   lbModel.fTemp6[3][lbModel.G6_DV_M1_ZERO_ZERO]=  tempArray[3];     

   
   _temp4  = SET1_PD(lbModel.yMinus3_SC2);
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1 
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_SC2);
   _temp5  = MUL_PD(_temp2,_temp5);                          // order2 
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_ZERO_ZERO_P2]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]   
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V
   _UDOTC  = MUL_PD(_twoReg,_UZ);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2]=  tempArray[0];    
   lbModel.fTemp1[1][lbModel.G1_DV_ZERO_ZERO_P2]=  tempArray[1];    
   lbModel.fTemp1[2][lbModel.G1_DV_ZERO_ZERO_P2]=  tempArray[2];    
   lbModel.fTemp1[3][lbModel.G1_DV_ZERO_ZERO_P2]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2]=  tempArray[0];    
   lbModel.fTemp2[1][lbModel.G2_DV_ZERO_ZERO_M2]=  tempArray[1];    
   lbModel.fTemp2[2][lbModel.G2_DV_ZERO_ZERO_M2]=  tempArray[2];    
   lbModel.fTemp2[3][lbModel.G2_DV_ZERO_ZERO_M2]=  tempArray[3];    

   _UDOTC  = MUL_PD(_twoReg,_UY);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO]=  tempArray[0];    
   lbModel.fTemp1[1][lbModel.G1_DV_ZERO_P2_ZERO]=  tempArray[1];    
   lbModel.fTemp1[2][lbModel.G1_DV_ZERO_P2_ZERO]=  tempArray[2];    
   lbModel.fTemp1[3][lbModel.G1_DV_ZERO_P2_ZERO]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO]=  tempArray[0];    
   lbModel.fTemp2[1][lbModel.G2_DV_ZERO_M2_ZERO]=  tempArray[1];    
   lbModel.fTemp2[2][lbModel.G2_DV_ZERO_M2_ZERO]=  tempArray[2];    
   lbModel.fTemp2[3][lbModel.G2_DV_ZERO_M2_ZERO]=  tempArray[3];    

   _UDOTC  = MUL_PD(_twoReg,_UX);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO]=  tempArray[0];    
   lbModel.fTemp1[1][lbModel.G1_DV_P2_ZERO_ZERO]=  tempArray[1];    
   lbModel.fTemp1[2][lbModel.G1_DV_P2_ZERO_ZERO]=  tempArray[2];    
   lbModel.fTemp1[3][lbModel.G1_DV_P2_ZERO_ZERO]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO]=  tempArray[0];    
   lbModel.fTemp2[1][lbModel.G2_DV_M2_ZERO_ZERO]=  tempArray[1];    
   lbModel.fTemp2[2][lbModel.G2_DV_M2_ZERO_ZERO]=  tempArray[2];    
   lbModel.fTemp2[3][lbModel.G2_DV_M2_ZERO_ZERO]=  tempArray[3];    

   
   _temp4  = SET1_PD(lbModel.yMinus3_FCC);
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1 
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_FCC);
   _temp5  = MUL_PD(_temp2,_temp5);                          // order2 
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_ZERO_P1_P1]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]   
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V

   _UDOTC  = ADD_PD(_UY,_UZ);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1]=  tempArray[0];    
   lbModel.fTemp3[1][lbModel.G3_DV_ZERO_P1_P1]=  tempArray[1];    
   lbModel.fTemp3[2][lbModel.G3_DV_ZERO_P1_P1]=  tempArray[2];    
   lbModel.fTemp3[3][lbModel.G3_DV_ZERO_P1_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1]=  tempArray[0];       
   lbModel.fTemp4[1][lbModel.G4_DV_ZERO_M1_M1]=  tempArray[1];       
   lbModel.fTemp4[2][lbModel.G4_DV_ZERO_M1_M1]=  tempArray[2];       
   lbModel.fTemp4[3][lbModel.G4_DV_ZERO_M1_M1]=  tempArray[3];       

   _UDOTC  = SUB_PD(_UZ,_UY);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1]=  tempArray[0];    
   lbModel.fTemp3[1][lbModel.G3_DV_ZERO_M1_P1]=  tempArray[1];    
   lbModel.fTemp3[2][lbModel.G3_DV_ZERO_M1_P1]=  tempArray[2];    
   lbModel.fTemp3[3][lbModel.G3_DV_ZERO_M1_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1]=  tempArray[0];       
   lbModel.fTemp4[1][lbModel.G4_DV_ZERO_P1_M1]=  tempArray[1];       
   lbModel.fTemp4[2][lbModel.G4_DV_ZERO_P1_M1]=  tempArray[2];       
   lbModel.fTemp4[3][lbModel.G4_DV_ZERO_P1_M1]=  tempArray[3];       

   _UDOTC  = ADD_PD(_UX,_UZ);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1]=  tempArray[0];    
   lbModel.fTemp3[1][lbModel.G3_DV_P1_ZERO_P1]=  tempArray[1];    
   lbModel.fTemp3[2][lbModel.G3_DV_P1_ZERO_P1]=  tempArray[2];    
   lbModel.fTemp3[3][lbModel.G3_DV_P1_ZERO_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1]=  tempArray[0];       
   lbModel.fTemp4[1][lbModel.G4_DV_M1_ZERO_M1]=  tempArray[1];       
   lbModel.fTemp4[2][lbModel.G4_DV_M1_ZERO_M1]=  tempArray[2];       
   lbModel.fTemp4[3][lbModel.G4_DV_M1_ZERO_M1]=  tempArray[3];       

   _UDOTC  = SUB_PD(_UZ,_UX);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1]=  tempArray[0];    
   lbModel.fTemp3[1][lbModel.G3_DV_M1_ZERO_P1]=  tempArray[1];    
   lbModel.fTemp3[2][lbModel.G3_DV_M1_ZERO_P1]=  tempArray[2];    
   lbModel.fTemp3[3][lbModel.G3_DV_M1_ZERO_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1]=  tempArray[0];       
   lbModel.fTemp4[1][lbModel.G4_DV_P1_ZERO_M1]=  tempArray[1];       
   lbModel.fTemp4[2][lbModel.G4_DV_P1_ZERO_M1]=  tempArray[2];       
   lbModel.fTemp4[3][lbModel.G4_DV_P1_ZERO_M1]=  tempArray[3];       

   _UDOTC  = ADD_PD(_UX,_UY);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO]=  tempArray[0];    
   lbModel.fTemp5[1][lbModel.G5_DV_P1_P1_ZERO]=  tempArray[1];    
   lbModel.fTemp5[2][lbModel.G5_DV_P1_P1_ZERO]=  tempArray[2];    
   lbModel.fTemp5[3][lbModel.G5_DV_P1_P1_ZERO]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO]=  tempArray[0];       
   lbModel.fTemp6[1][lbModel.G6_DV_M1_M1_ZERO]=  tempArray[1];       
   lbModel.fTemp6[2][lbModel.G6_DV_M1_M1_ZERO]=  tempArray[2];       
   lbModel.fTemp6[3][lbModel.G6_DV_M1_M1_ZERO]=  tempArray[3];       

   _UDOTC  = SUB_PD(_UY,_UX);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 

   lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO]=  tempArray[0];    
   lbModel.fTemp5[1][lbModel.G5_DV_M1_P1_ZERO]=  tempArray[1];    
   lbModel.fTemp5[2][lbModel.G5_DV_M1_P1_ZERO]=  tempArray[2];    
   lbModel.fTemp5[3][lbModel.G5_DV_M1_P1_ZERO]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 

   lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO]=  tempArray[0];       
   lbModel.fTemp6[1][lbModel.G6_DV_P1_M1_ZERO]=  tempArray[1];       
   lbModel.fTemp6[2][lbModel.G6_DV_P1_M1_ZERO]=  tempArray[2];       
   lbModel.fTemp6[3][lbModel.G6_DV_P1_M1_ZERO]=  tempArray[3];       
   
   _temp4  = SET1_PD(lbModel.yMinus3_BCC);
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1 
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_BCC);
   _temp5  = MUL_PD(_temp2,_temp5);                          // order2 
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_P_P_P]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]   
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V   
   
 
   _temp6  = SET1_PD(lbModel.yMinus3_BCC1);
   _temp6  = MUL_PD(_temp1,_temp6);                          // order1 
   _temp7  = SET1_PD(lbModel.yTenMinusYSqrPlus15_BCC1);
   _temp7  = MUL_PD(_temp2,_temp7);                          // order2 
   _temp6  = ADD_PD(_temp6,_temp7);                          //order1+ order2
   _temp6  = ADD_PD(_oneReg,_temp6);                         // 1.0 + order1+ order2
   _temp7  = SET1_PD(lbModel.wt[lbModel.DV_P1_P1_P1]); 
   _temp7  = MUL_PD(_RHO,_temp7);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]   
   _temp7  = MUL_PD(_temp6,_temp7);                          // f0V1  
   
   _UDOTC  = ADD_PD(_UX,_UY);   
   _UDOTC  = ADD_PD(_UDOTC,_UZ);   
   _temp4  = MUL_PD(_UDOTC,_UDOTC);                          // uDotCSq
   
   _temp1 = MUL_PD(_twoReg,_UDOTC);
   _temp1 = ADD_PD(_temp3,_temp1);
   _temp1 = ADD_PD(_temp4,_temp1);
   _temp1 = MUL_PD(_temp7,_temp1);


   _temp2 = MUL_PD(_twoReg,_UDOTC);
   _temp2 = SUB_PD(_temp3,_temp2);
   _temp2 = ADD_PD(_temp4,_temp2);
   _temp2 = MUL_PD(_temp7,_temp2);
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 

   lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1]=  tempArray[0];    
   lbModel.fTemp9[1][lbModel.G9_DV_P1_P1_P1]=  tempArray[1];    
   lbModel.fTemp9[2][lbModel.G9_DV_P1_P1_P1]=  tempArray[2];    
   lbModel.fTemp9[3][lbModel.G9_DV_P1_P1_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 

   lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1]=  tempArray[0];       
   lbModel.fTemp10[1][lbModel.G10_DV_M1_M1_M1]=  tempArray[1];       
   lbModel.fTemp10[2][lbModel.G10_DV_M1_M1_M1]=  tempArray[2];       
   lbModel.fTemp10[3][lbModel.G10_DV_M1_M1_M1]=  tempArray[3];       

   _temp1 = ADD_PD(_temp3,_UDOTC);
   _temp2 = SUB_PD(_temp3,_UDOTC);
   _temp6 = SET1_PD(0.25);
   _temp6 = MUL_PD(_temp6,_temp4);
   _temp1 = ADD_PD(_temp6,_temp1);
   _temp2 = ADD_PD(_temp6,_temp2);
   _temp1 = MUL_PD(_temp5,_temp1);
   _temp2 = MUL_PD(_temp5,_temp2);   
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 

   lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]=  tempArray[0];    
   lbModel.fTemp7[1][lbModel.G7_DV_P_P_P]=  tempArray[1];    
   lbModel.fTemp7[2][lbModel.G7_DV_P_P_P]=  tempArray[2];    
   lbModel.fTemp7[3][lbModel.G7_DV_P_P_P]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 

   lbModel.fTemp8[0][lbModel.G8_DV_M_M_M]=  tempArray[0];      
   lbModel.fTemp8[1][lbModel.G8_DV_M_M_M]=  tempArray[1];      
   lbModel.fTemp8[2][lbModel.G8_DV_M_M_M]=  tempArray[2];      
   lbModel.fTemp8[3][lbModel.G8_DV_M_M_M]=  tempArray[3];      


   _UDOTC  = SUB_PD(_UY,_UX);   
   _UDOTC  = ADD_PD(_UDOTC,_UZ);   
   _temp4  = MUL_PD(_UDOTC,_UDOTC);                          // uDotCSq
   
   _temp1 = MUL_PD(_twoReg,_UDOTC);
   _temp1 = ADD_PD(_temp3,_temp1);
   _temp1 = ADD_PD(_temp4,_temp1);
   _temp1 = MUL_PD(_temp7,_temp1);


   _temp2 = MUL_PD(_twoReg,_UDOTC);
   _temp2 = SUB_PD(_temp3,_temp2);
   _temp2 = ADD_PD(_temp4,_temp2);
   _temp2 = MUL_PD(_temp7,_temp2);
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 

   lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1]=  tempArray[0];    
   lbModel.fTemp9[1][lbModel.G9_DV_M1_P1_P1]=  tempArray[1];    
   lbModel.fTemp9[2][lbModel.G9_DV_M1_P1_P1]=  tempArray[2];    
   lbModel.fTemp9[3][lbModel.G9_DV_M1_P1_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 

   lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1]=  tempArray[0];       
   lbModel.fTemp10[1][lbModel.G10_DV_P1_M1_M1]=  tempArray[1];       
   lbModel.fTemp10[2][lbModel.G10_DV_P1_M1_M1]=  tempArray[2];       
   lbModel.fTemp10[3][lbModel.G10_DV_P1_M1_M1]=  tempArray[3];       

   _temp1 = ADD_PD(_temp3,_UDOTC);
   _temp2 = SUB_PD(_temp3,_UDOTC);
   _temp6 = SET1_PD(0.25);
   _temp6 = MUL_PD(_temp6,_temp4);
   _temp1 = ADD_PD(_temp6,_temp1);
   _temp2 = ADD_PD(_temp6,_temp2);
   _temp1 = MUL_PD(_temp5,_temp1);
   _temp2 = MUL_PD(_temp5,_temp2);   
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 

   lbModel.fTemp7[0][lbModel.G7_DV_M_P_P]=  tempArray[0];    
   lbModel.fTemp7[1][lbModel.G7_DV_M_P_P]=  tempArray[1];    
   lbModel.fTemp7[2][lbModel.G7_DV_M_P_P]=  tempArray[2];    
   lbModel.fTemp7[3][lbModel.G7_DV_M_P_P]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 

   lbModel.fTemp8[0][lbModel.G8_DV_P_M_M]=  tempArray[0];      
   lbModel.fTemp8[1][lbModel.G8_DV_P_M_M]=  tempArray[1];      
   lbModel.fTemp8[2][lbModel.G8_DV_P_M_M]=  tempArray[2];      
   lbModel.fTemp8[3][lbModel.G8_DV_P_M_M]=  tempArray[3];      
   

   _UDOTC  = SUB_PD(_UZ,_UX);   
   _UDOTC  = SUB_PD(_UDOTC,_UY);   
   _temp4  = MUL_PD(_UDOTC,_UDOTC);                          // uDotCSq
   
   _temp1 = MUL_PD(_twoReg,_UDOTC);
   _temp1 = ADD_PD(_temp3,_temp1);
   _temp1 = ADD_PD(_temp4,_temp1);
   _temp1 = MUL_PD(_temp7,_temp1);


   _temp2 = MUL_PD(_twoReg,_UDOTC);
   _temp2 = SUB_PD(_temp3,_temp2);
   _temp2 = ADD_PD(_temp4,_temp2);
   _temp2 = MUL_PD(_temp7,_temp2);
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 

   lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]=  tempArray[0];    
   lbModel.fTemp9[1][lbModel.G9_DV_M1_M1_P1]=  tempArray[1];    
   lbModel.fTemp9[2][lbModel.G9_DV_M1_M1_P1]=  tempArray[2];    
   lbModel.fTemp9[3][lbModel.G9_DV_M1_M1_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 

   lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1]=  tempArray[0];       
   lbModel.fTemp10[1][lbModel.G10_DV_P1_P1_M1]=  tempArray[1];       
   lbModel.fTemp10[2][lbModel.G10_DV_P1_P1_M1]=  tempArray[2];       
   lbModel.fTemp10[3][lbModel.G10_DV_P1_P1_M1]=  tempArray[3];       

   _temp1 = ADD_PD(_temp3,_UDOTC);
   _temp2 = SUB_PD(_temp3,_UDOTC);
   _temp6 = SET1_PD(0.25);
   _temp6 = MUL_PD(_temp6,_temp4);
   _temp1 = ADD_PD(_temp6,_temp1);
   _temp2 = ADD_PD(_temp6,_temp2);
   _temp1 = MUL_PD(_temp5,_temp1);
   _temp2 = MUL_PD(_temp5,_temp2);   
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 

   lbModel.fTemp7[0][lbModel.G7_DV_M_M_P]=  tempArray[0];    
   lbModel.fTemp7[1][lbModel.G7_DV_M_M_P]=  tempArray[1];    
   lbModel.fTemp7[2][lbModel.G7_DV_M_M_P]=  tempArray[2];    
   lbModel.fTemp7[3][lbModel.G7_DV_M_M_P]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 

   lbModel.fTemp8[0][lbModel.G8_DV_P_P_M]=  tempArray[0];      
   lbModel.fTemp8[1][lbModel.G8_DV_P_P_M]=  tempArray[1];      
   lbModel.fTemp8[2][lbModel.G8_DV_P_P_M]=  tempArray[2];      
   lbModel.fTemp8[3][lbModel.G8_DV_P_P_M]=  tempArray[3];      


   _UDOTC  = SUB_PD(_UX,_UY);   
   _UDOTC  = ADD_PD(_UDOTC,_UZ);   
   _temp4  = MUL_PD(_UDOTC,_UDOTC);                          // uDotCSq
   
   _temp1 = MUL_PD(_twoReg,_UDOTC);
   _temp1 = ADD_PD(_temp3,_temp1);
   _temp1 = ADD_PD(_temp4,_temp1);
   _temp1 = MUL_PD(_temp7,_temp1);


   _temp2 = MUL_PD(_twoReg,_UDOTC);
   _temp2 = SUB_PD(_temp3,_temp2);
   _temp2 = ADD_PD(_temp4,_temp2);
   _temp2 = MUL_PD(_temp7,_temp2);
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 

   lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]=  tempArray[0];    
   lbModel.fTemp9[1][lbModel.G9_DV_P1_M1_P1]=  tempArray[1];    
   lbModel.fTemp9[2][lbModel.G9_DV_P1_M1_P1]=  tempArray[2];    
   lbModel.fTemp9[3][lbModel.G9_DV_P1_M1_P1]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 

   lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1]=  tempArray[0];       
   lbModel.fTemp10[1][lbModel.G10_DV_M1_P1_M1]=  tempArray[1];       
   lbModel.fTemp10[2][lbModel.G10_DV_M1_P1_M1]=  tempArray[2];       
   lbModel.fTemp10[3][lbModel.G10_DV_M1_P1_M1]=  tempArray[3];       

   _temp1 = ADD_PD(_temp3,_UDOTC);
   _temp2 = SUB_PD(_temp3,_UDOTC);
   _temp6 = SET1_PD(0.25);
   _temp6 = MUL_PD(_temp6,_temp4);
   _temp1 = ADD_PD(_temp6,_temp1);
   _temp2 = ADD_PD(_temp6,_temp2);
   _temp1 = MUL_PD(_temp5,_temp1);
   _temp2 = MUL_PD(_temp5,_temp2);   
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 

   lbModel.fTemp7[0][lbModel.G7_DV_P_M_P]=  tempArray[0];    
   lbModel.fTemp7[1][lbModel.G7_DV_P_M_P]=  tempArray[1];    
   lbModel.fTemp7[2][lbModel.G7_DV_P_M_P]=  tempArray[2];    
   lbModel.fTemp7[3][lbModel.G7_DV_P_M_P]=  tempArray[3];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 

   lbModel.fTemp8[0][lbModel.G8_DV_M_P_M]=  tempArray[0];      
   lbModel.fTemp8[1][lbModel.G8_DV_M_P_M]=  tempArray[1];      
   lbModel.fTemp8[2][lbModel.G8_DV_M_P_M]=  tempArray[2];      
   lbModel.fTemp8[3][lbModel.G8_DV_M_P_M]=  tempArray[3];      

//    _UX = MUL_PD(_UX,_THETA);
//    _UY = MUL_PD(_UY,_THETA);
//    _UZ = MUL_PD(_UZ,_THETA);   
//    _RHO = MUL_PD(_twoReg,_RHO);
// 
//    STORE_PD(rho  ,_RHO  );  
//    STORE_PD(uX   ,_UX   ); 
//    STORE_PD(uY   ,_UY   ); 
//    STORE_PD(uZ   ,_UZ   ); 
//     
}


template<typename dataType1>
void getFEqSIMD4Pt41Array(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta,dataType1 feq[][41])
{
    SIMD_REG _RHO, _UX, _UY, _UZ, _THETA;              //4
    SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
    SIMD_REG _temp5,_temp6,_temp7,_temp8;              //4       
    SIMD_REG _UDOTC,_twoReg,_oneReg;                   //3   = 16 Registers in Total    
    
    dataType1 *pointer1;     
    dataType1 tempArray[4];

    _oneReg = SET1_PD(1.0);     
    _twoReg = SET1_PD(2.0);
    _temp8 = SET1_PD(0.5);
    _temp7 = SET1_PD(lbModel.theta0);
    _temp6 = SET1_PD(lbModel.oneByTheta0);

    pointer1 = &rho[0];
    _RHO     = LOAD_PD(pointer1);  //rho      
    pointer1 = &uX[0];
    _UX = LOAD_PD(pointer1);       //uX     
    pointer1 = &uY[0];
    _UY = LOAD_PD(pointer1);       //uY
    pointer1 = &uZ[0];
    _UZ = LOAD_PD(pointer1);       //uZ    
    pointer1 = &theta[0];
    _THETA = LOAD_PD(pointer1);     //theta 

    _temp1 = SUB_PD(_THETA,_temp7);
    _temp1 = MUL_PD(_temp1,_temp6);
    _temp1 = MUL_PD(_temp1,_temp8); // delThetaBy2
    _temp2 = MUL_PD(_temp1,_temp1);
    _temp2 = MUL_PD(_temp2,_temp8); // delSqTheta0p125
    _temp7 = DIV_PD(_oneReg,_THETA);
    
    _UX    = MUL_PD(_temp7,_UX);
    _UY    = MUL_PD(_temp7,_UY);
    _UZ    = MUL_PD(_temp7,_UZ);
    _RHO   = MUL_PD(_temp8,_RHO);
    
   // CENTER
   _temp3  = MUL_PD(_UX,_UX);                                //uX^2
   _temp4  = MUL_PD(_UY,_UY);                                //uY^2 
   _temp3  = ADD_PD(_temp3,_temp4);                          //uX^2+uY^2 
   _temp5  = MUL_PD(_UZ,_UZ);                                //uZ^2 
   _temp3  = ADD_PD(_temp3,_temp5);                          //uX^2+uY^2+uZ^2
   _temp3  = MUL_PD(_temp3,_THETA);                          //(uX^2+uY^2+uZ^2)*theta
   _temp3  = SUB_PD(_twoReg,_temp3);  //twoMinusU2           // twoMinusU2 =  2.0 - (uX^2+uY^2+uZ^2)*theta
 
   
    // _temp1,_temp2,_temp3 will be used till the end of the function 
   
   _temp4  = SET1_PD(lbModel.yMinus3_CENTER);                
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_CENTER);    
   _temp5  = MUL_PD(_temp2,_temp5);                          //order2
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO]
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V
   _temp5  = MUL_PD(_temp3,_temp5);                          // f0V*twoMinusU2

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp5); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_ZERO_ZERO] =  tempArray[i];    

//    pointer1  = &lbModel.fTemp0;
//    STORE_PD(pointer1,_temp5); 
//    for(int i=0;i<VECT_LENGTH;i++)
//     lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO]=  tempArray[i];    

   _temp4  = SET1_PD(lbModel.yMinus3_SC1);
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1 
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_SC1);
   _temp5  = MUL_PD(_temp2,_temp5);                          // order2 
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_ZERO_ZERO_P1]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V
   _temp6  = ADD_PD(_twoReg,_UZ);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UZ);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UZ);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UZ);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_ZERO_P1] =  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_ZERO_M1]=  tempArray[i];    

   _temp6  = ADD_PD(_twoReg,_UY);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UY);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UY);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UY);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_P1_ZERO]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_M1_ZERO]=  tempArray[i];     
   
   _temp6  = ADD_PD(_twoReg,_UX);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UX);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UX);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UX);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_ZERO_ZERO]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_ZERO_ZERO]=  tempArray[i];     

   
   _temp4  = SET1_PD(lbModel.yMinus3_SC2);
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1 
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_SC2);
   _temp5  = MUL_PD(_temp2,_temp5);                          // order2 
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_ZERO_ZERO_P2]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]   
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V
   _UDOTC  = MUL_PD(_twoReg,_UZ);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_ZERO_P2]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_ZERO_M2]=  tempArray[i];    

   _UDOTC  = MUL_PD(_twoReg,_UY);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_P2_ZERO]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_M2_ZERO]=  tempArray[i];    

   _UDOTC  = MUL_PD(_twoReg,_UX);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P2_ZERO_ZERO]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M2_ZERO_ZERO]=  tempArray[i];    

   
   
   
   
   
   
   
   
   
   
   
   
   _temp4  = SET1_PD(lbModel.yMinus3_FCC);
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1 
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_FCC);
   _temp5  = MUL_PD(_temp2,_temp5);                          // order2 
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_ZERO_P1_P1]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]   
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V

   _UDOTC  = ADD_PD(_UY,_UZ);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_P1_P1]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_M1_M1]=  tempArray[i];       

   _UDOTC  = SUB_PD(_UZ,_UY);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_M1_P1]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_ZERO_P1_M1]=  tempArray[i];       

   _UDOTC  = ADD_PD(_UX,_UZ);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_ZERO_P1]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_ZERO_M1]=  tempArray[i];       

   _UDOTC  = SUB_PD(_UZ,_UX);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_ZERO_P1]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_ZERO_M1]=  tempArray[i];       

   _UDOTC  = ADD_PD(_UX,_UY);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_P1_ZERO]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_M1_ZERO]=  tempArray[i];       

   _UDOTC  = SUB_PD(_UY,_UX);   
   _temp6  = ADD_PD(_twoReg,_UDOTC);                            // 2.0 + uDotC       
   _temp6  = MUL_PD(_temp6,_UDOTC);                             // uDotC (2.0 + uDotC)  
   _temp6  = ADD_PD(_temp3,_temp6);                          // twoMinusU2 + uDotC (2.0 + uDotC)  
   _temp6  = MUL_PD(_temp5,_temp6);                          // f0V * (twoMinusU2 + uDotC (2.0 + uDotC))
   _temp7  = SUB_PD(_twoReg,_UDOTC);                            // 2.0 - uDotC
   _temp7  = MUL_PD(_temp7,_UDOTC);                             // uDotC (2.0 - uDotC)
   _temp7  = SUB_PD(_temp3,_temp7);                          // twoMinusU2 - uDotC (2.0 + uDotC)
   _temp7  = MUL_PD(_temp5,_temp7);                          // f0V * (twoMinusU2 - uDotC (2.0 - uDotC))

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp6); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_P1_ZERO]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp7); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_M1_ZERO]=  tempArray[i];       
   
    
 
   
   
   
   
   
   
   _temp4  = SET1_PD(lbModel.yMinus3_BCC);
   _temp4  = MUL_PD(_temp1,_temp4);                          // order1 
   _temp5  = SET1_PD(lbModel.yTenMinusYSqrPlus15_BCC);
   _temp5  = MUL_PD(_temp2,_temp5);                          // order2 
   _temp4  = ADD_PD(_temp4,_temp5);                          //order1+ order2
   _temp4  = ADD_PD(_oneReg,_temp4);                         // 1.0 + order1+ order2
   _temp5  = SET1_PD(lbModel.wt[lbModel.DV_P_P_P]); 
   _temp5  = MUL_PD(_RHO,_temp5);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]   
   _temp5  = MUL_PD(_temp4,_temp5);                          // f0V   
   
 
   _temp6  = SET1_PD(lbModel.yMinus3_BCC1);
   _temp6  = MUL_PD(_temp1,_temp6);                          // order1 
   _temp7  = SET1_PD(lbModel.yTenMinusYSqrPlus15_BCC1);
   _temp7  = MUL_PD(_temp2,_temp7);                          // order2 
   _temp6  = ADD_PD(_temp6,_temp7);                          //order1+ order2
   _temp6  = ADD_PD(_oneReg,_temp6);                         // 1.0 + order1+ order2
   _temp7  = SET1_PD(lbModel.wt[lbModel.DV_P1_P1_P1]); 
   _temp7  = MUL_PD(_RHO,_temp7);                            //rho[i]*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]   
   _temp7  = MUL_PD(_temp6,_temp7);                          // f0V1  
   
   _UDOTC  = ADD_PD(_UX,_UY);   
   _UDOTC  = ADD_PD(_UDOTC,_UZ);   
   _temp4  = MUL_PD(_UDOTC,_UDOTC);                          // uDotCSq
   
   _temp1 = MUL_PD(_twoReg,_UDOTC);
   _temp1 = ADD_PD(_temp3,_temp1);
   _temp1 = ADD_PD(_temp4,_temp1);
   _temp1 = MUL_PD(_temp7,_temp1);


   _temp2 = MUL_PD(_twoReg,_UDOTC);
   _temp2 = SUB_PD(_temp3,_temp2);
   _temp2 = ADD_PD(_temp4,_temp2);
   _temp2 = MUL_PD(_temp7,_temp2);
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_P1_P1]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_M1_M1]=  tempArray[i];       

   _temp1 = ADD_PD(_temp3,_UDOTC);
   _temp2 = SUB_PD(_temp3,_UDOTC);
   _temp6 = SET1_PD(0.25);
   _temp6 = MUL_PD(_temp6,_temp4);
   _temp1 = ADD_PD(_temp6,_temp1);
   _temp2 = ADD_PD(_temp6,_temp2);
   _temp1 = MUL_PD(_temp5,_temp1);
   _temp2 = MUL_PD(_temp5,_temp2);   
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P_P_P]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M_M_M]=  tempArray[i];      


   _UDOTC  = SUB_PD(_UY,_UX);   
   _UDOTC  = ADD_PD(_UDOTC,_UZ);   
   _temp4  = MUL_PD(_UDOTC,_UDOTC);                          // uDotCSq
   
   _temp1 = MUL_PD(_twoReg,_UDOTC);
   _temp1 = ADD_PD(_temp3,_temp1);
   _temp1 = ADD_PD(_temp4,_temp1);
   _temp1 = MUL_PD(_temp7,_temp1);


   _temp2 = MUL_PD(_twoReg,_UDOTC);
   _temp2 = SUB_PD(_temp3,_temp2);
   _temp2 = ADD_PD(_temp4,_temp2);
   _temp2 = MUL_PD(_temp7,_temp2);
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_P1_P1]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_M1_M1]=  tempArray[i];       

   _temp1 = ADD_PD(_temp3,_UDOTC);
   _temp2 = SUB_PD(_temp3,_UDOTC);
   _temp6 = SET1_PD(0.25);
   _temp6 = MUL_PD(_temp6,_temp4);
   _temp1 = ADD_PD(_temp6,_temp1);
   _temp2 = ADD_PD(_temp6,_temp2);
   _temp1 = MUL_PD(_temp5,_temp1);
   _temp2 = MUL_PD(_temp5,_temp2);   
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M_P_P]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P_M_M]=  tempArray[i];      
   

   _UDOTC  = SUB_PD(_UZ,_UX);   
   _UDOTC  = SUB_PD(_UDOTC,_UY);   
   _temp4  = MUL_PD(_UDOTC,_UDOTC);                          // uDotCSq
   
   _temp1 = MUL_PD(_twoReg,_UDOTC);
   _temp1 = ADD_PD(_temp3,_temp1);
   _temp1 = ADD_PD(_temp4,_temp1);
   _temp1 = MUL_PD(_temp7,_temp1);


   _temp2 = MUL_PD(_twoReg,_UDOTC);
   _temp2 = SUB_PD(_temp3,_temp2);
   _temp2 = ADD_PD(_temp4,_temp2);
   _temp2 = MUL_PD(_temp7,_temp2);
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_M1_P1]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_P1_M1]=  tempArray[i];       

   _temp1 = ADD_PD(_temp3,_UDOTC);
   _temp2 = SUB_PD(_temp3,_UDOTC);
   _temp6 = SET1_PD(0.25);
   _temp6 = MUL_PD(_temp6,_temp4);
   _temp1 = ADD_PD(_temp6,_temp1);
   _temp2 = ADD_PD(_temp6,_temp2);
   _temp1 = MUL_PD(_temp5,_temp1);
   _temp2 = MUL_PD(_temp5,_temp2);   
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M_M_P]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P_P_M]=  tempArray[i];      


   _UDOTC  = SUB_PD(_UX,_UY);   
   _UDOTC  = ADD_PD(_UDOTC,_UZ);   
   _temp4  = MUL_PD(_UDOTC,_UDOTC);                          // uDotCSq
   
   _temp1 = MUL_PD(_twoReg,_UDOTC);
   _temp1 = ADD_PD(_temp3,_temp1);
   _temp1 = ADD_PD(_temp4,_temp1);
   _temp1 = MUL_PD(_temp7,_temp1);


   _temp2 = MUL_PD(_twoReg,_UDOTC);
   _temp2 = SUB_PD(_temp3,_temp2);
   _temp2 = ADD_PD(_temp4,_temp2);
   _temp2 = MUL_PD(_temp7,_temp2);
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P1_M1_P1]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M1_P1_M1]=  tempArray[i];       

   _temp1 = ADD_PD(_temp3,_UDOTC);
   _temp2 = SUB_PD(_temp3,_UDOTC);
   _temp6 = SET1_PD(0.25);
   _temp6 = MUL_PD(_temp6,_temp4);
   _temp1 = ADD_PD(_temp6,_temp1);
   _temp2 = ADD_PD(_temp6,_temp2);
   _temp1 = MUL_PD(_temp5,_temp1);
   _temp2 = MUL_PD(_temp5,_temp2);   
   
   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp1); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_P_M_P]=  tempArray[i];    

   pointer1  = &tempArray[0];
   STORE_PD(pointer1 ,_temp2); 
   for(int i=0;i<VECT_LENGTH;i++)
    feq[i][lbModel.DV_M_P_M]=  tempArray[i];      

   _UX = MUL_PD(_UX,_THETA);
   _UY = MUL_PD(_UY,_THETA);
   _UZ = MUL_PD(_UZ,_THETA);   
   _RHO = MUL_PD(_twoReg,_RHO);

   STORE_PD(rho  ,_RHO  );  
   STORE_PD(uX   ,_UX   ); 
   STORE_PD(uY   ,_UY   ); 
   STORE_PD(uZ   ,_UZ   ); 
    
}

template<typename dataType1>
void getGrad(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *Pxx, dataType1 *Pyy, dataType1 *Pzz, dataType1 *Pxy, dataType1 *Pyz, dataType1 *Pzx)   
{
    dataType1 oneByTheta0             = 1.0/lbModel.theta0;
    dataType1 oneByTheta0Sqrd         = oneByTheta0*oneByTheta0;     
    dataType1 oneByTwoTheta0          = 0.5*oneByTheta0;   
    dataType1 oneByTwoTheta0Sqrd      = 0.50*oneByTheta0Sqrd;
    dataType1 oneByFourTheta0Sqrd     = 0.25*oneByTheta0Sqrd;   
    dataType1 twoByTheta0Sqrd         = 2.0*oneByTheta0Sqrd;
    dataType1 factorBCC               = (0.125*oneByTheta0Sqrd - oneByTwoTheta0);
    dataType1 factorBCC1              = (oneByTwoTheta0Sqrd - oneByTwoTheta0);
    dataType1 jX(0.0),jY(0.0),jZ(0.0),pTrace(0.0),oneByTwoTheta0TimesPTrace(0.0);
    dataType1 term0,term1,term2;
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
        jX         =  uX[i]*rho[i]*oneByTheta0;
        jY         =  uY[i]*rho[i]*oneByTheta0;
        jZ         =  uZ[i]*rho[i]*oneByTheta0; 
        pTrace     =  Pxx[i] + Pyy[i] + Pzz[i];
        
        oneByTwoTheta0TimesPTrace =  oneByTwoTheta0*pTrace;
        
        lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO]   =   lbModel.w0    * (rho[i] - oneByTwoTheta0TimesPTrace);
        term0 = rho[i]- oneByTwoTheta0TimesPTrace;
        
        term1 = lbModel.wSC1  * (term0 + Pzz[i]*oneByTwoTheta0Sqrd);
        term2 = lbModel.wSC1  * jZ;
        lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P1]         =   term1 + term2 ;
        lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M1]         =   term1 - term2 ; 
        
        
        term1 = lbModel.wSC2  * (term0 + Pzz[i]*twoByTheta0Sqrd);
        term2 = lbModel.wSC2  * 2.0*jZ;
        lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P2]         =   term1 + term2 ;
        lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M2]         =   term1 - term2 ;
        
        
        
        term1 =  lbModel.wSC2  * (term0 + Pyy[i]*twoByTheta0Sqrd);
        term2 =  lbModel.wSC2  * 2.0*jY;
        lbModel.fTemp1[i][lbModel.G1_DV_ZERO_P2_ZERO]         =   term1 + term2;
        lbModel.fTemp2[i][lbModel.G2_DV_ZERO_M2_ZERO]         =   term1 - term2;
        
        
        term1 =  lbModel.wSC2  * (term0 + Pxx[i]*twoByTheta0Sqrd);
        term2 =  lbModel.wSC2  * 2.0*jX;
        lbModel.fTemp1[i][lbModel.G1_DV_P2_ZERO_ZERO]         =  term1 + term2 ;
        lbModel.fTemp2[i][lbModel.G2_DV_M2_ZERO_ZERO]         =  term1 - term2 ;
        
        
        term1 =  lbModel.wFCC  * (term0 + (Pyy[i]+Pzz[i])*oneByTwoTheta0Sqrd + Pyz[i]*oneByTheta0Sqrd);
        term2 =  lbModel.wFCC  * (jY + jZ);
        lbModel.fTemp3[i][lbModel.G3_DV_ZERO_P1_P1]           =   term1 + term2 ;
        lbModel.fTemp4[i][lbModel.G4_DV_ZERO_M1_M1]           =   term1 - term2 ;
        
        
        term1 =  lbModel.wFCC  * (term0 + (Pyy[i]+Pzz[i])*oneByTwoTheta0Sqrd - Pyz[i]*oneByTheta0Sqrd);
        term2 =  lbModel.wFCC  * (jY - jZ);            
        lbModel.fTemp4[i][lbModel.G4_DV_ZERO_P1_M1]           =   term1 + term2 ;
        lbModel.fTemp3[i][lbModel.G3_DV_ZERO_M1_P1]           =   term1 - term2 ;
        
        
        term1 =  lbModel.wFCC  * (term0 + (Pxx[i]+Pzz[i])*oneByTwoTheta0Sqrd - Pzx[i]*oneByTheta0Sqrd);
        term2 =  lbModel.wFCC  * (jX - jZ);            
        lbModel.fTemp4[i][lbModel.G4_DV_P1_ZERO_M1]           =   term1 + term2 ;
        lbModel.fTemp3[i][lbModel.G3_DV_M1_ZERO_P1]           =   term1 - term2 ;
        
        term1 =  lbModel.wFCC  * (term0 + (Pxx[i]+Pzz[i])*oneByTwoTheta0Sqrd + Pzx[i]*oneByTheta0Sqrd);
        term2 =  lbModel.wFCC  * (jX + jZ);              
        lbModel.fTemp3[i][lbModel.G3_DV_P1_ZERO_P1]           =   term1 + term2 ;
        lbModel.fTemp4[i][lbModel.G4_DV_M1_ZERO_M1]           =   term1 - term2 ;
        
        term1 =  lbModel.wFCC  * (term0 + (Pxx[i]+Pyy[i])*oneByTwoTheta0Sqrd + Pxy[i]*oneByTheta0Sqrd);
        term2 =  lbModel.wFCC  * (jX + jY);             
        lbModel.fTemp5[i][lbModel.G5_DV_P1_P1_ZERO  ]         =   term1 + term2 ;
        lbModel.fTemp6[i][lbModel.G6_DV_M1_M1_ZERO  ]         =   term1 - term2 ;
        
        term1 =  lbModel.wFCC  * (term0 + (Pxx[i]+Pyy[i])*oneByTwoTheta0Sqrd - Pxy[i]*oneByTheta0Sqrd);
        term2 =  lbModel.wFCC  * (jX - jY);             
        lbModel.fTemp6[i][lbModel.G6_DV_P1_M1_ZERO  ]         =   term1 + term2  ;
        lbModel.fTemp5[i][lbModel.G5_DV_M1_P1_ZERO  ]         =   term1 - term2  ;
        
        term1 =  lbModel.wSC1  * (term0 + Pyy[i]*oneByTwoTheta0Sqrd);
        term2 =  lbModel.wSC1  * jY;              
        lbModel.fTemp5[i][lbModel.G5_DV_ZERO_P1_ZERO]         =   term1 + term2 ;
        lbModel.fTemp6[i][lbModel.G6_DV_ZERO_M1_ZERO]         =   term1 - term2 ;
        
        term1 =  lbModel.wSC1  * (term0 + Pxx[i]*oneByTwoTheta0Sqrd);
        term2 =  lbModel.wSC1  * jX;                
        lbModel.fTemp5[i][lbModel.G5_DV_P1_ZERO_ZERO]         =   term1 + term2 ;
        lbModel.fTemp6[i][lbModel.G6_DV_M1_ZERO_ZERO]         =   term1 - term2 ;
        
        term0 =  lbModel.wBCC  * (rho[i] + factorBCC*pTrace);
        term1 =  lbModel.wBCC  * ((Pxy[i] + Pyz[i] + Pzx[i] )*oneByFourTheta0Sqrd);
        term2 =  lbModel.wBCC  * 0.5 *(  jX + jY + jZ );                            
        lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]                =   term0 + term1 + term2;
        lbModel.fTemp8[i][lbModel.G8_DV_M_M_M]                =   term0 + term1 - term2;
        
        term1 =  lbModel.wBCC  * (( -Pxy[i] + Pyz[i] - Pzx[i] )*oneByFourTheta0Sqrd);
        term2 =  lbModel.wBCC  * 0.5 *( -jX + jY + jZ );             
        lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]                =   term0 + term1 + term2;
        lbModel.fTemp8[i][lbModel.G8_DV_P_M_M]                =   term0 + term1 - term2;
        
        
        term1 =  lbModel.wBCC  * ((Pxy[i] - Pyz[i] - Pzx[i])*oneByFourTheta0Sqrd);
        term2 =  lbModel.wBCC  * 0.5 *(-jX - jY + jZ);            
        lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]                =   term0 + term1 + term2;
        lbModel.fTemp8[i][lbModel.G8_DV_P_P_M]                =   term0 + term1 - term2;
        
        term1 =  lbModel.wBCC  * (( -Pxy[i] - Pyz[i] + Pzx[i])*oneByFourTheta0Sqrd);
        term2 =  lbModel.wBCC  * 0.5 *(jX - jY + jZ);              
        lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]                =   term0 + term1 + term2;
        lbModel.fTemp8[i][lbModel.G8_DV_M_P_M]                =   term0 + term1 - term2;
        
        
        term0 =  lbModel.wBCC1  * (rho[i] + factorBCC1*pTrace);
        term1 =  lbModel.wBCC1  * ((Pxy[i] + Pyz[i] + Pzx[i] )*oneByTheta0Sqrd);
        term2 =  lbModel.wBCC1  * (  jX + jY + jZ );                            
        lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]             =   term0 + term1 + term2;
        lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1]           =   term0 + term1 - term2;
        
        term1 =  lbModel.wBCC1  * (( -Pxy[i] + Pyz[i] - Pzx[i] )*oneByTheta0Sqrd);
        term2 =  lbModel.wBCC1  * ( -jX + jY + jZ );             
        lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]             =   term0 + term1 + term2;
        lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1]           =   term0 + term1 - term2;
        
        
        term1 =  lbModel.wBCC1  * ((Pxy[i] - Pyz[i] - Pzx[i])*oneByTheta0Sqrd);
        term2 =  lbModel.wBCC1  * (-jX - jY + jZ);            
        lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]             =   term0 + term1 + term2;
        lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1]           =   term0 + term1 - term2;
        
        term1 =  lbModel.wBCC1  * (( -Pxy[i] - Pyz[i] + Pzx[i])*oneByTheta0Sqrd);
        term2 =  lbModel.wBCC1  * (jX - jY + jZ);              
        lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1]             =   term0 + term1 + term2;
        lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1]           =   term0 + term1 - term2;            
    }
    
}    


// Explicit definition
template void getFEq<double>(lbmRD3Q41<double> &,int , double *, double *, double *, double *, double *);
template void getFEqSIMD<double>(lbmRD3Q41<double> &,int , double *, double *, double *, double *, double *);
template void getFEqSIMD4Pt41Array(lbmRD3Q41<double> &,int , double *, double *, double *, double *, double *,double feq[][41]);
