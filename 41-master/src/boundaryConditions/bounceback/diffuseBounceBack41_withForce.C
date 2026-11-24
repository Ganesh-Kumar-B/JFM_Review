#include"diffuseBounceBack41_withForce.h"

template <int N,int numblock, typename dataType1>
void getDensityFromNode(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<N, numblock, dataType1> &myGrid,int i1, int i2, int i3, dataType1 *rho)
{    
    //         dataType1 sum(0.0);
    //         dataType1 sum(0.0);
    SIMD_REG _RHO, _UX, _UY, _UZ, _THETA;              //4
    SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
    SIMD_REG _temp5,_temp6,_temp7,_temp8;              //4   
    SIMD_REG _temp9,_twoReg,_fourReg;                  //3   = 16 Registers in Total               
    dataType1 tempArray[4] __attribute__ ((aligned(32)));
    dataType1  *pointer1;
    
    //////////////
    //  CENTER  //
    //////////////  
    tempArray[0]=myGrid(i1  ,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    tempArray[1]=myGrid(i1+1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    tempArray[2]=myGrid(i1+2,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    tempArray[3]=myGrid(i1+3,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    pointer1 = &tempArray[0]; 
    _RHO = LOAD_PD(pointer1);        
    
    ///////////////////
    //  SC1 and SC2  //
    ///////////////////
    pointer1 = &myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1);
    _temp1 = LOAD_PD(pointer1);      // All SC1 at  i 
    _temp2 = LOAD_PD(pointer1+4);    //     "      i+1
    _temp3 = LOAD_PD(pointer1+8);    //     "      i+2
    _temp4 = LOAD_PD(pointer1+12);   //     "      i+3
    
    //Transpose them
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1);
    _UZ    = LOAD_PD(pointer1);       // All SC2 at  i         
    _temp6 = LOAD_PD(pointer1+4);     //     "      i+1        
    _UY    = LOAD_PD(pointer1+8);     //     "      i+2        
    _UX    = LOAD_PD(pointer1+12);    //     "      i+3        
    
    //Transpose them        
    AVX_TRANSPOSE4_PD(_UZ,_temp6,_UY,_UX);          
    
    _THETA = ADD_PD(_temp1,_UZ)   ;  _UZ    = SUB_PD(_temp1,_UZ);        
    _temp1 = ADD_PD(_temp2,_temp6);  _temp6 = SUB_PD(_temp2,_temp6);        
    _temp2 = ADD_PD(_temp3,_UY)   ;  _UY    = SUB_PD(_temp3,_UY);        
    _temp3 = ADD_PD(_temp4,_UX)   ;  _UX    = SUB_PD(_temp4,_UX);        
    
    _RHO = ADD_PD(_RHO,_THETA); // ZZP1 + ZZM1         
    _RHO = ADD_PD(_RHO,_temp1); // ZZP1 + ZZM1 + ZZP2 + ZZM2                                    
    _RHO = ADD_PD(_RHO,_temp2); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z        
    _RHO = ADD_PD(_RHO,_temp3); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z + P2ZZ + M2ZZ  at i,i+1,i+2,i+3        
    
    /////////////////////
    //  FCC1 and FCC2  //
    ///////////////////// 
    pointer1 = &myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1);
    
    _temp1 = LOAD_PD(pointer1);    // All FCC1 at  i 
    _temp2 = LOAD_PD(pointer1+4);    //     "      i+1
    _temp3 = LOAD_PD(pointer1+8);    //     "      i+2
    _temp4 = LOAD_PD(pointer1+12);    //     "      i+3
    
    //Transpose them
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1);
    
    _temp5 = LOAD_PD(pointer1);      // All FCC2 at  i 
    _temp6 = LOAD_PD(pointer1+4);    //     "      i+1
    _temp7 = LOAD_PD(pointer1+8);    //     "      i+2
    _temp8 = LOAD_PD(pointer1+12);   //     "      i+3
    
    //Transpose them
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);  
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9); // ZPP + ZMM 
    _RHO = ADD_PD(_RHO,_temp1); // ZPP + ZMM + ZMP + ZPM                            
    _RHO = ADD_PD(_RHO,_temp2); // ZPP + ZMM + ZMP + ZPM + PZP + MZM 
    _RHO = ADD_PD(_RHO,_temp3); // ZPP + ZMM + ZMP + ZPM + PZP + MZM + MZP + PZM at i,i+1,i+2,i+3
    
    /////////////////////          
    //  FCC3 and FCC4  //          
    /////////////////////           
    pointer1 = &myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO);          
    
    _temp1 = LOAD_PD(pointer1);      // All FCC3 at  i  
    _temp2 = LOAD_PD(pointer1+4);    //     "      i+1 
    _temp3 = LOAD_PD(pointer1+8);    //     "      i+2 
    _temp4 = LOAD_PD(pointer1+12);   //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);   
    pointer1 = &myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO); 
    
    _temp5 = LOAD_PD(pointer1);      // All FCC4 at  i  
    _temp6 = LOAD_PD(pointer1+4);    //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);    //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);   //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    /////////////////////          
    // BCCP and BCCM  //          
    /////////////////////  
    pointer1 = &myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P); 
    
    _temp1 = LOAD_PD(pointer1);       // All BCCP at  i  
    _temp2 = LOAD_PD(pointer1+4);     //     "      i+1 
    _temp3 = LOAD_PD(pointer1+8);     //     "      i+2 
    _temp4 = LOAD_PD(pointer1+12);    //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);   
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M); 
    
    _temp5 = LOAD_PD(pointer1);       // All BCCM at  i  
    _temp6 = LOAD_PD(pointer1+4);     //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);     //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);    //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    ///////////////////// 
    // BCCP1 and BCCM1  // 
    /////////////////////  
    pointer1 = &myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_P1_P1); 
    
    _temp1 = LOAD_PD(pointer1);    // All BCCP1 at  i  
    _temp2 = LOAD_PD(pointer1+4);      //     "      i+1 
    _temp3 = LOAD_PD(pointer1+8);      //     "      i+2 
    _temp4 = LOAD_PD(pointer1+12);     //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);   
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1); 
    
    _temp5 = LOAD_PD(pointer1);    // All BCCM1 at  i  
    _temp6 = LOAD_PD(pointer1+4);      //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);      //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);     //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);  
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);  
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);  
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);  
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    STORE_PD(rho  ,_RHO  );  
} 


template <int N,int numblock, typename dataType1>
void getDensityFromCell(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<N, numblock, dataType1> &myGrid,int i1, int i2, int i3, dataType1 *rho)
{    
    //         dataType1 sum(0.0);
    //         dataType1 sum(0.0);
    SIMD_REG _RHO, _UX, _UY, _UZ, _THETA;              //4
    SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
    SIMD_REG _temp5,_temp6,_temp7,_temp8;              //4   
    SIMD_REG _temp9,_twoReg,_fourReg;                  //3   = 16 Registers in Total               
    dataType1 tempArray[4] __attribute__ ((aligned(32)));
    dataType1  *pointer1;
    
    //////////////
    //  CENTER  //
    //////////////  
    tempArray[0]=myGrid(i1  ,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    tempArray[1]=myGrid(i1+1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    tempArray[2]=myGrid(i1+2,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    tempArray[3]=myGrid(i1+3,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    pointer1 = &tempArray[0]; 
    _RHO = LOAD_PD(pointer1);        
    
    ///////////////////
    //  SC1 and SC2  //
    ///////////////////
    pointer1 = &myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1);
    _temp1 = LOAD_PD(pointer1);      // All SC1 at  i 
    _temp2 = LOAD_PD(pointer1+4);    //     "      i+1
    _temp3 = LOAD_PD(pointer1+8);    //     "      i+2
    _temp4 = LOAD_PD(pointer1+12);   //     "      i+3
    
    //Transpose them
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1);
    _UZ    = LOAD_PD(pointer1);       // All SC2 at  i         
    _temp6 = LOAD_PD(pointer1+4);     //     "      i+1        
    _UY    = LOAD_PD(pointer1+8);     //     "      i+2        
    _UX    = LOAD_PD(pointer1+12);    //     "      i+3        
    
    //Transpose them        
    AVX_TRANSPOSE4_PD(_UZ,_temp6,_UY,_UX);          
    
    _THETA = ADD_PD(_temp1,_UZ)   ;  _UZ    = SUB_PD(_temp1,_UZ);        
    _temp1 = ADD_PD(_temp2,_temp6);  _temp6 = SUB_PD(_temp2,_temp6);        
    _temp2 = ADD_PD(_temp3,_UY)   ;  _UY    = SUB_PD(_temp3,_UY);        
    _temp3 = ADD_PD(_temp4,_UX)   ;  _UX    = SUB_PD(_temp4,_UX);        
    
    _RHO = ADD_PD(_RHO,_THETA); // ZZP1 + ZZM1         
    _RHO = ADD_PD(_RHO,_temp1); // ZZP1 + ZZM1 + ZZP2 + ZZM2                                    
    _RHO = ADD_PD(_RHO,_temp2); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z        
    _RHO = ADD_PD(_RHO,_temp3); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z + P2ZZ + M2ZZ  at i,i+1,i+2,i+3        
    
    /////////////////////
    //  FCC1 and FCC2  //
    ///////////////////// 
    pointer1 = &myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1);
    
    _temp1 = LOAD_PD(pointer1);    // All FCC1 at  i 
    _temp2 = LOAD_PD(pointer1+4);    //     "      i+1
    _temp3 = LOAD_PD(pointer1+8);    //     "      i+2
    _temp4 = LOAD_PD(pointer1+12);    //     "      i+3
    
    //Transpose them
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1);
    
    _temp5 = LOAD_PD(pointer1);      // All FCC2 at  i 
    _temp6 = LOAD_PD(pointer1+4);    //     "      i+1
    _temp7 = LOAD_PD(pointer1+8);    //     "      i+2
    _temp8 = LOAD_PD(pointer1+12);   //     "      i+3
    
    //Transpose them
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);  
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9); // ZPP + ZMM 
    _RHO = ADD_PD(_RHO,_temp1); // ZPP + ZMM + ZMP + ZPM                            
    _RHO = ADD_PD(_RHO,_temp2); // ZPP + ZMM + ZMP + ZPM + PZP + MZM 
    _RHO = ADD_PD(_RHO,_temp3); // ZPP + ZMM + ZMP + ZPM + PZP + MZM + MZP + PZM at i,i+1,i+2,i+3
    
    /////////////////////          
    //  FCC3 and FCC4  //          
    /////////////////////           
    pointer1 = &myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO);          
    
    _temp1 = LOAD_PD(pointer1);      // All FCC3 at  i  
    _temp2 = LOAD_PD(pointer1+4);    //     "      i+1 
    _temp3 = LOAD_PD(pointer1+8);    //     "      i+2 
    _temp4 = LOAD_PD(pointer1+12);   //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);   
    pointer1 = &myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO); 
    
    _temp5 = LOAD_PD(pointer1);      // All FCC4 at  i  
    _temp6 = LOAD_PD(pointer1+4);    //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);    //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);   //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    /////////////////////          
    // BCCP and BCCM  //          
    /////////////////////  
    pointer1 = &myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P); 
    
    _temp1 = LOAD_PD(pointer1);       // All BCCP at  i  
    _temp2 = LOAD_PD(pointer1+4);     //     "      i+1 
    _temp3 = LOAD_PD(pointer1+8);     //     "      i+2 
    _temp4 = LOAD_PD(pointer1+12);    //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);   
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M); 
    
    _temp5 = LOAD_PD(pointer1);       // All BCCM at  i  
    _temp6 = LOAD_PD(pointer1+4);     //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);     //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);    //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    ///////////////////// 
    // BCCP1 and BCCM1  // 
    /////////////////////  
    pointer1 = &myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_P1_P1); 
    
    _temp1 = LOAD_PD(pointer1);    // All BCCP1 at  i  
    _temp2 = LOAD_PD(pointer1+4);      //     "      i+1 
    _temp3 = LOAD_PD(pointer1+8);      //     "      i+2 
    _temp4 = LOAD_PD(pointer1+12);     //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp1,_temp2,_temp3,_temp4);   
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1); 
    
    _temp5 = LOAD_PD(pointer1);    // All BCCM1 at  i  
    _temp6 = LOAD_PD(pointer1+4);      //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);      //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);     //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);  
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);  
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);  
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);  
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    STORE_PD(rho  ,_RHO  );  
} 


template <int N,int numblock, typename dataType1>
void getRhoNodeSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,dataType1 &rho, int i1,int i2,int i3)
{
    rho = 0.0;
    //         dataType1 sum(0.0);
    SIMD_REG _RHO;              //4
    SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
    
    dataType1  *pointer1,*pointer2;
    
    rho = myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],0);
    _temp1 = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],0);
    _temp2 = LOAD_PD(pointer2);           
    _temp1 = ADD_PD(_temp1,_temp2); // 1,2
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],0);
    _temp3   = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],0);
    _temp4 = LOAD_PD(pointer2);           
    _temp3 = ADD_PD(_temp3,_temp4); // 3,4
    _temp1 = ADD_PD(_temp1,_temp3); // 1,2,3,4
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],0);
    _temp2 = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],0);
    _temp4 = LOAD_PD(pointer2);           
    _temp2 = ADD_PD(_temp2,_temp4); // 5,6
    _temp1 = ADD_PD(_temp1,_temp2); // 1,2,3,4,5,6
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],0);
    _temp2 = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],0);
    _temp4 = LOAD_PD(pointer2);           
    _temp2 = ADD_PD(_temp2,_temp4); // 7,8
    _temp1 = ADD_PD(_temp1,_temp2); // 1,2,3,4,5,6,7,8
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G9 ,myGrid.node[lbModel.G9],0);
    _temp2 = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],0);
    _temp4 = LOAD_PD(pointer2);           
    _temp2 = ADD_PD(_temp2,_temp4); // 7,8
    _temp1 = ADD_PD(_temp1,_temp2); // 1,2,3,4,5,6,7,8,9,10
    
    dataType1 tempArray[4] __attribute__ ((aligned(32)));
    pointer1 = &tempArray[0]; 
    
    STORE_PD(pointer1,_temp1);
    
    rho += tempArray[0];
    rho += tempArray[1];    
    rho += tempArray[2];    
    rho += tempArray[3];    
    
}   

template <int N,int numblock, typename dataType1>
void getRhoCellSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,dataType1 &rho, int i1,int i2,int i3)
{
    rho = 0.0;
    SIMD_REG _RHO;
    SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
    dataType1  *pointer1,*pointer2;
    
    rho = myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],0);
    _temp1 = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],0);
    _temp2 = LOAD_PD(pointer2);           
    _temp1 = ADD_PD(_temp1,_temp2); // 1,2
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],0);
    _temp3   = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],0);
    _temp4 = LOAD_PD(pointer2);           
    _temp3 = ADD_PD(_temp3,_temp4); // 3,4
    _temp1 = ADD_PD(_temp1,_temp3); // 1,2,3,4
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],0);
    _temp2 = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],0);
    _temp4 = LOAD_PD(pointer2);           
    _temp2 = ADD_PD(_temp2,_temp4); // 5,6
    _temp1 = ADD_PD(_temp1,_temp2); // 1,2,3,4,5,6
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],0);
    _temp2 = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],0);
    _temp4 = LOAD_PD(pointer2);           
    _temp2 = ADD_PD(_temp2,_temp4); // 7,8
    _temp1 = ADD_PD(_temp1,_temp2); // 1,2,3,4,5,6,7,8
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G9 ,myGrid.cell[lbModel.G9],0);
    _temp2 = LOAD_PD(pointer1);           
    pointer2 = &myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],0);
    _temp4 = LOAD_PD(pointer2);           
    _temp2 = ADD_PD(_temp2,_temp4); // 7,8
    _temp1 = ADD_PD(_temp1,_temp2); // 1,2,3,4,5,6,7,8,9,10
    
    dataType1 tempArray[4] __attribute__ ((aligned(32)));
    pointer1 = &tempArray[0]; 
    
    STORE_PD(pointer1,_temp1);
    
    rho += tempArray[0];
    rho += tempArray[1];    
    rho += tempArray[2];    
    rho += tempArray[3];  
    
}   

template <typename dataType1>
void getFEqG12(lbmRD3Q41<dataType1> &lbModel,dataType1 rho,dataType1 uX,dataType1 uY,dataType1 uZ,dataType1 theta)
{
    dataType1 delThetaBy2 = 0.5*(theta - lbModel.theta0)*lbModel.oneByTheta0;
    dataType1 delSqTheta0p125 =  0.5* delThetaBy2 *delThetaBy2;   
    
    dataType1 oneByTheta  = 1.0/(theta);
    uX      *= oneByTheta;
    uY      *= oneByTheta;
    uZ      *= oneByTheta;
    rho     *= 0.5;
    
    dataType1 twoMinusU2 = 2.0-(uX*uX + uY*uY + uZ*uZ)*theta;
    
    
    // CENTER
    dataType1  order1       =  delThetaBy2      *lbModel.yMinus3_CENTER;     
    dataType1  order2       =  delSqTheta0p125  *lbModel.yTenMinusYSqrPlus15_CENTER;      
    dataType1  f0V          =  rho*lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO]*(1.0 + order1+ order2); 
    lbModel.fTemp0[0][lbModel.CENTER_DV_ZERO_ZERO_ZERO]=  f0V*twoMinusU2;    
    
    // G1 and G2
    // ZZP1 and ZZM1
    order1       =  delThetaBy2     *lbModel.yMinus3_SC1;        
    order2       =  delSqTheta0p125 *lbModel.yTenMinusYSqrPlus15_SC1;         
    f0V          =  rho*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]*(1.0 + order1+ order2);        
    dataType1  uDotC        =  uZ;
    lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
    lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
    
    order1       =  delThetaBy2     *lbModel.yMinus3_SC2;        
    order2       =  delSqTheta0p125 *lbModel.yTenMinusYSqrPlus15_SC2;         
    f0V          =  rho*lbModel.wt[lbModel.DV_ZERO_ZERO_P2]*(1.0 + order1+ order2);   
    // ZZP2 and ZZM2
    uDotC        =  2.0*uZ;
    lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
    lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC)); 
    // ZP2Z and ZM2Z
    uDotC        =  2.0*uY;
    lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
    lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));         
    // P2ZZ and M2ZZ
    uDotC        =  2.0*uX;
    lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
    lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC)); 
    
}   

template <typename dataType1>
void getFEqG34(lbmRD3Q41<dataType1> &lbModel,dataType1 rho,dataType1 uX,dataType1 uY,dataType1 uZ,dataType1 theta)
{
    dataType1 delThetaBy2 ;
    dataType1 f0V(0.0),uDotC(0.0),twoMinusU2(0.0);
    dataType1 order1(0.0),order2(0.0);
    dataType1 oneByTheta ,  delSqTheta0p125 ;                                        
    
    oneByTheta  = 1.0/theta ;                                                             
    delThetaBy2 = 0.5*(theta - lbModel.theta0)*lbModel.oneByTheta0;                       
    delSqTheta0p125 =  0.5* delThetaBy2*delThetaBy2;                                              
    
    rho  *= 0.5;                                                                          
    dataType1 uX1 = uX*oneByTheta;                                           
    dataType1 uY1 = uY*oneByTheta;
    dataType1 uZ1 = uZ*oneByTheta;                                                         
    
    //         u2  =  (uX1*uX1+uY1*uY1+uZ1*uZ1)*oneByTheta;                                               
    //         twoMinusU2 = 2.0-u2;
    
    twoMinusU2 = 2.0-(uX1*uX1 + uY1*uY1 + uZ1*uZ1)*theta;
    
    // G3 and G4
    order1    =  delThetaBy2    *lbModel.yMinus3_FCC;        
    order2    =  delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_FCC;         
    f0V       =  rho*lbModel.wt[lbModel.DV_ZERO_P1_P1]*(1.0 + order1+ order2);        
    //ZPP and ZMM         
    uDotC     =  (uY1 + uZ1);        
    lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
    lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
    //ZMP and ZPM                                                                                            
    uDotC     =  (uZ1 - uY1);                                                                       
    lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
    lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
    //PZP and MZM                                                                                            
    uDotC     =  (uX1 + uZ1);                                                                       
    lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
    lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
    //MZP and PZM                                                                                            
    uDotC     =  (uZ1 - uX1);                                                                   
    lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));    
    lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC)); 
}   

template <typename dataType1>
void getFEqG56(lbmRD3Q41<dataType1> &lbModel,dataType1 rho,dataType1 uX,dataType1 uY,dataType1 uZ,dataType1 theta)
{
    dataType1 delThetaBy2 ;
    dataType1 f0V(0.0),uDotC(0.0),twoMinusU2(0.0);
    dataType1 order1(0.0),order2(0.0);
    dataType1 oneByTheta ,  delSqTheta0p125 ;                                        
    
    oneByTheta  = 1.0/theta ;                                                             
    delThetaBy2 = 0.5*(theta - lbModel.theta0)*lbModel.oneByTheta0;                       
    delSqTheta0p125 =  0.5* delThetaBy2*delThetaBy2;                                              
    
    rho  *= 0.5;                                                                          
    dataType1 uX1 = uX*oneByTheta;                                           
    dataType1 uY1 = uY*oneByTheta;
    dataType1 uZ1 = uZ*oneByTheta;                                                         
    
    //         u2  =  (uX1*uX1+uY1*uY1+uZ1*uZ1)*oneByTheta;                                               
    //         twoMinusU2 = 2.0-u2;
    twoMinusU2 = 2.0-(uX1*uX1 + uY1*uY1 + uZ1*uZ1)*theta;
    
    order1    =  delThetaBy2    *lbModel.yMinus3_FCC;
    order2    =  delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_FCC; 
    f0V       =  rho*lbModel.wt[lbModel.DV_P1_P1_ZERO]*(1.0 + order1+ order2);
    //PPZ and MMZ
    uDotC     =  uX1 + uY1;
    lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
    lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
    //MPZ and PMZ                                                                               
    uDotC     =  (uY1 - uX1);                                                             
    lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
    lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
    //ZPZ and ZMZ
    order1    =  delThetaBy2    *lbModel.yMinus3_SC1;
    order2    =  delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_SC1; 
    f0V       =  rho*lbModel.wt[lbModel.DV_ZERO_P1_ZERO]*(1.0 + order1+ order2);    
    uDotC     =  uY1;
    lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
    lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
    //PZZ aqnd MZZ                                                                                  
    uDotC     =   uX1;                                                                          
    lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
    lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));                      
}                                                                                                            

template <typename dataType1>
void getFEqG78910(lbmRD3Q41<dataType1> &lbModel,dataType1 rho,dataType1 uX,dataType1 uY,dataType1 uZ,dataType1 theta)
{
    dataType1 delThetaBy2 ;
    dataType1 f0V(0.0),f0V1(0.0),uDotC(0.0),twoMinusU2(0.0),uDotCSq(0.0);
    dataType1 order1(0.0),order2(0.0);
    dataType1 oneByTheta ,  delSqTheta0p125 ;                                        
    
    delThetaBy2 = 0.5*(theta - lbModel.theta0)*lbModel.oneByTheta0;                       
    delSqTheta0p125 =  0.5* delThetaBy2*delThetaBy2;                                              
    oneByTheta  = 1.0/theta ;                                                             
    
    rho  *= 0.5;                                                                          
    dataType1 uX1 = uX*oneByTheta;                                           
    dataType1 uY1 = uY*oneByTheta;
    dataType1 uZ1 = uZ*oneByTheta;                                                         
    
    twoMinusU2 = 2.0-(uX1*uX1 + uY1*uY1 + uZ1*uZ1)*theta;
    
    order1    =  1.0 + delThetaBy2*lbModel.yMinus3_BCC +  delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_BCC; 
    f0V       =  rho*lbModel.wt[lbModel.DV_P_P_P]*(order1);
    order2    =  1.0 + delThetaBy2*lbModel.yMinus3_BCC1 + delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_BCC1;         
    f0V1      =  rho*lbModel.wt[lbModel.DV_P1_P1_P1]*(order2);        
    //PPP1 and MMM1        
    uDotC     = (uX1 + uY1 + uZ1);      
    uDotCSq   = uDotC*uDotC;        
    lbModel.fTemp9 [0][lbModel.G9_DV_P1_P1_P1]   = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);
    lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1]  = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);   
    //PPP and MMM
    lbModel.fTemp7[0][lbModel.G7_DV_P_P_P]   = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);
    lbModel.fTemp8[0][lbModel.G8_DV_M_M_M]   = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);
    
    //MPP1 and PMM1                                                                             
    uDotC     = (uY1 - uX1 + uZ1); 
    uDotCSq   = uDotC*uDotC;
    lbModel.fTemp9 [0][lbModel.G9_DV_M1_P1_P1]  = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);
    lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);  
    //MPP and PMM                                                                           
    lbModel.fTemp7[0][lbModel.G7_DV_M_P_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);     
    lbModel.fTemp8[0][lbModel.G8_DV_P_M_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);       
    
    //MMP1 and PPM 1                                                                                     
    uDotC     = (uZ1 - uX1 - uY1);           
    uDotCSq   = uDotC*uDotC;       
    lbModel.fTemp9 [0][lbModel.G9_DV_M1_M1_P1] = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);       
    lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);        
    //MMP and PPM                                                                                  
    lbModel.fTemp7[0][lbModel.G7_DV_M_M_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);       
    lbModel.fTemp8[0][lbModel.G8_DV_P_P_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);       
    
    //PMP and MPM                                                                                      
    uDotC     = (uX1 - uY1 + uZ1);        
    uDotCSq   = uDotC*uDotC;       
    lbModel.fTemp9 [0][lbModel.G9_DV_P1_M1_P1]  = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);       
    lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);         
    //PMP and MPM                                                                                  
    lbModel.fTemp7[0][lbModel.G7_DV_P_M_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);       
    lbModel.fTemp8[0][lbModel.G8_DV_M_P_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq); 
}

/////////////////////////////////////////
/////////////////////////////////////////
/////////////////////////////////////////
/////////////////////////////////////////
//          Diffuse Bounceback         //
/////////////////////////////////////////
/////////////////////////////////////////
/////////////////////////////////////////
/////////////////////////////////////////

template <int N,int numblock, typename dataType1>
void getRhoAll(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, dataType1> &rhoGrid)            
{
    dataType1 rho(0.0);
    dataType1 rhoArr[4] __attribute__ ((aligned(32)));
    
    for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++)                   
        for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++)                          
            for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1=i1+4)                  
            {
                getDensityFromNode(lbModel,myGrid,i1,i2,i3, rhoArr);		
                for(int index=0;index<4;index++)
                    rhoGrid(i1+index,i2,i3,0,nodeTYPE::NODE,0) = rhoArr[index]; 
            }
            for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++)                   
                for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++)                          
                    for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1=i1+4)                  
                    {
                        getDensityFromCell(lbModel,myGrid,i1,i2,i3, rhoArr);		
                        for(int index=0;index<4;index++)
                            rhoGrid(i1+index,i2,i3,0,nodeTYPE::CELL,0) = rhoArr[index]; 
                    }
}

template <int N,int numblock, typename dataType1>
void getRhoAndVelocityAll(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, dataType1> &rhoGrid,gridBCC3D<1, 1, dataType1> &uXGrid,gridBCC3D<1, 1, dataType1> &uYGrid,gridBCC3D<1, 1, dataType1> &uZGrid)            
{
    int VECT_LENGTH = 4;
    
    dataType1 *rho1,*uX1,*uY1,*uZ1,*theta1; 
    rho1   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uX1    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uY1    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uZ1    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    theta1 = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);
    
    for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++)                   
    {                                                                
        for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++)                          
        {                    
            for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1=i1+4)                  
            {
                getHydroMomentsFromNode(lbModel,myGrid,i1,i2,i3,rho1,uX1,uY1,uZ1,theta1);
                
                for(int i=0;i<4;i++)
                {
                    rhoGrid(i1+i,i2,i3,0,nodeTYPE::NODE,0) = rho1[i]; 
                    uXGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0) = 0.0;//uX1[i]; 
                    uYGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0) = 0.0;//uY1[i]; 
                    uZGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0) = 0.0;//uZ1[i]; 
                }
            }
        }
    }
    
    for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++)                   
    {                                                                
        for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++)                          
        {                    
            for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1=i1+4)                  
            {
                getHydroMomentsFromCell(lbModel,myGrid,i1,i2,i3,rho1,uX1,uY1,uZ1,theta1);
                for(int i=0;i<4;i++)
                {
                    rhoGrid(i1+i,i2,i3,0,nodeTYPE::CELL,0) = rho1[i]; 
                    uXGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0) = 0.0;//uX1[i]; 
                    uYGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0) = 0.0;//uY1[i]; 
                    uZGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0) = 0.0;//uZ1[i]; 
                }
            }
        }
    }
}

template <int N,int numblock, typename dataType1>
void getAllMoments(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, dataType1> &rhoGrid,gridBCC3D<1, 1, dataType1> &uXGrid,gridBCC3D<1, 1, dataType1> &uYGrid,gridBCC3D<1, 1, dataType1> &uZGrid,gridBCC3D<1, 1, dataType1> &pXXGrid,gridBCC3D<1, 1, dataType1> &pYYGrid,gridBCC3D<1, 1, dataType1> &pZZGrid,gridBCC3D<1, 1, dataType1> &pXYGrid,gridBCC3D<1, 1, dataType1> &pYZGrid,gridBCC3D<1, 1, dataType1> &pZXGrid)            
{
    int VECT_LENGTH = 4;
    
    dataType1 *rho1,*uX1,*uY1,*uZ1,*theta1;
    dataType1 *pXX,*pYY,*pZZ,*pXY,*pYZ,*pZX;
    rho1   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uX1    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uY1    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uZ1    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    theta1 = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);
    pXX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    pYY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    pZZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    pXY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    pYZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);
    pZX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);
    
    
    //     dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    //     dataType1 Pxx(0.0),Pyy(0.0),Pzz(0.0),Pxy(0.0),Pyz(0.0),Pzx(0.0); 
    //     dataType1 grad[lbModel.dvN];    
    
    for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++)                   
    {                                                                
        for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++)                          
        {                    
            for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1=i1+4)                  
            {
                copyFromNode(lbModel,myGrid,VECT_LENGTH,i1,i2,i3);
                getGrad11Moment(lbModel,VECT_LENGTH,rho1,uX1,uY1,uZ1,theta1,pXX,pYY,pZZ,pXY,pYZ,pZX);  
                
                for(int i=0;i<4;i++)
                {  
                    rhoGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = rho1[i];  
                    uXGrid  (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = 0.0;//uX1 [i]; 
                    uYGrid  (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = 0.0;//uY1 [i]; 
                    uZGrid  (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = 0.0;//uZ1 [i]; 
                    pXXGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = pXX [i]; 
                    pYYGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = pYY [i]; 
                    pZZGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = pZZ [i];
                    pXYGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = pXY [i]; 
                    pYZGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = pYZ [i]; 
                    pZXGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = pZX [i];
                    //                     thetaGrid (i1+i,i2,i3,0,nodeTYPE::NODE,0)  = theta1 [i];
                }
            }
        }
    }
    
    
    for (int i3 = myGrid.nB3; i3 <= myGrid.nE3; i3++)                   
    {                                                                
        for (int i2 = myGrid.nB2; i2 <= myGrid.nE2; i2++)                          
        {                    
            for (int i1 = myGrid.nB1; i1 <= myGrid.nE1; i1=i1+4)                  
            {
                copyFromCell(lbModel,myGrid,VECT_LENGTH,i1,i2,i3);
                getGrad11Moment(lbModel,VECT_LENGTH,rho1,uX1,uY1,uZ1,theta1,pXX,pYY,pZZ,pXY,pYZ,pZX);  
                
                for(int i=0;i<4;i++)
                {  
                    rhoGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = rho1[i];  
                    uXGrid  (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = 0.0;//uX1 [i]; 
                    uYGrid  (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = 0.0;//uY1 [i]; 
                    uZGrid  (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = 0.0;//uZ1 [i]; 
                    pXXGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = pXX [i]; 
                    pYYGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = pYY [i]; 
                    pZZGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = pZZ [i];
                    pXYGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = pXY [i]; 
                    pYZGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = pYZ [i]; 
                    pZXGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = pZX [i];
                    //                     thetaGrid (i1+i,i2,i3,0,nodeTYPE::CELL,0)  = theta1 [i];
                }
            }
        }
    }
}

template <int N,int numblock, typename dataType1>
void diffusebounceBackNodeG12Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)                
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)                 
            {
                if(marker(i1,i2,i3,0,nodeTYPE::NODE,0) == FLUID)
                {
                    int calculate = 0;
                    //ZZP1
                    if(marker(i1,i2,i3+1,0,nodeTYPE::NODE,0)!=FLUID && marker(i1,i2,i3+2,0,nodeTYPE::NODE,0)!=FLUID) 
                    {
                        if(calculate==0)
                        {       
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1; 
                        }
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_ZERO_M1) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_ZERO_M1);
                    } 
                    
                    if(marker(i1,i2,i3+1,0,nodeTYPE::NODE,0)!=FLUID && marker(i1,i2,i3+2,0,nodeTYPE::NODE,0)==FLUID) 
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_ZERO_M1) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_ZERO_M1);
                    } 
                    
                    //ZZP2
                    if((marker(i1,i2,i3+2,0,nodeTYPE::NODE,0)!=FLUID)) 
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_ZERO_M2) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ += 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_ZERO_M2);
                    } 
                    
                    if( (marker(i1,i2,i3+1,0,nodeTYPE::NODE,0) != FLUID && marker(i1,i2,i3+2,0,nodeTYPE::NODE,0) == FLUID) )
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_ZERO_M2) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ += 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_ZERO_M2);
                    }
                    
                    //ZP2Z
                    if( (marker(i1,i2+2,i3,0,nodeTYPE::NODE,0)!=FLUID))
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_M2_ZERO) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY += 2.0*myGrid(i1  ,i2 ,i3  ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_M2_ZERO);
                    }
                    
                    if( (marker(i1,i2+1,i3,0,nodeTYPE::NODE,0) != FLUID && marker(i1,i2+2,i3,0,nodeTYPE::NODE,0) == FLUID) )
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_M2_ZERO) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY += 2.0*myGrid(i1  ,i2   ,i3,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_ZERO_M2_ZERO);
                    }                    
                    
                    //P2ZZ
                    if((marker(i1+2,i2,i3,0,nodeTYPE::NODE,0)!=FLUID))
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_M2_ZERO_ZERO) = lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX += 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_M2_ZERO_ZERO);
                    }
                    
                    if( (marker(i1+1,i2,i3,0,nodeTYPE::NODE,0) != FLUID && marker(i1+2,i2,i3,0,nodeTYPE::NODE,0) == FLUID) )
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_M2_ZERO_ZERO) = lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX += 2.0*myGrid(i1,i2,i3,lbModel.G2,nodeTYPE::NODE,lbModel.G2_DV_M2_ZERO_ZERO);
                    }              
                    
                    //ZZM1
                    if(marker(i1,i2,i3-1,0,nodeTYPE::NODE,0)!=FLUID && marker(i1,i2,i3-2,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_ZERO_P1) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ -= myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_ZERO_P1);
                    }   
                    //ZZM1
                    if(marker(i1,i2,i3-1,0,nodeTYPE::NODE,0)!=FLUID && marker(i1,i2,i3-2,0,nodeTYPE::NODE,0)==FLUID)
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_ZERO_P1) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ -= myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_ZERO_P1);
                    }               
                    
                    //ZZM2
                    if((marker(i1,i2,i3-2,0,nodeTYPE::NODE,0)!=FLUID))
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_ZERO_P2) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ -= 2.0*myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_ZERO_P2);
                    }   
                    
                    if( (marker(i1,i2,i3-1,0,nodeTYPE::NODE,0) != FLUID && marker(i1,i2,i3-2,0,nodeTYPE::NODE,0) == FLUID) )
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_ZERO_P2) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ -= 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_ZERO_P2);
                    }
                    
                    //ZM2Z
                    if((marker(i1,i2-2,i3,0,nodeTYPE::NODE,0)!=FLUID))
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_P2_ZERO) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY -= 2.0*myGrid(i1  ,i2 ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_P2_ZERO);
                    }
                    
                    if( (marker(i1,i2-1,i3,0,nodeTYPE::NODE,0) != FLUID && marker(i1,i2-2,i3,0,nodeTYPE::NODE,0) == FLUID) )
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_P2_ZERO) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY -= 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_ZERO_P2_ZERO);
                    }
                    
                    //M2ZZ
                    if((marker(i1-2,i2,i3,0,nodeTYPE::NODE,0)!=FLUID))
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_P2_ZERO_ZERO) = lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX -= 2.0*myGrid(i1 ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_P2_ZERO_ZERO);
                    }
                    
                    if( (marker(i1-1,i2,i3,0,nodeTYPE::NODE,0) != FLUID && marker(i1-2,i2,i3,0,nodeTYPE::NODE,0) == FLUID) )
                    {
                        if(calculate==0)
                        {                        
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate=1;   
                        }
                        
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_P2_ZERO_ZERO) = lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX -= 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::NODE,lbModel.G1_DV_P2_ZERO_ZERO);
                    }
                }
            }
        }
    }        
}

template <int N,int numblock, typename dataType1>
void diffusebounceBackCellG12Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)                
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)                 
            {
                
                if(marker(i1,i2,i3,0,nodeTYPE::CELL,0) == FLUID)
                {
                    int calculate = 0;
                    //ZZP1
                    if(marker(i1,i2,i3+1,0,nodeTYPE::CELL,0)!=FLUID && marker(i1,i2,i3+2,0,nodeTYPE::CELL,0)!=FLUID) 
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_ZERO_M1) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_ZERO_M1);
                    } 
                    
                    if(marker(i1,i2,i3+1,0,nodeTYPE::CELL,0)!=FLUID && marker(i1,i2,i3+2,0,nodeTYPE::CELL,0)==FLUID) 
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_ZERO_M1) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_ZERO_M1);
                    } 
                    
                    //ZZP2
                    if((marker(i1,i2,i3+2,0,nodeTYPE::CELL,0)!=FLUID)) 
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_ZERO_M2) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ += 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_ZERO_M2);
                    } 
                    
                    if( (marker(i1,i2,i3+1,0,nodeTYPE::CELL,0) != FLUID && marker(i1,i2,i3+2,0,nodeTYPE::CELL,0) == FLUID) )
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_ZERO_M2) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_ZERO_M2];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ += 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_ZERO_M2);
                    }
                    
                    //ZP2Z
                    if( (marker(i1,i2+2,i3,0,nodeTYPE::CELL,0)!=FLUID))
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_M2_ZERO) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY += 2.0*myGrid(i1  ,i2 ,i3  ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_M2_ZERO);
                    }
                    
                    if( (marker(i1,i2+1,i3,0,nodeTYPE::CELL,0) != FLUID && marker(i1,i2+2,i3,0,nodeTYPE::CELL,0) == FLUID) )
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_M2_ZERO) = lbModel.fTemp2[0][lbModel.G2_DV_ZERO_M2_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY += 2.0*myGrid(i1  ,i2   ,i3,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_ZERO_M2_ZERO);
                    }                    
                    
                    //P2ZZ
                    if((marker(i1+2,i2,i3,0,nodeTYPE::CELL,0)!=FLUID))
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_M2_ZERO_ZERO) = lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX += 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_M2_ZERO_ZERO);
                    }
                    
                    if( (marker(i1+1,i2,i3,0,nodeTYPE::CELL,0) != FLUID && marker(i1+2,i2,i3,0,nodeTYPE::CELL,0) == FLUID) )
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_M2_ZERO_ZERO) = lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX += 2.0*myGrid(i1,i2,i3,lbModel.G2,nodeTYPE::CELL,lbModel.G2_DV_M2_ZERO_ZERO);
                    }              
                    
                    //ZZM1
                    if(marker(i1,i2,i3-1,0,nodeTYPE::CELL,0)!=FLUID && marker(i1,i2,i3-2,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_ZERO_P1) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ -= myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_ZERO_P1);
                    }   
                    //ZZM1
                    if(marker(i1,i2,i3-1,0,nodeTYPE::CELL,0)!=FLUID && marker(i1,i2,i3-2,0,nodeTYPE::CELL,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_ZERO_P1) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ -= myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_ZERO_P1);
                    }               
                    
                    //ZZM2
                    if((marker(i1,i2,i3-2,0,nodeTYPE::CELL,0)!=FLUID))
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_ZERO_P2) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ -= 2.0*myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_ZERO_P2);
                    }   
                    
                    if( (marker(i1,i2,i3-1,0,nodeTYPE::CELL,0) != FLUID && marker(i1,i2,i3-2,0,nodeTYPE::CELL,0) == FLUID) )
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_ZERO_P2) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_ZERO_P2];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceZ -= 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_ZERO_P2);
                    }
                    
                    //ZM2Z
                    if((marker(i1,i2-2,i3,0,nodeTYPE::CELL,0)!=FLUID))
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_P2_ZERO) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY -= 2.0*myGrid(i1  ,i2 ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_P2_ZERO);
                    }
                    
                    if( (marker(i1,i2-1,i3,0,nodeTYPE::CELL,0) != FLUID && marker(i1,i2-2,i3,0,nodeTYPE::CELL,0) == FLUID) )
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_P2_ZERO) = lbModel.fTemp1[0][lbModel.G1_DV_ZERO_P2_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY -= 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_ZERO_P2_ZERO);
                    }
                    
                    //M2ZZ
                    if((marker(i1-2,i2,i3,0,nodeTYPE::CELL,0)!=FLUID))
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_P2_ZERO_ZERO) = lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX -= 2.0*myGrid(i1 ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_P2_ZERO_ZERO);
                    }
                    
                    if( (marker(i1-1,i2,i3,0,nodeTYPE::CELL,0) != FLUID && marker(i1-2,i2,i3,0,nodeTYPE::CELL,0) == FLUID) )
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG12(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }                       
                        myGrid(i1  ,i2  ,i3 ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_P2_ZERO_ZERO) = lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX -= 2.0*myGrid(i1  ,i2  ,i3  ,lbModel.G1,nodeTYPE::CELL,lbModel.G1_DV_P2_ZERO_ZERO);
                    }
                }
            }
        }
    }        
}

template <int N,int numblock, typename dataType1>
void diffusebounceBackNodeG34Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)                
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)                 
            {
                
                if(marker(i1,i2,i3,0,nodeTYPE::NODE,0) == FLUID)
                {
                    int calculate = 0;
                    if(marker(i1  ,i2+1,i3+1,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_ZERO_M1_M1) = lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceY += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_ZERO_M1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_ZERO_M1_M1);
                        }
                    }
                    if(marker(i1  ,i2-1,i3+1,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        
                            calculate = 1;
                        }
                        
                        myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_ZERO_P1_M1) = lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceY -= myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_ZERO_P1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_ZERO_P1_M1);
                        }
                    }
                    if(marker(i1+1,i2  ,i3+1,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        
                            calculate = 1;
                        }
                        
                        myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_M1_ZERO_M1) = lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_M1_ZERO_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_M1_ZERO_M1);
                        }
                    }                           
                    if(marker(i1-1,i2  ,i3+1,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        
                            calculate = 1;
                        }
                        
                        myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_P1_ZERO_M1) = lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_P1_ZERO_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::NODE,lbModel.G4_DV_P1_ZERO_M1);
                        } 
                    }
                    if(marker(i1  ,i2-1,i3-1,0,nodeTYPE::NODE,0)!=FLUID)                                                                                    
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        
                            calculate = 1;
                        }
                        
                        myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_ZERO_P1_P1) = lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceY -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_ZERO_P1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_ZERO_P1_P1);
                        }
                    }                           
                    if(marker(i1  ,i2+1,i3-1,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        
                            calculate = 1;
                        }
                        
                        myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_ZERO_M1_P1) = lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceY += myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_ZERO_M1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_ZERO_M1_P1);
                        }
                    }         
                    if(marker(i1-1,i2  ,i3-1,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        
                            calculate = 1;
                        }
                        
                        myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_P1_ZERO_P1) = lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_P1_ZERO_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_P1_ZERO_P1);
                        }  
                    }      
                    if(marker(i1+1,i2  ,i3-1,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        
                            calculate = 1;
                        }
                        
                        myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_M1_ZERO_P1) = lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_M1_ZERO_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::NODE,lbModel.G3_DV_M1_ZERO_P1);
                        }
                    }
                }
            }
        }
    }
}

template <int N,int numblock, typename dataType1>
void diffusebounceBackCellG34Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)               
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)                 
            {
                if(marker(i1,i2,i3,0,nodeTYPE::CELL,0) == FLUID)
                {
                    int calculate = 0;
                    if(marker(i1  ,i2+1,i3+1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        calculate = 1;
                        }  
                        myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_ZERO_M1_M1) = lbModel.fTemp4[0][lbModel.G4_DV_ZERO_M1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceY += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_ZERO_M1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_ZERO_M1_M1);
                        }
                    }
                    if(marker(i1  ,i2-1,i3+1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        calculate = 1;
                        }  
                        myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_ZERO_P1_M1) = lbModel.fTemp4[0][lbModel.G4_DV_ZERO_P1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceY -= myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_ZERO_P1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_ZERO_P1_M1);
                        }
                    }
                    if(marker(i1+1,i2  ,i3+1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        calculate = 1;
                        }  
                        
                        myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_M1_ZERO_M1) = lbModel.fTemp4[0][lbModel.G4_DV_M1_ZERO_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_M1_ZERO_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_M1_ZERO_M1);
                        }
                    }                           
                    if(marker(i1-1,i2  ,i3+1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        calculate = 1;
                        }  
                        
                        myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_P1_ZERO_M1) = lbModel.fTemp4[0][lbModel.G4_DV_P1_ZERO_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_P1_ZERO_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G4,nodeTYPE::CELL,lbModel.G4_DV_P1_ZERO_M1);
                        } 
                    }
                    if(marker(i1  ,i2-1,i3-1,0,nodeTYPE::CELL,0)!=FLUID)                                                                                    
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        calculate = 1;
                        }  
                        myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_ZERO_P1_P1) = lbModel.fTemp3[0][lbModel.G3_DV_ZERO_P1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceY -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_ZERO_P1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_ZERO_P1_P1);
                        }
                    }                           
                    if(marker(i1  ,i2+1,i3-1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        calculate = 1;
                        }  
                        myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_ZERO_M1_P1) = lbModel.fTemp3[0][lbModel.G3_DV_ZERO_M1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceY += myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_ZERO_M1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_ZERO_M1_P1);
                        }
                    }         
                    if(marker(i1-1,i2  ,i3-1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        calculate = 1;
                        }  
                        myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_P1_ZERO_P1) = lbModel.fTemp3[0][lbModel.G3_DV_P1_ZERO_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_P1_ZERO_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_P1_ZERO_P1);
                        }  
                    }      
                    if(marker(i1+1,i2  ,i3-1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG34(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);                        calculate = 1;
                        }  
                        myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_M1_ZERO_P1) = lbModel.fTemp3[0][lbModel.G3_DV_M1_ZERO_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_M1_ZERO_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G3,nodeTYPE::CELL,lbModel.G3_DV_M1_ZERO_P1);
                        }
                    }
                }
            }
        }
    }
}

template <int N,int numblock, typename dataType1>
void diffusebounceBackNodeG56Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)               
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)                 
            {
                if(marker(i1,i2,i3,0,nodeTYPE::NODE,0) == FLUID)
                {  
                    int calculate = 0;
                    
                    if(marker(i1+1,i2+1,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_M1_M1_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_M1_M1_ZERO);
                            ForceY += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_M1_M1_ZERO);
                        }   
                    }
                    if(marker(i1-1,i2+1,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_P1_M1_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {             
                            ForceX -= myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_P1_M1_ZERO);
                            ForceY += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_P1_M1_ZERO);
                        }
                    }
                    if(marker(i1  ,i2+1,i3  ,0,nodeTYPE::NODE,0)!=FLUID && marker(i1  ,i2+2,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_ZERO_M1_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY += myGrid(i1,i2,i3 ,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_ZERO_M1_ZERO);
                    } 
                    if(marker(i1  ,i2+1,i3  ,0,nodeTYPE::NODE,0)!=FLUID && marker(i1  ,i2+2,i3  ,0,nodeTYPE::NODE,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_ZERO_M1_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY += myGrid(i1,i2,i3 ,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_ZERO_M1_ZERO);
                    } 
                    if(marker(i1+1,i2  ,i3  ,0,nodeTYPE::NODE,0)!=FLUID && marker(i1+2,i2  ,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_M1_ZERO_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_M1_ZERO_ZERO);
                    }  
                    if(marker(i1+1,i2  ,i3  ,0,nodeTYPE::NODE,0)!=FLUID && marker(i1+2,i2  ,i3  ,0,nodeTYPE::NODE,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_M1_ZERO_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::NODE,lbModel.G6_DV_M1_ZERO_ZERO);
                    }              
                    if(marker(i1-1,i2-1,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_P1_P1_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_P1_P1_ZERO);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_P1_P1_ZERO);
                        } 
                    }
                    if(marker(i1+1,i2-1,i3  ,0,nodeTYPE::NODE,0) !=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_M1_P1_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {             
                            ForceX += myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_M1_P1_ZERO);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_M1_P1_ZERO);
                        }
                    }
                    if(marker(i1  ,i2-1,i3  ,0,nodeTYPE::NODE,0)!=FLUID && marker(i1  ,i2-2,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_ZERO_P1_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_ZERO_P1_ZERO);
                    }              
                    if(marker(i1  ,i2-1,i3  ,0,nodeTYPE::NODE,0)!=FLUID && marker(i1  ,i2-2,i3  ,0,nodeTYPE::NODE,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_ZERO_P1_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_ZERO_P1_ZERO);
                    }   
                    if(marker(i1-1,i2  ,i3  ,0,nodeTYPE::NODE,0)!=FLUID && marker(i1-2,i2  ,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_P1_ZERO_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_P1_ZERO_ZERO);
                    }   
                    if(marker(i1-1,i2  ,i3  ,0,nodeTYPE::NODE,0)!=FLUID && marker(i1-2,i2  ,i3  ,0,nodeTYPE::NODE,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }   
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_P1_ZERO_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::NODE,lbModel.G5_DV_P1_ZERO_ZERO);
                    }     
                }   
            }
        }
    }
}         

template <int N,int numblock, typename dataType1>
void diffusebounceBackCellG56Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)               
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)                 
            {
                if(marker(i1,i2,i3,0,nodeTYPE::CELL,0) == FLUID)
                {  
                    int calculate = 0;
                    if(marker(i1+1,i2+1,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_M1_M1_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_M1_M1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_M1_M1_ZERO);
                            ForceY += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_M1_M1_ZERO);
                        }   
                    }
                    if(marker(i1-1,i2+1,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_P1_M1_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_P1_M1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {             
                            ForceX -= myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_P1_M1_ZERO);
                            ForceY += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_P1_M1_ZERO);
                        }
                    }
                    if(marker(i1  ,i2+1,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1  ,i2+2,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_ZERO_M1_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY += myGrid(i1,i2,i3 ,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_ZERO_M1_ZERO);
                    } 
                    if(marker(i1  ,i2+1,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1  ,i2+2,i3  ,0,nodeTYPE::CELL,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_ZERO_M1_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_ZERO_M1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY += myGrid(i1,i2,i3 ,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_ZERO_M1_ZERO);
                    } 
                    if(marker(i1+1,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1+2,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_M1_ZERO_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_M1_ZERO_ZERO);
                    }  
                    if(marker(i1+1,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1+2,i2  ,i3  ,0,nodeTYPE::CELL,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_M1_ZERO_ZERO) = lbModel.fTemp6[0][lbModel.G6_DV_M1_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX += myGrid(i1,i2,i3,lbModel.G6,nodeTYPE::CELL,lbModel.G6_DV_M1_ZERO_ZERO);
                    }              
                    if(marker(i1-1,i2-1,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_P1_P1_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_P1_P1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_P1_P1_ZERO);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_P1_P1_ZERO);
                        } 
                    }
                    if(marker(i1+1,i2-1,i3  ,0,nodeTYPE::CELL,0) !=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_M1_P1_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_M1_P1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {             
                            ForceX += myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_M1_P1_ZERO);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_M1_P1_ZERO);
                        }
                    }
                    if(marker(i1  ,i2-1,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1  ,i2-2,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_ZERO_P1_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_ZERO_P1_ZERO);
                    }              
                    if(marker(i1  ,i2-1,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1  ,i2-2,i3  ,0,nodeTYPE::CELL,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_ZERO_P1_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_ZERO_P1_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceY -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_ZERO_P1_ZERO);
                    }   
                    if(marker(i1-1,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1-2,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_P1_ZERO_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_P1_ZERO_ZERO);
                    }   
                    if(marker(i1-1,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1-2,i2  ,i3  ,0,nodeTYPE::CELL,0)==FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG56(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_P1_ZERO_ZERO) = lbModel.fTemp5[0][lbModel.G5_DV_P1_ZERO_ZERO];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                            ForceX -= myGrid(i1,i2,i3,lbModel.G5,nodeTYPE::CELL,lbModel.G5_DV_P1_ZERO_ZERO);
                    }     
                }   
            }
        }
    }
}         

template <int N,int numblock, typename dataType1>
void diffusebounceBackNodeG910Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)               
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)                 
            { 
                if(marker(i1,i2,i3,0,nodeTYPE::NODE,0) == FLUID)
                {  
                    if(marker(i1+1,i2+1,i3+1,0,nodeTYPE::NODE,0)!=FLUID)  
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_M1_M1) = lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_M1_M1);
                            ForceY += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_M1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_M1_M1);
                        }   
                    }
                    
                    if(marker(i1-1,i2+1,i3+1,0,nodeTYPE::NODE,0)!=FLUID)  
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_M1_M1) = lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_M1_M1);
                            ForceY += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_M1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_M1_M1);
                        }   
                    }
                    
                    if(marker(i1-1,i2-1,i3+1,0,nodeTYPE::NODE,0)!=FLUID)  
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_P1_M1) = lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_P1_M1);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_P1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_P1_M1);
                        }   
                    }
                    
                    if(marker(i1+1,i2-1,i3+1,0,nodeTYPE::NODE,0)!=FLUID)  
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_P1_M1) = lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_P1_M1);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_P1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_P1_M1);
                        }  
                    }
                    if(marker(i1-1,i2-1,i3-1,0,nodeTYPE::NODE,0)!=FLUID)  
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_P1_P1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_P1_P1_P1);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_P1_P1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_P1_P1_P1);
                        }
                    }
                    if(marker(i1+1,i2-1,i3-1,0,nodeTYPE::NODE,0)!=FLUID)  
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_M1_P1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1];
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_M1_P1_P1);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_M1_P1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_M1_P1_P1);
                        }   
                    }
                    if(marker(i1+1,i2+1,i3-1,0,nodeTYPE::NODE,0)!=FLUID)  
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_M1_M1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_M1_M1_P1);
                            ForceY += myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_M1_M1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_M1_M1_P1);
                        }   
                    }
                    if(marker(i1-1,i2+1,i3-1,0,nodeTYPE::NODE,0)!=FLUID)  
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_P1_M1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_P1_M1_P1);
                            ForceY += myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_P1_M1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::NODE,lbModel.G9_DV_P1_M1_P1);
                        }
                    }
                    
                    
                    if (marker(i1  ,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1+1,i2+1,i3+1,0,nodeTYPE::NODE,0)==FLUID)
                    {
                        rho  = rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_M1_M1)  = lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1];
                        
                        rho  = rhoGrid(i1+1,i2+1,i3+1,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1+1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_P1_P1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1];      
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_M1_M1);
                            ForceY += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_M1_M1);                       
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_M1_M1);
                            ForceX -= myGrid(i1+1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_P1_P1_P1);
                            ForceY -= myGrid(i1+1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_P1_P1_P1);                       
                            ForceZ -= myGrid(i1+1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_P1_P1_P1);                
                        }
                    } 
                    if((marker(i1-1,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1-1,i2+1,i3+1,0,nodeTYPE::NODE,0)==FLUID)) 
                    {
                        
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_M1_M1)  = lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1];
                        
                        rho  =    rhoGrid(i1-1,i2+1,i3+1,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1-1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_M1_P1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1];  
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {                ForceX -= myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_M1_M1);
                            ForceY += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_M1_M1);                       
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_M1_M1);  
                            ForceX += myGrid(i1-1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_M1_P1_P1);
                            ForceY -= myGrid(i1-1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_M1_P1_P1);                       
                            ForceZ -= myGrid(i1-1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_M1_P1_P1);  
                        }      
                    } 
                    if(marker(i1-1,i2-1,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1-1,i2-1,i3+1,0,nodeTYPE::NODE,0)==FLUID)
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_P1_M1)  = lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1];
                        
                        rho  =    rhoGrid(i1-1,i2-1,i3+1,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1-1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_M1_M1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]; 
                        
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_P1_M1);
                            ForceY -= myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_P1_M1);                       
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_P1_P1_M1);                 
                            ForceX += myGrid(i1-1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_M1_M1_P1);
                            ForceY += myGrid(i1-1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_M1_M1_P1);                       
                            ForceZ -= myGrid(i1-1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_M1_M1_P1); 
                        }
                    }
                    
                    if(marker(i1  ,i2-1,i3  ,0,nodeTYPE::CELL,0)!=FLUID && marker(i1+1,i2-1,i3+1,0,nodeTYPE::NODE,0)==FLUID)
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_P1_M1)  = lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1];
                        
                        rho  =    rhoGrid(i1+1,i2-1,i3+1,0,nodeTYPE::NODE,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1+1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_P1_M1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]; 
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_P1_M1);
                            ForceY -= myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_P1_M1);                       
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::NODE,lbModel.G10_DV_M1_P1_M1); 
                            ForceX -= myGrid(i1+1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_P1_M1_P1);
                            ForceY += myGrid(i1+1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_P1_M1_P1);                       
                            ForceZ -= myGrid(i1+1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::NODE, lbModel.G9_DV_P1_M1_P1); 
                        }            
                        
                    }
                    
                }
            }
        }
    }
}

template <int N,int numblock, typename dataType1>
void diffusebounceBackCellG910Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)               
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)                 
            { 
                if(marker(i1,i2,i3,0,nodeTYPE::CELL,0) == FLUID)
                {  
                    if(marker(i1+1,i2+1,i3+1,0,nodeTYPE::CELL,0)!=FLUID)  
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        
                        myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_M1_M1) = lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_M1_M1);
                            ForceY += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_M1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_M1_M1);
                        }   
                    }
                    if(marker(i1-1,i2+1,i3+1,0,nodeTYPE::CELL,0)!=FLUID)  
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        
                        myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_M1_M1) = lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_M1_M1);
                            ForceY += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_M1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_M1_M1);
                        }   
                    }
                    if(marker(i1-1,i2-1,i3+1,0,nodeTYPE::CELL,0)!=FLUID)  
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        
                        myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_P1_M1) = lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_P1_M1);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_P1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_P1_M1);
                        }   
                    }
                    if(marker(i1+1,i2-1,i3+1,0,nodeTYPE::CELL,0)!=FLUID)  
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        
                        myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_P1_M1) = lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_P1_M1);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_P1_M1);
                            ForceZ += myGrid(i1,i2,i3,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_P1_M1);
                        }   
                    }
                    
                    if(marker(i1-1,i2-1,i3-1,0,nodeTYPE::CELL,0)!=FLUID)  
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        
                        myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_P1_P1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_P1_P1_P1);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_P1_P1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_P1_P1_P1);
                        }   
                    }
                    if(marker(i1+1,i2-1,i3-1,0,nodeTYPE::CELL,0)!=FLUID)  
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        
                        myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_M1_P1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_M1_P1_P1);
                            ForceY -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_M1_P1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_M1_P1_P1);
                        }   
                    }
                    if(marker(i1+1,i2+1,i3-1,0,nodeTYPE::CELL,0)!=FLUID)  
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        
                        myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_M1_M1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_M1_M1_P1);
                            ForceY += myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_M1_M1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_M1_M1_P1);
                        }   
                    }
                    if(marker(i1-1,i2+1,i3-1,0,nodeTYPE::CELL,0)!=FLUID)  
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        
                        myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_P1_M1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_P1_M1_P1);
                            ForceY += myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_P1_M1_P1);
                            ForceZ -= myGrid(i1,i2,i3,lbModel.G9,nodeTYPE::CELL,lbModel.G9_DV_P1_M1_P1);
                        }
                    }
                    
                    if(marker(i1+1,i2+1,i3+1,0,nodeTYPE::NODE,0)!=FLUID && marker(i1+1,i2+1,i3+1,0,nodeTYPE::CELL,0)==FLUID)
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_M1_M1)  = lbModel.fTemp10[0][lbModel.G10_DV_M1_M1_M1];
                        
                        rho  =    rhoGrid(i1+1,i2+1,i3+1,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1+1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_P1_P1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_P1_P1_P1];      
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_M1_M1);
                            ForceY += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_M1_M1);                       
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_M1_M1);
                            ForceX -= myGrid(i1+1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_P1_P1_P1);
                            ForceY -= myGrid(i1+1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_P1_P1_P1);                       
                            ForceZ -= myGrid(i1+1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_P1_P1_P1);                
                        } 
                    }
                    if( (marker(i1  ,i2+1,i3+1,0,nodeTYPE::NODE,0)!=FLUID && marker(i1-1,i2+1,i3+1,0,nodeTYPE::CELL,0)==FLUID))
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_M1_M1)  = lbModel.fTemp10[0][lbModel.G10_DV_P1_M1_M1];
                        
                        rho  =    rhoGrid(i1-1,i2+1,i3+1,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1-1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_M1_P1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_M1_P1_P1];  
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_M1_M1);
                            ForceY += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_M1_M1);                       
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_M1_M1);  
                            ForceX += myGrid(i1-1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_M1_P1_P1);
                            ForceY -= myGrid(i1-1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_M1_P1_P1);                       
                            ForceZ -= myGrid(i1-1,i2+1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_M1_P1_P1);  
                        } 
                    }
                    if(marker(i1  ,i2  ,i3+1,0,nodeTYPE::NODE,0)!=FLUID && marker(i1-1,i2-1,i3+1,0,nodeTYPE::CELL,0)==FLUID )
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_P1_M1)  = lbModel.fTemp10[0][lbModel.G10_DV_P1_P1_M1];
                        
                        rho  =    rhoGrid(i1-1,i2-1,i3+1,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1-1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_M1_M1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_M1_M1_P1]; 
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {      
                            ForceX -= myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_P1_M1);
                            ForceY -= myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_P1_M1);                       
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_P1_P1_M1);                 
                            ForceX += myGrid(i1-1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_M1_M1_P1);
                            ForceY += myGrid(i1-1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_M1_M1_P1);                       
                            ForceZ -= myGrid(i1-1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_M1_M1_P1); 
                        }
                    }
                    if(marker(i1+1,i2  ,i3+1,0,nodeTYPE::NODE,0)!=FLUID && marker(i1+1,i2-1,i3+1,0,nodeTYPE::CELL,0)==FLUID)
                    {
                        rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_P1_M1)  = lbModel.fTemp10[0][lbModel.G10_DV_M1_P1_M1];
                        
                        rho  =    rhoGrid(i1+1,i2-1,i3+1,0,nodeTYPE::CELL,0); 
                        getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                        myGrid(i1+1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_P1_M1_P1) = lbModel.fTemp9[0][lbModel.G9_DV_P1_M1_P1]; 
                        
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_P1_M1);
                            ForceY -= myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_P1_M1);                       
                            ForceZ += myGrid(i1  ,i2  ,i3  ,lbModel.G10,nodeTYPE::CELL,lbModel.G10_DV_M1_P1_M1); 
                            ForceX -= myGrid(i1+1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_P1_M1_P1);
                            ForceY += myGrid(i1+1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_P1_M1_P1);                       
                            ForceZ -= myGrid(i1+1,i2-1,i3+1,lbModel.G9 ,nodeTYPE::CELL, lbModel.G9_DV_P1_M1_P1); 
                        } 
                    }
                }
            }
        }
    }
}

template <int N,int numblock, typename dataType1>
void diffusebounceBackNodeCellG78Solid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ)               
{
    dataType1 rho(0.0),uX(0.0),uY(0.0),uZ(0.0),theta(0.0); 
    dataType1 pXX(0.0),pYY(0.0),pZZ(0.0),pXY(0.0),pYZ(0.0),pZX(0.0); 
    dataType1 grad[lbModel.dvN];
    
    ///////////////////
    // Node --> Cell //
    ///////////////////        
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--)               
            {  
                int calculate=0;
                if(marker(i1,i2,i3,0,nodeTYPE::NODE,0) == FLUID)
                {  
                    //PPP
                    if(marker(i1  ,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3 ,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M) = lbModel.fTemp8[0][lbModel.G8_DV_M_M_M];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M);
                            ForceY += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M);
                            ForceZ += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M);
                        }
                    }
                    //MPP
                    if(marker(i1-1,i2  ,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M) = lbModel.fTemp8[0][lbModel.G8_DV_P_M_M];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M);
                            ForceY += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M);
                            ForceZ += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M);
                        }
                    }
                    //MMP
                    if(marker(i1-1,i2-1,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M) = lbModel.fTemp8[0][lbModel.G8_DV_P_P_M];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {             
                            ForceX -= 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M);
                            ForceY -= 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M);
                            ForceZ += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M);
                        }
                    }
                    //PMP
                    if(marker(i1  ,i2-1,i3  ,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M) = lbModel.fTemp8[0][lbModel.G8_DV_M_P_M];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M);
                            ForceY -= 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M);
                            ForceZ += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M);
                        }   
                    }
                    
                    if(marker(i1-1,i2-1,i3-1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P) = lbModel.fTemp7[0][lbModel.G7_DV_P_P_P];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {             
                            ForceX -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P);
                            ForceY -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P);
                            ForceZ -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P);
                        }
                    }
                    
                    if(marker(i1  ,i2-1,i3-1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P) = lbModel.fTemp7[0][lbModel.G7_DV_M_P_P];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P);
                            ForceY -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P);
                            ForceZ -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P);
                        }                        
                    }
                    
                    if(marker(i1  ,i2  ,i3-1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P) = lbModel.fTemp7[0][lbModel.G7_DV_M_M_P];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P);
                            ForceY += 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P);
                            ForceZ -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P);
                        }   
                    }
                    
                    if(marker(i1-1,i2  ,i3-1,0,nodeTYPE::CELL,0)!=FLUID)
                    {
                        if(calculate==0)
                        {
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::NODE,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P) = lbModel.fTemp7[0][lbModel.G7_DV_P_M_P];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {             
                            ForceX -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P);
                            ForceY += 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P);
                            ForceZ -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P);
                        }
                    }
                }
            }
        }
    }
    
    ////////////////////
    // Cell --> Node  //
    ////////////////////             
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
        for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                          
        {                    
            for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--) 
            {
                int calculate = 0;
                if(marker(i1,i2,i3,0,nodeTYPE::CELL,0)==FLUID)
                {               
                    if(marker(i1+1,i2+1,i3+1,0,nodeTYPE::NODE,0)!=FLUID)
                    {
                        if(calculate==0)
                        {      
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        //PPP
                        myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M) = lbModel.fTemp8[0][lbModel.G8_DV_M_M_M];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M);
                            ForceY += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M);
                            ForceZ += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M);
                        }
                    }
                    //MPP
                    if(marker(i1  ,i2+1,i3+1,0,nodeTYPE::NODE,0)!=FLUID)
                    {              
                        if(calculate==0)
                        {      
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M) = lbModel.fTemp8[0][lbModel.G8_DV_P_M_M];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M);
                            ForceY += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M);
                            ForceZ += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M);
                        }   
                    }
                    //MMP
                    if(marker(i1  ,i2  ,i3+1,0,nodeTYPE::NODE,0)!=FLUID)
                    {              
                        if(calculate==0)
                        {      
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M) = lbModel.fTemp8[0][lbModel.G8_DV_P_P_M];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M);
                            ForceY -= 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M);
                            ForceZ += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M);
                        }   
                    }
                    //PMP
                    if(marker(i1+1,i2  ,i3+1,0,nodeTYPE::NODE,0)!=FLUID)                                                                                    
                    {      
                        if(calculate==0)
                        {      
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M) = lbModel.fTemp8[0][lbModel.G8_DV_M_P_M];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M);
                            ForceY -= 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M);
                            ForceZ += 0.5*myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M);
                        }   
                    }
                    
                    if(marker(i1  ,i2   ,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {    
                        if(calculate==0)
                        {      
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1  ,i2   ,i3  ,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P) = lbModel.fTemp7[0][lbModel.G7_DV_P_P_P];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= 0.5*myGrid(i1  ,i2   ,i3  ,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P);
                            ForceY -= 0.5*myGrid(i1  ,i2   ,i3  ,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P);
                            ForceZ -= 0.5*myGrid(i1  ,i2   ,i3  ,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P);
                        }                 
                    }
                    if(marker(i1+1,i2  ,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {    
                        if(calculate==0)
                        {      
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P) = lbModel.fTemp7[0][lbModel.G7_DV_M_P_P];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P);
                            ForceY -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P);
                            ForceZ -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P);
                        }   
                    }
                    
                    if(marker(i1+1,i2+1,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {    
                        if(calculate==0)
                        {      
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P) = lbModel.fTemp7[0][lbModel.G7_DV_M_M_P];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX += 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P);
                            ForceY += 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P);
                            ForceZ -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P);
                        }    
                    }
                    if(marker(i1  ,i2+1,i3  ,0,nodeTYPE::NODE,0)!=FLUID)
                    {    
                        if(calculate==0)
                        {      
                            rho  =    rhoGrid(i1,i2,i3,0,nodeTYPE::CELL,0); 
                            getFEqG78910(lbModel,rho,0.0,0.0,0.0,lbModel.theta0);
                            calculate = 1;
                        }
                        myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P) = lbModel.fTemp7[0][lbModel.G7_DV_P_M_P];
                        if(i1 >= myGrid.nB1 && i2 >= myGrid.nB2 && i3 >= myGrid.nB3 && i1 <= myGrid.nE1 && i2 <= myGrid.nE2 && i3 <= myGrid.nE3)
                        {
                            ForceX -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P);
                            ForceY += 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P);
                            ForceZ -= 0.5*myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P);
                        }   
                    }
                }  
            }
        }
    }
}

template <int N,int numblock, typename dataType1> 
void diffusebounceBackSolid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,gridBCC3D<1, 1, dataType1> &rhoGrid,int FLUID, int SOLID, dataType1 uXBody, dataType1 uYBody, dataType1 uZBody, dataType1 &ForceX, dataType1 &ForceY, dataType1 &ForceZ )
{
    getRhoAll(lbModel,myGrid,rhoGrid);
    
    diffusebounceBackNodeG12Solid    (lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    diffusebounceBackNodeG34Solid    (lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    diffusebounceBackNodeG56Solid    (lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    diffusebounceBackNodeG910Solid   (lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    diffusebounceBackCellG12Solid    (lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    diffusebounceBackCellG34Solid    (lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    diffusebounceBackCellG56Solid    (lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    diffusebounceBackCellG910Solid   (lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    diffusebounceBackNodeCellG78Solid(lbModel,myGrid,marker,rhoGrid,FLUID,SOLID,uXBody,uYBody,uZBody,ForceX,ForceY,ForceZ);
    
}

// Explicit Declarations
template void getRhoNodeSinglePoint<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,double &, int ,int ,int );
template void getRhoCellSinglePoint<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,double &, int ,int ,int );
template void getFEqG12<double>(lbmRD3Q41<double> &,double ,double ,double ,double ,double );
template void getFEqG34<double>(lbmRD3Q41<double> &,double ,double ,double ,double ,double );
template void getFEqG56<double>(lbmRD3Q41<double> &,double ,double ,double ,double ,double );
template void getFEqG78910<double>(lbmRD3Q41<double> &,double ,double ,double ,double ,double );
template void getRhoAll<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1,1,double> &);            
template void getRhoAndVelocityAll<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1,1,double> &,gridBCC3D<1,1,double> &,gridBCC3D<1,1,double> &,gridBCC3D<1,1,double> &);
// template void diffusebounceBackNodeG12Solid<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,gridBCC3D<1, 1, double> &,gridBCC3D<1, 1, double> &,gridBCC3D<1, 1, double> & ,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackNodeG12Solid<4,11,double>    (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackNodeG34Solid<4,11,double>    (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackNodeG56Solid<4,11,double>    (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackNodeG910Solid<4,11,double>   (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackCellG12Solid<4,11,double>    (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackCellG34Solid<4,11,double>    (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackCellG56Solid<4,11,double>    (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackCellG910Solid<4,11,double>   (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackNodeCellG78Solid<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);                
template void diffusebounceBackSolid<4,11,double>           (lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1, 1, int> &,gridBCC3D<1, 1, double> &,int ,int , double , double , double , double &, double &, double &);           




