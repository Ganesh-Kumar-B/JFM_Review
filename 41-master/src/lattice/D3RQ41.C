#include"D3RQ41.h"

  template <typename dataType1>
  void setModelParameters(lbmRD3Q41<dataType1> &lbModel)
  {
    lbModel.theta0      = 0.2948964908710636;
    lbModel.oneByTheta0 =  1.0/lbModel.theta0;
    lbModel.wSC1        = 0.04743040745116578;     
    lbModel.wSC2        = 0.0016568766450157603 ;  
    lbModel.wFCC        = 0.006511753278324646;    
    lbModel.wBCC        = 0.04917980624482672;     
    lbModel.wBCC1       = 0.004540878011544409 ;  
    lbModel.w0          = 1.0 - (6.0*(lbModel.wSC1+lbModel.wSC2) + 12.0*lbModel.wFCC + 8.0*lbModel.wBCC + 8.0*lbModel.wBCC1);
    lbModel.yMinus3_CENTER               =  -3.0;
    lbModel.yTenMinusYSqrPlus15_CENTER   =  15.0;      
    lbModel.yMinus3_SC2                  =  (4.0*lbModel.oneByTheta0)-3.0;
    lbModel.yTenMinusYSqrPlus15_SC2      =  (16.0*lbModel.oneByTheta0*lbModel.oneByTheta0)-10.0*(4.0*lbModel.oneByTheta0) + 15.0; 
    lbModel.yMinus3_SC1                  =  (1.0*lbModel.oneByTheta0)-3.0;
    lbModel.yTenMinusYSqrPlus15_SC1      =  (lbModel.oneByTheta0*lbModel.oneByTheta0)-10.0*(1.0*lbModel.oneByTheta0) + 15.0; 
    lbModel.yMinus3_FCC                  =  (2.0*lbModel.oneByTheta0)-3.0;
    lbModel.yTenMinusYSqrPlus15_FCC      =  (4.0*lbModel.oneByTheta0*lbModel.oneByTheta0)-10.0*(2.0*lbModel.oneByTheta0) + 15.0; 
    lbModel.yMinus3_BCC                  =  (0.75*lbModel.oneByTheta0)-3.0;
    lbModel.yTenMinusYSqrPlus15_BCC      =  (0.5625*lbModel.oneByTheta0*lbModel.oneByTheta0)-10.0*(0.75*lbModel.oneByTheta0) + 15.0;  
    lbModel.yMinus3_BCC1                 =  (3.0*lbModel.oneByTheta0)-3.0;
    lbModel.yTenMinusYSqrPlus15_BCC1     =  (9.0*lbModel.oneByTheta0*lbModel.oneByTheta0)-10.0*(3.0*lbModel.oneByTheta0) + 15.0;              
  }
  
  
  template <typename dataType1>
  void getLatticeParameter(lbmRD3Q41<dataType1> &lbModel)
  {
    lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO]  = lbModel.w0;     lbModel.cx[lbModel.DV_ZERO_ZERO_ZERO]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_ZERO_ZERO]  =  0.0;   lbModel.cz[lbModel.DV_ZERO_ZERO_ZERO]  =  0.0;
    lbModel.wt[lbModel.DV_ZERO_ZERO_P1  ]  = lbModel.wSC1;   lbModel.cx[lbModel.DV_ZERO_ZERO_P1  ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_ZERO_P1  ]  =  0.0;   lbModel.cz[lbModel.DV_ZERO_ZERO_P1  ]  =  1.0;
    lbModel.wt[lbModel.DV_ZERO_ZERO_P2  ]  = lbModel.wSC2;   lbModel.cx[lbModel.DV_ZERO_ZERO_P2  ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_ZERO_P2  ]  =  0.0;   lbModel.cz[lbModel.DV_ZERO_ZERO_P2  ]  =  2.0;
    lbModel.wt[lbModel.DV_ZERO_P2_ZERO  ]  = lbModel.wSC2;   lbModel.cx[lbModel.DV_ZERO_P2_ZERO  ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_P2_ZERO  ]  =  2.0;   lbModel.cz[lbModel.DV_ZERO_P2_ZERO  ]  =  0.0;
    lbModel.wt[lbModel.DV_P2_ZERO_ZERO  ]  = lbModel.wSC2;   lbModel.cx[lbModel.DV_P2_ZERO_ZERO  ]  =  2.0;   lbModel.cy[lbModel.DV_P2_ZERO_ZERO  ]  =  0.0;   lbModel.cz[lbModel.DV_P2_ZERO_ZERO  ]  =  0.0;
    lbModel.wt[lbModel.DV_ZERO_ZERO_M1  ]  = lbModel.wSC1;   lbModel.cx[lbModel.DV_ZERO_ZERO_M1  ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_ZERO_M1  ]  =  0.0;   lbModel.cz[lbModel.DV_ZERO_ZERO_M1  ]  = -1.0;
    lbModel.wt[lbModel.DV_ZERO_ZERO_M2  ]  = lbModel.wSC2;   lbModel.cx[lbModel.DV_ZERO_ZERO_M2  ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_ZERO_M2  ]  =  0.0;   lbModel.cz[lbModel.DV_ZERO_ZERO_M2  ]  = -2.0;
    lbModel.wt[lbModel.DV_ZERO_M2_ZERO  ]  = lbModel.wSC2;   lbModel.cx[lbModel.DV_ZERO_M2_ZERO  ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_M2_ZERO  ]  = -2.0;   lbModel.cz[lbModel.DV_ZERO_M2_ZERO  ]  =  0.0;
    lbModel.wt[lbModel.DV_M2_ZERO_ZERO  ]  = lbModel.wSC2;   lbModel.cx[lbModel.DV_M2_ZERO_ZERO  ]  = -2.0;   lbModel.cy[lbModel.DV_M2_ZERO_ZERO  ]  =  0.0;   lbModel.cz[lbModel.DV_M2_ZERO_ZERO  ]  =  0.0;
    lbModel.wt[lbModel.DV_ZERO_P1_P1    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_ZERO_P1_P1    ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_P1_P1    ]  =  1.0;   lbModel.cz[lbModel.DV_ZERO_P1_P1    ]  =  1.0;
    lbModel.wt[lbModel.DV_ZERO_M1_P1    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_ZERO_M1_P1    ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_M1_P1    ]  = -1.0;   lbModel.cz[lbModel.DV_ZERO_M1_P1    ]  =  1.0;
    lbModel.wt[lbModel.DV_P1_ZERO_P1    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_P1_ZERO_P1    ]  =  1.0;   lbModel.cy[lbModel.DV_P1_ZERO_P1    ]  =  0.0;   lbModel.cz[lbModel.DV_P1_ZERO_P1    ]  =  1.0;
    lbModel.wt[lbModel.DV_M1_ZERO_P1    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_M1_ZERO_P1    ]  = -1.0;   lbModel.cy[lbModel.DV_M1_ZERO_P1    ]  =  0.0;   lbModel.cz[lbModel.DV_M1_ZERO_P1    ]  =  1.0;
    lbModel.wt[lbModel.DV_ZERO_M1_M1    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_ZERO_M1_M1    ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_M1_M1    ]  = -1.0;   lbModel.cz[lbModel.DV_ZERO_M1_M1    ]  = -1.0;
    lbModel.wt[lbModel.DV_ZERO_P1_M1    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_ZERO_P1_M1    ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_P1_M1    ]  =  1.0;   lbModel.cz[lbModel.DV_ZERO_P1_M1    ]  = -1.0;
    lbModel.wt[lbModel.DV_M1_ZERO_M1    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_M1_ZERO_M1    ]  = -1.0;   lbModel.cy[lbModel.DV_M1_ZERO_M1    ]  =  0.0;   lbModel.cz[lbModel.DV_M1_ZERO_M1    ]  = -1.0;
    lbModel.wt[lbModel.DV_P1_ZERO_M1    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_P1_ZERO_M1    ]  =  1.0;   lbModel.cy[lbModel.DV_P1_ZERO_M1    ]  =  0.0;   lbModel.cz[lbModel.DV_P1_ZERO_M1    ]  = -1.0;
    lbModel.wt[lbModel.DV_P1_P1_ZERO    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_P1_P1_ZERO    ]  =  1.0;   lbModel.cy[lbModel.DV_P1_P1_ZERO    ]  =  1.0;   lbModel.cz[lbModel.DV_P1_P1_ZERO    ]  =  0.0;
    lbModel.wt[lbModel.DV_M1_P1_ZERO    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_M1_P1_ZERO    ]  = -1.0;   lbModel.cy[lbModel.DV_M1_P1_ZERO    ]  =  1.0;   lbModel.cz[lbModel.DV_M1_P1_ZERO    ]  =  0.0;
    lbModel.wt[lbModel.DV_ZERO_P1_ZERO  ]  = lbModel.wSC1;   lbModel.cx[lbModel.DV_ZERO_P1_ZERO  ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_P1_ZERO  ]  =  1.0;   lbModel.cz[lbModel.DV_ZERO_P1_ZERO  ]  =  0.0;
    lbModel.wt[lbModel.DV_P1_ZERO_ZERO  ]  = lbModel.wSC1;   lbModel.cx[lbModel.DV_P1_ZERO_ZERO  ]  =  1.0;   lbModel.cy[lbModel.DV_P1_ZERO_ZERO  ]  =  0.0;   lbModel.cz[lbModel.DV_P1_ZERO_ZERO  ]  =  0.0;
    lbModel.wt[lbModel.DV_M1_M1_ZERO    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_M1_M1_ZERO    ]  = -1.0;   lbModel.cy[lbModel.DV_M1_M1_ZERO    ]  = -1.0;   lbModel.cz[lbModel.DV_M1_M1_ZERO    ]  =  0.0;
    lbModel.wt[lbModel.DV_P1_M1_ZERO    ]  = lbModel.wFCC;   lbModel.cx[lbModel.DV_P1_M1_ZERO    ]  =  1.0;   lbModel.cy[lbModel.DV_P1_M1_ZERO    ]  = -1.0;   lbModel.cz[lbModel.DV_P1_M1_ZERO    ]  =  0.0;
    lbModel.wt[lbModel.DV_ZERO_M1_ZERO  ]  = lbModel.wSC1;   lbModel.cx[lbModel.DV_ZERO_M1_ZERO  ]  =  0.0;   lbModel.cy[lbModel.DV_ZERO_M1_ZERO  ]  = -1.0;   lbModel.cz[lbModel.DV_ZERO_M1_ZERO  ]  =  0.0;
    lbModel.wt[lbModel.DV_M1_ZERO_ZERO  ]  = lbModel.wSC1;   lbModel.cx[lbModel.DV_M1_ZERO_ZERO  ]  = -1.0;   lbModel.cy[lbModel.DV_M1_ZERO_ZERO  ]  =  0.0;   lbModel.cz[lbModel.DV_M1_ZERO_ZERO  ]  =  0.0;
    lbModel.wt[lbModel.DV_P_P_P         ]  = lbModel.wBCC;   lbModel.cx[lbModel.DV_P_P_P         ]  =  0.5;   lbModel.cy[lbModel.DV_P_P_P         ]  =  0.5;   lbModel.cz[lbModel.DV_P_P_P         ]  =  0.5;
    lbModel.wt[lbModel.DV_M_P_P         ]  = lbModel.wBCC;   lbModel.cx[lbModel.DV_M_P_P         ]  = -0.5;   lbModel.cy[lbModel.DV_M_P_P         ]  =  0.5;   lbModel.cz[lbModel.DV_M_P_P         ]  =  0.5;
    lbModel.wt[lbModel.DV_M_M_P         ]  = lbModel.wBCC;   lbModel.cx[lbModel.DV_M_M_P         ]  = -0.5;   lbModel.cy[lbModel.DV_M_M_P         ]  = -0.5;   lbModel.cz[lbModel.DV_M_M_P         ]  =  0.5;
    lbModel.wt[lbModel.DV_P_M_P         ]  = lbModel.wBCC;   lbModel.cx[lbModel.DV_P_M_P         ]  =  0.5;   lbModel.cy[lbModel.DV_P_M_P         ]  = -0.5;   lbModel.cz[lbModel.DV_P_M_P         ]  =  0.5;
    lbModel.wt[lbModel.DV_M_M_M         ]  = lbModel.wBCC;   lbModel.cx[lbModel.DV_M_M_M         ]  = -0.5;   lbModel.cy[lbModel.DV_M_M_M         ]  = -0.5;   lbModel.cz[lbModel.DV_M_M_M         ]  = -0.5;
    lbModel.wt[lbModel.DV_P_M_M         ]  = lbModel.wBCC;   lbModel.cx[lbModel.DV_P_M_M         ]  =  0.5;   lbModel.cy[lbModel.DV_P_M_M         ]  = -0.5;   lbModel.cz[lbModel.DV_P_M_M         ]  = -0.5;
    lbModel.wt[lbModel.DV_P_P_M         ]  = lbModel.wBCC;   lbModel.cx[lbModel.DV_P_P_M         ]  =  0.5;   lbModel.cy[lbModel.DV_P_P_M         ]  =  0.5;   lbModel.cz[lbModel.DV_P_P_M         ]  = -0.5;
    lbModel.wt[lbModel.DV_M_P_M         ]  = lbModel.wBCC;   lbModel.cx[lbModel.DV_M_P_M         ]  = -0.5;   lbModel.cy[lbModel.DV_M_P_M         ]  =  0.5;   lbModel.cz[lbModel.DV_M_P_M         ]  = -0.5;
    lbModel.wt[lbModel.DV_P1_P1_P1      ]  = lbModel.wBCC1;  lbModel.cx[lbModel.DV_P1_P1_P1      ]  =  1.0;   lbModel.cy[lbModel.DV_P1_P1_P1      ]  =  1.0;   lbModel.cz[lbModel.DV_P1_P1_P1      ]  =  1.0;
    lbModel.wt[lbModel.DV_M1_P1_P1      ]  = lbModel.wBCC1;  lbModel.cx[lbModel.DV_M1_P1_P1      ]  = -1.0;   lbModel.cy[lbModel.DV_M1_P1_P1      ]  =  1.0;   lbModel.cz[lbModel.DV_M1_P1_P1      ]  =  1.0;
    lbModel.wt[lbModel.DV_M1_M1_P1      ]  = lbModel.wBCC1;  lbModel.cx[lbModel.DV_M1_M1_P1      ]  = -1.0;   lbModel.cy[lbModel.DV_M1_M1_P1      ]  = -1.0;   lbModel.cz[lbModel.DV_M1_M1_P1      ]  =  1.0;
    lbModel.wt[lbModel.DV_P1_M1_P1      ]  = lbModel.wBCC1;  lbModel.cx[lbModel.DV_P1_M1_P1      ]  =  1.0;   lbModel.cy[lbModel.DV_P1_M1_P1      ]  = -1.0;   lbModel.cz[lbModel.DV_P1_M1_P1      ]  =  1.0;
    lbModel.wt[lbModel.DV_M1_M1_M1      ]  = lbModel.wBCC1;  lbModel.cx[lbModel.DV_M1_M1_M1      ]  = -1.0;   lbModel.cy[lbModel.DV_M1_M1_M1      ]  = -1.0;   lbModel.cz[lbModel.DV_M1_M1_M1      ]  = -1.0;
    lbModel.wt[lbModel.DV_P1_M1_M1      ]  = lbModel.wBCC1;  lbModel.cx[lbModel.DV_P1_M1_M1      ]  =  1.0;   lbModel.cy[lbModel.DV_P1_M1_M1      ]  = -1.0;   lbModel.cz[lbModel.DV_P1_M1_M1      ]  = -1.0;  
    lbModel.wt[lbModel.DV_P1_P1_M1      ]  = lbModel.wBCC1;  lbModel.cx[lbModel.DV_P1_P1_M1      ]  =  1.0;   lbModel.cy[lbModel.DV_P1_P1_M1      ]  =  1.0;   lbModel.cz[lbModel.DV_P1_P1_M1      ]  = -1.0;
    lbModel.wt[lbModel.DV_M1_P1_M1      ]  = lbModel.wBCC1;  lbModel.cx[lbModel.DV_M1_P1_M1      ]  = -1.0;   lbModel.cy[lbModel.DV_M1_P1_M1      ]  =  1.0;   lbModel.cz[lbModel.DV_M1_P1_M1      ]  = -1.0;

    lbModel.opp[0]  = 0;
    lbModel.opp[1]  = 2;     lbModel.opp[2]  = 1;
    lbModel.opp[3]  = 4;     lbModel.opp[4]  = 3;
    lbModel.opp[5]  = 6;     lbModel.opp[6]  = 5;
    lbModel.opp[7]  = 8;     lbModel.opp[8]  = 7;
    lbModel.opp[9]  = 10;    lbModel.opp[10] = 9;
    
}
  

  
  template <int N,int numblock, typename dataType1>
  void copyFromNode(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3)   
  {
    for(int i=0;i<VECT_LENGTH;i++)
      lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO] = myGrid(i1+i,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp1[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp2[i][dv]  =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp3[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp4[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp5[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp6[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp7[i][dv]   =    myGrid.value(index+dv) ;
    }
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp8[i][dv]   =    myGrid.value(index+dv) ;
    } 
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp9[i][dv]   =    myGrid.value(index+dv) ;
    }  
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp10[i][dv]   =    myGrid.value(index+dv) ;
    }  
  }
  
  
  template <int N,int numblock, typename dataType1>
  void copyToNode(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3)   
  {
    for(int i=0;i<VECT_LENGTH;i++)
      myGrid(i1+i,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO)=   lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO] ;
    
    for(int i=0;i<VECT_LENGTH;i++)
      for(int dv=0;dv<4;dv++)
        myGrid(i1+i,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],dv)     =    lbModel.fTemp1[i][dv] ;
      
      for(int i=0;i<VECT_LENGTH;i++)
        for(int dv=0;dv<4;dv++)
          myGrid(i1+i,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],dv)     =    lbModel.fTemp2[i][dv] ;
        
        for(int i=0;i<VECT_LENGTH;i++)
          for(int dv=0;dv<4;dv++)
            myGrid(i1+i,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],dv)     =    lbModel.fTemp3[i][dv] ;
          
          for(int i=0;i<VECT_LENGTH;i++)
            for(int dv=0;dv<4;dv++)
              myGrid(i1+i,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],dv)     =    lbModel.fTemp4[i][dv] ;
            
            for(int i=0;i<VECT_LENGTH;i++)
              for(int dv=0;dv<4;dv++)
                myGrid(i1+i,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],dv)     =    lbModel.fTemp5[i][dv] ;
              
              for(int i=0;i<VECT_LENGTH;i++)
                for(int dv=0;dv<4;dv++)
                  myGrid(i1+i,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],dv)     =    lbModel.fTemp6[i][dv] ;
                
                for(int i=0;i<VECT_LENGTH;i++)
                  for(int dv=0;dv<4;dv++)
                    myGrid(i1+i,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],dv)     =    lbModel.fTemp7[i][dv] ;
                  
                  
                  for(int i=0;i<VECT_LENGTH;i++)
                    for(int dv=0;dv<4;dv++)
                      myGrid(i1+i,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],dv)     =    lbModel.fTemp8[i][dv] ;  
                    
                    for(int i=0;i<VECT_LENGTH;i++)
                      for(int dv=0;dv<4;dv++)
                        myGrid(i1+i,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],dv)     =    lbModel.fTemp9[i][dv] ;
                      
                      for(int i=0;i<VECT_LENGTH;i++)
                        for(int dv=0;dv<4;dv++)
                          myGrid(i1+i,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],dv)   =    lbModel.fTemp10[i][dv]; 
  }
  
  template <int N,int numblock, typename dataType1>
  inline void copyToCell(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3)   
  {
    for(int i=0;i<VECT_LENGTH;i++)
      myGrid(i1+i,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO)=   lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO] ;
    
    for(int i=0;i<VECT_LENGTH;i++)
      for(int dv=0;dv<4;dv++)
        myGrid(i1+i,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],dv)     =    lbModel.fTemp1[i][dv] ;
      
      for(int i=0;i<VECT_LENGTH;i++)
        for(int dv=0;dv<4;dv++)
          myGrid(i1+i,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],dv)     =    lbModel.fTemp2[i][dv] ;
        
        for(int i=0;i<VECT_LENGTH;i++)
          for(int dv=0;dv<4;dv++)
            myGrid(i1+i,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],dv)     =    lbModel.fTemp3[i][dv] ;
          
          for(int i=0;i<VECT_LENGTH;i++)
            for(int dv=0;dv<4;dv++)
              myGrid(i1+i,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],dv)     =    lbModel.fTemp4[i][dv] ;
            
            for(int i=0;i<VECT_LENGTH;i++)
              for(int dv=0;dv<4;dv++)
                myGrid(i1+i,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],dv)     =    lbModel.fTemp5[i][dv] ;
              
              for(int i=0;i<VECT_LENGTH;i++)
                for(int dv=0;dv<4;dv++)
                  myGrid(i1+i,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],dv)     =    lbModel.fTemp6[i][dv] ;
                
                for(int i=0;i<VECT_LENGTH;i++)
                  for(int dv=0;dv<4;dv++)
                    myGrid(i1+i,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],dv)     =    lbModel.fTemp7[i][dv] ;
                  
                  for(int i=0;i<VECT_LENGTH;i++)
                    for(int dv=0;dv<4;dv++)
                      myGrid(i1+i,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],dv)     =    lbModel.fTemp8[i][dv] ;            
                    
                    for(int i=0;i<VECT_LENGTH;i++)
                      for(int dv=0;dv<4;dv++)
                        myGrid(i1+i,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],dv)     =    lbModel.fTemp9[i][dv] ;
                      
                      for(int i=0;i<VECT_LENGTH;i++)
                        for(int dv=0;dv<4;dv++)
                          myGrid(i1+i,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],dv)   =    lbModel.fTemp10[i][dv]; 
  }    
  
  template <int N,int numblock, typename dataType1>
  inline void copyFromCell(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3)   
  {
    for(int i=0;i<VECT_LENGTH;i++)
    {         
      lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO] = myGrid(i1+i,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    }
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp1[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp2[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp3[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp4[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp5[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp6[i][dv]   =    myGrid.value(index+dv) ;
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp7[i][dv]   =    myGrid.value(index+dv) ;
    }
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp8[i][dv]   =    myGrid.value(index+dv) ;
    } 
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp9[i][dv]   =    myGrid.value(index+dv) ;
    }  
    for(int i=0;i<VECT_LENGTH;i++)
    {
      unsigned long long int index = myGrid.getIndex(i1+i,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],  0);   
      for(int dv=0;dv<4;dv++)
        lbModel.fTemp10[i][dv]   =    myGrid.value(index+dv) ;
    }  
  }        
  
  
  
    template <int N,int numblock, typename dataType1>
    void copyToNodeSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3,int point)
    {
       myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) = lbModel.fTemp0[point][lbModel.CENTER_DV_ZERO_ZERO_ZERO];
        
        int index = myGrid.getIndex(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv)  =  lbModel.fTemp1[point][dv];
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv) =  lbModel.fTemp2[point][dv] ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv) = lbModel.fTemp3[point][dv];
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],  0);   
        for(int dv=0;dv<4;dv++)
            myGrid.value(index+dv) = lbModel.fTemp4[point][dv] ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv) = lbModel.fTemp5[point][dv] ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],  0);   
        for(int dv=0;dv<4;dv++)
            myGrid.value(index+dv) = lbModel.fTemp6[point][dv]   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],  0);   
        for(int dv=0;dv<4;dv++)
            myGrid.value(index+dv) = lbModel.fTemp7[point][dv]    ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],  0);   
        for(int dv=0;dv<4;dv++)
            myGrid.value(index+dv) = lbModel.fTemp8[point][dv]     ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],  0);   
        for(int dv=0;dv<4;dv++)
          myGrid.value(index+dv) = lbModel.fTemp9[point][dv]    ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv) = lbModel.fTemp10[point][dv]  ;
        
    }
        
    template <int N,int numblock, typename dataType1>
    void copyToCellSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3,int point)
    {
       myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) = lbModel.fTemp0[point][lbModel.CENTER_DV_ZERO_ZERO_ZERO];
        
        int index = myGrid.getIndex(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv)  =  lbModel.fTemp1[point][dv];
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv) =  lbModel.fTemp2[point][dv] ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv) = lbModel.fTemp3[point][dv];
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],  0);   
        for(int dv=0;dv<4;dv++)
            myGrid.value(index+dv) = lbModel.fTemp4[point][dv] ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv) = lbModel.fTemp5[point][dv] ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],  0);   
        for(int dv=0;dv<4;dv++)
            myGrid.value(index+dv) = lbModel.fTemp6[point][dv]   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],  0);   
        for(int dv=0;dv<4;dv++)
            myGrid.value(index+dv) = lbModel.fTemp7[point][dv]    ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],  0);   
        for(int dv=0;dv<4;dv++)
            myGrid.value(index+dv) = lbModel.fTemp8[point][dv]     ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],  0);   
        for(int dv=0;dv<4;dv++)
          myGrid.value(index+dv) = lbModel.fTemp9[point][dv]    ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],  0);   
        for(int dv=0;dv<4;dv++)
           myGrid.value(index+dv) = lbModel.fTemp10[point][dv]  ;
    }
        

    template <int N,int numblock, typename dataType1>
    void copyFromNodeSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3,int point)
    {
       lbModel.fTemp0[point][lbModel.CENTER_DV_ZERO_ZERO_ZERO] = myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) ;
        
        int index = myGrid.getIndex(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],  0);   
        for(int dv=0;dv<4;dv++)
            lbModel.fTemp1[point][dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],  0);   
        for(int dv=0;dv<4;dv++)
          lbModel.fTemp2[point][dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp3[point][dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp4[point][dv] = myGrid.value(index+dv)  ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp5[point][dv] = myGrid.value(index+dv)  ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],  0);   
        for(int dv=0;dv<4;dv++)
            lbModel.fTemp6[point][dv] = myGrid.value(index+dv)  ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],  0);   
        for(int dv=0;dv<4;dv++)
            lbModel.fTemp7[point][dv] = myGrid.value(index+dv)   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp8[point][dv] =  myGrid.value(index+dv)   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],  0);   
        for(int dv=0;dv<4;dv++)
          lbModel.fTemp9[point][dv]   = myGrid.value(index+dv)   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp10[point][dv]  = myGrid.value(index+dv)  ;
        
    }
        
    template <int N,int numblock, typename dataType1>
    void copyFromCellSinglePoint(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3,int point)
    {
       lbModel.fTemp0[point][lbModel.CENTER_DV_ZERO_ZERO_ZERO] = myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) ;
        
        int index = myGrid.getIndex(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],  0);   
        for(int dv=0;dv<4;dv++)
            lbModel.fTemp1[point][dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],  0);   
        for(int dv=0;dv<4;dv++)
          lbModel.fTemp2[point][dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp3[point][dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp4[point][dv] = myGrid.value(index+dv)  ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp5[point][dv] = myGrid.value(index+dv)  ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],  0);   
        for(int dv=0;dv<4;dv++)
            lbModel.fTemp6[point][dv] = myGrid.value(index+dv)  ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],  0);   
        for(int dv=0;dv<4;dv++)
            lbModel.fTemp7[point][dv] = myGrid.value(index+dv)   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp8[point][dv] =  myGrid.value(index+dv)   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],  0);   
        for(int dv=0;dv<4;dv++)
          lbModel.fTemp9[point][dv]   = myGrid.value(index+dv)   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],  0);   
        for(int dv=0;dv<4;dv++)
           lbModel.fTemp10[point][dv]  = myGrid.value(index+dv)  ;
        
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


template<typename dataType1>
  void getHydroMoment(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta)
  {    
    dataType1 sum(0.0);
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      rho[i] = lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO]; 
    }
    
    // G1 and G2
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp1[i][lbModel.G1_DV_P2_ZERO_ZERO]+lbModel.fTemp2[i][lbModel.G2_DV_M2_ZERO_ZERO];
      rho[i]    += sum;
      theta[i]  = 4.0*sum;
      uX[i]     = 2.0*(lbModel.fTemp1[i][lbModel.G1_DV_P2_ZERO_ZERO]-lbModel.fTemp2[i][lbModel.G2_DV_M2_ZERO_ZERO]);
      
      sum       = lbModel.fTemp1[i][lbModel.G1_DV_ZERO_P2_ZERO]+lbModel.fTemp2[i][lbModel.G2_DV_ZERO_M2_ZERO];
      rho[i]   += sum;
      theta[i] += 4.0*sum;
      uY[i]     = 2.0*(lbModel.fTemp1[i][lbModel.G1_DV_ZERO_P2_ZERO]-lbModel.fTemp2[i][lbModel.G2_DV_ZERO_M2_ZERO]);
      
      sum       = lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P2]+lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M2];
      rho[i]   += sum;
      theta[i] += 4.0*sum;
      uZ[i]     = 2.0*(lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P2]-lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M2]);
      
      sum       = lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P1]+lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M1];
      rho[i]   += sum;
      theta[i] += sum;
      uZ[i]    += lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P1]-lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M1];     
    }
    
    // G3 and G4   
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp3[i][lbModel.G3_DV_ZERO_P1_P1]+lbModel.fTemp4[i][lbModel.G4_DV_ZERO_M1_M1];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      uY[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_ZERO_P1_P1]-lbModel.fTemp4[i][lbModel.G4_DV_ZERO_M1_M1]);
      uZ[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_ZERO_P1_P1]-lbModel.fTemp4[i][lbModel.G4_DV_ZERO_M1_M1]);
      
      sum       = lbModel.fTemp3[i][lbModel.G3_DV_ZERO_M1_P1 ]+lbModel.fTemp4[i][lbModel.G4_DV_ZERO_P1_M1];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      uY[i]    -= (lbModel.fTemp3[i][lbModel.G3_DV_ZERO_M1_P1]-lbModel.fTemp4[i][lbModel.G4_DV_ZERO_P1_M1]);
      uZ[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_ZERO_M1_P1]-lbModel.fTemp4[i][lbModel.G4_DV_ZERO_P1_M1]);
      
      sum       = lbModel.fTemp3[i][lbModel.G3_DV_P1_ZERO_P1]+lbModel.fTemp4[i][lbModel.G4_DV_M1_ZERO_M1];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      uX[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_P1_ZERO_P1]-lbModel.fTemp4[i][lbModel.G4_DV_M1_ZERO_M1]);
      uZ[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_P1_ZERO_P1]-lbModel.fTemp4[i][lbModel.G4_DV_M1_ZERO_M1]);
      
      sum       = lbModel.fTemp3[i][lbModel.G3_DV_M1_ZERO_P1]+lbModel.fTemp4[i][lbModel.G4_DV_P1_ZERO_M1];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      uX[i]    -= (lbModel.fTemp3[i][lbModel.G3_DV_M1_ZERO_P1]-lbModel.fTemp4[i][lbModel.G4_DV_P1_ZERO_M1]);
      uZ[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_M1_ZERO_P1]-lbModel.fTemp4[i][lbModel.G4_DV_P1_ZERO_M1]);
    }
    
    // G5 and G6
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp5[i][lbModel.G5_DV_P1_P1_ZERO]+lbModel.fTemp6[i][lbModel.G6_DV_M1_M1_ZERO];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      uX[i]    += (lbModel.fTemp5[i][lbModel.G5_DV_P1_P1_ZERO]-lbModel.fTemp6[i][lbModel.G6_DV_M1_M1_ZERO]);
      uY[i]    += (lbModel.fTemp5[i][lbModel.G5_DV_P1_P1_ZERO]-lbModel.fTemp6[i][lbModel.G6_DV_M1_M1_ZERO]);
      
      sum       = lbModel.fTemp5[i][lbModel.G5_DV_M1_P1_ZERO]+lbModel.fTemp6[i][lbModel.G6_DV_P1_M1_ZERO];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      uX[i]    += (lbModel.fTemp6[i][lbModel.G6_DV_P1_M1_ZERO]-lbModel.fTemp5[i][lbModel.G5_DV_M1_P1_ZERO]);
      uY[i]    -= (lbModel.fTemp6[i][lbModel.G6_DV_P1_M1_ZERO]-lbModel.fTemp5[i][lbModel.G5_DV_M1_P1_ZERO]);
      
      sum      = lbModel.fTemp5[i][lbModel.G5_DV_ZERO_P1_ZERO]+lbModel.fTemp6[i][lbModel.G6_DV_ZERO_M1_ZERO];
      rho[i]   += sum;
      theta[i] += sum; 
      uY[i]    += (lbModel.fTemp5[i][lbModel.G5_DV_ZERO_P1_ZERO]-lbModel.fTemp6[i][lbModel.G6_DV_ZERO_M1_ZERO]);
      
      sum       = lbModel.fTemp5[i][lbModel.G5_DV_P1_ZERO_ZERO]+lbModel.fTemp6[i][lbModel.G6_DV_M1_ZERO_ZERO];
      rho[i]   += sum;
      theta[i] += sum; 
      uX[i]    += (lbModel.fTemp5[i][lbModel.G5_DV_P1_ZERO_ZERO]-lbModel.fTemp6[i][lbModel.G6_DV_M1_ZERO_ZERO]);
    }
    
    // G7 and G8
    const dataType1 threeByFour=3.0/4.0;
    for(int i=0;i< VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]+lbModel.fTemp8[i][lbModel.G8_DV_M_M_M];
      rho[i]   += sum;
      theta[i] += threeByFour*sum ; 
      uX[i]    += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_M_M]);
      uY[i]    += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_M_M]);
      uZ[i]    += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_M_M]);
      
      sum       = lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]+lbModel.fTemp8[i][lbModel.G8_DV_P_M_M];
      rho[i]   += sum;
      theta[i] += threeByFour*sum ; 
      uX[i]    -= 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_M_M]);
      uY[i]    += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_M_M]);
      uZ[i]    += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_M_M]);
      
      
      sum       = lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]+lbModel.fTemp8[i][lbModel.G8_DV_P_P_M];
      rho[i]   += sum;
      theta[i] += threeByFour*sum ; 
      uX[i]    -= 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_P_M]);
      uY[i]    -= 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_P_M]);
      uZ[i]    += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_P_M]);
      
      sum       = lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]+lbModel.fTemp8[i][lbModel.G8_DV_M_P_M];
      rho[i]   += sum;
      theta[i] += threeByFour*sum ; 
      uX[i]    += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_P_M ]);
      uY[i]    -= 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_P_M ]);
      uZ[i]    += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_P_M ]);
    }
    
    // G9 and G10 
    for(int i=0;i< VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]+lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1];
      rho[i]   += sum;
      theta[i] += 3.0*sum ; 
      uX[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1]);
      uY[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1]);
      uZ[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1]);
      
      sum       = lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]+lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1];
      rho[i]   += sum;
      theta[i] += 3.0*sum ; 
      uX[i]    -= (lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1]);
      uY[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1]);
      uZ[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1]);
      
      
      sum       = lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]+lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1];
      rho[i]   += sum;
      theta[i] += 3.0*sum ; 
      uX[i]    -= ( lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1]);
      uY[i]    -= ( lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1]);
      uZ[i]    += ( lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1]);
      
      sum       = lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1 ]+lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1];
      rho[i]   += sum;
      theta[i] += 3.0*sum ; 
      uX[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1]);
      uY[i]    -= (lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1]);
      uZ[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1]);
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {    
      dataType1  oneByRho = 1.0/rho[i];
      dataType1  oneByThree = 1.0/3.0;
      uX[i]  *= oneByRho;
      uY[i]  *= oneByRho;
      uZ[i]  *= oneByRho;
      theta[i] = oneByThree * (theta[i] - rho[i]*(uX[i]*uX[i] + uY[i]*uY[i] + uZ[i]*uZ[i])); 
      theta[i] *= oneByRho;     
    }   
  }
  
  
  template <int N,int numblock, typename dataType1>
  void getHydroMomentsFromNode(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<N, numblock, dataType1> &myGrid,int i1, int i2, int i3, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta)
  {    
    //         dataType1 sum(0.0);
    SIMD_REG _RHO, _UX, _UY, _UZ, _THETA;              //4
    SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
    SIMD_REG _temp5,_temp6,_temp7,_temp8;              //4   
    SIMD_REG _temp9,_twoReg,_fourReg;                  //3   = 16 Registers in Total         
    alignas(32) dataType1 tempArray[4];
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
    // temp1 now contains ZZP1 from i,i+1,i+2,i+3
    // temp2 now contains ZZP2 from i,i+1,i+2,i+3
    // temp3 now contains ZP2Z from i,i+1,i+2,i+3 
    // temp4 now contains P2ZZ from i,i+1,i+2,i+3 
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1);
    _UZ    = LOAD_PD(pointer1);       // All SC2 at  i         
    _temp6 = LOAD_PD(pointer1+4);     //     "      i+1        
    _UY    = LOAD_PD(pointer1+8);     //     "      i+2        
    _UX    = LOAD_PD(pointer1+12);    //     "      i+3        
    
    //Transpose them        
    AVX_TRANSPOSE4_PD(_UZ,_temp6,_UY,_UX);          
    // _UZ   now contains ZZM1 from i,i+1,i+2,i+3        
    // temp6 now contains ZZM2 from i,i+1,i+2,i+3        
    // _UY   now contains ZM2Z from i,i+1,i+2,i+3         
    // _UX   now contains M2ZZ from i,i+1,i+2,i+3         
    
    _THETA = ADD_PD(_temp1,_UZ)   ;  _UZ    = SUB_PD(_temp1,_UZ);        
    _temp1 = ADD_PD(_temp2,_temp6);  _temp6 = SUB_PD(_temp2,_temp6);        
    _temp2 = ADD_PD(_temp3,_UY)   ;  _UY    = SUB_PD(_temp3,_UY);        
    _temp3 = ADD_PD(_temp4,_UX)   ;  _UX    = SUB_PD(_temp4,_UX);        
    
    _RHO = ADD_PD(_RHO,_THETA); // ZZP1 + ZZM1         
    _RHO = ADD_PD(_RHO,_temp1); // ZZP1 + ZZM1 + ZZP2 + ZZM2                                    
    _RHO = ADD_PD(_RHO,_temp2); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z        
    _RHO = ADD_PD(_RHO,_temp3); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z + P2ZZ + M2ZZ  at i,i+1,i+2,i+3        
    
    
    _twoReg = SET1_PD(2.0);           
    _temp6  = MUL_PD(_temp6,_twoReg);    // (ZZP2-ZZM2)*2.0          
    _UY     = MUL_PD(_UY   ,_twoReg);    // (ZP2Z-ZM2Z)*2.0          
    _UX     = MUL_PD(_UX   ,_twoReg);    // (P2ZZ-M2ZZ)*2.0          
    
    _UZ     = ADD_PD(_UZ,_temp6);        // (ZZP1-ZZM1) + (ZZP2-ZZM2)*2.0          
    
    _fourReg = SET1_PD(4.0);          
    _temp1   = MUL_PD(_temp1,_fourReg);    // (ZZP2+ZZM2)*4.0          
    _temp2   = MUL_PD(_temp2,_fourReg);    // (ZP2Z+ZM2Z)*4.0          
    _temp3   = MUL_PD(_temp3,_fourReg);    // (P2ZZ+M2ZZ)*4.0          
    
    _THETA = ADD_PD(_THETA,_temp1);          
    _THETA = ADD_PD(_THETA,_temp2);          
    _THETA = ADD_PD(_THETA,_temp3);          
    
    
    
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
    // temp1 now contains ZPP  from i,i+1,i+2,i+3
    // temp2 now contains ZMP  from i,i+1,i+2,i+3
    // temp3 now contains PZP  from i,i+1,i+2,i+3 
    // temp4 now contains MZP  from i,i+1,i+2,i+3 
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1);
    
    _temp5 = LOAD_PD(pointer1);      // All FCC2 at  i 
    _temp6 = LOAD_PD(pointer1+4);    //     "      i+1
    _temp7 = LOAD_PD(pointer1+8);    //     "      i+2
    _temp8 = LOAD_PD(pointer1+12);   //     "      i+3
    
    //Transpose them
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);  
    // temp5 now contains ZMM from i,i+1,i+2,i+3
    // temp6 now contains ZPM from i,i+1,i+2,i+3
    // temp7 now contains MZM from i,i+1,i+2,i+3 
    // temp8 now contains PZM from i,i+1,i+2,i+3 
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9); // ZPP + ZMM 
    _RHO = ADD_PD(_RHO,_temp1); // ZPP + ZMM + ZMP + ZPM                            
    _RHO = ADD_PD(_RHO,_temp2); // ZPP + ZMM + ZMP + ZPM + PZP + MZM 
    _RHO = ADD_PD(_RHO,_temp3); // ZPP + ZMM + ZMP + ZPM + PZP + MZM + MZP + PZM at i,i+1,i+2,i+3
    
    //  temp9 =  ZPP + ZMM    temp5 =  ZPP - ZMM
    //  temp1 =  ZMP + ZPM    temp6 =  ZMP - ZPM
    //  temp2 =  PZP + MZM    temp7 =  PZP - MZM
    //  temp3 =  MZP + PZM    temp8 =  MZP - PZM
    
    _UZ  = ADD_PD(_UZ,_temp5);  
    _UZ  = ADD_PD(_UZ,_temp6);  
    _UZ  = ADD_PD(_UZ,_temp7);  
    _UZ  = ADD_PD(_UZ,_temp8);  
    _UY  = ADD_PD(_UY,_temp5);
    _UY  = SUB_PD(_UY,_temp6);
    _UX  = ADD_PD(_UX,_temp7);
    _UX  = SUB_PD(_UX,_temp8); //at i,i+1,i+2,i+3
    
    
    
    _temp9 = MUL_PD(_temp9,_twoReg);     
    _temp1 = MUL_PD(_temp1,_twoReg);    
    _temp2 = MUL_PD(_temp2,_twoReg);    
    _temp3 = MUL_PD(_temp3,_twoReg);    
    
    _THETA = ADD_PD(_THETA,_temp9);          
    _THETA = ADD_PD(_THETA,_temp1);          
    _THETA = ADD_PD(_THETA,_temp2);          
    _THETA = ADD_PD(_THETA,_temp3);          
    
    
    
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
    // temp1 now contains PPZ  from i,i+1,i+2,i+3 
    // temp2 now contains MPZ  from i,i+1,i+2,i+3 
    // temp3 now contains ZPZ  from i,i+1,i+2,i+3  
    // temp4 now contains PZZ  from i,i+1,i+2,i+3  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO); 
    
    _temp5 = LOAD_PD(pointer1);      // All FCC4 at  i  
    _temp6 = LOAD_PD(pointer1+4);    //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);    //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);   //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    // temp5 now contains MMZ from i,i+1,i+2,i+3 
    // temp6 now contains PMZ from i,i+1,i+2,i+3 
    // temp7 now contains ZMZ from i,i+1,i+2,i+3  
    // temp8 now contains MZZ from i,i+1,i+2,i+3  
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    //  temp1 =  PPZ + MMZ    temp5 =  PPZ - MMZ 
    //  temp2 =  MPZ + PMZ    temp6 =  MPZ - PMZ 
    //  temp3 =  ZPZ + ZMZ    temp7 =  ZPZ - ZMZ 
    //  temp4 =  PZZ + MZZ    temp8 =  PZZ - MZZ 
    
    _UY  = ADD_PD(_UY,_temp5); 
    _UY  = ADD_PD(_UY,_temp6); 
    _UY  = ADD_PD(_UY,_temp7); 
    _UX  = ADD_PD(_UX,_temp5); 
    _UX  = SUB_PD(_UX,_temp6); 
    _UX  = ADD_PD(_UX,_temp8); //at i,i+1,i+2,i+3          
    
    
    _temp9 = MUL_PD(_temp9,_twoReg);               
    _temp1 = MUL_PD(_temp1,_twoReg);              
    
    _THETA = ADD_PD(_THETA,_temp9);          
    _THETA = ADD_PD(_THETA,_temp1);          
    _THETA = ADD_PD(_THETA,_temp2);          
    _THETA = ADD_PD(_THETA,_temp3);          
    
    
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
    // temp1 now contains PPP  from i,i+1,i+2,i+3 
    // temp2 now contains MPP  from i,i+1,i+2,i+3 
    // temp3 now contains MMP  from i,i+1,i+2,i+3  
    // temp4 now contains PMP  from i,i+1,i+2,i+3  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M); 
    
    _temp5 = LOAD_PD(pointer1);       // All BCCM at  i  
    _temp6 = LOAD_PD(pointer1+4);     //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);     //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);    //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    // temp5 now contains MMM from i,i+1,i+2,i+3 
    // temp6 now contains PMM from i,i+1,i+2,i+3 
    // temp7 now contains PPM from i,i+1,i+2,i+3  
    // temp8 now contains MPM from i,i+1,i+2,i+3  
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    //  temp1 =  PPP + MMM    temp5 =  PPP - MMM 
    //  temp2 =  MPP + PMM    temp6 =  MPP - PMM 
    //  temp3 =  MMP + PPM    temp7 =  MMP - PPM 
    //  temp4 =  PMP + MPM    temp8 =  PMP - MPM 
    
    _temp4 = SET1_PD(0.5);  
    _temp5 = MUL_PD(_temp5,_temp4);    // (PPP - MMM)*0.5 
    _temp6 = MUL_PD(_temp6,_temp4);    // (MPP - PMM)*0.5 
    _temp7 = MUL_PD(_temp7,_temp4);    // (MMP - PPM)*0.5 
    _temp8 = MUL_PD(_temp8,_temp4);    // (PMP - MPM)*0.5  
    
    _UZ  = ADD_PD(_UZ,_temp5); 
    _UZ  = ADD_PD(_UZ,_temp6); 
    _UZ  = ADD_PD(_UZ,_temp7); 
    _UZ  = ADD_PD(_UZ,_temp8); 
    _UY  = ADD_PD(_UY,_temp5); 
    _UY  = ADD_PD(_UY,_temp6); 
    _UY  = SUB_PD(_UY,_temp7); 
    _UY  = SUB_PD(_UY,_temp8); 
    _UX  = ADD_PD(_UX,_temp5); 
    _UX  = SUB_PD(_UX,_temp6); 
    _UX  = SUB_PD(_UX,_temp7); 
    _UX  = ADD_PD(_UX,_temp8);  //at i,i+1,i+2,i+3 
    
    _temp4 = SET1_PD(0.75); 
    _temp9 = MUL_PD(_temp9,_temp4);      
    _temp1 = MUL_PD(_temp1,_temp4);              
    _temp2 = MUL_PD(_temp2,_temp4);     
    _temp3 = MUL_PD(_temp3,_temp4);     
    
    _THETA = ADD_PD(_THETA,_temp9); 
    _THETA = ADD_PD(_THETA,_temp1); 
    _THETA = ADD_PD(_THETA,_temp2); 
    _THETA = ADD_PD(_THETA,_temp3); 
    
    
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
    // temp1 now contains PPP  from i,i+1,i+2,i+3 
    // temp2 now contains MPP  from i,i+1,i+2,i+3 
    // temp3 now contains MMP  from i,i+1,i+2,i+3  
    // temp4 now contains PMP  from i,i+1,i+2,i+3  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1); 
    
    _temp5 = LOAD_PD(pointer1);    // All BCCM1 at  i  
    _temp6 = LOAD_PD(pointer1+4);      //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);      //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);     //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    // temp5 now contains MMM from i,i+1,i+2,i+3 
    // temp6 now contains PMM from i,i+1,i+2,i+3 
    // temp7 now contains PPM from i,i+1,i+2,i+3  
    // temp8 now contains MPM from i,i+1,i+2,i+3  
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);  
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);  
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);  
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);  
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    //  temp9 =  PPP1 + MMM1    temp5 =  PPP1 - MMM1 
    //  temp1 =  MPP1 + PMM1    temp6 =  MPP1 - PMM1 
    //  temp2 =  MMP1 + PPM1    temp7 =  MMP1 - PPM1 
    //  temp3 =  PMP1 + MPM1    temp8 =  PMP1 - MPM1 
    
    _UZ  = ADD_PD(_UZ,_temp5); 
    _UZ  = ADD_PD(_UZ,_temp6); 
    _UZ  = ADD_PD(_UZ,_temp7); 
    _UZ  = ADD_PD(_UZ,_temp8); 
    _UY  = ADD_PD(_UY,_temp5); 
    _UY  = ADD_PD(_UY,_temp6); 
    _UY  = SUB_PD(_UY,_temp7); 
    _UY  = SUB_PD(_UY,_temp8); 
    _UX  = ADD_PD(_UX,_temp5); 
    _UX  = SUB_PD(_UX,_temp6); 
    _UX  = SUB_PD(_UX,_temp7); 
    _UX  = ADD_PD(_UX,_temp8);  //at i,i+1,i+2,i+3 
    
    _UX = DIV_PD(_UX,_RHO);      
    _UY = DIV_PD(_UY,_RHO);     
    _UZ = DIV_PD(_UZ,_RHO);     
    
    _temp4 = SET1_PD(3.0); 
    _temp9 = MUL_PD(_temp9,_temp4);      
    _temp1 = MUL_PD(_temp1,_temp4);      
    _temp2 = MUL_PD(_temp2,_temp4);      
    _temp3 = MUL_PD(_temp3,_temp4);      
    
    _THETA = ADD_PD(_THETA,_temp9); 
    _THETA = ADD_PD(_THETA,_temp1); 
    _THETA = ADD_PD(_THETA,_temp2); 
    _THETA = ADD_PD(_THETA,_temp3); 
    
    
    
    _temp1  = MUL_PD(_UX,_UX);             //temp9  = uX*uX
    _temp2  = MUL_PD(_UY,_UY);             //temp10 = uY*uY
    _temp3  = ADD_PD(_temp1,_temp2);       //temp9  = uX*uX + uY*uY
    _temp4  = MUL_PD(_UZ,_UZ);             //temp10 = uZ*uZ
    _temp1  = ADD_PD(_temp3,_temp4);       //temp9  = uX*uX + uY*uY + uZ*uZ
    _temp2  = MUL_PD(_RHO,_temp1);         //temp9  = rho*(uX*uX + uY*uY + uZ*uZ)
    _THETA  = SUB_PD(_THETA,_temp2);       //theta  = theta - rho*(uX*uX + uY*uY + uZ*uZ)
    _temp1  = SET1_PD(1.0/3.0);
    _THETA  = MUL_PD(_THETA,_temp1);  //theta  = 1.0/3.0 *(theta - rho*(uX*uX + uY*uY + uZ*uZ))
    _THETA = DIV_PD(_THETA,_RHO);         // oneByRho
    
    
    STORE_PD(rho  ,_RHO  );  
    STORE_PD(uX   ,_UX   ); 
    STORE_PD(uY   ,_UY   ); 
    STORE_PD(uZ   ,_UZ   ); 
    STORE_PD(theta,_THETA);  
  } 
  
  
   template <int N,int numblock, typename dataType1>
  void getHydroMomentsFromCell(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<N, numblock, dataType1> &myGrid,int i1, int i2, int i3, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta)
  {    
    //         dataType1 sum(0.0);
    SIMD_REG _RHO, _UX, _UY, _UZ, _THETA;              //4
    SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4            
    SIMD_REG _temp5,_temp6,_temp7,_temp8;              //4   
    SIMD_REG _temp9,_twoReg,_fourReg;                  //3   = 16 Registers in Total         
    alignas(32) dataType1 tempArray[4];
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
    // temp1 now contains ZZP1 from i,i+1,i+2,i+3
    // temp2 now contains ZZP2 from i,i+1,i+2,i+3
    // temp3 now contains ZP2Z from i,i+1,i+2,i+3 
    // temp4 now contains P2ZZ from i,i+1,i+2,i+3 
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1);
    
    _UZ    = LOAD_PD(pointer1);       // All SC2 at  i         
    _temp6 = LOAD_PD(pointer1+4);     //     "      i+1        
    _UY    = LOAD_PD(pointer1+8);     //     "      i+2        
    _UX    = LOAD_PD(pointer1+12);    //     "      i+3        
    
    //Transpose them        
    AVX_TRANSPOSE4_PD(_UZ,_temp6,_UY,_UX);          
    // temp5 now contains ZZM1 from i,i+1,i+2,i+3        
    // temp6 now contains ZZM2 from i,i+1,i+2,i+3        
    // temp7 now contains ZM2Z from i,i+1,i+2,i+3         
    // temp8 now contains M2ZZ from i,i+1,i+2,i+3         
    
    _THETA = ADD_PD(_temp1,_UZ)   ;  _UZ    = SUB_PD(_temp1,_UZ);        
    _temp1 = ADD_PD(_temp2,_temp6);  _temp6 = SUB_PD(_temp2,_temp6);        
    _temp2 = ADD_PD(_temp3,_UY)   ;  _UY    = SUB_PD(_temp3,_UY);        
    _temp3 = ADD_PD(_temp4,_UX)   ;  _UX    = SUB_PD(_temp4,_UX);        
    
    _RHO = ADD_PD(_RHO,_THETA); // ZZP1 + ZZM1         
    _RHO = ADD_PD(_RHO,_temp1); // ZZP1 + ZZM1 + ZZP2 + ZZM2                                    
    _RHO = ADD_PD(_RHO,_temp2); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z        
    _RHO = ADD_PD(_RHO,_temp3); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z + P2ZZ + M2ZZ  at i,i+1,i+2,i+3        
    
    
    _twoReg = SET1_PD(2.0);           
    _temp6  = MUL_PD(_temp6,_twoReg);    // (ZZP2-ZZM2)*2.0          
    _UY     = MUL_PD(_UY   ,_twoReg);    // (ZP2Z-ZM2Z)*2.0          
    _UX     = MUL_PD(_UX   ,_twoReg);    // (P2ZZ-M2ZZ)*2.0          
    
    _UZ     = ADD_PD(_UZ,_temp6);        // (ZZP1-ZZM1) + (ZZP2-ZZM2)*2.0          
    
    _fourReg = SET1_PD(4.0);          
    _temp1   = MUL_PD(_temp1,_fourReg);    // (ZZP2+ZZM2)*4.0          
    _temp2   = MUL_PD(_temp2,_fourReg);    // (ZP2Z+ZM2Z)*4.0          
    _temp3   = MUL_PD(_temp3,_fourReg);    // (P2ZZ+M2ZZ)*4.0          
    
    _THETA = ADD_PD(_THETA,_temp1);          
    _THETA = ADD_PD(_THETA,_temp2);          
    _THETA = ADD_PD(_THETA,_temp3);          
    
    
    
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
    // temp1 now contains ZPP  from i,i+1,i+2,i+3
    // temp2 now contains ZMP  from i,i+1,i+2,i+3
    // temp3 now contains PZP  from i,i+1,i+2,i+3 
    // temp4 now contains MZP  from i,i+1,i+2,i+3 
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1);
    
    _temp5 = LOAD_PD(pointer1);      // All FCC2 at  i 
    _temp6 = LOAD_PD(pointer1+4);    //     "      i+1
    _temp7 = LOAD_PD(pointer1+8);    //     "      i+2
    _temp8 = LOAD_PD(pointer1+12);   //     "      i+3
    
    //Transpose them
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);  
    // temp5 now contains ZMM from i,i+1,i+2,i+3
    // temp6 now contains ZPM from i,i+1,i+2,i+3
    // temp7 now contains MZM from i,i+1,i+2,i+3 
    // temp8 now contains PZM from i,i+1,i+2,i+3 
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9); // ZPP + ZMM 
    _RHO = ADD_PD(_RHO,_temp1); // ZPP + ZMM + ZMP + ZPM                            
    _RHO = ADD_PD(_RHO,_temp2); // ZPP + ZMM + ZMP + ZPM + PZP + MZM 
    _RHO = ADD_PD(_RHO,_temp3); // ZPP + ZMM + ZMP + ZPM + PZP + MZM + MZP + PZM at i,i+1,i+2,i+3
    
    //  temp9 =  ZPP + ZMM    temp5 =  ZPP - ZMM
    //  temp1 =  ZMP + ZPM    temp6 =  ZMP - ZPM
    //  temp2 =  PZP + MZM    temp7 =  PZP - MZM
    //  temp3 =  MZP + PZM    temp8 =  MZP - PZM
    
    _UZ  = ADD_PD(_UZ,_temp5);  
    _UZ  = ADD_PD(_UZ,_temp6);  
    _UZ  = ADD_PD(_UZ,_temp7);  
    _UZ  = ADD_PD(_UZ,_temp8);  
    _UY  = ADD_PD(_UY,_temp5);
    _UY  = SUB_PD(_UY,_temp6);
    _UX  = ADD_PD(_UX,_temp7);
    _UX  = SUB_PD(_UX,_temp8); //at i,i+1,i+2,i+3
    
    
    
    _temp9 = MUL_PD(_temp9,_twoReg);     
    _temp1 = MUL_PD(_temp1,_twoReg);    
    _temp2 = MUL_PD(_temp2,_twoReg);    
    _temp3 = MUL_PD(_temp3,_twoReg);    
    
    _THETA = ADD_PD(_THETA,_temp9);          
    _THETA = ADD_PD(_THETA,_temp1);          
    _THETA = ADD_PD(_THETA,_temp2);          
    _THETA = ADD_PD(_THETA,_temp3);          
    
    
    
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
    // temp1 now contains PPZ  from i,i+1,i+2,i+3 
    // temp2 now contains MPZ  from i,i+1,i+2,i+3 
    // temp3 now contains ZPZ  from i,i+1,i+2,i+3  
    // temp4 now contains PZZ  from i,i+1,i+2,i+3  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO); 
    
    _temp5 = LOAD_PD(pointer1);      // All FCC4 at  i  
    _temp6 = LOAD_PD(pointer1+4);    //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);    //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);   //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    // temp5 now contains MMZ from i,i+1,i+2,i+3 
    // temp6 now contains PMZ from i,i+1,i+2,i+3 
    // temp7 now contains ZMZ from i,i+1,i+2,i+3  
    // temp8 now contains MZZ from i,i+1,i+2,i+3  
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    //  temp1 =  PPZ + MMZ    temp5 =  PPZ - MMZ 
    //  temp2 =  MPZ + PMZ    temp6 =  MPZ - PMZ 
    //  temp3 =  ZPZ + ZMZ    temp7 =  ZPZ - ZMZ 
    //  temp4 =  PZZ + MZZ    temp8 =  PZZ - MZZ 
    
    _UY  = ADD_PD(_UY,_temp5); 
    _UY  = ADD_PD(_UY,_temp6); 
    _UY  = ADD_PD(_UY,_temp7); 
    _UX  = ADD_PD(_UX,_temp5); 
    _UX  = SUB_PD(_UX,_temp6); 
    _UX  = ADD_PD(_UX,_temp8); //at i,i+1,i+2,i+3          
    
    
    _temp9 = MUL_PD(_temp9,_twoReg);               
    _temp1 = MUL_PD(_temp1,_twoReg);              
    
    _THETA = ADD_PD(_THETA,_temp9);          
    _THETA = ADD_PD(_THETA,_temp1);          
    _THETA = ADD_PD(_THETA,_temp2);          
    _THETA = ADD_PD(_THETA,_temp3);          
    
    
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
    // temp1 now contains PPP  from i,i+1,i+2,i+3 
    // temp2 now contains MPP  from i,i+1,i+2,i+3 
    // temp3 now contains MMP  from i,i+1,i+2,i+3  
    // temp4 now contains PMP  from i,i+1,i+2,i+3  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M); 
    
    _temp5 = LOAD_PD(pointer1);       // All BCCM at  i  
    _temp6 = LOAD_PD(pointer1+4);     //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);     //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);    //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    // temp5 now contains MMM from i,i+1,i+2,i+3 
    // temp6 now contains PMM from i,i+1,i+2,i+3 
    // temp7 now contains PPM from i,i+1,i+2,i+3  
    // temp8 now contains MPM from i,i+1,i+2,i+3  
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5); 
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6); 
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7); 
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8); 
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    //  temp1 =  PPP + MMM    temp5 =  PPP - MMM 
    //  temp2 =  MPP + PMM    temp6 =  MPP - PMM 
    //  temp3 =  MMP + PPM    temp7 =  MMP - PPM 
    //  temp4 =  PMP + MPM    temp8 =  PMP - MPM 
    
    _temp4 = SET1_PD(0.5);  
    _temp5 = MUL_PD(_temp5,_temp4);    // (PPP - MMM)*0.5 
    _temp6 = MUL_PD(_temp6,_temp4);    // (MPP - PMM)*0.5 
    _temp7 = MUL_PD(_temp7,_temp4);    // (MMP - PPM)*0.5 
    _temp8 = MUL_PD(_temp8,_temp4);    // (PMP - MPM)*0.5  
    
    _UZ  = ADD_PD(_UZ,_temp5); 
    _UZ  = ADD_PD(_UZ,_temp6); 
    _UZ  = ADD_PD(_UZ,_temp7); 
    _UZ  = ADD_PD(_UZ,_temp8); 
    _UY  = ADD_PD(_UY,_temp5); 
    _UY  = ADD_PD(_UY,_temp6); 
    _UY  = SUB_PD(_UY,_temp7); 
    _UY  = SUB_PD(_UY,_temp8); 
    _UX  = ADD_PD(_UX,_temp5); 
    _UX  = SUB_PD(_UX,_temp6); 
    _UX  = SUB_PD(_UX,_temp7); 
    _UX  = ADD_PD(_UX,_temp8);  //at i,i+1,i+2,i+3 
    
    _temp4 = SET1_PD(0.75); 
    _temp9 = MUL_PD(_temp9,_temp4);      
    _temp1 = MUL_PD(_temp1,_temp4);              
    _temp2 = MUL_PD(_temp2,_temp4);     
    _temp3 = MUL_PD(_temp3,_temp4);     
    
    _THETA = ADD_PD(_THETA,_temp9); 
    _THETA = ADD_PD(_THETA,_temp1); 
    _THETA = ADD_PD(_THETA,_temp2); 
    _THETA = ADD_PD(_THETA,_temp3); 
    
    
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
    // temp1 now contains PPP  from i,i+1,i+2,i+3 
    // temp2 now contains MPP  from i,i+1,i+2,i+3 
    // temp3 now contains MMP  from i,i+1,i+2,i+3  
    // temp4 now contains PMP  from i,i+1,i+2,i+3  
    
    pointer1 = &myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1); 
    
    _temp5 = LOAD_PD(pointer1);    // All BCCM1 at  i  
    _temp6 = LOAD_PD(pointer1+4);      //     "      i+1 
    _temp7 = LOAD_PD(pointer1+8);      //     "      i+2 
    _temp8 = LOAD_PD(pointer1+12);     //     "      i+3 
    
    //Transpose them 
    AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);   
    // temp5 now contains MMM from i,i+1,i+2,i+3 
    // temp6 now contains PMM from i,i+1,i+2,i+3 
    // temp7 now contains PPM from i,i+1,i+2,i+3  
    // temp8 now contains MPM from i,i+1,i+2,i+3  
    
    _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);  
    _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);  
    _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);  
    _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);  
    
    _RHO = ADD_PD(_RHO,_temp9);  
    _RHO = ADD_PD(_RHO,_temp1);     
    _RHO = ADD_PD(_RHO,_temp2);  
    _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3 
    
    //  temp9 =  PPP1 + MMM1    temp5 =  PPP1 - MMM1 
    //  temp1 =  MPP1 + PMM1    temp6 =  MPP1 - PMM1 
    //  temp2 =  MMP1 + PPM1    temp7 =  MMP1 - PPM1 
    //  temp3 =  PMP1 + MPM1    temp8 =  PMP1 - MPM1 
    
    _UZ  = ADD_PD(_UZ,_temp5); 
    _UZ  = ADD_PD(_UZ,_temp6); 
    _UZ  = ADD_PD(_UZ,_temp7); 
    _UZ  = ADD_PD(_UZ,_temp8); 
    _UY  = ADD_PD(_UY,_temp5); 
    _UY  = ADD_PD(_UY,_temp6); 
    _UY  = SUB_PD(_UY,_temp7); 
    _UY  = SUB_PD(_UY,_temp8); 
    _UX  = ADD_PD(_UX,_temp5); 
    _UX  = SUB_PD(_UX,_temp6); 
    _UX  = SUB_PD(_UX,_temp7); 
    _UX  = ADD_PD(_UX,_temp8);  //at i,i+1,i+2,i+3 
    
    _UX = DIV_PD(_UX,_RHO);      
    _UY = DIV_PD(_UY,_RHO);     
    _UZ = DIV_PD(_UZ,_RHO);     
    
    _temp4 = SET1_PD(3.0); 
    _temp9 = MUL_PD(_temp9,_temp4);      
    _temp1 = MUL_PD(_temp1,_temp4);      
    _temp2 = MUL_PD(_temp2,_temp4);      
    _temp3 = MUL_PD(_temp3,_temp4);      
    
    _THETA = ADD_PD(_THETA,_temp9); 
    _THETA = ADD_PD(_THETA,_temp1); 
    _THETA = ADD_PD(_THETA,_temp2); 
    _THETA = ADD_PD(_THETA,_temp3); 
    
    _temp1  = MUL_PD(_UX,_UX);             //temp9  = uX*uX
    _temp2  = MUL_PD(_UY,_UY);             //temp10 = uY*uY
    _temp3  = ADD_PD(_temp1,_temp2);       //temp9  = uX*uX + uY*uY
    _temp4  = MUL_PD(_UZ,_UZ);             //temp10 = uZ*uZ
    _temp1  = ADD_PD(_temp3,_temp4);       //temp9  = uX*uX + uY*uY + uZ*uZ
    _temp2  = MUL_PD(_RHO,_temp1);         //temp9  = rho*(uX*uX + uY*uY + uZ*uZ)
    _THETA  = SUB_PD(_THETA,_temp2);       //theta  = theta - rho*(uX*uX + uY*uY + uZ*uZ)
    _temp1  = SET1_PD(1.0/3.0);
    _THETA  = MUL_PD(_THETA,_temp1);  //theta  = 1.0/3.0 *(theta - rho*(uX*uX + uY*uY + uZ*uZ))
    _THETA = DIV_PD(_THETA,_RHO);         // oneByRho
    
    STORE_PD(rho  ,_RHO  );  
    STORE_PD(uX   ,_UX   ); 
    STORE_PD(uY   ,_UY   ); 
    STORE_PD(uZ   ,_UZ   ); 
    STORE_PD(theta,_THETA);  
  }


template <int N,int numblock, typename dataType1>
void getHydroMomentsFromNodeWithForce(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta,dataType1 F1, dataType1 F2, dataType1 F3, dataType1 dt)
{
  //         dataType1 sum(0.0);
  SIMD_REG _RHO, _UX, _UY, _UZ, _THETA;              //4
  SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
  SIMD_REG _temp5,_temp6,_temp7,_temp8;              //4
  SIMD_REG _temp9,_twoReg,_fourReg;                  //3   = 16 Registers in Total
  alignas(32) dataType1 tempArray[4];
  dataType1  *pointer1;

  dataType1 pt5F1 = 0.5 * dt * F1;
  dataType1 pt5F2 = 0.5 * dt * F2;
  dataType1 pt5F3 = 0.5 * dt * F3;
  dataType1 dot(0.0),csq(0.0);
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
  // temp1 now contains ZZP1 from i,i+1,i+2,i+3
  // temp2 now contains ZZP2 from i,i+1,i+2,i+3
  // temp3 now contains ZP2Z from i,i+1,i+2,i+3
  // temp4 now contains P2ZZ from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1);
  _UZ    = LOAD_PD(pointer1);       // All SC2 at  i
  _temp6 = LOAD_PD(pointer1+4);     //     "      i+1
  _UY    = LOAD_PD(pointer1+8);     //     "      i+2
  _UX    = LOAD_PD(pointer1+12);    //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_UZ,_temp6,_UY,_UX);
  // _UZ   now contains ZZM1 from i,i+1,i+2,i+3
  // temp6 now contains ZZM2 from i,i+1,i+2,i+3
  // _UY   now contains ZM2Z from i,i+1,i+2,i+3
  // _UX   now contains M2ZZ from i,i+1,i+2,i+3

  _THETA = ADD_PD(_temp1,_UZ)   ;  _UZ    = SUB_PD(_temp1,_UZ);
  _temp1 = ADD_PD(_temp2,_temp6);  _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_UY)   ;  _UY    = SUB_PD(_temp3,_UY);
  _temp3 = ADD_PD(_temp4,_UX)   ;  _UX    = SUB_PD(_temp4,_UX);

  _RHO = ADD_PD(_RHO,_THETA); // ZZP1 + ZZM1
  _RHO = ADD_PD(_RHO,_temp1); // ZZP1 + ZZM1 + ZZP2 + ZZM2
  _RHO = ADD_PD(_RHO,_temp2); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z
  _RHO = ADD_PD(_RHO,_temp3); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z + P2ZZ + M2ZZ  at i,i+1,i+2,i+3


  _twoReg = SET1_PD(2.0);
  _temp6  = MUL_PD(_temp6,_twoReg);    // (ZZP2-ZZM2)*2.0
  _UY     = MUL_PD(_UY   ,_twoReg);    // (ZP2Z-ZM2Z)*2.0
  _UX     = MUL_PD(_UX   ,_twoReg);    // (P2ZZ-M2ZZ)*2.0

  _UZ     = ADD_PD(_UZ,_temp6);        // (ZZP1-ZZM1) + (ZZP2-ZZM2)*2.0

  _fourReg = SET1_PD(4.0);
  _temp1   = MUL_PD(_temp1,_fourReg);    // (ZZP2+ZZM2)*4.0
  _temp2   = MUL_PD(_temp2,_fourReg);    // (ZP2Z+ZM2Z)*4.0
  _temp3   = MUL_PD(_temp3,_fourReg);    // (P2ZZ+M2ZZ)*4.0

  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);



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
  // temp1 now contains ZPP  from i,i+1,i+2,i+3
  // temp2 now contains ZMP  from i,i+1,i+2,i+3
  // temp3 now contains PZP  from i,i+1,i+2,i+3
  // temp4 now contains MZP  from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1);

  _temp5 = LOAD_PD(pointer1);      // All FCC2 at  i
  _temp6 = LOAD_PD(pointer1+4);    //     "      i+1
  _temp7 = LOAD_PD(pointer1+8);    //     "      i+2
  _temp8 = LOAD_PD(pointer1+12);   //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);
  // temp5 now contains ZMM from i,i+1,i+2,i+3
  // temp6 now contains ZPM from i,i+1,i+2,i+3
  // temp7 now contains MZM from i,i+1,i+2,i+3
  // temp8 now contains PZM from i,i+1,i+2,i+3

  _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);
  _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);
  _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);

  _RHO = ADD_PD(_RHO,_temp9); // ZPP + ZMM
  _RHO = ADD_PD(_RHO,_temp1); // ZPP + ZMM + ZMP + ZPM
  _RHO = ADD_PD(_RHO,_temp2); // ZPP + ZMM + ZMP + ZPM + PZP + MZM
  _RHO = ADD_PD(_RHO,_temp3); // ZPP + ZMM + ZMP + ZPM + PZP + MZM + MZP + PZM at i,i+1,i+2,i+3

  //  temp9 =  ZPP + ZMM    temp5 =  ZPP - ZMM
  //  temp1 =  ZMP + ZPM    temp6 =  ZMP - ZPM
  //  temp2 =  PZP + MZM    temp7 =  PZP - MZM
  //  temp3 =  MZP + PZM    temp8 =  MZP - PZM

  _UZ  = ADD_PD(_UZ,_temp5);
  _UZ  = ADD_PD(_UZ,_temp6);
  _UZ  = ADD_PD(_UZ,_temp7);
  _UZ  = ADD_PD(_UZ,_temp8);
  _UY  = ADD_PD(_UY,_temp5);
  _UY  = SUB_PD(_UY,_temp6);
  _UX  = ADD_PD(_UX,_temp7);
  _UX  = SUB_PD(_UX,_temp8); //at i,i+1,i+2,i+3



  _temp9 = MUL_PD(_temp9,_twoReg);
  _temp1 = MUL_PD(_temp1,_twoReg);
  _temp2 = MUL_PD(_temp2,_twoReg);
  _temp3 = MUL_PD(_temp3,_twoReg);

  _THETA = ADD_PD(_THETA,_temp9);
  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);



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
  // temp1 now contains PPZ  from i,i+1,i+2,i+3
  // temp2 now contains MPZ  from i,i+1,i+2,i+3
  // temp3 now contains ZPZ  from i,i+1,i+2,i+3
  // temp4 now contains PZZ  from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO);

  _temp5 = LOAD_PD(pointer1);      // All FCC4 at  i
  _temp6 = LOAD_PD(pointer1+4);    //     "      i+1
  _temp7 = LOAD_PD(pointer1+8);    //     "      i+2
  _temp8 = LOAD_PD(pointer1+12);   //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);
  // temp5 now contains MMZ from i,i+1,i+2,i+3
  // temp6 now contains PMZ from i,i+1,i+2,i+3
  // temp7 now contains ZMZ from i,i+1,i+2,i+3
  // temp8 now contains MZZ from i,i+1,i+2,i+3

  _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);
  _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);
  _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);

  _RHO = ADD_PD(_RHO,_temp9);
  _RHO = ADD_PD(_RHO,_temp1);
  _RHO = ADD_PD(_RHO,_temp2);
  _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3

  //  temp1 =  PPZ + MMZ    temp5 =  PPZ - MMZ
  //  temp2 =  MPZ + PMZ    temp6 =  MPZ - PMZ
  //  temp3 =  ZPZ + ZMZ    temp7 =  ZPZ - ZMZ
  //  temp4 =  PZZ + MZZ    temp8 =  PZZ - MZZ

  _UY  = ADD_PD(_UY,_temp5);
  _UY  = ADD_PD(_UY,_temp6);
  _UY  = ADD_PD(_UY,_temp7);
  _UX  = ADD_PD(_UX,_temp5);
  _UX  = SUB_PD(_UX,_temp6);
  _UX  = ADD_PD(_UX,_temp8); //at i,i+1,i+2,i+3


  _temp9 = MUL_PD(_temp9,_twoReg);
  _temp1 = MUL_PD(_temp1,_twoReg);

  _THETA = ADD_PD(_THETA,_temp9);
  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);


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
  // temp1 now contains PPP  from i,i+1,i+2,i+3
  // temp2 now contains MPP  from i,i+1,i+2,i+3
  // temp3 now contains MMP  from i,i+1,i+2,i+3
  // temp4 now contains PMP  from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M);

  _temp5 = LOAD_PD(pointer1);       // All BCCM at  i
  _temp6 = LOAD_PD(pointer1+4);     //     "      i+1
  _temp7 = LOAD_PD(pointer1+8);     //     "      i+2
  _temp8 = LOAD_PD(pointer1+12);    //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);
  // temp5 now contains MMM from i,i+1,i+2,i+3
  // temp6 now contains PMM from i,i+1,i+2,i+3
  // temp7 now contains PPM from i,i+1,i+2,i+3
  // temp8 now contains MPM from i,i+1,i+2,i+3

  _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);
  _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);
  _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);

  _RHO = ADD_PD(_RHO,_temp9);
  _RHO = ADD_PD(_RHO,_temp1);
  _RHO = ADD_PD(_RHO,_temp2);
  _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3

  //  temp1 =  PPP + MMM    temp5 =  PPP - MMM
  //  temp2 =  MPP + PMM    temp6 =  MPP - PMM
  //  temp3 =  MMP + PPM    temp7 =  MMP - PPM
  //  temp4 =  PMP + MPM    temp8 =  PMP - MPM

  _temp4 = SET1_PD(0.5);
  _temp5 = MUL_PD(_temp5,_temp4);    // (PPP - MMM)*0.5
  _temp6 = MUL_PD(_temp6,_temp4);    // (MPP - PMM)*0.5
  _temp7 = MUL_PD(_temp7,_temp4);    // (MMP - PPM)*0.5
  _temp8 = MUL_PD(_temp8,_temp4);    // (PMP - MPM)*0.5

  _UZ  = ADD_PD(_UZ,_temp5);
  _UZ  = ADD_PD(_UZ,_temp6);
  _UZ  = ADD_PD(_UZ,_temp7);
  _UZ  = ADD_PD(_UZ,_temp8);
  _UY  = ADD_PD(_UY,_temp5);
  _UY  = ADD_PD(_UY,_temp6);
  _UY  = SUB_PD(_UY,_temp7);
  _UY  = SUB_PD(_UY,_temp8);
  _UX  = ADD_PD(_UX,_temp5);
  _UX  = SUB_PD(_UX,_temp6);
  _UX  = SUB_PD(_UX,_temp7);
  _UX  = ADD_PD(_UX,_temp8);  //at i,i+1,i+2,i+3

  _temp4 = SET1_PD(0.75);
  _temp9 = MUL_PD(_temp9,_temp4);
  _temp1 = MUL_PD(_temp1,_temp4);
  _temp2 = MUL_PD(_temp2,_temp4);
  _temp3 = MUL_PD(_temp3,_temp4);

  _THETA = ADD_PD(_THETA,_temp9);
  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);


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
  // temp1 now contains PPP  from i,i+1,i+2,i+3
  // temp2 now contains MPP  from i,i+1,i+2,i+3
  // temp3 now contains MMP  from i,i+1,i+2,i+3
  // temp4 now contains PMP  from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1);

  _temp5 = LOAD_PD(pointer1);    // All BCCM1 at  i
  _temp6 = LOAD_PD(pointer1+4);      //     "      i+1
  _temp7 = LOAD_PD(pointer1+8);      //     "      i+2
  _temp8 = LOAD_PD(pointer1+12);     //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);
  // temp5 now contains MMM from i,i+1,i+2,i+3
  // temp6 now contains PMM from i,i+1,i+2,i+3
  // temp7 now contains PPM from i,i+1,i+2,i+3
  // temp8 now contains MPM from i,i+1,i+2,i+3

  _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);
  _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);
  _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);

  _RHO = ADD_PD(_RHO,_temp9);
  _RHO = ADD_PD(_RHO,_temp1);
  _RHO = ADD_PD(_RHO,_temp2);
  _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3

  //  temp9 =  PPP1 + MMM1    temp5 =  PPP1 - MMM1
  //  temp1 =  MPP1 + PMM1    temp6 =  MPP1 - PMM1
  //  temp2 =  MMP1 + PPM1    temp7 =  MMP1 - PPM1
  //  temp3 =  PMP1 + MPM1    temp8 =  PMP1 - MPM1

  _UZ  = ADD_PD(_UZ,_temp5);
  _UZ  = ADD_PD(_UZ,_temp6);
  _UZ  = ADD_PD(_UZ,_temp7);
  _UZ  = ADD_PD(_UZ,_temp8);
  _UY  = ADD_PD(_UY,_temp5);
  _UY  = ADD_PD(_UY,_temp6);
  _UY  = SUB_PD(_UY,_temp7);
  _UY  = SUB_PD(_UY,_temp8);
  _UX  = ADD_PD(_UX,_temp5);
  _UX  = SUB_PD(_UX,_temp6);
  _UX  = SUB_PD(_UX,_temp7);
  _UX  = ADD_PD(_UX,_temp8);  //at i,i+1,i+2,i+3

  _UX = DIV_PD(_UX,_RHO);
  _UY = DIV_PD(_UY,_RHO);
  _UZ = DIV_PD(_UZ,_RHO);

  _temp5 = SET1_PD(pt5F1);        // LINES FOR FORCE METHOD ARE ADDED HERE
  _temp6 = SET1_PD(pt5F2);        // LINES FOR FORCE METHOD ARE ADDED HERE
  _temp7 = SET1_PD(pt5F3);        // LINES FOR FORCE METHOD ARE ADDED HERE
  // LINES FOR FORCE METHOD ARE ADDED HERE
  _UX = ADD_PD(_UX,_temp5);       // LINES FOR FORCE METHOD ARE ADDED HERE
  _UY = ADD_PD(_UY,_temp6);       // LINES FOR FORCE METHOD ARE ADDED HERE
  _UZ = ADD_PD(_UZ,_temp7);       // LINES FOR FORCE METHOD ARE ADDED HERE


  _temp4 = SET1_PD(3.0);
  _temp9 = MUL_PD(_temp9,_temp4);
  _temp1 = MUL_PD(_temp1,_temp4);
  _temp2 = MUL_PD(_temp2,_temp4);
  _temp3 = MUL_PD(_temp3,_temp4);

  _THETA = ADD_PD(_THETA,_temp9);
  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);



  _temp1  = MUL_PD(_UX,_UX);             //temp9  = uX*uX
  _temp2  = MUL_PD(_UY,_UY);             //temp10 = uY*uY
  _temp3  = ADD_PD(_temp1,_temp2);       //temp9  = uX*uX + uY*uY
  _temp4  = MUL_PD(_UZ,_UZ);             //temp10 = uZ*uZ
  _temp1  = ADD_PD(_temp3,_temp4);       //temp9  = uX*uX + uY*uY + uZ*uZ
  _temp2  = MUL_PD(_RHO,_temp1);         //temp9  = rho*(uX*uX + uY*uY + uZ*uZ)
  _THETA  = SUB_PD(_THETA,_temp2);       //theta  = theta - rho*(uX*uX + uY*uY + uZ*uZ)
  _temp1  = SET1_PD(1.0/3.0);
  _THETA  = MUL_PD(_THETA,_temp1);  //theta  = 1.0/3.0 *(theta - rho*(uX*uX + uY*uY + uZ*uZ))
  _THETA = DIV_PD(_THETA,_RHO);         // oneByRho

  STORE_PD(rho  ,_RHO  );
  STORE_PD(uX   ,_UX   );
  STORE_PD(uY   ,_UY   );
  STORE_PD(uZ   ,_UZ   );
  STORE_PD(theta,_THETA);

//     for (int index=0;index<VECT_LENGTH;index++)                                                        // LINES FOR FORCE METHOD ARE ADDED HERE
//     {
//       for (int dv=0;dv<lbModel.dvN;dv++)                                                                        // LINES FOR FORCE METHOD ARE ADDED HERE
//       {                                                                                                         // LINES FOR FORCE METHOD ARE ADDED HERE
//         csq = lbModel.cx[dv]*lbModel.cx[dv] + lbModel.cy[dv]*lbModel.cy[dv] + lbModel.cz[dv]*lbModel.cz[dv];     // LINES FOR FORCE METHOD ARE ADDED HERE
//         dot = csq*(F1*lbModel.cx[dv]+F2*lbModel.cy[dv]+F3*lbModel.cz[dv]) ;                                      // LINES FOR FORCE METHOD ARE ADDED HERE
//         // LINES FOR FORCE METHOD ARE ADDED HERE
//         theta[index] +=  (0.5*lbModel.wt[dv]*dot) ;                                                             // LINES FOR FORCE METHOD ARE ADDED HERE
//       }                                                                                                        // LINES FOR FORCE METHOD ARE ADDED HERE
//     }                                                                                                         // LINES FOR FORCE METHOD ARE ADDED HERE



}



template <int N,int numblock, typename dataType1>
void getHydroMomentsFromCellWithForce(lbmRD3Q41<dataType1> &lbModel,gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta,dataType1 F1, dataType1 F2, dataType1 F3, dataType1 dt)
{
  //         dataType1 sum(0.0);
  SIMD_REG _RHO, _UX, _UY, _UZ, _THETA;              //4
  SIMD_REG _temp1,_temp2,_temp3,_temp4;              //4
  SIMD_REG _temp5,_temp6,_temp7,_temp8;              //4
  SIMD_REG _temp9,_twoReg,_fourReg;                  //3   = 16 Registers in Total
  alignas(32) dataType1 tempArray[4];
  dataType1  *pointer1;

  dataType1 pt5F1 = 0.5 * dt * F1;
  dataType1 pt5F2 = 0.5 * dt * F2;
  dataType1 pt5F3 = 0.5 * dt * F3;
  dataType1 dot(0.0),csq(0.0);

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
  // temp1 now contains ZZP1 from i,i+1,i+2,i+3
  // temp2 now contains ZZP2 from i,i+1,i+2,i+3
  // temp3 now contains ZP2Z from i,i+1,i+2,i+3
  // temp4 now contains P2ZZ from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1);

  _UZ    = LOAD_PD(pointer1);       // All SC2 at  i
  _temp6 = LOAD_PD(pointer1+4);     //     "      i+1
  _UY    = LOAD_PD(pointer1+8);     //     "      i+2
  _UX    = LOAD_PD(pointer1+12);    //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_UZ,_temp6,_UY,_UX);
  // temp5 now contains ZZM1 from i,i+1,i+2,i+3
  // temp6 now contains ZZM2 from i,i+1,i+2,i+3
  // temp7 now contains ZM2Z from i,i+1,i+2,i+3
  // temp8 now contains M2ZZ from i,i+1,i+2,i+3

  _THETA = ADD_PD(_temp1,_UZ)   ;  _UZ    = SUB_PD(_temp1,_UZ);
  _temp1 = ADD_PD(_temp2,_temp6);  _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_UY)   ;  _UY    = SUB_PD(_temp3,_UY);
  _temp3 = ADD_PD(_temp4,_UX)   ;  _UX    = SUB_PD(_temp4,_UX);

  _RHO = ADD_PD(_RHO,_THETA); // ZZP1 + ZZM1
  _RHO = ADD_PD(_RHO,_temp1); // ZZP1 + ZZM1 + ZZP2 + ZZM2
  _RHO = ADD_PD(_RHO,_temp2); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z
  _RHO = ADD_PD(_RHO,_temp3); // ZZP1 + ZZM1 + ZZP2 + ZZM2 + ZP2Z + ZM2Z + P2ZZ + M2ZZ  at i,i+1,i+2,i+3


  _twoReg = SET1_PD(2.0);
  _temp6  = MUL_PD(_temp6,_twoReg);    // (ZZP2-ZZM2)*2.0
  _UY     = MUL_PD(_UY   ,_twoReg);    // (ZP2Z-ZM2Z)*2.0
  _UX     = MUL_PD(_UX   ,_twoReg);    // (P2ZZ-M2ZZ)*2.0

  _UZ     = ADD_PD(_UZ,_temp6);        // (ZZP1-ZZM1) + (ZZP2-ZZM2)*2.0

  _fourReg = SET1_PD(4.0);
  _temp1   = MUL_PD(_temp1,_fourReg);    // (ZZP2+ZZM2)*4.0
  _temp2   = MUL_PD(_temp2,_fourReg);    // (ZP2Z+ZM2Z)*4.0
  _temp3   = MUL_PD(_temp3,_fourReg);    // (P2ZZ+M2ZZ)*4.0

  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);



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
  // temp1 now contains ZPP  from i,i+1,i+2,i+3
  // temp2 now contains ZMP  from i,i+1,i+2,i+3
  // temp3 now contains PZP  from i,i+1,i+2,i+3
  // temp4 now contains MZP  from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1);

  _temp5 = LOAD_PD(pointer1);      // All FCC2 at  i
  _temp6 = LOAD_PD(pointer1+4);    //     "      i+1
  _temp7 = LOAD_PD(pointer1+8);    //     "      i+2
  _temp8 = LOAD_PD(pointer1+12);   //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);
  // temp5 now contains ZMM from i,i+1,i+2,i+3
  // temp6 now contains ZPM from i,i+1,i+2,i+3
  // temp7 now contains MZM from i,i+1,i+2,i+3
  // temp8 now contains PZM from i,i+1,i+2,i+3

  _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);
  _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);
  _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);

  _RHO = ADD_PD(_RHO,_temp9); // ZPP + ZMM
  _RHO = ADD_PD(_RHO,_temp1); // ZPP + ZMM + ZMP + ZPM
  _RHO = ADD_PD(_RHO,_temp2); // ZPP + ZMM + ZMP + ZPM + PZP + MZM
  _RHO = ADD_PD(_RHO,_temp3); // ZPP + ZMM + ZMP + ZPM + PZP + MZM + MZP + PZM at i,i+1,i+2,i+3

  //  temp9 =  ZPP + ZMM    temp5 =  ZPP - ZMM
  //  temp1 =  ZMP + ZPM    temp6 =  ZMP - ZPM
  //  temp2 =  PZP + MZM    temp7 =  PZP - MZM
  //  temp3 =  MZP + PZM    temp8 =  MZP - PZM

  _UZ  = ADD_PD(_UZ,_temp5);
  _UZ  = ADD_PD(_UZ,_temp6);
  _UZ  = ADD_PD(_UZ,_temp7);
  _UZ  = ADD_PD(_UZ,_temp8);
  _UY  = ADD_PD(_UY,_temp5);
  _UY  = SUB_PD(_UY,_temp6);
  _UX  = ADD_PD(_UX,_temp7);
  _UX  = SUB_PD(_UX,_temp8); //at i,i+1,i+2,i+3



  _temp9 = MUL_PD(_temp9,_twoReg);
  _temp1 = MUL_PD(_temp1,_twoReg);
  _temp2 = MUL_PD(_temp2,_twoReg);
  _temp3 = MUL_PD(_temp3,_twoReg);

  _THETA = ADD_PD(_THETA,_temp9);
  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);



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
  // temp1 now contains PPZ  from i,i+1,i+2,i+3
  // temp2 now contains MPZ  from i,i+1,i+2,i+3
  // temp3 now contains ZPZ  from i,i+1,i+2,i+3
  // temp4 now contains PZZ  from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO);

  _temp5 = LOAD_PD(pointer1);      // All FCC4 at  i
  _temp6 = LOAD_PD(pointer1+4);    //     "      i+1
  _temp7 = LOAD_PD(pointer1+8);    //     "      i+2
  _temp8 = LOAD_PD(pointer1+12);   //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);
  // temp5 now contains MMZ from i,i+1,i+2,i+3
  // temp6 now contains PMZ from i,i+1,i+2,i+3
  // temp7 now contains ZMZ from i,i+1,i+2,i+3
  // temp8 now contains MZZ from i,i+1,i+2,i+3

  _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);
  _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);
  _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);

  _RHO = ADD_PD(_RHO,_temp9);
  _RHO = ADD_PD(_RHO,_temp1);
  _RHO = ADD_PD(_RHO,_temp2);
  _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3

  //  temp1 =  PPZ + MMZ    temp5 =  PPZ - MMZ
  //  temp2 =  MPZ + PMZ    temp6 =  MPZ - PMZ
  //  temp3 =  ZPZ + ZMZ    temp7 =  ZPZ - ZMZ
  //  temp4 =  PZZ + MZZ    temp8 =  PZZ - MZZ

  _UY  = ADD_PD(_UY,_temp5);
  _UY  = ADD_PD(_UY,_temp6);
  _UY  = ADD_PD(_UY,_temp7);
  _UX  = ADD_PD(_UX,_temp5);
  _UX  = SUB_PD(_UX,_temp6);
  _UX  = ADD_PD(_UX,_temp8); //at i,i+1,i+2,i+3


  _temp9 = MUL_PD(_temp9,_twoReg);
  _temp1 = MUL_PD(_temp1,_twoReg);

  _THETA = ADD_PD(_THETA,_temp9);
  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);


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
  // temp1 now contains PPP  from i,i+1,i+2,i+3
  // temp2 now contains MPP  from i,i+1,i+2,i+3
  // temp3 now contains MMP  from i,i+1,i+2,i+3
  // temp4 now contains PMP  from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M);

  _temp5 = LOAD_PD(pointer1);       // All BCCM at  i
  _temp6 = LOAD_PD(pointer1+4);     //     "      i+1
  _temp7 = LOAD_PD(pointer1+8);     //     "      i+2
  _temp8 = LOAD_PD(pointer1+12);    //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);
  // temp5 now contains MMM from i,i+1,i+2,i+3
  // temp6 now contains PMM from i,i+1,i+2,i+3
  // temp7 now contains PPM from i,i+1,i+2,i+3
  // temp8 now contains MPM from i,i+1,i+2,i+3

  _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);
  _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);
  _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);

  _RHO = ADD_PD(_RHO,_temp9);
  _RHO = ADD_PD(_RHO,_temp1);
  _RHO = ADD_PD(_RHO,_temp2);
  _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3

  //  temp1 =  PPP + MMM    temp5 =  PPP - MMM
  //  temp2 =  MPP + PMM    temp6 =  MPP - PMM
  //  temp3 =  MMP + PPM    temp7 =  MMP - PPM
  //  temp4 =  PMP + MPM    temp8 =  PMP - MPM

  _temp4 = SET1_PD(0.5);
  _temp5 = MUL_PD(_temp5,_temp4);    // (PPP - MMM)*0.5
  _temp6 = MUL_PD(_temp6,_temp4);    // (MPP - PMM)*0.5
  _temp7 = MUL_PD(_temp7,_temp4);    // (MMP - PPM)*0.5
  _temp8 = MUL_PD(_temp8,_temp4);    // (PMP - MPM)*0.5

  _UZ  = ADD_PD(_UZ,_temp5);
  _UZ  = ADD_PD(_UZ,_temp6);
  _UZ  = ADD_PD(_UZ,_temp7);
  _UZ  = ADD_PD(_UZ,_temp8);
  _UY  = ADD_PD(_UY,_temp5);
  _UY  = ADD_PD(_UY,_temp6);
  _UY  = SUB_PD(_UY,_temp7);
  _UY  = SUB_PD(_UY,_temp8);
  _UX  = ADD_PD(_UX,_temp5);
  _UX  = SUB_PD(_UX,_temp6);
  _UX  = SUB_PD(_UX,_temp7);
  _UX  = ADD_PD(_UX,_temp8);  //at i,i+1,i+2,i+3

  _temp4 = SET1_PD(0.75);
  _temp9 = MUL_PD(_temp9,_temp4);
  _temp1 = MUL_PD(_temp1,_temp4);
  _temp2 = MUL_PD(_temp2,_temp4);
  _temp3 = MUL_PD(_temp3,_temp4);

  _THETA = ADD_PD(_THETA,_temp9);
  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);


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
  // temp1 now contains PPP  from i,i+1,i+2,i+3
  // temp2 now contains MPP  from i,i+1,i+2,i+3
  // temp3 now contains MMP  from i,i+1,i+2,i+3
  // temp4 now contains PMP  from i,i+1,i+2,i+3

  pointer1 = &myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1);

  _temp5 = LOAD_PD(pointer1);    // All BCCM1 at  i
  _temp6 = LOAD_PD(pointer1+4);      //     "      i+1
  _temp7 = LOAD_PD(pointer1+8);      //     "      i+2
  _temp8 = LOAD_PD(pointer1+12);     //     "      i+3

  //Transpose them
  AVX_TRANSPOSE4_PD(_temp5,_temp6,_temp7,_temp8);
  // temp5 now contains MMM from i,i+1,i+2,i+3
  // temp6 now contains PMM from i,i+1,i+2,i+3
  // temp7 now contains PPM from i,i+1,i+2,i+3
  // temp8 now contains MPM from i,i+1,i+2,i+3

  _temp9 = ADD_PD(_temp1,_temp5); _temp5 = SUB_PD(_temp1,_temp5);
  _temp1 = ADD_PD(_temp2,_temp6); _temp6 = SUB_PD(_temp2,_temp6);
  _temp2 = ADD_PD(_temp3,_temp7); _temp7 = SUB_PD(_temp3,_temp7);
  _temp3 = ADD_PD(_temp4,_temp8); _temp8 = SUB_PD(_temp4,_temp8);

  _RHO = ADD_PD(_RHO,_temp9);
  _RHO = ADD_PD(_RHO,_temp1);
  _RHO = ADD_PD(_RHO,_temp2);
  _RHO = ADD_PD(_RHO,_temp3); //at i,i+1,i+2,i+3

  //  temp9 =  PPP1 + MMM1    temp5 =  PPP1 - MMM1
  //  temp1 =  MPP1 + PMM1    temp6 =  MPP1 - PMM1
  //  temp2 =  MMP1 + PPM1    temp7 =  MMP1 - PPM1
  //  temp3 =  PMP1 + MPM1    temp8 =  PMP1 - MPM1

  _UZ  = ADD_PD(_UZ,_temp5);
  _UZ  = ADD_PD(_UZ,_temp6);
  _UZ  = ADD_PD(_UZ,_temp7);
  _UZ  = ADD_PD(_UZ,_temp8);
  _UY  = ADD_PD(_UY,_temp5);
  _UY  = ADD_PD(_UY,_temp6);
  _UY  = SUB_PD(_UY,_temp7);
  _UY  = SUB_PD(_UY,_temp8);
  _UX  = ADD_PD(_UX,_temp5);
  _UX  = SUB_PD(_UX,_temp6);
  _UX  = SUB_PD(_UX,_temp7);
  _UX  = ADD_PD(_UX,_temp8);  //at i,i+1,i+2,i+3

  _UX = DIV_PD(_UX,_RHO);
  _UY = DIV_PD(_UY,_RHO);
  _UZ = DIV_PD(_UZ,_RHO);

  _temp5 = SET1_PD(pt5F1);        // LINES FOR FORCE METHOD ARE ADDED HERE
  _temp6 = SET1_PD(pt5F2);        // LINES FOR FORCE METHOD ARE ADDED HERE
  _temp7 = SET1_PD(pt5F3);        // LINES FOR FORCE METHOD ARE ADDED HERE
  // LINES FOR FORCE METHOD ARE ADDED HERE
  _UX = ADD_PD(_UX,_temp5);       // LINES FOR FORCE METHOD ARE ADDED HERE
  _UY = ADD_PD(_UY,_temp6);       // LINES FOR FORCE METHOD ARE ADDED HERE
  _UZ = ADD_PD(_UZ,_temp7);       // LINES FOR FORCE METHOD ARE ADDED HERE

  _temp4 = SET1_PD(3.0);
  _temp9 = MUL_PD(_temp9,_temp4);
  _temp1 = MUL_PD(_temp1,_temp4);
  _temp2 = MUL_PD(_temp2,_temp4);
  _temp3 = MUL_PD(_temp3,_temp4);

  _THETA = ADD_PD(_THETA,_temp9);
  _THETA = ADD_PD(_THETA,_temp1);
  _THETA = ADD_PD(_THETA,_temp2);
  _THETA = ADD_PD(_THETA,_temp3);

  _temp1  = MUL_PD(_UX,_UX);             //temp9  = uX*uX
  _temp2  = MUL_PD(_UY,_UY);             //temp10 = uY*uY
  _temp3  = ADD_PD(_temp1,_temp2);       //temp9  = uX*uX + uY*uY
  _temp4  = MUL_PD(_UZ,_UZ);             //temp10 = uZ*uZ
  _temp1  = ADD_PD(_temp3,_temp4);       //temp9  = uX*uX + uY*uY + uZ*uZ
  _temp2  = MUL_PD(_RHO,_temp1);         //temp9  = rho*(uX*uX + uY*uY + uZ*uZ)
  _THETA  = SUB_PD(_THETA,_temp2);       //theta  = theta - rho*(uX*uX + uY*uY + uZ*uZ)
  _temp1  = SET1_PD(1.0/3.0);
  _THETA  = MUL_PD(_THETA,_temp1);  //theta  = 1.0/3.0 *(theta - rho*(uX*uX + uY*uY + uZ*uZ))
  _THETA = DIV_PD(_THETA,_RHO);         // oneByRho

  STORE_PD(rho  ,_RHO  );
  STORE_PD(uX   ,_UX   );
  STORE_PD(uY   ,_UY   );
  STORE_PD(uZ   ,_UZ   );
  STORE_PD(theta,_THETA);

//     for (int dv=0;dv<lbModel.dvN;dv++)                                                                        // LINES FOR FORCE METHOD ARE ADDED HERE
//     {                                                                                                         // LINES FOR FORCE METHOD ARE ADDED HERE
//       csq = lbModel.cx[dv]*lbModel.cx[dv] + lbModel.cy[dv]*lbModel.cy[dv] + lbModel.cz[dv]*lbModel.cz[dv];     // LINES FOR FORCE METHOD ARE ADDED HERE
//       dot = csq*(F1*lbModel.cx[dv]+F2*lbModel.cy[dv]+F3*lbModel.cz[dv]) ;                                      // LINES FOR FORCE METHOD ARE ADDED HERE
//       for (int index=0;index<VECT_LENGTH;index++)                                                              // LINES FOR FORCE METHOD ARE ADDED HERE
//       {                                                                                                        // LINES FOR FORCE METHOD ARE ADDED HERE
//         theta[index] +=  (0.5*lbModel.wt[dv]*dot) ;                                                             // LINES FOR FORCE METHOD ARE ADDED HERE
//       }                                                                                                        // LINES FOR FORCE METHOD ARE ADDED HERE
//     }                                                                                                         // LINES FOR FORCE METHOD ARE ADDED HERE
}


template<typename dataType1>
  void getGrad10Moment(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *Pxx, dataType1 *Pyy, dataType1 *Pzz, dataType1 *Pxy, dataType1 *Pyz, dataType1 *Pzx)
  {    
    
    
    dataType1 sum(0.0),point25sum(0.0);
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      rho[i] = lbModel.fTemp0[lbModel.CENTER_DV_ZERO_ZERO_ZERO][i];  
    }
    
    // G1 and G2
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp1[lbModel.G1_DV_P2_ZERO_ZERO][i]+lbModel.fTemp2[lbModel.G2_DV_M2_ZERO_ZERO][i]; 
      rho[i]   += sum;
      Pxx[i]    = 4.0*sum;
      uX[i]     = 2.0*(lbModel.fTemp1[lbModel.G1_DV_P2_ZERO_ZERO][i]-lbModel.fTemp2[lbModel.G2_DV_M2_ZERO_ZERO][i]);
      
      sum       = lbModel.fTemp1[lbModel.G1_DV_ZERO_P2_ZERO][i]+lbModel.fTemp2[lbModel.G2_DV_ZERO_M2_ZERO][i]; 
      rho[i]   += sum;
      Pyy[i]    = 4.0*sum;
      uY[i]     = 2.0*(lbModel.fTemp1[lbModel.G1_DV_ZERO_P2_ZERO][i]-lbModel.fTemp2[lbModel.G2_DV_ZERO_M2_ZERO][i]);
      
      sum       = lbModel.fTemp1[lbModel.G1_DV_ZERO_ZERO_P2][i]+lbModel.fTemp2[lbModel.G2_DV_ZERO_ZERO_M2][i]; 
      rho[i]   += sum;
      Pzz[i]    = 4.0*sum;
      uZ[i]     = 2.0*(lbModel.fTemp1[lbModel.G1_DV_ZERO_ZERO_P2][i]-lbModel.fTemp2[lbModel.G2_DV_ZERO_ZERO_M2][i]);
      
      sum       = lbModel.fTemp1[lbModel.G1_DV_ZERO_ZERO_P1][i]+lbModel.fTemp2[lbModel.G2_DV_ZERO_ZERO_M1][i]; 
      rho[i]   += sum;
      Pzz[i]   += sum;
      uZ[i]    += lbModel.fTemp1[lbModel.G1_DV_ZERO_ZERO_P1][i]-lbModel.fTemp2[lbModel.G2_DV_ZERO_ZERO_M1][i];      
    }
    
    // G3 and G4   
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp3[lbModel.G3_DV_ZERO_P1_P1][i]+lbModel.fTemp4[lbModel.G4_DV_ZERO_M1_M1][i]; 
      rho[i]   += sum;
      Pyy[i]   += sum; 
      Pyz[i]    = sum; 
      Pzz[i]   += sum;             
      uY[i]    += (lbModel.fTemp3[lbModel.G3_DV_ZERO_P1_P1][i]-lbModel.fTemp4[lbModel.G4_DV_ZERO_M1_M1][i]);
      uZ[i]    += (lbModel.fTemp3[lbModel.G3_DV_ZERO_P1_P1][i]-lbModel.fTemp4[lbModel.G4_DV_ZERO_M1_M1][i]);
      
      sum       = lbModel.fTemp3[lbModel.G3_DV_ZERO_M1_P1 ][i]+lbModel.fTemp4[lbModel.G4_DV_ZERO_P1_M1][i]; 
      rho[i]   += sum;
      Pyy[i]   += sum; 
      Pzz[i]   += sum; 
      Pyz[i]   -= sum; 
      uY[i]    -= (lbModel.fTemp3[lbModel.G3_DV_ZERO_M1_P1][i]-lbModel.fTemp4[lbModel.G4_DV_ZERO_P1_M1][i]);
      uZ[i]    += (lbModel.fTemp3[lbModel.G3_DV_ZERO_M1_P1][i]-lbModel.fTemp4[lbModel.G4_DV_ZERO_P1_M1][i]);
      
      sum       = lbModel.fTemp3[lbModel.G3_DV_P1_ZERO_P1][i]+lbModel.fTemp4[lbModel.G4_DV_M1_ZERO_M1][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pzz[i]   += sum;
      Pzx[i]    = sum; 
      uX[i]    += (lbModel.fTemp3[lbModel.G3_DV_P1_ZERO_P1][i]-lbModel.fTemp4[lbModel.G4_DV_M1_ZERO_M1][i]);
      uZ[i]    += (lbModel.fTemp3[lbModel.G3_DV_P1_ZERO_P1][i]-lbModel.fTemp4[lbModel.G4_DV_M1_ZERO_M1][i]);
      
      sum       = lbModel.fTemp3[lbModel.G3_DV_M1_ZERO_P1][i]+lbModel.fTemp4[lbModel.G4_DV_P1_ZERO_M1][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pzz[i]   += sum;
      Pzx[i]   -= sum;             
      uX[i]    -= (lbModel.fTemp3[lbModel.G3_DV_M1_ZERO_P1][i]-lbModel.fTemp4[lbModel.G4_DV_P1_ZERO_M1][i]);
      uZ[i]    += (lbModel.fTemp3[lbModel.G3_DV_M1_ZERO_P1][i]-lbModel.fTemp4[lbModel.G4_DV_P1_ZERO_M1][i]);
    }
    
    // G5 and G6
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp5[lbModel.G5_DV_P1_P1_ZERO][i]+lbModel.fTemp6[lbModel.G6_DV_M1_M1_ZERO][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pxy[i]   += sum; 
      uX[i]    += (lbModel.fTemp5[lbModel.G5_DV_P1_P1_ZERO][i]-lbModel.fTemp6[lbModel.G6_DV_M1_M1_ZERO][i]);
      uY[i]    += (lbModel.fTemp5[lbModel.G5_DV_P1_P1_ZERO][i]-lbModel.fTemp6[lbModel.G6_DV_M1_M1_ZERO][i]);
      
      sum       = lbModel.fTemp5[lbModel.G5_DV_M1_P1_ZERO][i]+lbModel.fTemp6[lbModel.G6_DV_P1_M1_ZERO][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pxy[i]   -= sum;  
      uX[i]    += (lbModel.fTemp6[lbModel.G6_DV_P1_M1_ZERO][i]-lbModel.fTemp5[lbModel.G5_DV_M1_P1_ZERO][i]);
      uY[i]    -= (lbModel.fTemp6[lbModel.G6_DV_P1_M1_ZERO][i]-lbModel.fTemp5[lbModel.G5_DV_M1_P1_ZERO][i]);
      
      sum      = lbModel.fTemp5[lbModel.G5_DV_ZERO_P1_ZERO][i]+lbModel.fTemp6[lbModel.G6_DV_ZERO_M1_ZERO][i]; 
      rho[i]   += sum;
      Pyy[i]   += sum;
      uY[i]    += (lbModel.fTemp5[lbModel.G5_DV_ZERO_P1_ZERO][i]-lbModel.fTemp6[lbModel.G6_DV_ZERO_M1_ZERO][i]);
      
      sum       = lbModel.fTemp5[lbModel.G5_DV_P1_ZERO_ZERO][i]+lbModel.fTemp6[lbModel.G6_DV_M1_ZERO_ZERO][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum;
      uX[i]    += (lbModel.fTemp5[lbModel.G5_DV_P1_ZERO_ZERO][i]-lbModel.fTemp6[lbModel.G6_DV_M1_ZERO_ZERO][i]);
    }
    
    // G7 and G8
    const dataType1 threeByFour=3.0/4.0;
    for(int i=0;i< VECT_LENGTH;i++)
    {
      sum        = lbModel.fTemp7[lbModel.G7_DV_P_P_P][i]+lbModel.fTemp8[lbModel.G8_DV_M_M_M][i]; 
      rho[i]    += sum;
      point25sum = 0.25*sum;
      Pxx[i]    += point25sum; 
      Pyy[i]    += point25sum;
      Pzz[i]    += point25sum;
      Pxy[i]    += point25sum;
      Pyz[i]    += point25sum;
      Pzx[i]    += point25sum;            
      uX[i]     += 0.5*(lbModel.fTemp7[lbModel.G7_DV_P_P_P][i]-lbModel.fTemp8[lbModel.G8_DV_M_M_M][i]);
      uY[i]     += 0.5*(lbModel.fTemp7[lbModel.G7_DV_P_P_P][i]-lbModel.fTemp8[lbModel.G8_DV_M_M_M][i]);
      uZ[i]     += 0.5*(lbModel.fTemp7[lbModel.G7_DV_P_P_P][i]-lbModel.fTemp8[lbModel.G8_DV_M_M_M][i]);
      
      sum        = lbModel.fTemp7[lbModel.G7_DV_M_P_P][i]+lbModel.fTemp8[lbModel.G8_DV_P_M_M][i]; 
      rho[i]    += sum;
      point25sum = 0.25*sum;
      Pxx[i]    += point25sum; 
      Pyy[i]    += point25sum;
      Pzz[i]    += point25sum;
      Pxy[i]    -= point25sum;
      Pyz[i]    += point25sum;
      Pzx[i]    -= point25sum;    
      uX[i]     -= 0.5*(lbModel.fTemp7[lbModel.G7_DV_M_P_P][i]-lbModel.fTemp8[lbModel.G8_DV_P_M_M][i]);
      uY[i]     += 0.5*(lbModel.fTemp7[lbModel.G7_DV_M_P_P][i]-lbModel.fTemp8[lbModel.G8_DV_P_M_M][i]);
      uZ[i]     += 0.5*(lbModel.fTemp7[lbModel.G7_DV_M_P_P][i]-lbModel.fTemp8[lbModel.G8_DV_P_M_M][i]);
      
      
      sum        = lbModel.fTemp7[lbModel.G7_DV_M_M_P][i]+lbModel.fTemp8[lbModel.G8_DV_P_P_M][i]; 
      rho[i]    += sum;
      point25sum = 0.25*sum;
      Pxx[i]    += point25sum; 
      Pyy[i]    += point25sum;
      Pzz[i]    += point25sum;
      Pxy[i]    += point25sum;
      Pyz[i]    -= point25sum;
      Pzx[i]    -= point25sum; 
      uX[i]     -= 0.5*(lbModel.fTemp7[lbModel.G7_DV_M_M_P][i]-lbModel.fTemp8[lbModel.G8_DV_P_P_M][i]);
      uY[i]     -= 0.5*(lbModel.fTemp7[lbModel.G7_DV_M_M_P][i]-lbModel.fTemp8[lbModel.G8_DV_P_P_M][i]);
      uZ[i]     += 0.5*(lbModel.fTemp7[lbModel.G7_DV_M_M_P][i]-lbModel.fTemp8[lbModel.G8_DV_P_P_M][i]);
      
      sum        = lbModel.fTemp7[lbModel.G7_DV_P_M_P][i]+lbModel.fTemp8[lbModel.G8_DV_M_P_M][i]; 
      rho[i]    += sum;
      point25sum = 0.25*sum;
      Pxx[i]    += point25sum; 
      Pyy[i]    += point25sum;
      Pzz[i]    += point25sum;
      Pxy[i]    -= point25sum;
      Pyz[i]    -= point25sum;
      Pzx[i]    += point25sum; 
      uX[i]     += 0.5*(lbModel.fTemp7[lbModel.G7_DV_P_M_P][i]-lbModel.fTemp8[lbModel.G8_DV_M_P_M ][i]);
      uY[i]     -= 0.5*(lbModel.fTemp7[lbModel.G7_DV_P_M_P][i]-lbModel.fTemp8[lbModel.G8_DV_M_P_M ][i]);
      uZ[i]     += 0.5*(lbModel.fTemp7[lbModel.G7_DV_P_M_P][i]-lbModel.fTemp8[lbModel.G8_DV_M_P_M ][i]);
    }
    
    // G9 and G10 
    for(int i=0;i< VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp9[lbModel.G9_DV_P1_P1_P1][i]+lbModel.fTemp10[lbModel.G10_DV_M1_M1_M1][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pzz[i]   += sum;
      Pxy[i]   += sum;
      Pyz[i]   += sum;
      Pzx[i]   += sum; 
      uX[i]    += (lbModel.fTemp9[lbModel.G9_DV_P1_P1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_M1_M1_M1][i]);
      uY[i]    += (lbModel.fTemp9[lbModel.G9_DV_P1_P1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_M1_M1_M1][i]);
      uZ[i]    += (lbModel.fTemp9[lbModel.G9_DV_P1_P1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_M1_M1_M1][i]);
      
      sum       = lbModel.fTemp9[lbModel.G9_DV_M1_P1_P1][i]+lbModel.fTemp10[lbModel.G10_DV_P1_M1_M1][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pzz[i]   += sum;
      Pxy[i]   -= sum;
      Pyz[i]   += sum;
      Pzx[i]   -= sum;   
      uX[i]    -= (lbModel.fTemp9[lbModel.G9_DV_M1_P1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_P1_M1_M1][i]);
      uY[i]    += (lbModel.fTemp9[lbModel.G9_DV_M1_P1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_P1_M1_M1][i]);
      uZ[i]    += (lbModel.fTemp9[lbModel.G9_DV_M1_P1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_P1_M1_M1][i]);
      
      
      sum       = lbModel.fTemp9[lbModel.G9_DV_M1_M1_P1][i]+lbModel.fTemp10[lbModel.G10_DV_P1_P1_M1][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pzz[i]   += sum;
      Pxy[i]   += sum;
      Pyz[i]   -= sum;
      Pzx[i]   -= sum; 
      uX[i]    -= ( lbModel.fTemp9[lbModel.G9_DV_M1_M1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_P1_P1_M1][i]);
      uY[i]    -= ( lbModel.fTemp9[lbModel.G9_DV_M1_M1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_P1_P1_M1][i]);
      uZ[i]    += ( lbModel.fTemp9[lbModel.G9_DV_M1_M1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_P1_P1_M1][i]);
      
      sum       = lbModel.fTemp9[lbModel.G9_DV_P1_M1_P1 ][i]+lbModel.fTemp10[lbModel.G10_DV_M1_P1_M1][i]; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pzz[i]   += sum;
      Pxy[i]   -= sum;
      Pyz[i]   -= sum;
      Pzx[i]   += sum; 
      uX[i]    += (lbModel.fTemp9[lbModel.G9_DV_P1_M1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_M1_P1_M1][i]);
      uY[i]    -= (lbModel.fTemp9[lbModel.G9_DV_P1_M1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_M1_P1_M1][i]);
      uZ[i]    += (lbModel.fTemp9[lbModel.G9_DV_P1_M1_P1][i]-lbModel.fTemp10[lbModel.G10_DV_M1_P1_M1][i]);
    }
    
    for(int i=0;i<VECT_LENGTH;i++)
    {    
      dataType1  oneByRho = 1.0/rho[i]; 
      dataType1  oneByThree = 1.0/3.0;
      uX[i]    *= oneByRho;
      uY[i]    *= oneByRho;
      uZ[i]    *= oneByRho;
    }   
  }
  
  
  template<typename dataType1>
  void getGrad11Moment(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta, dataType1 *Pxx, dataType1 *Pyy, dataType1 *Pzz, dataType1 *Pxy, dataType1 *Pyz, dataType1 *Pzx)
  {    
    
    
    dataType1 sum(0.0),point25sum(0.0);
    
    for(int i=0;i<VECT_LENGTH;i++)
    {
      rho[i] = lbModel.fTemp0[i][lbModel.CENTER_DV_ZERO_ZERO_ZERO]; 
    }
    
    // G1 and G2
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp1[i][lbModel.G1_DV_P2_ZERO_ZERO]+lbModel.fTemp2[i][lbModel.G2_DV_M2_ZERO_ZERO];
      rho[i]   += sum;
      theta[i]  = 4.0*sum;
      Pxx[i]    = 4.0*sum;
      uX[i]     = 2.0*(lbModel.fTemp1[i][lbModel.G1_DV_P2_ZERO_ZERO]-lbModel.fTemp2[i][lbModel.G2_DV_M2_ZERO_ZERO]);
      
      sum       = lbModel.fTemp1[i][lbModel.G1_DV_ZERO_P2_ZERO]+lbModel.fTemp2[i][lbModel.G2_DV_ZERO_M2_ZERO];
      rho[i]   += sum;
      theta[i] += 4.0*sum;
      Pyy[i]    = 4.0*sum;
      uY[i]     = 2.0*(lbModel.fTemp1[i][lbModel.G1_DV_ZERO_P2_ZERO]-lbModel.fTemp2[i][lbModel.G2_DV_ZERO_M2_ZERO]);
      
      sum       = lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P2]+lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M2];
      rho[i]   += sum;
      theta[i] += 4.0*sum;
      Pzz[i]    = 4.0*sum;
      uZ[i]     = 2.0*(lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P2]-lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M2]);
      
      sum       = lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P1]+lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M1];
      rho[i]   += sum;
      theta[i] += sum;
      Pzz[i]   += sum;
      uZ[i]    += lbModel.fTemp1[i][lbModel.G1_DV_ZERO_ZERO_P1]-lbModel.fTemp2[i][lbModel.G2_DV_ZERO_ZERO_M1];     
    }
    
    // G3 and G4   
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp3[i][lbModel.G3_DV_ZERO_P1_P1]+lbModel.fTemp4[i][lbModel.G4_DV_ZERO_M1_M1];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      Pyy[i]   += sum; 
      Pzz[i]   += sum; 
      Pyz[i]    = sum;             
      uY[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_ZERO_P1_P1]-lbModel.fTemp4[i][lbModel.G4_DV_ZERO_M1_M1]);
      uZ[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_ZERO_P1_P1]-lbModel.fTemp4[i][lbModel.G4_DV_ZERO_M1_M1]);
      
      sum       = lbModel.fTemp3[i][lbModel.G3_DV_ZERO_M1_P1 ]+lbModel.fTemp4[i][lbModel.G4_DV_ZERO_P1_M1];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      Pyy[i]   += sum; 
      Pzz[i]   += sum; 
      Pyz[i]   -= sum; 
      uY[i]    -= (lbModel.fTemp3[i][lbModel.G3_DV_ZERO_M1_P1]-lbModel.fTemp4[i][lbModel.G4_DV_ZERO_P1_M1]);
      uZ[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_ZERO_M1_P1]-lbModel.fTemp4[i][lbModel.G4_DV_ZERO_P1_M1]);
      
      sum       = lbModel.fTemp3[i][lbModel.G3_DV_P1_ZERO_P1]+lbModel.fTemp4[i][lbModel.G4_DV_M1_ZERO_M1];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      Pxx[i]   += sum; 
      Pzz[i]   += sum;
      Pzx[i]    = sum; 
      uX[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_P1_ZERO_P1]-lbModel.fTemp4[i][lbModel.G4_DV_M1_ZERO_M1]);
      uZ[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_P1_ZERO_P1]-lbModel.fTemp4[i][lbModel.G4_DV_M1_ZERO_M1]);
      
      sum       = lbModel.fTemp3[i][lbModel.G3_DV_M1_ZERO_P1]+lbModel.fTemp4[i][lbModel.G4_DV_P1_ZERO_M1];
      theta[i] += 2.0*sum; 
      rho[i]   += sum;
      Pxx[i]   += sum; 
      Pzz[i]   += sum;
      Pzx[i]   -= sum;             
      uX[i]    -= (lbModel.fTemp3[i][lbModel.G3_DV_M1_ZERO_P1]-lbModel.fTemp4[i][lbModel.G4_DV_P1_ZERO_M1]);
      uZ[i]    += (lbModel.fTemp3[i][lbModel.G3_DV_M1_ZERO_P1]-lbModel.fTemp4[i][lbModel.G4_DV_P1_ZERO_M1]);
    }
    
    // G5 and G6
    for(int i=0;i<VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp5[i][lbModel.G5_DV_P1_P1_ZERO]+lbModel.fTemp6[i][lbModel.G6_DV_M1_M1_ZERO];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pxy[i]    = sum; 
      uX[i]    += (lbModel.fTemp5[i][lbModel.G5_DV_P1_P1_ZERO]-lbModel.fTemp6[i][lbModel.G6_DV_M1_M1_ZERO]);
      uY[i]    += (lbModel.fTemp5[i][lbModel.G5_DV_P1_P1_ZERO]-lbModel.fTemp6[i][lbModel.G6_DV_M1_M1_ZERO]);
      
      sum       = lbModel.fTemp5[i][lbModel.G5_DV_M1_P1_ZERO]+lbModel.fTemp6[i][lbModel.G6_DV_P1_M1_ZERO];
      rho[i]   += sum;
      theta[i] += 2.0*sum; 
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pxy[i]   -= sum;  
      uX[i]    += (lbModel.fTemp6[i][lbModel.G6_DV_P1_M1_ZERO]-lbModel.fTemp5[i][lbModel.G5_DV_M1_P1_ZERO]);
      uY[i]    -= (lbModel.fTemp6[i][lbModel.G6_DV_P1_M1_ZERO]-lbModel.fTemp5[i][lbModel.G5_DV_M1_P1_ZERO]);
      
      sum      = lbModel.fTemp5[i][lbModel.G5_DV_ZERO_P1_ZERO]+lbModel.fTemp6[i][lbModel.G6_DV_ZERO_M1_ZERO];
      rho[i]   += sum;
      theta[i] += sum; 
      Pyy[i]   += sum;
      uY[i]    += (lbModel.fTemp5[i][lbModel.G5_DV_ZERO_P1_ZERO]-lbModel.fTemp6[i][lbModel.G6_DV_ZERO_M1_ZERO]);
      
      sum       = lbModel.fTemp5[i][lbModel.G5_DV_P1_ZERO_ZERO]+lbModel.fTemp6[i][lbModel.G6_DV_M1_ZERO_ZERO];
      rho[i]   += sum;
      theta[i] += sum; 
      Pxx[i]   += sum;
      uX[i]    += (lbModel.fTemp5[i][lbModel.G5_DV_P1_ZERO_ZERO]-lbModel.fTemp6[i][lbModel.G6_DV_M1_ZERO_ZERO]);
    }
    
    // G7 and G8
    const dataType1 threeByFour=3.0/4.0;
    for(int i=0;i< VECT_LENGTH;i++)
    {
      sum        = lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]+lbModel.fTemp8[i][lbModel.G8_DV_M_M_M];
      rho[i]    += sum;
      point25sum = 0.25*sum;
      theta[i]  += threeByFour*sum ; 
      Pxx[i]    += point25sum; 
      Pyy[i]    += point25sum;
      Pzz[i]    += point25sum;
      Pxy[i]    += point25sum;
      Pyz[i]    += point25sum;
      Pzx[i]    += point25sum;            
      uX[i]     += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_M_M]);
      uY[i]     += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_M_M]);
      uZ[i]     += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_M_M]);
      
      sum        = lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]+lbModel.fTemp8[i][lbModel.G8_DV_P_M_M];
      rho[i]    += sum;
      theta[i]  += threeByFour*sum ; 
      point25sum = 0.25*sum;
      Pxx[i]    += point25sum; 
      Pyy[i]    += point25sum;
      Pzz[i]    += point25sum;
      Pxy[i]    -= point25sum;
      Pyz[i]    += point25sum;
      Pzx[i]    -= point25sum;    
      uX[i]     -= 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_M_M]);
      uY[i]     += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_M_M]);
      uZ[i]     += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_P_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_M_M]);
      
      
      sum        = lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]+lbModel.fTemp8[i][lbModel.G8_DV_P_P_M];
      rho[i]    += sum;
      theta[i]  += threeByFour*sum ; 
      point25sum = 0.25*sum;
      Pxx[i]    += point25sum; 
      Pyy[i]    += point25sum;
      Pzz[i]    += point25sum;
      Pxy[i]    += point25sum;
      Pyz[i]    -= point25sum;
      Pzx[i]    -= point25sum; 
      uX[i]     -= 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_P_M]);
      uY[i]     -= 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_P_M]);
      uZ[i]     += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_M_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_P_P_M]);
      
      sum        = lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]+lbModel.fTemp8[i][lbModel.G8_DV_M_P_M];
      rho[i]    += sum;
      theta[i] += threeByFour*sum ; 
      point25sum = 0.25*sum;
      Pxx[i]    += point25sum; 
      Pyy[i]    += point25sum;
      Pzz[i]    += point25sum;
      Pxy[i]    -= point25sum;
      Pyz[i]    -= point25sum;
      Pzx[i]    += point25sum; 
      uX[i]     += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_P_M ]);
      uY[i]     -= 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_P_M ]);
      uZ[i]     += 0.5*(lbModel.fTemp7[i][lbModel.G7_DV_P_M_P]-lbModel.fTemp8[i][lbModel.G8_DV_M_P_M ]);
    }
    
    // G9 and G10 
    for(int i=0;i< VECT_LENGTH;i++)
    {
      sum       = lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]+lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1];
      rho[i]   += sum;
      theta[i] += 3.0*sum ; 
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pzz[i]   += sum;
      Pxy[i]   += sum;
      Pyz[i]   += sum;
      Pzx[i]   += sum; 
      uX[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1]);
      uY[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1]);
      uZ[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_M1_M1]);
      
      sum       = lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]+lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1];
      rho[i]   += sum;
      theta[i] += 3.0*sum ; 
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pzz[i]   += sum;
      Pxy[i]   -= sum;
      Pyz[i]   += sum;
      Pzx[i]   -= sum;   
      uX[i]    -= (lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1]);
      uY[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1]);
      uZ[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_M1_P1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_M1_M1]);
      
      
      sum       = lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]+lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1];
      rho[i]   += sum;
      theta[i] += 3.0*sum ; 
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pzz[i]   += sum;
      Pxy[i]   += sum;
      Pyz[i]   -= sum;
      Pzx[i]   -= sum; 
      uX[i]    -= ( lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1]);
      uY[i]    -= ( lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1]);
      uZ[i]    += ( lbModel.fTemp9[i][lbModel.G9_DV_M1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_P1_P1_M1]);
      
      sum       = lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1 ]+lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1];
      rho[i]   += sum;
      theta[i] += 3.0*sum ; 
      Pxx[i]   += sum; 
      Pyy[i]   += sum;
      Pzz[i]   += sum;
      Pxy[i]   -= sum;
      Pyz[i]   -= sum;
      Pzx[i]   += sum; 
      uX[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1]);
      uY[i]    -= (lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1]);
      uZ[i]    += (lbModel.fTemp9[i][lbModel.G9_DV_P1_M1_P1]-lbModel.fTemp10[i][lbModel.G10_DV_M1_P1_M1]);
    }
    dataType1  oneByThree = 1.0/3.0;
    for(int i=0;i<VECT_LENGTH;i++)
    {    
      dataType1  oneByRho = 1.0/rho[i];
      uX[i]    *= oneByRho;
      uY[i]    *= oneByRho;
      uZ[i]    *= oneByRho;
      theta[i] = oneByThree * (theta[i] - rho[i]*(uX[i]*uX[i] + uY[i]*uY[i] + uZ[i]*uZ[i])); 
      theta[i] *= oneByRho;  
    }   
  }
  
  template<typename dataType1>
  void getEnstrophyMoments(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH, dataType1 *rho, dataType1 *uX, dataType1 *uY, dataType1 *uZ, dataType1 *theta, dataType1 *Pxx, dataType1 *Pyy, dataType1 *Pzz, dataType1 *Pxy, dataType1 *Pyz, dataType1 *Pzx, dataType1 *Sxx, dataType1 *Syy, dataType1 *Szz, dataType1 *Sxy, dataType1 *Syz, dataType1 *Szx,dataType1 dt, dataType1 beta)
  {
    getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx);//Sxx,Syy,Szz,Sxy,Syz,Szx  
    dataType1 factor[VECT_LENGTH];
    for(int i=0;i<VECT_LENGTH;i++)
    {   
      factor[i] = beta/(dt*rho[i]*theta[i]); 
      Sxx[i] = (rho[i]*uX[i]*uX[i] + rho[i]*theta[i] - Pxx[i]) * factor[i];
      Syy[i] = (rho[i]*uY[i]*uY[i] + rho[i]*theta[i] - Pyy[i]) * factor[i];
      Szz[i] = (rho[i]*uZ[i]*uZ[i] + rho[i]*theta[i] - Pzz[i]) * factor[i];
      Sxy[i] = (rho[i]*uX[i]*uY[i] - Pxy[i]) * factor[i];
      Syz[i] = (rho[i]*uY[i]*uZ[i] - Pyz[i]) * factor[i]; 
      Szx[i] = (rho[i]*uZ[i]*uX[i] - Pzx[i]) * factor[i];      
    }  
  }
  
  

  
template <int N,int numblock, typename dataType1>
void printEnstrophy(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,dataType1 u_inlet,dataType1 dt, dataType1 beta,int step,dataType1 convectionTime,int size,int myRank,dataType1 &rhoSum,dataType1 &thetasum,dataType1 &kineticEnergy,dataType1 &internalEnergy,dataType1 &totalEnergy,dataType1 &enstrophySum,dataType1 &enstrophyMax)   
  {
    alignas(32) dataType1 rho[VECT_LENGTH];
    alignas(32) dataType1 uX[VECT_LENGTH];
    alignas(32) dataType1 uY[VECT_LENGTH];
    alignas(32) dataType1 uZ[VECT_LENGTH];
    alignas(32) dataType1 theta[VECT_LENGTH];
    alignas(32) dataType1 Pxx[VECT_LENGTH];
    alignas(32) dataType1 Pyy[VECT_LENGTH];
    alignas(32) dataType1 Pzz[VECT_LENGTH];
    alignas(32) dataType1 Pxy[VECT_LENGTH];
    alignas(32) dataType1 Pyz[VECT_LENGTH];
    alignas(32) dataType1 Pzx[VECT_LENGTH];
    alignas(32) dataType1 Sxx[VECT_LENGTH];
    alignas(32) dataType1 Syy[VECT_LENGTH];
    alignas(32) dataType1 Szz[VECT_LENGTH];
    alignas(32) dataType1 Sxy[VECT_LENGTH];
    alignas(32) dataType1 Syz[VECT_LENGTH];
    alignas(32) dataType1 Szx[VECT_LENGTH];

    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
      for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
        for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1=i1+4)
        {
          copyFromNode(lbModel,myGrid,VECT_LENGTH,i1,i2,i3);
          getEnstrophyMoments(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx,Sxx,Syy,Szz,Sxy,Syz,Szx,dt,beta);
          for(int i=0;i<VECT_LENGTH;i++)
          {
            rhoSum           += rho[i];
            thetasum         += theta[i];                     
            internalEnergy   += 1.5*rho[i]*theta[i];
            kineticEnergy    += 0.5*rho[i]*(uX[i]*uX[i] + uY[i]*uY[i] + uZ[i]*uZ[i]);
            enstrophySum     += ( Sxx[i]*Sxx[i] + Syy[i]*Syy[i] + Szz[i]*Szz[i] + 2.0*(Sxy[i]*Sxy[i] + Syz[i]*Syz[i] + Szx[i]*Szx[i]) ); 
          }
        }
        
        
        for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
          for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1=i1+4)
            {
              copyFromCell(lbModel,myGrid,VECT_LENGTH,i1,i2,i3);
              getEnstrophyMoments(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx,Sxx,Syy,Szz,Sxy,Syz,Szx,dt,beta);
              for(int i=0;i<VECT_LENGTH;i++)
              {
                rhoSum           += rho[i];
                thetasum         += theta[i];                     
                internalEnergy   += 1.5*rho[i]*theta[i];
                kineticEnergy    += 0.5*rho[i]*(uX[i]*uX[i] + uY[i]*uY[i] + uZ[i]*uZ[i]);
                enstrophySum     += ( Sxx[i]*Sxx[i] + Syy[i]*Syy[i] + Szz[i]*Szz[i] + 2.0*(Sxy[i]*Sxy[i] + Syz[i]*Syz[i] + Szx[i]*Szx[i]) ); 
              }
            }
            dataType1 oneByDen      = 1.0/(2.0*myGrid.actualGridSize);  // that two is Node and cell        
            dataType1 oneByU_inlet2 = 1.0/(u_inlet*u_inlet);   
            kineticEnergy           = kineticEnergy  * oneByDen * oneByU_inlet2; 
            internalEnergy          = internalEnergy * oneByDen * oneByU_inlet2;  
            totalEnergy             = internalEnergy + kineticEnergy;  
            rhoSum                  = rhoSum*oneByDen; 
            thetasum                = thetasum*oneByDen;
            enstrophySum            = enstrophySum*oneByDen*oneByU_inlet2;
  }
  
  template <typename dataType1>
  inline void printFvalues(lbmRD3Q41<dataType1> &lbModel,int VECT_LENGTH,int index)   
  {
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 1 : "<< lbModel.fTemp1[index][i] <<"   ";
    std::cout<<std::endl;
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 2 : "<< lbModel.fTemp2[index][i] <<"   ";
    std::cout<<std::endl;
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 3 : "<< lbModel.fTemp3[index][i] <<"   ";
    std::cout<<std::endl;
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 4 : "<< lbModel.fTemp4[index][i] <<"   ";
    std::cout<<std::endl;        
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 5 : "<< lbModel.fTemp5[index][i] <<"   ";
    std::cout<<std::endl;
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 6 : "<< lbModel.fTemp6[index][i] <<"   ";
    std::cout<<std::endl;
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 7 : "<< lbModel.fTemp7[index][i] <<"   ";
    std::cout<<std::endl;        
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 8 : "<< lbModel.fTemp8[index][i] <<"   ";
    std::cout<<std::endl;
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 9 : "<< lbModel.fTemp9[index][i] <<"   ";
    std::cout<<std::endl;
    
    for(int i=0;i<VECT_LENGTH;i++)
      std::cout<<"Group 10 : "<< lbModel.fTemp10[index][i] <<"   ";
    std::cout<<std::endl;
    
  }
  
  
  template <int N,int numblock, typename dataType1>
  inline void getForce(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int SOLID,dataType1 *forceNode,dataType1 *forceCell)
  {
    forceNode[0] = forceCell[0] = 0.0;        
    forceNode[1] = forceCell[1] = 0.0;        
    forceNode[2] = forceCell[2] = 0.0;        
    
    
    for(int k=myGrid.nB3; k<=myGrid.nE3;k++)
      for(int j=myGrid.nB2; j<=myGrid.nE2;j++)                                                                                                                        
        for(int i=myGrid.nB1; i<=myGrid.nE1;i++)                                                                                                                       
        {                                                                                                                                                              
          if(marker(i,j,k,0,0,0) == SOLID)                                                                                                                             
          {    
            
            forceNode[0]  +=  2.0*(  myGrid(i,j,k,lbModel.G1 ,myGrid.node[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)                                                                                
              - myGrid(i,j,k,lbModel.G2 ,myGrid.node[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO))
              + myGrid(i,j,k,lbModel.G3 ,myGrid.node[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)
              - myGrid(i,j,k,lbModel.G3 ,myGrid.node[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)
              - myGrid(i,j,k,lbModel.G4 ,myGrid.node[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)
              + myGrid(i,j,k,lbModel.G4 ,myGrid.node[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)
              + myGrid(i,j,k,lbModel.G5 ,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO)
              - myGrid(i,j,k,lbModel.G5 ,myGrid.node[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO)
              + myGrid(i,j,k,lbModel.G5 ,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)
              - myGrid(i,j,k,lbModel.G6 ,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO)
              + myGrid(i,j,k,lbModel.G6 ,myGrid.node[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO)
              - myGrid(i,j,k,lbModel.G6 ,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)
              +0.5*(   myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P)
              - myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P)                         
              - myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P)                         
              + myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P)
              - myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M)
              + myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M)
              + myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M)
              - myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M) )
              + myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_P1_P1)
              - myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_P1_P1)                         
              - myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_M1_P1)                         
              + myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_M1_P1)
              - myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1)
              + myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_M1_M1)
              + myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_P1_M1)
              - myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_P1_M1) ;                         
              
              
              forceNode[1]  +=  2.0*(  myGrid(i,j,k,lbModel.G1 ,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)                                                                                
                - myGrid(i,j,k,lbModel.G2 ,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO))
                + myGrid(i,j,k,lbModel.G3 ,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)
                - myGrid(i,j,k,lbModel.G3 ,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)
                - myGrid(i,j,k,lbModel.G4 ,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)
                + myGrid(i,j,k,lbModel.G4 ,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)
                + myGrid(i,j,k,lbModel.G5 ,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO)
                + myGrid(i,j,k,lbModel.G5 ,myGrid.node[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO)
                + myGrid(i,j,k,lbModel.G5 ,myGrid.node[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)
                - myGrid(i,j,k,lbModel.G6 ,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO)
                - myGrid(i,j,k,lbModel.G6 ,myGrid.node[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO)
                - myGrid(i,j,k,lbModel.G6 ,myGrid.node[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)
                +0.5*(   myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P)
                + myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P)                         
                - myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P)                         
                - myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P)
                - myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M)
                - myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M)
                + myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M)
                + myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M) )
                + myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_P1_P1)
                + myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_P1_P1)                         
                - myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_M1_P1)                         
                - myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_M1_P1)
                - myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1)
                - myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_M1_M1)
                + myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_P1_M1)
                + myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_P1_M1) ;                         
                
                
                forceNode[2]  +=  2.0*(  myGrid(i,j,k,lbModel.G1 ,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)                                                                                
                  - myGrid(i,j,k,lbModel.G2 ,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2))
                  + myGrid(i,j,k,lbModel.G1 ,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)                                                                                
                  - myGrid(i,j,k,lbModel.G2 ,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)
                  + myGrid(i,j,k,lbModel.G3 ,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)
                  + myGrid(i,j,k,lbModel.G3 ,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)
                  + myGrid(i,j,k,lbModel.G3 ,myGrid.node[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)
                  + myGrid(i,j,k,lbModel.G3 ,myGrid.node[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)
                  - myGrid(i,j,k,lbModel.G4 ,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)
                  - myGrid(i,j,k,lbModel.G4 ,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)
                  - myGrid(i,j,k,lbModel.G4 ,myGrid.node[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)
                  - myGrid(i,j,k,lbModel.G4 ,myGrid.node[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)
                  +0.5*(   myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P)
                  + myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P)                         
                  + myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P)                         
                  + myGrid(i,j,k,lbModel.G7 ,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P)
                  - myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M)
                  - myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M)
                  - myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M)
                  - myGrid(i,j,k,lbModel.G8 ,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M) )
                  + myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_P1_P1)
                  + myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_P1_P1)                         
                  + myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_M1_P1)                         
                  + myGrid(i,j,k,lbModel.G9 ,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_M1_P1)
                  - myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1)
                  - myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_M1_M1)
                  - myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_P1_M1)
                  - myGrid(i,j,k,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_P1_M1) ;                          
          }
          if(marker(i,j,k,0,1,0) == SOLID)                                                                                                                             
          {    
            
            forceCell[0]  +=  2.0*(  myGrid(i,j,k,lbModel.G1 ,myGrid.cell[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)                                                                                
              - myGrid(i,j,k,lbModel.G2 ,myGrid.cell[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO))
              + myGrid(i,j,k,lbModel.G3 ,myGrid.cell[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)
              - myGrid(i,j,k,lbModel.G3 ,myGrid.cell[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)
              - myGrid(i,j,k,lbModel.G4 ,myGrid.cell[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)
              + myGrid(i,j,k,lbModel.G4 ,myGrid.cell[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)
              + myGrid(i,j,k,lbModel.G5 ,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO)
              - myGrid(i,j,k,lbModel.G5 ,myGrid.cell[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO)
              + myGrid(i,j,k,lbModel.G5 ,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)
              - myGrid(i,j,k,lbModel.G6 ,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO)
              + myGrid(i,j,k,lbModel.G6 ,myGrid.cell[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO)
              - myGrid(i,j,k,lbModel.G6 ,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)
              +0.5*(   myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P)
              - myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P)                         
              - myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P)                         
              + myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P)
              - myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M)
              + myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M)
              + myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M)
              - myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M) )
              + myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_P1_P1)
              - myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_P1_P1)                         
              - myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_M1_P1)                         
              + myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_M1_P1)
              - myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1)
              + myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_M1_M1)
              + myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_P1_M1)
              - myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_P1_M1) ;                         
              
              
              forceCell[1]  +=  2.0*(  myGrid(i,j,k,lbModel.G1 ,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)                                                                                
                - myGrid(i,j,k,lbModel.G2 ,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO))
                + myGrid(i,j,k,lbModel.G3 ,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)
                - myGrid(i,j,k,lbModel.G3 ,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)
                - myGrid(i,j,k,lbModel.G4 ,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)
                + myGrid(i,j,k,lbModel.G4 ,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)
                + myGrid(i,j,k,lbModel.G5 ,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO)
                + myGrid(i,j,k,lbModel.G5 ,myGrid.cell[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO)
                + myGrid(i,j,k,lbModel.G5 ,myGrid.cell[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)
                - myGrid(i,j,k,lbModel.G6 ,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO)
                - myGrid(i,j,k,lbModel.G6 ,myGrid.cell[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO)
                - myGrid(i,j,k,lbModel.G6 ,myGrid.cell[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)
                +0.5*(   myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P)
                + myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P)                         
                - myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P)                         
                - myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P)
                - myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M)
                - myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M)
                + myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M)
                + myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M) )
                + myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_P1_P1)
                + myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_P1_P1)                         
                - myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_M1_P1)                         
                - myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_M1_P1)
                - myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1)
                - myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_M1_M1)
                + myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_P1_M1)
                + myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_P1_M1) ;                         
                
                
                forceCell[2]  +=  2.0*(  myGrid(i,j,k,lbModel.G1 ,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)                                                                                
                  - myGrid(i,j,k,lbModel.G2 ,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2))
                  + myGrid(i,j,k,lbModel.G1 ,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)                                                                                
                  - myGrid(i,j,k,lbModel.G2 ,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)
                  + myGrid(i,j,k,lbModel.G3 ,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)
                  + myGrid(i,j,k,lbModel.G3 ,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)
                  + myGrid(i,j,k,lbModel.G3 ,myGrid.cell[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)
                  + myGrid(i,j,k,lbModel.G3 ,myGrid.cell[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)
                  - myGrid(i,j,k,lbModel.G4 ,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)
                  - myGrid(i,j,k,lbModel.G4 ,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)
                  - myGrid(i,j,k,lbModel.G4 ,myGrid.cell[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)
                  - myGrid(i,j,k,lbModel.G4 ,myGrid.cell[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)
                  +0.5*(   myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P)
                  + myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P)                         
                  + myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P)                         
                  + myGrid(i,j,k,lbModel.G7 ,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P)
                  - myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M)
                  - myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M)
                  - myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M)
                  - myGrid(i,j,k,lbModel.G8 ,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M) )
                  + myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_P1_P1)
                  + myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_P1_P1)                         
                  + myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_M1_P1)                         
                  + myGrid(i,j,k,lbModel.G9 ,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_M1_P1)
                  - myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1)
                  - myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_M1_M1)
                  - myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_P1_M1)
                  - myGrid(i,j,k,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_P1_M1) ;                   
          }                                                                                                                                                              
        }   
        
  }                                                                                                                                                              
  

  template <int N,int numblock, typename dataType1>
  inline void globalMassTotalFluid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step, std::ofstream &file,int size,int myRank)
  {
    dataType1 nodeMass(0.0),cellMass(0.0);
    int nodeCount(0),cellCount(0);
    
    int nodeCountGlobal(0.0);
    int cellCountGlobal(0.0);
    dataType1 nodeMassGlobal(0.0); 
    dataType1 cellMassGlobal(0.0); 
    
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
      for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
        for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
        {
          if(marker(i1,i2,i3,0,0,0) == FLUID)
          { 
            nodeMass += (  myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO)
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)        
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M)             
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_P1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_P1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_M1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_M1_P1)          
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_P1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_M1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_P1_M1));  
            
            nodeCount++;
          }
        }
        for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
          for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {                 
              if(marker(i1,i2,i3,0,1,0) == FLUID)
              { 
                cellMass += (    myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) 
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)        
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M)             
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_P1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_P1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_M1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_M1_P1)          
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_P1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_M1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_P1_M1) );   
                cellCount++;
                
              }
            }
            
            //             nodeMass = nodeMass;
            //             cellMass = cellMass;
            
            MPI_Reduce(&nodeCount,&nodeCountGlobal, 1, MPI_INT   , MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&cellCount,&cellCountGlobal, 1, MPI_INT   , MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&nodeMass ,&nodeMassGlobal, 1 , MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&cellMass ,&cellMassGlobal, 1 , MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
            //             int density = 1;
            if(myRank == 0)
            {
              file<< std::fixed<<std::setw(14)<<step<<"   "<<std::setw(26)<<(nodeMassGlobal/*/(nodeCountGlobal)*/)<<"  "<<std::setw(26)<<(cellMassGlobal/*/(cellCountGlobal)*/)<<"    "<<std::setw(16)<<(nodeMassGlobal+cellMassGlobal)<<"      "<<std::setw(16)<<(nodeMassGlobal+cellMassGlobal)/((cellCountGlobal+nodeCountGlobal))<<"      "<<std::setw(16)<<nodeCountGlobal<<"        "<<cellCountGlobal<<std::endl;//<<density*(cellCountGlobal+nodeCountGlobal)<<std::endl;
            }
  }
  
  template <int N,int numblock, typename dataType1>
  inline void globalMassTotalSolid(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step, std::ofstream &file,int size,int myRank)
  {
    dataType1 nodeMass(0.0),cellMass(0.0);
    int nodeCount(0),cellCount(0);
    
    int nodeCountGlobal(0.0);
    int cellCountGlobal(0.0);
    dataType1 nodeMassGlobal(0.0); 
    dataType1 cellMassGlobal(0.0); 
    
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
      for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
        for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
        {
          if(marker(i1,i2,i3,0,0,0) == SOLID)
          { 
            nodeMass += (  myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO)
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)        
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M)             
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_P1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_P1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_M1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_M1_P1)          
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_P1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_M1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_P1_M1));  
            
            nodeCount++;
          }
        }
        for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
          for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {                 
              if(marker(i1,i2,i3,0,1,0) == SOLID)
              { 
                cellMass += (    myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) 
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)        
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M)             
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_P1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_P1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_M1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_M1_P1)          
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_P1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_M1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_P1_M1));   
                cellCount++;
                
              }
            }
            
            //             nodeMass = nodeMass;
            //             cellMass = cellMass;
            
            MPI_Reduce(&nodeCount,&nodeCountGlobal, 1, MPI_INT   , MPI_SUM,0, MPI_COMM_WORLD);
            MPI_Reduce(&cellCount,&cellCountGlobal, 1, MPI_INT   , MPI_SUM,0, MPI_COMM_WORLD);
            MPI_Reduce(&nodeMass ,&nodeMassGlobal , 1, MPI_DOUBLE, MPI_SUM,0, MPI_COMM_WORLD);
            MPI_Reduce(&cellMass ,&cellMassGlobal , 1, MPI_DOUBLE, MPI_SUM,0, MPI_COMM_WORLD);
            int density = 1;
            if(myRank == 0)
            {
              file<< std::fixed<<std::setw(4)<<step<<"   "<<std::setw(16)<<(nodeMassGlobal/*/(nodeCountGlobal)*/)<<std::setw(16)<<(cellMassGlobal/*/(cellCountGlobal)*/)<<std::setw(16)<<(nodeMassGlobal+cellMassGlobal)/((cellCountGlobal+nodeCountGlobal))<<std::setw(16)<<nodeCountGlobal<<"        "<<cellCountGlobal<<std::endl;//<<density*(cellCountGlobal+nodeCountGlobal)<<std::endl;
            }
  }
  
  template <int N,int numblock, typename dataType1>
  inline void globalMassInternal(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step, std::ofstream &file,int size,int myRank, int *coord)
  {
    dataType1 nodeMass(0.0),cellMass(0.0);
    int nodeCount(0),cellCount(0);
    int nodeCount1(0);
    
    int nodeCountGlobal(0.0);
    int cellCountGlobal(0.0);
    dataType1 nodeMassGlobal(0.0); 
    dataType1 cellMassGlobal(0.0); 
    
    int XWALL1 = 30;
    int XWALL2 = 80;
    int YWALL1 = 30;
    int YWALL2 = 80;
    int ZWALL1 = 30;
    int ZWALL2 = 80;
    
    
    
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
      for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
        for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
        {
          
          int iGlobal = (int) i1 + (int)(marker.m1) * coord[0] ; 
          int jGlobal = (int) i2 + (int)(marker.m2) * coord[1] ; 
          int kGlobal = (int) i3 + (int)(marker.m3) * coord[2] ; 
          
          if( ( (iGlobal>=XWALL1 && iGlobal<=XWALL2) && (jGlobal>=YWALL1 && jGlobal<=YWALL2) && (kGlobal>=ZWALL1 && kGlobal<=ZWALL2) ) && (marker(i1,i2,i3,0,0,0) == FLUID)  ) 
          { 
            nodeMass += (  myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO)
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)        
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M)             
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_P1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_P1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_M1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_M1_P1)          
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_P1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_M1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_P1_M1));  
            nodeCount++;
            
          }
        }
        for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
          for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {   
              
              
              int iGlobal = (int) i1 + (int)(marker.m1) * coord[0] ; 
              int jGlobal = (int) i2 + (int)(marker.m2) * coord[1] ; 
              int kGlobal = (int) i3 + (int)(marker.m3) * coord[2] ; 
              
              if( ( (jGlobal>=YWALL1 && jGlobal<YWALL2) && (kGlobal>=ZWALL1 && kGlobal<ZWALL2) && (iGlobal >= XWALL1 && iGlobal < XWALL2) ) && (marker(i1,i2,i3,0,1,0) == FLUID)  ) 
              { 
                cellMass += (    myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) 
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)        
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M)             
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_P1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_P1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_M1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_M1_P1)          
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_P1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_M1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_P1_M1));   
                cellCount++;
                
              }
            }
            
            //             nodeMass = nodeMass/nodeCount;
            //             cellMass = cellMass/cellCount;
            
            MPI_Reduce(&nodeCount,&nodeCountGlobal, 1, MPI_INT   , MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&cellCount,&cellCountGlobal, 1, MPI_INT   , MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&nodeMass ,&nodeMassGlobal, 1,  MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&cellMass ,&cellMassGlobal, 1,  MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
            
            if(myRank == 0)
            {
              file<< std::fixed<<std::setw(4)<<step<<"   "<<std::setw(16)<<(nodeMassGlobal/(nodeCountGlobal))<<std::setw(16)<<(cellMassGlobal/(cellCountGlobal))<<std::setw(16)<<(nodeMassGlobal+cellMassGlobal)/((cellCountGlobal+nodeCountGlobal))<<std::setw(16)<<nodeCountGlobal<<"        "<<cellCountGlobal<<std::endl;//<<density*(cellCountGlobal+nodeCountGlobal)<<std::endl;
            }
  }
  
  
  template <int N,int numblock, typename dataType1>
  inline void globalMassExternal(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,int SOLID,int FLUID,int step, std::ofstream &file,int size,int myRank, int *coord)
  {
    dataType1 nodeMass(0.0),cellMass(0.0);
    int nodeCount(0),cellCount(0);
    int nodeCount1(0);
    
    int nodeCountGlobal(0.0);
    int cellCountGlobal(0.0);
    dataType1 nodeMassGlobal(0.0); 
    dataType1 cellMassGlobal(0.0); 
    
    int XWALL1 = 30;
    int XWALL2 = 80;
    int YWALL1 = 30;
    int YWALL2 = 80;
    int ZWALL1 = 30;
    int ZWALL2 = 80;
    
    
    
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
      for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
        for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
        {
          
          int iGlobal = (int) i1 + (int)(marker.m1) * coord[0] ; 
          int jGlobal = (int) i2 + (int)(marker.m2) * coord[1] ; 
          int kGlobal = (int) i3 + (int)(marker.m3) * coord[2] ; 
          
          if( ( (iGlobal<=XWALL1 || iGlobal>=XWALL2) && (jGlobal<=YWALL1 || jGlobal>=YWALL2) && (kGlobal<=ZWALL1 || kGlobal>=ZWALL2) ) && (marker(i1,i2,i3,0,0,0) == FLUID)  ) 
          { 
            nodeMass += (  myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO)
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)        
            + myGrid(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)        
            + myGrid(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)        
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO  )      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)      
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_P_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_P_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_M_M_P)             
            + myGrid(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],lbModel.G7_DV_P_M_P)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_M_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_M_P_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_M_M)             
            + myGrid(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],lbModel.G8_DV_P_P_M)             
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_P1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_P1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_M1_M1_P1)          
            + myGrid(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],lbModel.G9_DV_P1_M1_P1)          
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_M1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_M1_P1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_M1_M1)       
            + myGrid(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],lbModel.G10_DV_P1_P1_M1));  
            nodeCount++;
            
          }
        }
        for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
          for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {   
              
              int iGlobal = (int) i1 + (int)(marker.m1) * coord[0] ; 
              int jGlobal = (int) i2 + (int)(marker.m2) * coord[1] ; 
              int kGlobal = (int) i3 + (int)(marker.m3) * coord[2] ; 
              
              if( ( (jGlobal<=YWALL1-1 || jGlobal>=YWALL2) && (kGlobal<=ZWALL1-1 || kGlobal>=ZWALL2) && (iGlobal<=XWALL1-1 || iGlobal>=XWALL2) ) && (marker(i1,i2,i3,0,1,0) == FLUID)  ) 
              { 
                cellMass += (    myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) 
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P1)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_ZERO_P2)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_P2_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M1)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_ZERO_M2)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_M2_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_P1_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_ZERO_M1_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_P1_ZERO_P1)        
                + myGrid(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],lbModel.G3_DV_M1_ZERO_P1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_M1_ZERO_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_P1_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_ZERO_M1_M1)        
                + myGrid(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],lbModel.G4_DV_P1_ZERO_M1)        
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_P1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_M1_P1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_ZERO_P1_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],lbModel.G5_DV_P1_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_M1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_P1_M1_ZERO  )      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_ZERO_M1_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],lbModel.G6_DV_M1_ZERO_ZERO)      
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_P_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_P_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_M_M_P)             
                + myGrid(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],lbModel.G7_DV_P_M_P)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_M_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_M_P_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_M_M)             
                + myGrid(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],lbModel.G8_DV_P_P_M)             
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_P1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_P1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_M1_M1_P1)          
                + myGrid(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],lbModel.G9_DV_P1_M1_P1)          
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_M1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_M1_P1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_M1_M1)       
                + myGrid(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],lbModel.G10_DV_P1_P1_M1));   
                cellCount++;
                
              }
            }
            
            //             nodeMass = nodeMass/nodeCount;
            //             cellMass = cellMass/cellCount;
            
            MPI_Reduce(&nodeCount,&nodeCountGlobal, 1, MPI_INT   , MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&cellCount,&cellCountGlobal, 1, MPI_INT   , MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&nodeMass ,&nodeMassGlobal , 1, MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
            MPI_Reduce(&cellMass ,&cellMassGlobal , 1, MPI_DOUBLE, MPI_SUM,0,MPI_COMM_WORLD);
            
            if(myRank == 0)
            {
              file<< std::fixed<<std::setw(4)<<step<<"   "<<std::setw(16)<<(nodeMassGlobal/(nodeCountGlobal))<<std::setw(16)<<(cellMassGlobal/(cellCountGlobal))<<std::setw(16)<<(nodeMassGlobal+cellMassGlobal)/((cellCountGlobal+nodeCountGlobal))<<std::setw(16)<<nodeCountGlobal<<"        "<<cellCountGlobal<<std::endl;//<<density*(cellCountGlobal+nodeCountGlobal)<<std::endl;
            }
  }
  
  
  template <int N,int numblock, typename dataType1> 
  inline void printGridZplane(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid, int *coord,int n1,int n2,int n3,int ZPlaneValue)
  {
//     for(int k=myGrid.nB3; k<=myGrid.nE3;k++)
//     {
      for(int j=myGrid.ndB2 ;j<=myGrid.ndE2;j++)
      {
        for(int i=myGrid.ndB1; i<=myGrid.ndE1;i++)
        {
//           copyFromNode(lbModel,compGrid,lbModel.fTemp,i,j,k);
          copyFromNodeSinglePoint(lbModel,myGrid,i,j,ZPlaneValue,0);
          std::cout << "(" << i+coord[0]*(myGrid.m1) << "," << j+coord[1]*(myGrid.m2) << "," << ZPlaneValue << ") " <<"("<< lbModel.fTemp1[0][lbModel.G1_DV_P2_ZERO_ZERO] << ", " << lbModel.fTemp2[0][lbModel.G2_DV_M2_ZERO_ZERO] <<")"<< '\t';
        }
        std::cout<<std::endl;
      }
      std::cout<<std::endl;
    }
//   }
  
    template <int N,int numblock, typename dataType1>
    inline void copyFromCellToArray(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3)
    {        
       grad[lbModel.CENTER_DV_ZERO_ZERO_ZERO] = myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
        
        int index = myGrid.getIndex(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],  0);   
        for(int dv=0;dv<4;dv++)
           grad[1+dv] = myGrid.value(index+dv);
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],  0);   
        for(int dv=0;dv<4;dv++)
           grad[5+dv] =  myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],  0);   
        for(int dv=0;dv<4;dv++)
           grad[9+dv] = myGrid.value(index+dv)  ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],  0);   
        for(int dv=0;dv<4;dv++)
           grad[13+dv] =  myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],  0);   
        for(int dv=0;dv<4;dv++)
          grad[17+dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],  0);   
        for(int dv=0;dv<4;dv++)
           grad[21+dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],  0);   
        for(int dv=0;dv<4;dv++)
           grad[25+dv] = myGrid.value(index+dv)   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],  0);   
        for(int dv=0;dv<4;dv++)
          grad[29+dv] =  myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],  0);   
        for(int dv=0;dv<4;dv++)
          grad[33+dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],  0);   
        for(int dv=0;dv<4;dv++)
           grad[37+dv] = myGrid.value(index+dv);        
    }
     
    template <int N,int numblock, typename dataType1>
    inline void copyFromNodeToArray(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3)
    {        
       grad[lbModel.CENTER_DV_ZERO_ZERO_ZERO] = myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
        
        int index = myGrid.getIndex(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],  0);   
        for(int dv=0;dv<4;dv++)
           grad[1+dv] = myGrid.value(index+dv);
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],  0);   
        for(int dv=0;dv<4;dv++)
           grad[5+dv] =  myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],  0);   
        for(int dv=0;dv<4;dv++)
           grad[9+dv] = myGrid.value(index+dv)  ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],  0);   
        for(int dv=0;dv<4;dv++)
           grad[13+dv] =  myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],  0);   
        for(int dv=0;dv<4;dv++)
          grad[17+dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],  0);   
        for(int dv=0;dv<4;dv++)
           grad[21+dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],  0);   
        for(int dv=0;dv<4;dv++)
           grad[25+dv] = myGrid.value(index+dv)   ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],  0);   
        for(int dv=0;dv<4;dv++)
          grad[29+dv] =  myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],  0);   
        for(int dv=0;dv<4;dv++)
          grad[33+dv] = myGrid.value(index+dv) ;
        
        index = myGrid.getIndex(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],  0);   
        for(int dv=0;dv<4;dv++)
           grad[37+dv] = myGrid.value(index+dv);        
    }
        
    template<typename dataType1>
    void getFEqSinglePointIntoArray(lbmRD3Q41<dataType1> &lbModel , dataType1 rho, dataType1 uX, dataType1 uY, dataType1 uZ, dataType1 theta,dataType1*  array)
    {
        dataType1 delThetaBy2;  
        dataType1 delSqTheta0p125;
        dataType1 twoMinusU2,order1,order2,f0V,f0V1,uDotC,uDotCSq;
        dataType1 oneByTheta;

            delThetaBy2 = 0.5*(theta - lbModel.theta0)*lbModel.oneByTheta0;
            delSqTheta0p125 =  0.5* delThetaBy2 *delThetaBy2;   
        
            oneByTheta  = 1.0/(theta);
            uX         *= oneByTheta;
            uY         *= oneByTheta;
            uZ         *= oneByTheta;
            rho        *= 0.5;
        

            twoMinusU2 = 2.0-(uX*uX + uY*uY + uZ*uZ)*theta;
        
            
            // CENTER
            order1       =  delThetaBy2      *lbModel.yMinus3_CENTER;     
            order2       =  delSqTheta0p125  *lbModel.yTenMinusYSqrPlus15_CENTER;      
            f0V          =  rho*lbModel.wt[lbModel.DV_ZERO_ZERO_ZERO]*(1.0 + order1+ order2); 
            array[lbModel.DV_ZERO_ZERO_ZERO]=  f0V*twoMinusU2;    
            
            // G1 and G2
            // ZZP1 and ZZM1
            order1       =  delThetaBy2     *lbModel.yMinus3_SC1;        
            order2       =  delSqTheta0p125 *lbModel.yTenMinusYSqrPlus15_SC1;         
            f0V          =  rho*lbModel.wt[lbModel.DV_ZERO_ZERO_P1]*(1.0 + order1+ order2);        
            uDotC        =  uZ;
            array[lbModel.DV_ZERO_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
            array[lbModel.DV_ZERO_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
            
            order1       =  delThetaBy2     *lbModel.yMinus3_SC2;        
            order2       =  delSqTheta0p125 *lbModel.yTenMinusYSqrPlus15_SC2;         
            f0V          =  rho*lbModel.wt[lbModel.DV_ZERO_ZERO_P2]*(1.0 + order1+ order2);   
            // ZZP2 and ZZM2
            uDotC        =  2.0*uZ;
            array[lbModel.DV_ZERO_ZERO_P2] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
            array[lbModel.DV_ZERO_ZERO_M2] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC)); 
            // ZP2Z and ZM2Z
            uDotC        =  2.0*uY;
            array[lbModel.DV_ZERO_P2_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
            array[lbModel.DV_ZERO_M2_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));         
            // P2ZZ and M2ZZ
            uDotC        =  2.0*uX;
            array[lbModel.DV_P2_ZERO_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC)); 
            array[lbModel.DV_M2_ZERO_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));   


      
            // G3 and G4
            order1    =  delThetaBy2    *lbModel.yMinus3_FCC;        
            order2    =  delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_FCC;         
            f0V       =  rho*lbModel.wt[lbModel.DV_ZERO_P1_P1]*(1.0 + order1+ order2);        
            //ZPP and ZMM         
            uDotC     =  (uY + uZ);        
            array[lbModel.DV_ZERO_P1_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
            array[lbModel.DV_ZERO_M1_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
            //ZMP and ZPM                                                                                            
            uDotC     =  (uZ - uY);                                                                       
            array[lbModel.DV_ZERO_M1_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
            array[lbModel.DV_ZERO_P1_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
            //PZP and MZM                                                                                            
            uDotC     =  (uX + uZ);                                                                       
            array[lbModel.DV_P1_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));        
            array[lbModel.DV_M1_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
            //MZP and PZM                                                                                            
            uDotC     =  (uZ - uX);                                                                   
            array[lbModel.DV_M1_ZERO_P1] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));    
            array[lbModel.DV_P1_ZERO_M1] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
            
      
            order1    =  delThetaBy2    *lbModel.yMinus3_FCC;
            order2    =  delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_FCC; 
            f0V       =  rho*lbModel.wt[lbModel.DV_P1_P1_ZERO]*(1.0 + order1+ order2);
            //PPZ and MMZ
            uDotC     =  uX + uY;
           array[lbModel.DV_P1_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
           array[lbModel.DV_M1_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
            //MPZ and PMZ                                                                               
            uDotC     =  (uY - uX);                                                             
            array[lbModel.DV_M1_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
            array[lbModel.DV_P1_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
            //ZPZ and ZMZ
            order1    =  delThetaBy2    *lbModel.yMinus3_SC1;
            order2    =  delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_SC1; 
            f0V       =  rho*lbModel.wt[lbModel.DV_ZERO_P1_ZERO]*(1.0 + order1+ order2);    
            uDotC     =  uY;
            array[lbModel.DV_ZERO_P1_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
            array[lbModel.DV_ZERO_M1_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));
            //PZZ aqnd MZZ                                                                                  
            uDotC     =   uX;                                                                          
            array[lbModel.DV_P1_ZERO_ZERO] = f0V*(twoMinusU2 + uDotC * (2.0 + uDotC));
            array[lbModel.DV_M1_ZERO_ZERO] = f0V*(twoMinusU2 - uDotC * (2.0 - uDotC));        
  
            
         
            order1    =  1.0 + delThetaBy2*lbModel.yMinus3_BCC +  delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_BCC; 
            f0V       =  rho*lbModel.wt[lbModel.DV_P_P_P]*(order1);
            order2    =  1.0 + delThetaBy2*lbModel.yMinus3_BCC1 + delSqTheta0p125*lbModel.yTenMinusYSqrPlus15_BCC1;         
            f0V1      =  rho*lbModel.wt[lbModel.DV_P1_P1_P1]*(order2);        
            //PPP1 and MMM1        
            uDotC     = (uX + uY + uZ);      
            uDotCSq   = uDotC*uDotC;        
            array[lbModel.DV_P1_P1_P1]   = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);
            array[lbModel.DV_M1_M1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);   
            //PPP and MMM
            //uDotC     =   uDotC*0.5 ;
            array[lbModel.DV_P_P_P]   = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);
            array[lbModel.DV_M_M_M]   = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);
            
            //MPP1 and PMM1                                                                             
            uDotC     = (uY - uX + uZ); 
            uDotCSq   = uDotC*uDotC;
            array[lbModel.DV_M1_P1_P1]  = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);
            array[lbModel.DV_P1_M1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);  
            //MPP and PMM                                                                           
            // uDotC     =  uDotC*0.5 ;                                           
            array[lbModel.DV_M_P_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);     
            array[lbModel.DV_P_M_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);       
            
            //MMP1 and PPM 1                                                                                     
            uDotC     = (uZ - uX - uY);           
            uDotCSq   = uDotC*uDotC;       
            array[lbModel.DV_M1_M1_P1] = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);       
            array[lbModel.DV_P1_P1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);        
            //MMP and PPM                                                                                  
            // uDotC     =   uDotC*0.5 ;                                                  
            array[lbModel.DV_M_M_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);       
            array[lbModel.DV_P_P_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);       
            
            //PMP and MPM                                                                                      
            uDotC     = (uX - uY + uZ);        
            uDotCSq   = uDotC*uDotC;       
            array[lbModel.DV_P1_M1_P1]  = f0V1*(twoMinusU2 + uDotC * 2.0 + uDotCSq);       
            array[lbModel.DV_M1_P1_M1] = f0V1*(twoMinusU2 - uDotC * 2.0 + uDotCSq);         
            //PMP and MPM                                                                                  
            // uDotC     =  uDotC *0.5 ;                                                  
            array[lbModel.DV_P_M_P] = f0V*(twoMinusU2 + uDotC  + 0.25*uDotCSq);       
            array[lbModel.DV_M_P_M] = f0V*(twoMinusU2 - uDotC  + 0.25*uDotCSq);  
            
        
    }
  
        
  template <int N,int numblock, typename dataType1>
void printTransverseKineticEnergy(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,dataType1 u_inlet,dataType1 dt, dataType1 beta,int step,dataType1 convectionTime,int size,int myRank, std::ofstream &file,int yLocation, int *coord,dataType1 F1, dataType1 F2, dataType1 F3)   
{
    dataType1 rho,uX,uY,uZ,theta;
    int noOfPoints;
    dataType1 rhoSum(0.0),thetasum(0.0),transverseKineticEnergy(0.0);
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
        for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {
             int jGlobal = i2 + myGrid.m2*coord[1];    
                
             if(jGlobal == yLocation)
             {
              copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,0); 
              getHydroMomentSinglePointWithForce(lbModel,rho,uX,uY,uZ,theta,F1,F2,F3);
     
              rhoSum                     += rho;
              thetasum                   += theta;                     
              transverseKineticEnergy    += 0.5*rho*(uY*uY + uZ*uZ);
              
              
             }
            }
            
            dataType1  global_rho,global_theta,global_TKE;
            
            dataType1 oneByDen      = 1.0/(myGrid.m1*myGrid.m3);          
            dataType1 oneByU_inlet2 = 1.0/(u_inlet*u_inlet);   
            transverseKineticEnergy = transverseKineticEnergy  * oneByDen * oneByU_inlet2; 
            rhoSum                  = rhoSum   * oneByDen; 
            thetasum                = thetasum * oneByDen;
            
            MPI_Reduce(&rhoSum                   ,&global_rho         , 1, MPI_DOUBLE, MPI_SUM   ,0,MPI_COMM_WORLD);
            MPI_Reduce(&thetasum                 ,&global_theta       , 1, MPI_DOUBLE, MPI_SUM   ,0,MPI_COMM_WORLD);
            MPI_Reduce(&transverseKineticEnergy  ,&global_TKE         , 1, MPI_DOUBLE, MPI_SUM   ,0,MPI_COMM_WORLD);
            int space(16);
            if(myRank==0)
                file<<static_cast<dataType1>(step/convectionTime) << std::setw(space) << global_rho/size <<std::setw(space)<< global_theta/size<<std::setw(space)<< global_TKE/size<<std::endl;           
}

template <int N,int numblock, typename dataType1>
void printVelocityAtTheCenterOfDomain(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid, int *coord, dataType1 F1, dataType1 F2, dataType1 F3,int centerX, int centerY, int centerZ, std::ofstream &file,int step,dataType1 convectionTime)
{
    dataType1 rho,uX,uY,uZ,theta;
    
    for(int i3=myGrid.nB3; i3<=myGrid.nE3;i3++)
        for(int i2=myGrid.nB2; i2<=myGrid.nE2;i2++)
            for(int i1=myGrid.nB1; i1<=myGrid.nE1;i1++)
            {
             int iGlobal = i1 + myGrid.m1*coord[0];    
             int jGlobal = i2 + myGrid.m2*coord[1];    
             int kGlobal = i3 + myGrid.m3*coord[2];    
                
             if((iGlobal==centerX) && (jGlobal == centerY) && (kGlobal == centerZ))
             {
              copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,0); 
              getHydroMomentSinglePointWithForce(lbModel,rho,uX,uY,uZ,theta,F1,F2,F3);
              file<<dataType1(step)/convectionTime<<"  "<<iGlobal<<"  "<<jGlobal<<"  "<<kGlobal<<"  "<<rho<<"  "<<uX<<"  "<<uY<<"  "<<uZ<<"  "<<theta<<std::endl;
             }
            }    
}


  
  
  
  
  
  
  
  
  
  // Explicit template declarations
  template void getLatticeParameter<double>(lbmRD3Q41<double> &);
  template void setModelParameters<double>(lbmRD3Q41<double> &);
  template void getHydroMoment<double>(lbmRD3Q41<double> &,int , double *, double *, double *, double *, double *);
  template void copyFromNode<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,int ,int , int , int );   
  template void copyToNode<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,int ,int , int , int );   
  template void copyFromCell<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,int ,int , int , int );   
  template void copyToCell<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,int ,int , int , int ); 
template void copyToNodeSinglePoint<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int ,int ,int ,int );
template void copyToCellSinglePoint<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int ,int ,int ,int );
template void copyFromNodeSinglePoint<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int ,int ,int ,int );
template void copyFromCellSinglePoint<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int ,int ,int ,int );

  template void getHydroMomentsFromNode<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,int , int , int , double *, double *, double *, double *, double *);
  template void getHydroMomentsFromCell<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,int , int , int , double *, double *, double *, double *, double *);
template void getHydroMomentsFromNodeWithForce<4,11,double>(lbmRD3Q41<double> &,gridBCC3D<4,11,double> &,int ,int , int , int , double *, double *, double *, double *, double *,double , double , double ,double);
  template void getHydroMomentsFromCellWithForce<4,11,double>(lbmRD3Q41<double> &,gridBCC3D<4,11,double> &,int ,int , int , int , double *, double *, double *, double *, double *,double , double , double,double );
  template void globalMassTotalFluid<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,gridBCC3D<1, 1, int> &,int ,int ,int ,int , std::ofstream &,int ,int );
  template void globalMassTotalSolid<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,gridBCC3D<1, 1, int> &,int ,int ,int ,int , std::ofstream &,int ,int );
  template void globalMassInternal<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,gridBCC3D<1, 1, int> &,int ,int ,int ,int , std::ofstream &,int ,int ,int *);                                                                                                                                                           
  template void globalMassExternal<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4, 11, double> &,gridBCC3D<1, 1, int> &,int ,int ,int ,int , std::ofstream &,int ,int ,int *);                                                                                                                                                           
  template void getGrad11Moment<double>(lbmRD3Q41<double> &,int , double *, double *, double *, double *, double *, double *, double *, double *, double *, double *, double *);
    template void copyFromNodeToArray<4,11,double>(lbmRD3Q41<double> & ,double *, gridBCC3D<4,11,double> &,int ,int ,int );
    template void copyFromCellToArray<4,11,double>(lbmRD3Q41<double> & ,double *, gridBCC3D<4,11,double> &,int ,int ,int );
    template void getFEqSinglePointIntoArray<double>(lbmRD3Q41<double> &, double, double , double,double, double,double*  );
template void printEnstrophy<4,11,double>(lbmRD3Q41<double> &lbModel, gridBCC3D<4,11,double> &myGrid,int VECT_LENGTH,double u_inlet,double dt, double beta,int step,double convectionTime,int size,int myRank,double &rhoSum,double &thetasum,double &kineticEnergy,double &internalEnergy,double &totalEnergy,double &enstrophySum,double &enstrophyMax);   
  template void getGrad10Moment<double>(lbmRD3Q41<double> &,int , double *, double *, double *, double *, double *, double *, double *, double *, double *, double *);


template void printTransverseKineticEnergy<4,11,double>(lbmRD3Q41<double> &lbModel, gridBCC3D<4,11,double> &myGrid,int VECT_LENGTH,double u_inlet,double dt, double beta,int step,double convectionTime,int size,int myRank, std::ofstream &file,int yLocation, int *coord,double F1, double F2, double F3);   
template void printVelocityAtTheCenterOfDomain<4,11,double>(lbmRD3Q41<double> &lbModel, gridBCC3D<4,11,double> &myGrid, int *coord, double F1, double F2, double F3,int centerX, int centerY, int centerZ, std::ofstream &file,int step,double convectionTime);

template void getHydroMomentSinglePointWithForce<double>(lbmRD3Q41<double> &, double &, double &, double &, double &, double &,double , double , double  );
























