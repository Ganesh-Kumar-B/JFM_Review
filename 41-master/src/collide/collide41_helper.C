#include"collide41_helper.h"

void timestamp ( void )
{
# define TIME_SIZE 40
  static char time_buffer[TIME_SIZE] ;
  const struct tm *tm;
  size_t len;
  time_t now;
  now = time ( NULL ) ;
  tm = localtime ( &now ) ;
  len = strftime ( time_buffer, TIME_SIZE, "%d %B %Y %I:%M:%S %p", tm ) ;
  printf ( "%s\n", time_buffer ) ;
  return;
# undef TIME_SIZE
}

template <typename dataType1>
void getMomentsWithForce(lbmRD3Q41<dataType1> &lbModel,dataType1 *f, double F1, double F2, double F3)
{
  lbModel.rho = 0.0;  lbModel.uX = 0.0;  lbModel.uY = 0.0;  lbModel.uZ = 0.0;  lbModel.theta = 0.0;
  double rhoSC1= 0.0, rhoSC2= 0.0, rhoFCC= 0.0, rhoBCC= 0.0, rhoBCC1= 0.0;


  dataType1 csq(0.0),dot(0.0);

  lbModel.rho = f[lbModel.DV_ZERO_ZERO_ZERO];

  rhoSC1 = f[lbModel.DV_ZERO_ZERO_P1] +  f[lbModel.DV_ZERO_P1_ZERO]  + f[lbModel.DV_P1_ZERO_ZERO] + f[lbModel.DV_ZERO_ZERO_M1] + f[lbModel.DV_ZERO_M1_ZERO] + f[lbModel.DV_M1_ZERO_ZERO] ;

  rhoSC2 = f[lbModel.DV_ZERO_ZERO_P2] +  f[lbModel.DV_ZERO_P2_ZERO]  + f[lbModel.DV_P2_ZERO_ZERO] + f[lbModel.DV_ZERO_ZERO_M2] + f[lbModel.DV_ZERO_M2_ZERO] + f[lbModel.DV_M2_ZERO_ZERO] ;

  rhoFCC = f[lbModel.DV_ZERO_P1_P1 ]  + f[lbModel.DV_ZERO_M1_P1 ] + f [lbModel.DV_ZERO_M1_M1 ] + f[lbModel.DV_ZERO_P1_M1 ] +  f[lbModel.DV_M1_ZERO_M1 ]  + f[lbModel.DV_M1_ZERO_P1 ] + f [lbModel.DV_P1_ZERO_M1 ] + f[lbModel.DV_P1_ZERO_P1 ] +  f[lbModel.DV_M1_P1_ZERO ]  + f[lbModel.DV_P1_P1_ZERO ] + f [lbModel.DV_M1_M1_ZERO ] + f[lbModel.DV_P1_M1_ZERO ] ;

  rhoBCC   = f[lbModel.DV_P_P_P ] + f[lbModel.DV_M_P_P ] + f[lbModel.DV_M_M_P ] + f[lbModel.DV_P_M_P ] + f[lbModel.DV_M_M_M ] + f[lbModel.DV_P_M_M ] + f[lbModel.DV_P_P_M ] + f[lbModel.DV_M_P_M ] ;

  rhoBCC1 = f[lbModel.DV_P1_P1_P1] + f[lbModel.DV_M1_P1_P1] + f[lbModel.DV_M1_M1_P1]+ f[lbModel.DV_P1_M1_P1]+ f[lbModel.DV_M1_M1_M1]+ f[lbModel.DV_P1_M1_M1]+ f[lbModel.DV_P1_P1_M1]+ f[lbModel.DV_M1_P1_M1] ;

  lbModel.rho +=   rhoSC1+ rhoSC2+ rhoFCC +rhoBCC+ rhoBCC1;

  lbModel.uX =  f[lbModel.DV_P1_ZERO_ZERO] - f[lbModel.DV_M1_ZERO_ZERO] ;
  lbModel.uY =  f[lbModel.DV_ZERO_P1_ZERO] - f[lbModel.DV_ZERO_M1_ZERO] ;
  lbModel.uZ =  f[lbModel.DV_ZERO_ZERO_P1] - f[lbModel.DV_ZERO_ZERO_M1] ;

  lbModel.uX += 2.0*( f[lbModel.DV_P2_ZERO_ZERO] - f[lbModel.DV_M2_ZERO_ZERO]) ;
  lbModel.uY += 2.0*( f[lbModel.DV_ZERO_P2_ZERO] - f[lbModel.DV_ZERO_M2_ZERO]) ;
  lbModel.uZ += 2.0*( f[lbModel.DV_ZERO_ZERO_P2] - f[lbModel.DV_ZERO_ZERO_M2]) ;

  lbModel.uX += f[lbModel.DV_P1_ZERO_M1] - f[lbModel.DV_M1_ZERO_M1] - f[lbModel.DV_M1_ZERO_P1] + f[lbModel.DV_P1_ZERO_P1] - f[lbModel.DV_M1_P1_ZERO] + f[lbModel.DV_P1_P1_ZERO] - f[lbModel.DV_M1_M1_ZERO] + f[lbModel.DV_P1_M1_ZERO ] ;

  lbModel.uY += f[lbModel.DV_ZERO_P1_P1] - f[lbModel.DV_ZERO_M1_P1] - f[lbModel.DV_ZERO_M1_M1] + f[lbModel.DV_ZERO_P1_M1] + f[lbModel.DV_M1_P1_ZERO] + f[lbModel.DV_P1_P1_ZERO] - f[lbModel.DV_M1_M1_ZERO] - f[lbModel.DV_P1_M1_ZERO ] ;

  lbModel.uZ += f[lbModel.DV_ZERO_P1_P1] + f[lbModel.DV_ZERO_M1_P1] - f[lbModel.DV_ZERO_M1_M1] - f[lbModel.DV_ZERO_P1_M1] - f[lbModel.DV_M1_ZERO_M1] + f[lbModel.DV_M1_ZERO_P1] - f[lbModel.DV_P1_ZERO_M1] + f[lbModel.DV_P1_ZERO_P1 ] ;

  lbModel.uX += 0.5*( f[lbModel.DV_P_P_P ] - f[lbModel.DV_M_P_P ] - f[lbModel.DV_M_M_P ] + f[lbModel.DV_P_M_P ] - f[lbModel.DV_M_M_M ] + f[lbModel.DV_P_M_M ] + f[lbModel.DV_P_P_M ] - f[lbModel.DV_M_P_M ]) ;
  lbModel.uY += 0.5*( f[lbModel.DV_P_P_P ] + f[lbModel.DV_M_P_P ] - f[lbModel.DV_M_M_P ] - f[lbModel.DV_P_M_P ] - f[lbModel.DV_M_M_M ] - f[lbModel.DV_P_M_M ] + f[lbModel.DV_P_P_M ] + f[lbModel.DV_M_P_M ]) ;
  lbModel.uZ += 0.5*( f[lbModel.DV_P_P_P ] + f[lbModel.DV_M_P_P ] + f[lbModel.DV_M_M_P ] + f[lbModel.DV_P_M_P ] - f[lbModel.DV_M_M_M ] - f[lbModel.DV_P_M_M ] - f[lbModel.DV_P_P_M ] - f[lbModel.DV_M_P_M ]) ;

  lbModel.uX +=  f[lbModel.DV_P1_P1_P1] - f[lbModel.DV_M1_P1_P1] - f[lbModel.DV_M1_M1_P1] + f[lbModel.DV_P1_M1_P1] - f[lbModel.DV_M1_M1_M1] + f[lbModel.DV_P1_M1_M1] + f[lbModel.DV_P1_P1_M1] - f[lbModel.DV_M1_P1_M1] ;
  lbModel.uY +=  f[lbModel.DV_P1_P1_P1] + f[lbModel.DV_M1_P1_P1] - f[lbModel.DV_M1_M1_P1] - f[lbModel.DV_P1_M1_P1] - f[lbModel.DV_M1_M1_M1] - f[lbModel.DV_P1_M1_M1] + f[lbModel.DV_P1_P1_M1] + f[lbModel.DV_M1_P1_M1] ;
  lbModel.uZ +=  f[lbModel.DV_P1_P1_P1] + f[lbModel.DV_M1_P1_P1] + f[lbModel.DV_M1_M1_P1] + f[lbModel.DV_P1_M1_P1] - f[lbModel.DV_M1_M1_M1] - f[lbModel.DV_P1_M1_M1] - f[lbModel.DV_P1_P1_M1] - f[lbModel.DV_M1_P1_M1] ;

  lbModel.theta  = rhoSC1 + rhoSC2* 4.0 + rhoFCC* 2.0 + rhoBCC* 0.75 + rhoBCC1 * 3.0 ;


  dataType1  oneByRho = 1.0/lbModel.rho;
  dataType1  oneByThree = 1.0/3.0;
  lbModel.uX    = lbModel.uX * oneByRho;
  lbModel.uY    = lbModel.uY * oneByRho;
  lbModel.uZ    = lbModel.uZ * oneByRho;

  lbModel.uX += 0.5*F1;
  lbModel.uY += 0.5*F2;
  lbModel.uZ += 0.5*F3;

  lbModel.theta = oneByThree * (lbModel.theta - lbModel.rho*(lbModel.uX*lbModel.uX + lbModel.uY*lbModel.uY + lbModel.uZ*lbModel.uZ));
  lbModel.theta = lbModel.theta * oneByRho;

  for (int dv=0;dv<lbModel.dvN;dv++)
  {
    csq = lbModel.cx[dv]*lbModel.cx[dv] + lbModel.cy[dv]*lbModel.cy[dv] + lbModel.cz[dv]*lbModel.cz[dv];
    dot = csq*(F1*lbModel.cx[dv]+F2*lbModel.cy[dv]+F3*lbModel.cz[dv]) ;
    lbModel.theta +=  (0.5*lbModel.wt[dv]*dot) ;
  }
}

template <typename dataType1>
void copyFrom4To41Array(lbmRD3Q41<dataType1> &lbModel,double feq[][41])
{
  for(int index=0;index<4;index++)
  {
    feq[index][lbModel.DV_ZERO_ZERO_ZERO]  = lbModel.fTemp0 [index][lbModel.CENTER_DV_ZERO_ZERO_ZERO];
    feq[index][lbModel.DV_ZERO_ZERO_P1  ]  = lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_ZERO_P1      ];
    feq[index][lbModel.DV_ZERO_ZERO_P2  ]  = lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_ZERO_P2      ];
    feq[index][lbModel.DV_ZERO_P2_ZERO  ]  = lbModel.fTemp1 [index][lbModel.G1_DV_ZERO_P2_ZERO      ];
    feq[index][lbModel.DV_P2_ZERO_ZERO  ]  = lbModel.fTemp1 [index][lbModel.G1_DV_P2_ZERO_ZERO      ];
    feq[index][lbModel.DV_ZERO_ZERO_M1  ]  = lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_ZERO_M1      ];
    feq[index][lbModel.DV_ZERO_ZERO_M2  ]  = lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_ZERO_M2      ];
    feq[index][lbModel.DV_ZERO_M2_ZERO  ]  = lbModel.fTemp2 [index][lbModel.G2_DV_ZERO_M2_ZERO      ];
    feq[index][lbModel.DV_M2_ZERO_ZERO  ]  = lbModel.fTemp2 [index][lbModel.G2_DV_M2_ZERO_ZERO      ];
    feq[index][lbModel.DV_ZERO_P1_P1    ]  = lbModel.fTemp3 [index][lbModel.G3_DV_ZERO_P1_P1        ];
    feq[index][lbModel.DV_ZERO_M1_P1    ]  = lbModel.fTemp3 [index][lbModel.G3_DV_ZERO_M1_P1        ];
    feq[index][lbModel.DV_P1_ZERO_P1    ]  = lbModel.fTemp3 [index][lbModel.G3_DV_P1_ZERO_P1        ];
    feq[index][lbModel.DV_M1_ZERO_P1    ]  = lbModel.fTemp3 [index][lbModel.G3_DV_M1_ZERO_P1        ];
    feq[index][lbModel.DV_M1_ZERO_M1    ]  = lbModel.fTemp4 [index][lbModel.G4_DV_M1_ZERO_M1        ];
    feq[index][lbModel.DV_ZERO_P1_M1    ]  = lbModel.fTemp4 [index][lbModel.G4_DV_ZERO_P1_M1        ];
    feq[index][lbModel.DV_ZERO_M1_M1    ]  = lbModel.fTemp4 [index][lbModel.G4_DV_ZERO_M1_M1        ];
    feq[index][lbModel.DV_P1_ZERO_M1    ]  = lbModel.fTemp4 [index][lbModel.G4_DV_P1_ZERO_M1        ];
    feq[index][lbModel.DV_P1_P1_ZERO    ]  = lbModel.fTemp5 [index][lbModel.G5_DV_P1_P1_ZERO        ];
    feq[index][lbModel.DV_M1_P1_ZERO    ]  = lbModel.fTemp5 [index][lbModel.G5_DV_M1_P1_ZERO        ];
    feq[index][lbModel.DV_ZERO_P1_ZERO  ]  = lbModel.fTemp5 [index][lbModel.G5_DV_ZERO_P1_ZERO      ];
    feq[index][lbModel.DV_P1_ZERO_ZERO  ]  = lbModel.fTemp5 [index][lbModel.G5_DV_P1_ZERO_ZERO      ];
    feq[index][lbModel.DV_M1_M1_ZERO    ]  = lbModel.fTemp6 [index][lbModel.G6_DV_M1_M1_ZERO        ];
    feq[index][lbModel.DV_P1_M1_ZERO    ]  = lbModel.fTemp6 [index][lbModel.G6_DV_P1_M1_ZERO        ];
    feq[index][lbModel.DV_ZERO_M1_ZERO  ]  = lbModel.fTemp6 [index][lbModel.G6_DV_ZERO_M1_ZERO      ];
    feq[index][lbModel.DV_M1_ZERO_ZERO  ]  = lbModel.fTemp6 [index][lbModel.G6_DV_M1_ZERO_ZERO      ];
    feq[index][lbModel.DV_P_P_P         ]  = lbModel.fTemp7 [index][lbModel.G7_DV_P_P_P             ];
    feq[index][lbModel.DV_M_P_P         ]  = lbModel.fTemp7 [index][lbModel.G7_DV_M_P_P             ];
    feq[index][lbModel.DV_M_M_P         ]  = lbModel.fTemp7 [index][lbModel.G7_DV_M_M_P             ];
    feq[index][lbModel.DV_P_M_P         ]  = lbModel.fTemp7 [index][lbModel.G7_DV_P_M_P             ];
    feq[index][lbModel.DV_M_M_M         ]  = lbModel.fTemp8 [index][lbModel.G8_DV_M_M_M             ];
    feq[index][lbModel.DV_M_P_M         ]  = lbModel.fTemp8 [index][lbModel.G8_DV_M_P_M             ];
    feq[index][lbModel.DV_P_M_M         ]  = lbModel.fTemp8 [index][lbModel.G8_DV_P_M_M             ];
    feq[index][lbModel.DV_P_P_M         ]  = lbModel.fTemp8 [index][lbModel.G8_DV_P_P_M             ];
    feq[index][lbModel.DV_P1_P1_P1      ]  = lbModel.fTemp9 [index][lbModel.G9_DV_P1_P1_P1          ];
    feq[index][lbModel.DV_M1_P1_P1      ]  = lbModel.fTemp9 [index][lbModel.G9_DV_M1_P1_P1          ];
    feq[index][lbModel.DV_M1_M1_P1      ]  = lbModel.fTemp9 [index][lbModel.G9_DV_M1_M1_P1          ];
    feq[index][lbModel.DV_P1_M1_P1      ]  = lbModel.fTemp9 [index][lbModel.G9_DV_P1_M1_P1          ];
    feq[index][lbModel.DV_M1_M1_M1      ]  = lbModel.fTemp10[index][lbModel.G10_DV_M1_M1_M1         ];
    feq[index][lbModel.DV_M1_P1_M1      ]  = lbModel.fTemp10[index][lbModel.G10_DV_M1_P1_M1         ];
    feq[index][lbModel.DV_P1_M1_M1      ]  = lbModel.fTemp10[index][lbModel.G10_DV_P1_M1_M1         ];
    feq[index][lbModel.DV_P1_P1_M1      ]  = lbModel.fTemp10[index][lbModel.G10_DV_P1_P1_M1         ];
  }
}

template <int N,int numblock, typename dataType1>
void copyFromNodeTo4Pt41Array(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3, dataType1 feq[][4])
{
  unsigned long long int index;
  
  for(int i=0;i<VECT_LENGTH;i++)
  {
    feq[lbModel.DV_ZERO_ZERO_ZERO][i] = myGrid(i1+i,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],  0);
    for(int dv=0;dv<4;dv++)
      feq[1+dv][i]  =  myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],  0);
    for(int dv=0;dv<4;dv++)
      feq[5+dv][i]  =  myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],  0);
    for(int dv=0;dv<4;dv++)
      feq[9+dv][i]  =  myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],  0);
    for(int dv=0;dv<4;dv++)
      feq[13+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],  0);
    for(int dv=0;dv<4;dv++)
      feq[17+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],  0);
    for(int dv=0;dv<4;dv++)
      feq[21+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],  0);
    for(int dv=0;dv<4;dv++)
      feq[25+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],  0);
    for(int dv=0;dv<4;dv++)
      feq[29+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],  0);
    for(int dv=0;dv<4;dv++)
      feq[33+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],  0);
    for(int dv=0;dv<4;dv++)
      feq[37+dv][i]  = myGrid.value(index+dv) ;
  }
}

template <int N,int numblock, typename dataType1>
void copyFromCellTo4Pt41Array(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,int i1, int i2, int i3, dataType1 feq[][4])
{
  unsigned long long int index;
  
  for(int i=0;i<VECT_LENGTH;i++)
  {
    feq[lbModel.DV_ZERO_ZERO_ZERO][i] = myGrid(i1+i,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO);
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],  0);
    for(int dv=0;dv<4;dv++)
      feq[1+dv][i]  =  myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],  0);
    for(int dv=0;dv<4;dv++)
      feq[5+dv][i]  =  myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],  0);
    for(int dv=0;dv<4;dv++)
      feq[9+dv][i] =  myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],  0);
    for(int dv=0;dv<4;dv++)
      feq[13+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],  0);
    for(int dv=0;dv<4;dv++)
      feq[17+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],  0);
    for(int dv=0;dv<4;dv++)
      feq[21+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],  0);
    for(int dv=0;dv<4;dv++)
      feq[25+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],  0);
    for(int dv=0;dv<4;dv++)
      feq[29+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],  0);
    for(int dv=0;dv<4;dv++)
      feq[33+dv][i]  = myGrid.value(index+dv) ;
    
    index = myGrid.getIndex(i1+i,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],  0);
    for(int dv=0;dv<4;dv++)
      feq[37+dv][i] = myGrid.value(index+dv) ;
  }
}


template <int N,int numblock, typename dataType1>
void copyFromNodeToArray(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3)
{
  grad[lbModel.CENTER_DV_ZERO_ZERO_ZERO] = myGrid(i1,i2,i3,lbModel.G0,myGrid.node[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) ;

  int index = myGrid.getIndex(i1,i2,i3,lbModel.G1,myGrid.node[lbModel.G1],  0);
  for(int dv=0;dv<4;dv++)
    grad[1+dv] =  myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G2,myGrid.node[lbModel.G2],  0);
  for(int dv=0;dv<4;dv++)
    grad[5+dv] = myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G3,myGrid.node[lbModel.G3],  0);
  for(int dv=0;dv<4;dv++)
    grad[9+dv] =  myGrid.value(index+dv) ;

  index = myGrid.getIndex(i1,i2,i3,lbModel.G4,myGrid.node[lbModel.G4],  0);
  for(int dv=0;dv<4;dv++)
    grad[13+dv] =  myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G5,myGrid.node[lbModel.G5],  0);
  for(int dv=0;dv<4;dv++)
    grad[17+dv] = myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G6,myGrid.node[lbModel.G6],  0);
  for(int dv=0;dv<4;dv++)
    grad[21+dv] =  myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G7,myGrid.node[lbModel.G7],  0);
  for(int dv=0;dv<4;dv++)
    grad[25+dv] =  myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G8,myGrid.node[lbModel.G8],  0);
  for(int dv=0;dv<4;dv++)
    grad[29+dv] =  myGrid.value(index+dv) ;

  index = myGrid.getIndex(i1,i2,i3,lbModel.G9,myGrid.node[lbModel.G9],  0);
  for(int dv=0;dv<4;dv++)
    grad[33+dv] = myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G10,myGrid.node[lbModel.G10],  0);
  for(int dv=0;dv<4;dv++)
    grad[37+dv] =  myGrid.value(index+dv);
}

template <int N,int numblock, typename dataType1>
void copyFromCellToArray(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad, gridBCC3D<N, numblock, dataType1> &myGrid,int i1,int i2,int i3)
{
  grad[lbModel.CENTER_DV_ZERO_ZERO_ZERO] = myGrid(i1,i2,i3,lbModel.G0,myGrid.cell[lbModel.G0],lbModel.CENTER_DV_ZERO_ZERO_ZERO) ;

  int index = myGrid.getIndex(i1,i2,i3,lbModel.G1,myGrid.cell[lbModel.G1],  0);
  for(int dv=0;dv<4;dv++)
    grad[1+dv] =  myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G2,myGrid.cell[lbModel.G2],  0);
  for(int dv=0;dv<4;dv++)
    grad[5+dv] = myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G3,myGrid.cell[lbModel.G3],  0);
  for(int dv=0;dv<4;dv++)
    grad[9+dv] =  myGrid.value(index+dv) ;

  index = myGrid.getIndex(i1,i2,i3,lbModel.G4,myGrid.cell[lbModel.G4],  0);
  for(int dv=0;dv<4;dv++)
    grad[13+dv] =  myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G5,myGrid.cell[lbModel.G5],  0);
  for(int dv=0;dv<4;dv++)
    grad[17+dv] = myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G6,myGrid.cell[lbModel.G6],  0);
  for(int dv=0;dv<4;dv++)
    grad[21+dv] =  myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G7,myGrid.cell[lbModel.G7],  0);
  for(int dv=0;dv<4;dv++)
    grad[25+dv] =  myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G8,myGrid.cell[lbModel.G8],  0);
  for(int dv=0;dv<4;dv++)
    grad[29+dv] =  myGrid.value(index+dv) ;

  index = myGrid.getIndex(i1,i2,i3,lbModel.G9,myGrid.cell[lbModel.G9],  0);
  for(int dv=0;dv<4;dv++)
    grad[33+dv] = myGrid.value(index+dv);

  index = myGrid.getIndex(i1,i2,i3,lbModel.G10,myGrid.cell[lbModel.G10],  0);
  for(int dv=0;dv<4;dv++)
    grad[37+dv] =  myGrid.value(index+dv);
}


template <typename dataType1>
void copyFeqToArray(lbmRD3Q41<dataType1> &lbModel ,dataType1 *grad,int index)
{
  grad[0]     =  lbModel.fTemp0[index][0] ;

  for(int dv=0;dv<4;dv++)
    grad[1+dv] =  lbModel.fTemp1[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[5+dv] =  lbModel.fTemp2[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[9+dv] =  lbModel.fTemp3[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[13+dv] =  lbModel.fTemp4[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[17+dv] =  lbModel.fTemp5[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[21+dv] =  lbModel.fTemp6[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[25+dv] =  lbModel.fTemp7[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[29+dv] =  lbModel.fTemp8[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[33+dv] =  lbModel.fTemp9[index][dv] ;

  for(int dv=0;dv<4;dv++)
    grad[37+dv] =  lbModel.fTemp10[index][dv];
}

template<typename dataType1>
void calculateAlpha(lbmRD3Q41<dataType1> &lbModel,dataType1* x_i,dataType1* f_i,dataType1 beta,int index,dataType1& alpha)
{
  double a(0.0), b(0.0), c(0.0),oneBySix(1.0/6.0);
  double ximin(0.0), ximax(0.0);

  alignas(32) dataType1 xSq[41];
  alignas(32) dataType1 fxSq[41];

  for(int dv = 0;dv<41;dv++)
  {
    ximin = std::min(ximin, x_i[dv])  ;
    ximax = std::max(ximax, x_i[dv])  ;
  }

  for(int dv = 0;dv<41;dv++)
  {
    xSq[dv]  = x_i[dv]*x_i[dv] ;
    fxSq[dv] = f_i[dv]*x_i[dv]*x_i[dv] ;

    if(x_i[dv]<0.0)
      a += fxSq[dv]*x_i[dv]*0.5 ;

    b += fxSq[dv]*0.5 ;
    c += fxSq[dv]/(1.0 + 0.5*x_i[dv]) ;
  }

  dataType1 alphaMax = -1.0/(beta*ximin);

  dataType1 k;
  if(a<0 && b>0 && c>0)
    k = (b-sqrt(b*b - 4.0*a*c))/(2.0*a);
  else
    k = 1.5;

  a = 0.0;b=0.0;c=0.0;
//   dataType1 kBeta   = k*beta;
  dataType1 beta2   = beta*beta;
  dataType1 fourByK = 4.0/k;
  dataType1 hBeta = 0.0;

  for(int dv = 0; dv < 41; dv++)
  {
    if(x_i[dv]<0.0)
    {
      a += fxSq[dv]*x_i[dv]*beta2*( 1.0/6.0 - hBeta*x_i[dv]/12.0 + hBeta*hBeta*x_i[dv]*x_i[dv]/20 - hBeta*hBeta*hBeta*x_i[dv]*x_i[dv]*x_i[dv]/5.0 );
      b += fxSq[dv]*0.5;
    }

    if(x_i[dv]>0.0)
      b += f_i[dv]*( (x_i[dv]*x_i[dv]*0.5) - beta2*(x_i[dv]*x_i[dv]*x_i[dv]/15.0)* ( (4.0/(fourByK+x_i[dv])) + (2.0/(fourByK+2.0*x_i[dv])) + (4.0/(fourByK+3.0*x_i[dv])) ));

    c += f_i[dv]*(60.0*x_i[dv]*x_i[dv] + 60.0*x_i[dv]*x_i[dv]*x_i[dv] + 11.0*x_i[dv]*x_i[dv]*x_i[dv]*x_i[dv])/( 60.0 + 90.0*x_i[dv] + 36.0*x_i[dv]*x_i[dv] + 3.0*x_i[dv]*x_i[dv]*x_i[dv]);
  }

  dataType1  h;
  if(a<0 && b>0 && c>0)
    h = (b-std::sqrt(b*b - 4.0*a*c))/(2.0*a);
  else
    h = 2.1;

  a = 0.0;
  hBeta = h*beta;

  for(int dv = 0; dv < 41; dv++)
  {
    if(x_i[dv]<0.0)
    {
      a += f_i[dv]*x_i[dv]*x_i[dv]*x_i[dv]*beta2*( 1.0/6.0 - hBeta*x_i[dv]/12.0 + hBeta*hBeta*x_i[dv]*x_i[dv]/20 - hBeta*hBeta*hBeta*x_i[dv]*x_i[dv]*x_i[dv]/5.0 );
    }
  }

  if(a<0 && b>0 && c>0)
    alpha = 2.0*c/(b+sqrt(b*b - 4.0*a*c));

  if(alpha > alphaMax)
  {
    if ( alphaMax > 1.0)
      alpha = 0.5*(1.0+alphaMax) ;
    else
      alpha = 0.95*alphaMax;
  }
}

template<typename dataType1>
void calculateAlphaSIMD(lbmRD3Q41<dataType1> &lbModel,
                        dataType1 x_i[][4],
                        dataType1 f_i[][4],
                        dataType1 beta,
                        dataType1* alpha)
{
  alignas(32) dataType1 ximin[4];
  alignas(32) dataType1 ximax[4];
  alignas(32) dataType1 k[4];
  alignas(32) dataType1 xSqr[41][4];
  alignas(32) dataType1 xCube[41][4];
  alignas(32) dataType1 f_xSqr[41][4];
  alignas(32) dataType1 f_xCube[41][4];

  SIMD_REG REG1_ = SET_ZERO();
  SIMD_REG REG2_ = SET_ZERO();
  double *pointer;
  SIMD_REG REG3_, REG4_, REG5_, REG6_, REG7_, REG8_; // 8

  for (int dv = 0; dv < 41; dv++) {
    pointer= &x_i[dv][0];
    REG3_ = LOAD_PD(pointer); // x_i
    REG2_ = MAX_PD(REG2_, REG3_); // max
    REG1_ = MIN_PD(REG1_, REG3_); // min
  }

  pointer = &ximin[0];
  STORE_PD(pointer,REG1_);
  pointer = &ximax[0];
  STORE_PD(pointer,REG2_);

  SIMD_REG A_ = SET_ZERO(); // 10
  SIMD_REG B_ = SET_ZERO(); // 11
  SIMD_REG C_ = SET_ZERO(); // 12

  SIMD_REG MASK_REG_; ///// _13th Register_

  for (int dv = 0; dv < 41; dv++) {
    pointer = &x_i[dv][0];
    REG1_ = LOAD_PD(pointer); // x_i[dv][]
    REG2_ = MUL_PD(REG1_,REG1_);  // xSqr[dv][4]
    pointer = &xSqr[dv][0];
    STORE_PD(pointer,REG2_);
    REG3_ = MUL_PD(REG2_,REG1_);  // xCube[dv][4]
    pointer = &xCube[dv][0];
    STORE_PD(pointer,REG3_);

    pointer = &f_i[dv][0];
    REG4_ = LOAD_PD(pointer);     // f_i[dv][index]
    REG4_ = MUL_PD(REG4_,REG2_);  // f_xSqr[dv][index]
    pointer = &f_xSqr[dv][0];
    STORE_PD(pointer,REG4_);
    REG5_ = MUL_PD(REG4_,REG1_);  // f_xCube[dv][index]
    pointer = &f_xCube[dv][0];
    STORE_PD(pointer,REG5_);

    REG6_ = SET_ZERO();

    MASK_REG_ = _mm256_cmp_pd(REG1_, REG6_, _CMP_LT_OQ);
    REG7_ = SET1_PD(0.5); //  0.5
    REG6_ = MUL_PD(REG5_,REG7_);  //  0.5 * f_xCube[dv][index]
    REG6_ = _mm256_and_pd(MASK_REG_, REG6_);  //  if x_i[dv][] < 0.0

    A_ = ADD_PD(A_,REG6_);  // a + 0.5 * f_xCube[dv][index] (if)

    REG8_ = MUL_PD(REG4_, REG7_); // f_xSqr[dv][index]* 0.5
    B_ = ADD_PD(REG8_, B_); // b = f_xSqr[dv][index]*0.5 + b

    REG7_ = MUL_PD(REG7_,REG1_); // 0.5*x_i[dv][]
    REG8_ = SET1_PD(1.0);
    REG8_ = ADD_PD(REG8_,REG7_); // 1.0 + 0.5*x_i[dv][]
    REG7_ = DIV_PD(REG4_,REG8_);  //  f_xSqr[index] [dv] / (0.5*x_i[dv][] + 1.0)
    C_ = ADD_PD(REG7_,C_); // c = c + f_xSqr[index] [dv] / (0.5*x_i[dv][] + 1.0)
  }

  REG5_ = SET_ZERO();
  REG6_ = _mm256_cmp_pd(A_, REG5_, _CMP_LT_OQ); // a < 0
  REG7_ = _mm256_cmp_pd(B_, REG5_, _CMP_GT_OQ); // b > 0
  REG8_ = _mm256_cmp_pd(C_, REG5_, _CMP_GT_OQ); // c > 0
  MASK_REG_ = AND_PD(REG6_,REG7_);
  MASK_REG_ = AND_PD(MASK_REG_,REG8_); // a<0 && b>0 && c>0

  REG6_ = MUL_PD(B_,B_); //  b*b
  REG7_ = MUL_PD(A_,C_); //  ac
  REG8_ = SET1_PD(4.0);  //  4
  REG8_ = MUL_PD(REG7_,REG8_); //  4ac
  REG7_ = SUB_PD(REG6_,REG8_); //  b*b-4ac
  REG7_ = SQRT_PD(REG7_); // sqrt(b*b-4ac)
  REG8_ = SET1_PD(2.0);  // 2
  REG8_ = MUL_PD(REG8_,A_);  //  2a
  REG6_ = SUB_PD(B_,REG7_);  // b-sqrt(b*b-4ac)
  REG7_ = DIV_PD(REG6_,REG8_); // (b-sqrt(b*b-4ac))/2a

  REG8_ = SET1_PD(1.5);  // 1.5

  REG1_ = AND_PD(MASK_REG_,REG7_); // if (true) (b-sqrt(b*b-4ac))/2a
  REG2_ = ANDNOT_PD(MASK_REG_, REG8_);  //  else 1.5
  SIMD_REG K_ = OR_PD(REG1_, REG2_); ///// _14th Register_
  pointer = &k[0];
  STORE_PD(pointer,K_);
  A_ = SET_ZERO();  //  a = 0
  B_ = SET_ZERO();  //  b = 0
  C_ = SET_ZERO();  //  c = 0

  SIMD_REG REG9_; //  ///// _15th Register_
  SIMD_REG REG10_; //  ///// _16th Register_

  for (int dv = 0; dv < 41; dv++) {
    pointer = &k[0];
    SIMD_REG K_ = LOAD_PD(pointer);
    REG1_ = SET1_PD(4.0);
    REG1_ = DIV_PD(REG1_,K_); // 4/k

    pointer = &x_i[dv][0];
    REG3_ = LOAD_PD(pointer);  // x_i[dv][0]

    pointer = &f_xSqr[dv][0];
    REG7_ =  LOAD_PD(pointer); // f_xSqr

    pointer = &f_xCube[dv][0];
    REG9_ = LOAD_PD(pointer); // f_xCube

    REG10_ = SET1_PD(beta*beta);

    REG2_ = SET_ZERO();
    MASK_REG_ = _mm256_cmp_pd(REG3_, REG2_, _CMP_LT_OQ); // x_i[dv][0] < 0

    REG5_ = SET1_PD(1.0/6.0);
    REG5_ = MUL_PD(REG5_,REG10_); // beta2/6
    REG4_ = MUL_PD(REG9_, REG5_); // f_xCube*beta2/6
    REG5_ = SET1_PD(0.5);
    REG8_ = MUL_PD(REG7_,REG5_); // f_xSqr*0.5
    REG4_ = AND_PD(MASK_REG_, REG4_); // if (true) f_xCube*beta2/6
    REG5_ = AND_PD(MASK_REG_, REG8_); // if (true) f_xSqr*0.5

    A_ = ADD_PD(A_,REG4_); // a = a + if (true) f_xCube*beta2/6
    B_ = ADD_PD(B_,REG5_); // b = b + if (true) f_xSqr*0.5

    REG2_ = ADD_PD(REG1_,REG3_); // 4/k + x_i[index][dv]    // temp1
    REG6_ = ADD_PD(REG2_,REG3_); // 4/k + 2*x_i[index][dv]  // temp2
    REG5_ = ADD_PD(REG6_,REG3_); // 4/k + 3*x_i[index][dv]  // temp3

    REG4_ = SET1_PD(4.0);
    REG2_ = DIV_PD(REG4_,REG2_); // 4/temp1

    REG5_ = DIV_PD(REG4_,REG5_); // 4/temp3
    REG4_ = SET1_PD(2.0);
    REG6_ = DIV_PD(REG4_,REG6_);  //  2/temp2
    REG4_ = ADD_PD(REG2_,REG6_);  //  4/temp1 + 2/temp2
    REG4_ = ADD_PD(REG4_,REG5_);  //  4/temp1 + 2/temp2 + 4/temp3

    REG6_ = MUL_PD(REG10_,REG4_); // beta2*(4/temp1 + 2/temp2 + 4/temp3)
    REG4_ = SET1_PD(15.0);
    REG10_ = DIV_PD(REG9_,REG4_);  // f_xCube/15
    REG10_ = MUL_PD(REG10_,REG6_);//(f_xCube/15)*beta2*(4/temp1+2/temp2+4/temp3)
    REG8_ = SUB_PD(REG8_,REG10_);//f_xSqr*0.5 -["Above term "]

    REG2_ = SET_ZERO();
    MASK_REG_ = _mm256_cmp_pd(REG3_, REG2_, _CMP_GT_OQ); // x_i[dv][0] > 0
    REG8_ = AND_PD(MASK_REG_,REG8_); // if x_i[dv][0] > 0

    B_ = ADD_PD(B_,REG8_);
    REG1_ = SET1_PD(60.0);
    REG2_ = MUL_PD(REG1_,REG7_); // 60*f_xSqr
    REG4_ = MUL_PD(REG1_,REG9_); // 60*f_xCube
    REG5_ = MUL_PD(REG9_,REG3_); // f_xCube * x_i[dv][0]
    REG7_ = ADD_PD(REG2_,REG4_); // 60*f_xSqr + 60*f_xCube
    REG2_ = SET1_PD(11.0);
    REG5_ = MUL_PD(REG5_,REG2_); // 11 * f_xCube * x_i[dv][0]
    REG7_ = ADD_PD(REG7_,REG5_); // 60*f_xSqr+60*f_xCube+11*f_xCube*x_i[dv][0]

    pointer = &xSqr[dv][0];
    REG2_ = LOAD_PD(pointer); // xSqr
    pointer = &xCube[dv][0];
    REG4_ = LOAD_PD(pointer); // xCube
    REG6_ = SET1_PD(90.0);
    REG5_ = MUL_PD(REG6_,REG3_);  // 90*x1
    REG1_ = ADD_PD(REG1_,REG5_);  // 60 + 90*x1
    REG6_ = SET1_PD(36.0);
    REG2_ = MUL_PD(REG2_,REG6_); // 36*xSqr
    REG1_ = ADD_PD(REG1_,REG2_);  // 60 + 90*x1 + 36*xSqr
    REG6_ = SET1_PD(3.0);
    REG3_ = MUL_PD(REG4_,REG6_); // 3*xCube
    REG1_ = ADD_PD(REG1_,REG3_);  // 60 + 90*x1 + 36*xSqr + 3*xCube

    REG7_ = DIV_PD(REG7_,REG1_);
    C_ = ADD_PD(C_,REG7_); // c += (60*f_xSqr+60*f_xCube+11*f_xCube*x_i[dv][0])
    //        /(60 + 90*x1 + 36*xSqr + 3*xCube)
  }

  REG1_ = SET_ZERO();
  REG2_ = _mm256_cmp_pd(A_, REG1_, _CMP_LT_OQ); // a < 0
  REG3_ = _mm256_cmp_pd(B_, REG1_, _CMP_GT_OQ); // b > 0
  REG4_ = _mm256_cmp_pd(C_, REG1_, _CMP_GT_OQ); // c > 0

  MASK_REG_ = AND_PD(REG2_,REG3_);
  MASK_REG_ = AND_PD(MASK_REG_,REG4_);

  REG6_ = MUL_PD(B_,B_); //  b*b
  REG7_ = MUL_PD(A_,C_); //  ac
  REG8_ = SET1_PD(4.0);  //  4
  REG8_ = MUL_PD(REG7_,REG8_); //  4ac
  REG7_ = SUB_PD(REG6_,REG8_); //  b*b-4ac
  REG7_ = SQRT_PD(REG7_); // sqrt(b*b-4ac)
  REG8_ = SET1_PD(2.0);  // 2
  REG8_ = MUL_PD(REG8_,A_);  //  2a
  REG6_ = SUB_PD(B_,REG7_);  // b-sqrt(b*b-4ac)
  REG7_ = DIV_PD(REG6_,REG8_); // (b-sqrt(b*b-4ac))/2a

  REG8_ = SET1_PD(2.1);  // 2.1

  REG1_ = AND_PD(MASK_REG_,REG7_); // if (true) (b-sqrt(b*b-4ac))/2a
  REG2_ = ANDNOT_PD(MASK_REG_, REG8_);  //  else 2.1
  REG10_ = OR_PD(REG1_, REG2_); // h

  A_ = SET_ZERO();

  for (int dv = 0; dv < 41; dv++) {
    REG2_ = SET1_PD(beta);
    REG9_ = MUL_PD(REG10_, REG2_); // h*beta

    pointer = &x_i[dv][0];
    REG3_ = LOAD_PD(pointer);  // x_i[dv][0]

    REG4_ = MUL_PD(REG9_,REG3_);  // hxBeta1 = hBeta * x_i[index][dv];
    REG5_ = MUL_PD(REG4_,REG4_);  // hxBeta1 *  hxBeta1
    REG6_ = MUL_PD(REG5_,REG4_);  // hxBeta1 *  hxBeta1 *  hxBeta1

    pointer = &f_xCube[dv][0];
    REG8_ = LOAD_PD(pointer); // f_xCube
    REG2_ = SET1_PD(beta*beta);
    REG8_ = MUL_PD(REG8_,REG2_); // f_xCube*beta2
    REG2_ = SET1_PD(12.0);
    REG4_ = DIV_PD(REG4_,REG2_); // hxBeta1/12
    REG2_ = SET1_PD(20.0);
    REG5_ = DIV_PD(REG5_,REG2_); // hxBeta2/20
    REG2_ = SET1_PD(5.0);
    REG6_ = DIV_PD(REG6_,REG2_); // hxBeta3/5
    REG2_ = SET1_PD(1.0/6.0);
    REG2_ = SUB_PD(REG2_,REG4_); // 1/6 - hxBeta1/12.0
    REG2_ = ADD_PD(REG2_,REG5_); // 1/6 - hxBeta1/12.0 + hxBeta2/20
    REG2_ = SUB_PD(REG2_,REG6_); // 1/6-hxBeta1/12.0+hxBeta2/20-hxBeta3/5
    REG8_ = MUL_PD(REG8_,REG2_); // f_xCube*beta2*["above term"]

    REG2_ = SET1_PD(0.0);
    MASK_REG_ = _mm256_cmp_pd(REG3_, REG2_, _CMP_LT_OQ); // x_i[dv][0] < 0

    REG8_ = AND_PD(MASK_REG_,REG8_);
    A_ = ADD_PD(A_, REG8_);
  }

  REG1_ = SET_ZERO();
  REG2_ = _mm256_cmp_pd(A_, REG1_, _CMP_LT_OQ); // a < 0
  REG3_ = _mm256_cmp_pd(B_, REG1_, _CMP_GT_OQ); // b > 0
  REG4_ = _mm256_cmp_pd(C_, REG1_, _CMP_GT_OQ); // c > 0

  MASK_REG_ = AND_PD(REG2_,REG3_);
  MASK_REG_ = AND_PD(MASK_REG_,REG4_);

  REG6_ = MUL_PD(B_,B_); //  b*b
  REG7_ = MUL_PD(A_,C_); //  ac
  REG8_ = SET1_PD(4.0);  //  4
  REG8_ = MUL_PD(REG7_,REG8_); //  4ac
  REG7_ = SUB_PD(REG6_,REG8_); //  b*b-4ac
  REG7_ = SQRT_PD(REG7_); // sqrt(b*b-4ac)
  REG8_ = SET1_PD(2.0);  // 2
  REG8_ = MUL_PD(REG8_,C_);  //  2c
  REG6_ = ADD_PD(B_,REG7_);  // b+sqrt(b*b-4ac)
  REG7_ = DIV_PD(REG8_,REG6_); // 2c/(b+sqrt(b*b-4ac))

  REG1_ = AND_PD(MASK_REG_,REG7_); // alpha: - if (true) (b-sqrt(b*b-4ac))/2a

  pointer = &ximin[0];
  REG2_ = LOAD_PD(pointer); // xi_min
  REG3_ = SET1_PD(beta); // beta
  REG3_ = MUL_PD(REG2_,REG3_); // beta * xi_min
  REG2_ = SET1_PD(-1.0);
  REG2_ = DIV_PD(REG2_,REG3_); // alpha_max:  -1/(beta*xi_min)


//   REG4_ = SET1_PD(0.95);
//   REG7_ = MUL_PD(REG4_,REG2_); // 0.95*alpha_max // if NOT(alphaMax[index]>1.0)

  REG7_ = SET1_PD(2.0);

  REG4_ = SET1_PD(1.0);
  REG6_ = ADD_PD(REG4_,REG2_); // 1 + alpha_max
  REG3_ = SET1_PD(0.5);
  REG6_ = MUL_PD(REG3_,REG6_); // 0.5 *(1+alpha_max) // if(alphaMax[index]>1.0)

  REG5_ = _mm256_cmp_pd(REG2_, REG4_, _CMP_GT_OQ); // alpha_max > 1
  REG3_ = AND_PD(REG5_,REG6_); // true elements
  REG4_ = ANDNOT_PD(REG5_,REG7_); // false
  REG3_ = OR_PD(REG3_,REG4_);

  MASK_REG_ = _mm256_cmp_pd(REG1_, REG2_, _CMP_GT_OQ); // alpha > alpha_max
  REG7_ = AND_PD(MASK_REG_,REG3_);
  REG8_ = ANDNOT_PD(MASK_REG_,REG1_);
  REG9_ = OR_PD(REG7_,REG8_);

//   MASK_REG_ = _mm256_cmp_pd(REG1_, REG2_, _CMP_GT_OQ); // alpha > alpha_max
//
//   REG4_ = SET1_PD(1.0);
//   REG5_ = _mm256_cmp_pd(REG2_, REG4_, _CMP_GT_OQ); // alpha_max > 1
//
//   REG6_ = ADD_PD(REG4_,REG2_); // 1 + alpha_max
//   REG4_ = SET1_PD(0.5);
//   REG6_ = MUL_PD(REG4_,REG6_); // 0.5 *(1+alpha_max)
//
//   REG4_ = SET1_PD(0.95);
//   REG7_ = MUL_PD(REG4_,REG2_); // 0.95*alpha_max
//
//   REG8_ = AND_PD(MASK_REG_,REG5_); // (alpha > alpha_max) && (alpha_max > 1)
//
//   REG1_ = AND_PD(REG8_,REG6_); // if (above true) alpha = (1 + alpha_max)
//
//   REG8_ = ANDNOT_PD(REG5_,MASK_REG_); // if(alpha>alpha_max) and
//   // NOT(alpha_max > 1)
//   REG1_ = AND_PD(REG8_,REG7_); // if (above true) alpha = 0.95*alpha_max

  pointer = &alpha[0];
  STORE_PD(pointer, REG9_);
}


// Explicit declaration
template void calculateAlpha<double>(lbmRD3Q41<double> &,double* ,double* , double, int, double&);
template void getMomentsWithForce<double>(lbmRD3Q41<double> &,double *, double , double , double );
template void copyFrom4To41Array<double>(lbmRD3Q41<double> &lbModel,double feq[][41]);
template void copyFeqToArray<double>(lbmRD3Q41<double> &lbModel ,double *grad,int index);
template void copyFromNodeTo4Pt41Array<4,11,double>(lbmRD3Q41<double> &lbModel, gridBCC3D<4,11,double> &myGrid,int VECT_LENGTH,int i1, int i2, int i3, double feq[][4]);
template void copyFromCellTo4Pt41Array<4,11,double>(lbmRD3Q41<double> &lbModel, gridBCC3D<4,11,double> &myGrid,int VECT_LENGTH,int i1, int i2, int i3, double feq[][4]);
template void copyFromNodeToArray<4,11,double>(lbmRD3Q41<double> &lbModel ,double *grad, gridBCC3D<4,11,double> &myGrid,int i1,int i2,int i3);
template void copyFromCellToArray<4,11,double>(lbmRD3Q41<double> &lbModel ,double *grad, gridBCC3D<4,11,double> &myGrid,int i1,int i2,int i3);
template void calculateAlphaSIMD<double>(lbmRD3Q41<double>&, double [][4], double [][4], double, double*);

