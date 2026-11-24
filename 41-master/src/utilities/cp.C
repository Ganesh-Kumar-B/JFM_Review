#include"cp.h"


template <int N,int numblock, typename dataType1>
void getInletPressure(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int *coord, dataType1 &P0)
{
  dataType1 rho, uX, uY, uZ, temp, P, cP,cP1;   
//    P0 = 0.0;
    for(int k=myGrid.nB3; k<=myGrid.nE3;k++)
    {  
      for(int j=myGrid.nB2; j<=myGrid.nE2;j++)
      {  
        for(int i=myGrid.nB1; i<=myGrid.nE1;i++)
        { 
            int x =  i + myGrid.m1*coord[0] ;
            int y =  j + myGrid.m2*coord[1] ;
            int z =  k + myGrid.m3*coord[2] ;
          if(x==myGrid.nB1)
	  {
            copyFromNodeSinglePoint(lbModel,myGrid,myGrid.nB1,j,k,0);               
            getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);
	    P0 += rho*temp;
	  }
	}
      }
    }
} 
  

   template <int N,int numblock, typename dataType1>
  void getCp(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker, int FLUID, int SOLID, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius,double dr,dataType1 P0)
{ 
//   std::cout<<"("<<coord[0]<<","<<coord[0]<<","<<coord[2]<<")  "<<P0<<std::endl; 

  dataType1 rho, uX, uY, uZ, temp, P, cP,cP1;   
  dataType1 i1G, i2G, i3G, dist2 ;
    
  dataType1 fTemp[41] ;
  dataType1 U_BODY = U0 ;
  dataType1 theta(0.0);
    
  int i1 = myGrid.nB1;
  dataType1 fEq[41];//, fGrad[41];
//   dataType1 Pxx, Pyy, Pzz, Pxy, Pxz, Pyz;

  dataType1 inletP = 0.0, inlettheta = 0.0; 

//   dataType1 P0 = lbModel.theta0 ;// inletP;
          
  
  int Nbin = 90, iBin ; 
  int thetaBinCounter[Nbin], thetaBinCounterG[Nbin];
  dataType1 thetaAngleBin[Nbin+1], cpBin[Nbin], cpBinG[Nbin], cp1Bin[Nbin], cp1BinG[Nbin] ;
  dataType1 dist, dThetaBin = 180.0/(dataType1)Nbin;
 
  for(int i = 0; i<Nbin; i++){
   cpBin[i] = 0.0;
   cp1Bin[i] = 0.0;
   thetaBinCounter[i] = 0;
   cpBinG[i] = 0.0;
   cp1BinG[i] = 0.0;
   thetaBinCounterG[i] = 0; 
  }

  double inletPressure(0.0),inletPressureG(0.0);
  
  int count(0);
  

  for(int i=0; i<Nbin+1 ;i++)
    thetaAngleBin[i] = i*dThetaBin ;
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
      for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                  
      {                    
        for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--) 
        {
          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]);
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]);
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]);
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          if(dist <= radius+dr && dist > radius)	
          {
            copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
            getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

            
            P = rho * temp; 
//             std::cout<<P<<"  "<<P0<<"  "<<(P-P0)<<"   "<<(P-P0)/(U_BODY*U_BODY)<<std::endl;
            cP = 2.0*(P-P0)/(U_BODY*U_BODY);
            cP1 = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
            dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
            theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
            
            iBin = (int) (theta/dThetaBin) ;
            if (iBin == Nbin)
            iBin -= 1;
            cpBin[iBin] += cP ;
            cp1Bin[iBin] += cP1 ;
            thetaBinCounter[iBin] += 1 ;
          }

          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]) +0.5;
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]) +0.5;
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]) +0.5;
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          if(dist <= radius+dr && dist > radius)	
          {  
            copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
            getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

            P = rho * temp; 
            cP = 2.0*(P-P0)/(U_BODY*U_BODY);
            cP1 = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
            
            dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
            theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
            
            iBin = (int) (theta/dThetaBin) ;
            if (iBin == Nbin)
            iBin -= 1;
            cpBin[iBin] += cP ;
            cp1Bin[iBin] += cP1 ;
            thetaBinCounter[iBin] += 1 ;
          }
         }
       }
     }

MPI::COMM_WORLD.Reduce( cpBin, cpBinG ,Nbin, MPI::DOUBLE, MPI::SUM,0);
MPI::COMM_WORLD.Reduce( cp1Bin, cp1BinG ,Nbin, MPI::DOUBLE, MPI::SUM,0);
MPI::COMM_WORLD.Reduce( thetaBinCounter, thetaBinCounterG ,Nbin, MPI::INT, MPI::SUM,0);

if(uid == 0)
{
  
  char filename[50]; 
  
  std::ofstream cPfile ;
  sprintf(filename,"cpfiles/%d_%d.data",countR,uid);
  cPfile.open(filename,std::ios_base::app); 
//  	    		file.open(cdFile,std::ios_base::app);
 
  for(int i = 0; i<Nbin; i++)
  {    
  cPfile<<0.5*(thetaAngleBin[i] + thetaAngleBin[i+1])<<"\t"<< cpBinG[i]*(1.0/((double)thetaBinCounterG[i])) <<"\t"<< cpBinG[i]<< "\t"<< cp1BinG[i]*(1.0/((double)thetaBinCounterG[i])) <<"\t"<< cp1BinG[i]<< "\t"<<thetaBinCounterG[i]<<"   "<<P0<<"   " <<lbModel.theta0<<std::endl ;
  }
  
  cPfile.close();
}



}


   template <int N,int numblock, typename dataType1>
  void getCpNormal(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker, int FLUID, int SOLID, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius,double dr,dataType1 P0)
{ 
//   std::cout<<"("<<coord[0]<<","<<coord[0]<<","<<coord[2]<<")  "<<P0<<std::endl; 

  dataType1 rho, uX, uY, uZ, temp, P, cP,cP1;   
  dataType1 i1G, i2G, i3G, dist2 ;
    
  dataType1 fTemp[41] ;
  dataType1 U_BODY = U0 ;
  dataType1 theta(0.0);
    
  int i1 = myGrid.nB1;
  dataType1 fEq[41];//, fGrad[41];
//   dataType1 Pxx, Pyy, Pzz, Pxy, Pxz, Pyz;

  dataType1 inletP = 0.0, inlettheta = 0.0; 

  P0 = lbModel.theta0 ;// inletP;
          
  
  int Nbin = 90, iBin ; 
  int thetaBinCounter[Nbin], thetaBinCounterG[Nbin];
  dataType1 thetaAngleBin[Nbin+1], cpBin[Nbin], cpBinG[Nbin], cp1Bin[Nbin], cp1BinG[Nbin] ;
  dataType1 dist, dThetaBin = 180.0/(dataType1)Nbin;
 
  for(int i = 0; i<Nbin; i++){
   cpBin[i] = 0.0;
   cp1Bin[i] = 0.0;
   thetaBinCounter[i] = 0;
   cpBinG[i] = 0.0;
   cp1BinG[i] = 0.0;
   thetaBinCounterG[i] = 0; 
  }

  double inletPressure(0.0),inletPressureG(0.0);
  
  int count(0);
  

  for(int i=0; i<Nbin+1 ;i++)
    thetaAngleBin[i] = i*dThetaBin ;
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
      for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                  
      {                    
        for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--) 
        {
          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]);
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]);
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]);
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          if(dist <= radius+dr && dist > radius)	
          {
            copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
            getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

            
            P = rho * temp; 
//             std::cout<<P<<"  "<<P0<<"  "<<(P-P0)<<"   "<<(P-P0)/(U_BODY*U_BODY)<<std::endl;
            cP = 2.0*(P-P0)/(U_BODY*U_BODY);
            cP1 = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
            dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
            theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
            
            iBin = (int) (theta/dThetaBin) ;
            if (iBin == Nbin)
            iBin -= 1;
            cpBin[iBin] += cP ;
            cp1Bin[iBin] += cP1 ;
            thetaBinCounter[iBin] += 1 ;
          }

          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]) +0.5;
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]) +0.5;
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]) +0.5;
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          if(dist <= radius+dr && dist > radius)	
          {  
            copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
            getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

            P = rho * temp; 
            cP = 2.0*(P-P0)/(U_BODY*U_BODY);
            cP1 = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
            
            dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
            theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
            
            iBin = (int) (theta/dThetaBin) ;
            if (iBin == Nbin)
            iBin -= 1;
            cpBin[iBin] += cP ;
            cp1Bin[iBin] += cP1 ;
            thetaBinCounter[iBin] += 1 ;
          }
         }
       }
     }

MPI::COMM_WORLD.Reduce( cpBin, cpBinG ,Nbin, MPI::DOUBLE, MPI::SUM,0);
MPI::COMM_WORLD.Reduce( cp1Bin, cp1BinG ,Nbin, MPI::DOUBLE, MPI::SUM,0);
MPI::COMM_WORLD.Reduce( thetaBinCounter, thetaBinCounterG ,Nbin, MPI::INT, MPI::SUM,0);

if(uid == 0)
{
  
  char filename[50]; 
  
  std::ofstream cPfile ;
  sprintf(filename,"cpfilesNormal/%d_%d.data",countR,uid);
  cPfile.open(filename,std::ios_base::app); 
//  	    		file.open(cdFile,std::ios_base::app);
 
  for(int i = 0; i<Nbin; i++)
  {    
  cPfile<<0.5*(thetaAngleBin[i] + thetaAngleBin[i+1])<<"\t"<< cpBinG[i]*(1.0/((double)thetaBinCounterG[i])) <<"\t"<< cpBinG[i]<< "\t"<< cp1BinG[i]*(1.0/((double)thetaBinCounterG[i])) <<"\t"<< cp1BinG[i]<< "\t"<<thetaBinCounterG[i]<<"   "<<P0<<"   " <<lbModel.theta0<<std::endl ;
  }
  
  cPfile.close();
}



}

template <int N,int numblock, typename dataType1>
  void getCp_3pt(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker, int FLUID, int SOLID, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius)
{ 
  dataType1 rho, uX, uY, uZ, temp, P, cP;   
  dataType1 i1G, i2G, i3G, dist2 ;
    
  dataType1 fTemp[41] ;
  dataType1 U_BODY = U0 ;
  dataType1 theta(0.0);
    
  int i1 = myGrid.nB1;
  dataType1 fEq[41];//, fGrad[41];
//   dataType1 Pxx, Pyy, Pzz, Pxy, Pxz, Pyz;

  dataType1 inletP = 0.0, inlettheta = 0.0; 

  dataType1 P0 = lbModel.theta0 ;// inletP;
          
  
  int Nbin = 90, iBin ; 
  int thetaBinCounter[Nbin], thetaBinCounterG[Nbin];
  dataType1 thetaAngleBin[Nbin+1], cpBin[Nbin], cpBinG[Nbin] ;
  dataType1 dist, dr = 3.0, dThetaBin = 180.0/(dataType1)Nbin;
 
  for(int i = 0; i<Nbin; i++){
   cpBin[i] = 0.0;
   thetaBinCounter[i] = 0;
   cpBinG[i] = 0.0;
   thetaBinCounterG[i] = 0; 
  }

  
  
  
  for(int i=0; i<Nbin+1 ;i++)
    thetaAngleBin[i] = i*dThetaBin ;
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
      for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                  
      {                    
        for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--) 
        {
          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]);
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]);
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]);
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          if(dist <= radius+dr && dist > radius)	
          {
            copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
            getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

            
            P = rho * temp; 
            cP = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
            
            dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
            theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
            
            iBin = (int) (theta/dThetaBin) ;
            if (iBin == Nbin)
            iBin -= 1;
            cpBin[iBin] += cP ;
            thetaBinCounter[iBin] += 1 ;
          }

          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]) +0.5;
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]) +0.5;
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]) +0.5;
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          if(dist <= radius+dr && dist > radius)	
          {  
             copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
             getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

            P = rho * temp; 
            cP = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
            
            dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
            theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
            
            iBin = (int) (theta/dThetaBin) ;
            if (iBin == Nbin)
            iBin -= 1;
            cpBin[iBin] += cP ;
            thetaBinCounter[iBin] += 1 ;
          }
          
          }
  }
}
     
MPI::COMM_WORLD.Reduce( cpBin, cpBinG ,Nbin, MPI::DOUBLE, MPI::SUM,0);
MPI::COMM_WORLD.Reduce( thetaBinCounter, thetaBinCounterG ,Nbin, MPI::INT, MPI::SUM,0);

if(uid == 0)
{
  
  char filename[50]; 
  
  std::ofstream cPfile ;
  sprintf(filename,"cpfiles_3pt/%d_%d.data",countR,uid);
  cPfile.open(filename); 
  
  for(int i = 0; i<Nbin; i++)
  {    
  cPfile<<0.5*(thetaAngleBin[i] + thetaAngleBin[i+1])<<"\t"<< cpBinG[i]*(1.0/((double)thetaBinCounterG[i])) <<"\t"<< cpBinG[i]<< "\t"<<thetaBinCounterG[i] <<std::endl ;
  }
  
  cPfile.close();
}

}


template <int N,int numblock, typename dataType1>
  void printCPsphere(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker, int FLUID, int SOLID, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius,double dr)
{ 
  dataType1 rho, uX, uY, uZ, temp, P, cP;   
  dataType1 i1G, i2G, i3G, dist2 ;
    
  dataType1 fTemp[41] ;
  dataType1 U_BODY = U0 ;
  dataType1 theta(0.0);
    
  int i1 = myGrid.nB1;
  dataType1 fEq[41];//, fGrad[41];
//   dataType1 Pxx, Pyy, Pzz, Pxy, Pxz, Pyz;

  dataType1 inletP = 0.0, inlettheta = 0.0; 

  dataType1 P0 = lbModel.theta0 ;// inletP;
          
  
  int Nbin = 90, iBin ; 
  int thetaBinCounter[Nbin], thetaBinCounterG[Nbin];
  dataType1 thetaAngleBin[Nbin+1], cpBin[Nbin], cpBinG[Nbin] ;
  dataType1 dist , dThetaBin = 180.0/(dataType1)Nbin;
 
  for(int i = 0; i<Nbin; i++){
   cpBin[i] = 0.0;
   thetaBinCounter[i] = 0;
   cpBinG[i] = 0.0;
   thetaBinCounterG[i] = 0; 
  }

  
  
  
  for(int i=0; i<Nbin+1 ;i++)
    thetaAngleBin[i] = i*dThetaBin ;
    
    for (int i3 = myGrid.nE3; i3 >= myGrid.nB3; i3--)                   
    {                                                                
      for (int i2 = myGrid.nE2; i2 >= myGrid.nB2; i2--)                  
      {                    
        for (int i1 = myGrid.nE1; i1 >= myGrid.nB1; i1--) 
        {
          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]);
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]);
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]);
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          if(dist <= radius+dr && dist > radius)	
          {
            copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
            getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

            
            P = rho * temp; 
            cP = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
            
            dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
            theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
            
            iBin = (int) (theta/dThetaBin) ;
            if (iBin == Nbin)
            iBin -= 1;
            cpBin[iBin] += cP ;
            thetaBinCounter[iBin] += 1 ;
          }

          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]) +0.5;
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]) +0.5;
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]) +0.5;
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          if(dist <= radius+dr && dist > radius)	
          {  
             copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
             getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

            P = rho * temp; 
            cP = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
            
            dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
            theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
            
            iBin = (int) (theta/dThetaBin) ;
            if (iBin == Nbin)
            iBin -= 1;
            cpBin[iBin] += cP ;
            thetaBinCounter[iBin] += 1 ;
          }
          
          }
  }
}
     
MPI::COMM_WORLD.Reduce( cpBin, cpBinG ,Nbin, MPI::DOUBLE, MPI::SUM,0);
MPI::COMM_WORLD.Reduce( thetaBinCounter, thetaBinCounterG ,Nbin, MPI::INT, MPI::SUM,0);

if(uid == 0)
{
  
  char filename[50]; 
  
  std::ofstream cPfile ;
  sprintf(filename,"cpfiles/%d_%d.data",countR,uid);
  cPfile.open(filename); 
  
  for(int i = 0; i<Nbin; i++)
  {    
  cPfile<<0.5*(thetaAngleBin[i] + thetaAngleBin[i+1])<<"\t"<< cpBinG[i]*(1.0/((double)thetaBinCounterG[i])) <<"\t"<< cpBinG[i]<< "\t"<<thetaBinCounterG[i] <<std::endl ;
  }
  
  cPfile.close();
}

}

template <int N,int numblock, typename dataType1>
void getCp_markerList(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker, int countR, int *coord,  dataType1 cX, dataType1 cY, dataType1 cZ, int uid, double U0, int radius,double dr,dataType1 P0)
{ 
//   std::cout<<"("<<coord[0]<<","<<coord[1]<<","<<coord[2]<<")  "<<P0<<std::endl; 

  dataType1 rho, uX, uY, uZ, temp, P, cP,cP1;   
  dataType1 i1G, i2G, i3G, dist2 ;
    
  dataType1 fTemp[41] ;
  dataType1 U_BODY = U0 ;
  dataType1 theta(0.0);
    
  int i1 = myGrid.nB1;
  dataType1 fEq[41];//, fGrad[41];
//   dataType1 Pxx, Pyy, Pzz, Pxy, Pxz, Pyz;

  dataType1 inletP = 0.0, inlettheta = 0.0; 

//   dataType1 P0 = lbModel.theta0 ;// inletP;
          
  
  int Nbin = 720, iBin ; 
  int thetaBinCounter[Nbin], thetaBinCounterG[Nbin];
  dataType1 thetaAngleBin[Nbin+1], cpBin[Nbin], cpBinG[Nbin], cp1Bin[Nbin], cp1BinG[Nbin] ;
  dataType1 dist, dThetaBin = 180.0/(dataType1)Nbin;
 
  for(int i = 0; i<Nbin; i++){
   cpBin[i] = 0.0;
   cp1Bin[i] = 0.0;
   thetaBinCounter[i] = 0;
   cpBinG[i] = 0.0;
   cp1BinG[i] = 0.0;
   thetaBinCounterG[i] = 0; 
  }

  double inletPressure(0.0),inletPressureG(0.0);
  
  int count(0);
  

  for(int i=0; i<Nbin+1 ;i++)
    thetaAngleBin[i] = i*dThetaBin ;
    
        for(int i=0;i<nodeMarker.size();i++)
        {
          int i1 = nodeMarker[i].x;  
          int i2 = nodeMarker[i].y;  
          int i3 = nodeMarker[i].z;  
          i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]);
          i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]);
          i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]);
          
          dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          
          copyFromNodeSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
          getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);

          
          P = rho * temp; 
//             std::cout<<P<<"  "<<P0<<"  "<<(P-P0)<<"   "<<(P-P0)/(U_BODY*U_BODY)<<std::endl;
          cP = 2.0*(P-P0)/(U_BODY*U_BODY);
          cP1 = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
          dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
          theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
          
          iBin = (int) (theta/dThetaBin) ;
          if (iBin == Nbin)
          iBin -= 1;
          cpBin[iBin] += cP ;
          cp1Bin[iBin] += cP1 ;
          thetaBinCounter[iBin] += 1 ;
        }
        
        for(int i=0;i<cellMarker.size();i++)
        {        
           int i1 = cellMarker[i].x;  
           int i2 = cellMarker[i].y;  
           int i3 = cellMarker[i].z;  

           i1G = (dataType1)(i1 + (myGrid.nE1 - myGrid.nB1 + 1.0)*coord[0]) +0.5;
           i2G = (dataType1)(i2 + (myGrid.nE2 - myGrid.nB2 + 1.0)*coord[1]) +0.5;
           i3G = (dataType1)(i3 + (myGrid.nE3 - myGrid.nB3 + 1.0)*coord[2]) +0.5;
           
           dist = sqrt((i1G-cX)*(i1G-cX) + (i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
           
//            if(dist <= radius+dr && dist > radius)	
//            {  
             copyFromCellSinglePoint(lbModel,myGrid,i1,i2,i3,0);               
             getHydroMomentSinglePoint(lbModel, rho, uX, uY, uZ, temp);
 
             P = rho * temp; 
             cP = 2.0*(P-P0)/(U_BODY*U_BODY);
             cP1 = 2.0*(P-P0)/(rho*U_BODY*U_BODY);
             
             dist2 = sqrt((i2G-cY)*(i2G-cY) + (i3G-cZ)*(i3G-cZ));
             theta = atan2 (dist2,(cX-i1G))*180.0/M_PI ;
             
             iBin = (int) (theta/dThetaBin) ;
             if (iBin == Nbin)
             iBin -= 1;
             cpBin[iBin] += cP ;
             cp1Bin[iBin] += cP1 ;
             thetaBinCounter[iBin] += 1 ;
//            }
          }

MPI::COMM_WORLD.Reduce( cpBin, cpBinG ,Nbin, MPI::DOUBLE, MPI::SUM,0);
MPI::COMM_WORLD.Reduce( cp1Bin, cp1BinG ,Nbin, MPI::DOUBLE, MPI::SUM,0);
MPI::COMM_WORLD.Reduce( thetaBinCounter, thetaBinCounterG ,Nbin, MPI::INT, MPI::SUM,0);

if(uid == 0)
{
  
  char filename[50]; 
  
  std::ofstream cPfile ;
  sprintf(filename,"cpfiles/%d_%d.data",countR,uid);
  cPfile.open(filename,std::ios_base::app); 
//  	    		file.open(cdFile,std::ios_base::app);
 
  for(int i = 0; i<Nbin; i++)
  {    
  cPfile<<0.5*(thetaAngleBin[i] + thetaAngleBin[i+1])<<"\t"<< cpBinG[i]*(1.0/((double)thetaBinCounterG[i])) <<"\t"<< cpBinG[i]<< "\t"<< cp1BinG[i]*(1.0/((double)thetaBinCounterG[i])) <<"\t"<< cp1BinG[i]<< "\t"<<thetaBinCounterG[i]<<"   "<<P0<<"   " <<lbModel.theta0<<std::endl ;
  }
  
  cPfile.close();
}



}



template void getCp<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1,1,int> &, int ,int , int , int *,  double, double, double, int, double, int,double,double);
template void getCpNormal<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1,1,int> &, int ,int , int , int *,  double, double, double, int, double, int,double,double);
template void getCp_3pt<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1,1,int> &, int ,int , int , int *,  double, double, double, int, double, int);
template void printCPsphere<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,gridBCC3D<1,1,int> &, int ,int , int , int *,  double, double, double, int, double, int,double);
template void getInletPressure<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int *, double &);
template void getCp_markerList<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,std::vector< markerList<4,11,double> > &, std::vector< markerList<4,11,double> > &, int , int *,  double, double, double, int, double, int,double,double);

