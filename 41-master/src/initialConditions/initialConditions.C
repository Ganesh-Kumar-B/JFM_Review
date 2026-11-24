#include"initialConditions.h"
#include <random>
#include <cmath>
#include <limits>
#include <immintrin.h>
/*! \brief Initialise the Grid with Density 1 and  \f$ \theta_0 \f$ and Zero velocity  
 */  

//   // // // Initialise the Grid with Density 1 and theta0 and Zero velocity   
//   template <int N,int numblock, typename dataType1>
//   void initialConditions(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,dataType1 u_inlet,int FLUID,dataType1  *rho,dataType1 *uX,dataType1 *uY,dataType1 *uZ,dataType1 *theta)
//   {
//     for(int k=0; k<myGrid.n3;k++)
//     {  
//       for(int j=0; j<myGrid.n2;j++)
//       {  
//         for(int i=0; i<myGrid.n1;i=i+4)
//         {
//           for(int index=0;index<VECT_LENGTH;index++)
//           {      
//               rho[index]   = 1.0;
//               uX[index]    = u_inlet;//0.0;//0.0;//u_inlet;
//               uY[index]    = 0.0;
//               uZ[index]    = 0.0;
//               theta[index] = lbModel.theta0;    
//           }
//           getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta); 
//           copyToNode(lbModel,myGrid,VECT_LENGTH,i,j,k);
//         }
//       }
//     }
//     
//     for(int k=0; k<myGrid.n3;k++)
//     {  
//       for(int j=0; j<myGrid.n2;j++)
//       {  
//         for(int i=0; i<myGrid.n1;i=i+4)
//         {
//           for(int index=0;index<VECT_LENGTH;index++)
//           {                  
//               rho[index]   = 1.0;
//               uX[index]    = u_inlet;//0.0;//u_inlet;//0.0;//u_inlet;
//               uY[index]    = 0.0;
//               uZ[index]    = 0.0;
//               theta[index] = lbModel.theta0;             
//           }
//           getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta); 
//           copyToCell(lbModel,myGrid,VECT_LENGTH,i,j,k);
//         }
//       }          
//     } 
//     
//     
//   }
//   

  template <int N,int numblock, typename dataType1>
  void initializeVortexRing(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,dataType1 u_inlet,dataType1 gamma0, dataType1 sigma0, dataType1 vortexRadius,dataType1 distanceBetweenRingsByR0, int *coord,int nP1,int nP2,int nP3)
  {
    dataType1 x,y,z;
    int n1 = myGrid.m1;
    int n2 = myGrid.m2;
    int n3 = myGrid.m3;
    dataType1 *rho,*uX,*uY,*uZ,*theta; 
    rho   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    theta = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
  

    dataType1 delx = 0.250;  // shift to make the singularily not land on the point -- used only in the x and y direction 
    dataType1 sigma = 0.0, uSigma = 0.0, zeta = 0.0;
    dataType1 phi = 0.0, sigmaBysigma0 = 0.0;

    int n1Centre = n1*nP1 / 2;
    int n2Centre = n2*nP2 / 2;
    int n3Centre = n3*nP3 / 2;

    x = static_cast<dataType1>(n1Centre) - 3.5 - delx ;
    y = static_cast<dataType1>(n2Centre) - 3.5 - delx ;
    z = static_cast<dataType1>(n3Centre) - 3.5 ;

    z = z - (distanceBetweenRingsByR0/2.0)*vortexRadius;

    if(coord[0] == 0 && coord[1] == 0 && coord [2] == 0 ){
      std::cout<<"Centre of First Ring      : ("<<x<<","<<y<<","<<z<<")"<<std::endl;
    }

    z = z + (distanceBetweenRingsByR0)*vortexRadius;

    if(coord[0] == 0 && coord[1] == 0 && coord [2] == 0 ){
      std::cout<<"Centre of second Ring     : ("<<x<<","<<y<<","<<z<<")"<<std::endl;
    }

    for(int k=myGrid.nB3; k<=myGrid.nE3;k++)
    {  
      for(int j=myGrid.nB2; j<=myGrid.nE2;j++)
      {  
        for(int i=myGrid.nB1; i<=myGrid.nE1;i=i+4)
        { 
          for(int index=0;index<VECT_LENGTH;index++)
          {   
            
            x = static_cast<dataType1>(i +index)-  0.5  + static_cast<dataType1>(n1*coord[0]) + delx - static_cast<dataType1>(n1Centre) ;
            y = static_cast<dataType1>(j)       -  0.5  + static_cast<dataType1>(n2*coord[1]) + delx - static_cast<dataType1>(n2Centre) ;
            z = static_cast<dataType1>(k)       -  0.5  + static_cast<dataType1>(n3*coord[2])        - static_cast<dataType1>(n3Centre) ;

            // ///////First Vortex Ring
            z = z - (distanceBetweenRingsByR0/2.0)*vortexRadius;
            
            sigma = sqrt(z*z + (sqrt(x*x + y*y) - vortexRadius)*(sqrt(x*x + y*y) - vortexRadius));

            
            sigmaBysigma0 = sigma/sigma0;
            
            uSigma = (gamma0/(2.0*M_PI *sigma * sigma))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));



            // if(sigmaBysigma0 < 0.5){
             
            //   uSigma = (gamma0/(2.0*M_PI))(pow(sigma, 1)/pow(sigma0,2) - pow(sigma, 3)/pow(sigma0,4) + pow(sigma, 5)/pow(sigma0, 6) - pow(sigma, 7)/pow(sigma0, 8)  );

            // }
            // else{

            //   uSigma = (gamma0/(2.0*M_PI*sigma ))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));
            
            // }
            





            phi = atan2(y,x);
            zeta = atan2(z,(sqrt(x*x + y*y) - vortexRadius));

            rho[index] = 1.0;
            uX[index] = - uSigma*sigma*sin(zeta)* cos(phi);
            uY[index] = - uSigma*sigma*sin(zeta)* sin(phi);
            uZ[index] =   uSigma*sigma*cos(zeta);
            theta[index] = lbModel.theta0;

            //---------Second Vortex Ring
            z = z + (distanceBetweenRingsByR0)*vortexRadius;


            sigma = sqrt(z*z + (sqrt(x*x + y*y) - vortexRadius)*(sqrt(x*x + y*y) - vortexRadius));
            
            sigmaBysigma0 = sigma/sigma0;

            uSigma = -(gamma0/(2.0*M_PI*sigma *sigma ))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));
            


            phi = atan2(y,x);
            zeta = atan2(z,(sqrt(x*x + y*y) - vortexRadius));

            rho[index] = 1.0;
            uX[index] += - uSigma*sigma*sin(zeta)* cos(phi);
            uY[index] += - uSigma*sigma*sin(zeta)* sin(phi);
            uZ[index] +=   uSigma*sigma*cos(zeta);
            theta[index] = lbModel.theta0;
           
          }
          getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta); 
          copyToNode(lbModel,myGrid,VECT_LENGTH,i,j,k);   
        }
      }
    }
    
    
    //Cells
    for(int k=myGrid.nB3; k<=myGrid.nE3;k++)
    {  
      for(int j=myGrid.nB2; j<=myGrid.nE2;j++)
      {  
        for(int i=myGrid.nB1; i<=myGrid.nE1;i=i+4)
        { 
          for(int index=0;index<VECT_LENGTH;index++)
          {   
            

            x = (static_cast<dataType1>(i +index)  + static_cast<dataType1>(n1*coord[0]) + delx - static_cast<dataType1>(n1Centre)) ;
            y = (static_cast<dataType1>(j)         + static_cast<dataType1>(n2*coord[1]) + delx - static_cast<dataType1>(n2Centre)) ;
            z = (static_cast<dataType1>(k)         + static_cast<dataType1>(n3*coord[2])        - static_cast<dataType1>(n3Centre)) ;

            /////////First Vortex Ring
            z = z - (distanceBetweenRingsByR0/2.0)*vortexRadius;

            sigma = sqrt(z*z + (sqrt(x*x + y*y) - vortexRadius)*(sqrt(x*x + y*y) - vortexRadius));
            
            sigmaBysigma0 = sigma/sigma0;

            uSigma = (gamma0/(2.0*M_PI *sigma * sigma))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));


            // if(sigmaBysigma0 < 0.5){
             
            //   uSigma = (gamma0/(2.0*M_PI))(pow(sigma, 1)/pow(sigma0,2) - pow(sigma, 3)/pow(sigma0,4) + pow(sigma, 5)/pow(sigma0, 6) - pow(sigma, 7)/pow(sigma0, 8)  );

            // }
            // else{

            //   uSigma = (gamma0/(2.0*M_PI*sigma ))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));
            
            // }


            phi = atan2(y,x);
            zeta = atan2(z,(sqrt(x*x + y*y) - vortexRadius));

            rho[index] = 1.0;
            uX[index] = - uSigma*sigma*sin(zeta)* cos(phi);
            uY[index] = - uSigma*sigma*sin(zeta)* sin(phi);
            uZ[index] =   uSigma*sigma*cos(zeta);
            theta[index] = lbModel.theta0;


            // /////----------Second Vortex Ring
            z = z + (distanceBetweenRingsByR0)*vortexRadius;


            sigma = sqrt(z*z + (sqrt(x*x + y*y) - vortexRadius)*(sqrt(x*x + y*y) - vortexRadius));
            
            sigmaBysigma0 = sigma/sigma0;

            uSigma =  -(gamma0/(2.0*M_PI *sigma *sigma))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));



            phi = atan2(y,x);
            zeta = atan2(z,(sqrt(x*x + y*y) - vortexRadius));

            rho[index]   = 1.0;
            uX[index]   += - uSigma*sigma*sin(zeta)* cos(phi);
            uY[index]   += - uSigma*sigma*sin(zeta)* sin(phi);
            uZ[index]   +=   uSigma*sigma*cos(zeta);
            theta[index] = lbModel.theta0;

          }
          getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta); 
          copyToCell(lbModel,myGrid,VECT_LENGTH,i,j,k);  
        }
      }
    }
  }   
  


  // template <int N,int numblock, typename dataType1>
  // void initializeVortexRingWithPerturbation(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,dataType1 u_inlet,dataType1 gamma0, dataType1 sigma0, dataType1 vortexCoreRatio,
  //                                           dataType1 vortexRadius,dataType1 distanceBetweenRingsByR0, dataType1 perturbationAmplitude, dataType1 perturbationWaveNumber , dataType1 axialDistance,
  //                                           int *coord,int nP1,int nP2,int nP3)
  // {
  //   dataType1 x,y,z;
  //   int n1 = myGrid.m1;
  //   int n2 = myGrid.m2;
  //   int n3 = myGrid.m3;
  //   dataType1 *rho,*uX,*uY,*uZ,*theta; 
  //   rho   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
  //   uX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
  //   uY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
  //   uZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
  //   theta = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
  

  //   dataType1 delx = 0.250;  // shift to make the singularily not land on the point -- used only in the x and y direction 
  //   dataType1 sigma = 0.0, uSigma = 0.0, zeta = 0.0;
  //   dataType1 phi = 0.0, sigmaBysigma0 = 0.0;

  //   int n1Centre = n1*nP1 / 2;
  //   int n2Centre = n2*nP2 / 2;
  //   int n3Centre = n3*nP3 / 2;

  //   x = static_cast<dataType1>(n1Centre) - 3.5 - delx ;
  //   y = static_cast<dataType1>(n2Centre) - 3.5 - delx ;
  //   z = static_cast<dataType1>(n3Centre) - 3.5 ;

  //   z = z - (distanceBetweenRingsByR0/2.0)*vortexRadius;

  //   if(coord[0] == 0 && coord[1] == 0 && coord [2] == 0 ){
  //     std::cout<<"Centre of First Ring      : ("<<x<<","<<y<<","<<z<<")"<<std::endl;
  //   }

  //   z = z + (distanceBetweenRingsByR0)*vortexRadius;

  //   if(coord[0] == 0 && coord[1] == 0 && coord [2] == 0 ){
  //     std::cout<<"Centre of second Ring     : ("<<x<<","<<y<<","<<z<<")"<<std::endl;
  //   }

  //   for(int k=myGrid.nB3; k<=myGrid.nE3;k++)
  //   {  
  //     for(int j=myGrid.nB2; j<=myGrid.nE2;j++)
  //     {  
  //       for(int i=myGrid.nB1; i<=myGrid.nE1;i=i+4)
  //       { 
  //         for(int index=0;index<VECT_LENGTH;index++)
  //         {   
            
  //           x = static_cast<dataType1>(i +index)-  0.5  + static_cast<dataType1>(n1*coord[0]) + delx - static_cast<dataType1>(n1Centre) ;
  //           y = static_cast<dataType1>(j)       -  0.5  + static_cast<dataType1>(n2*coord[1]) + delx - static_cast<dataType1>(n2Centre) ;
  //           z = static_cast<dataType1>(k)       -  0.5  + static_cast<dataType1>(n3*coord[2])        - static_cast<dataType1>(n3Centre) ;


  //           // ///////First Vortex Ring
  //           z = z - (distanceBetweenRingsByR0/2.0)*vortexRadius;
  //           y = y - axialDistance;
            
  //           phi = atan2(y,x);
  //           sigma = sqrt(z*z + (sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi))*(sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi)));

            
  //           sigmaBysigma0 = sigma/sigma0;
            
  //           uSigma = (gamma0/(2.0*M_PI *sigma * sigma))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));



  //           phi = atan2(y,x);
  //           zeta = atan2(z,(sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi)));

  //           rho[index] = 1.0;
  //           uX[index] = - uSigma*sigma*sin(zeta)* cos(phi);
  //           uY[index] = - uSigma*sigma*sin(zeta)* sin(phi);
  //           uZ[index] =   uSigma*sigma*cos(zeta);
  //           theta[index] = lbModel.theta0;

  //           //---------Second Vortex Ring
  //           z = z + (distanceBetweenRingsByR0)*vortexRadius;
  //           y = y + axialDistance;

  //           phi = atan2(y,x);
  //           sigma = sqrt(z*z + (sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi))*(sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi)));
            
  //           sigmaBysigma0 = sigma/(vortexCoreRatio*sigma0);

  //           uSigma = -(gamma0/(2.0*M_PI*sigma *sigma ))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));
            


  //           phi = atan2(y,x);
  //           zeta = atan2(z,(sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi)));

  //           rho[index] = 1.0;
  //           uX[index] += - uSigma*sigma*sin(zeta)* cos(phi);
  //           uY[index] += - uSigma*sigma*sin(zeta)* sin(phi);
  //           uZ[index] +=   uSigma*sigma*cos(zeta);
  //           theta[index] = lbModel.theta0;
           
  //         }
  //         getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta); 
  //         copyToNode(lbModel,myGrid,VECT_LENGTH,i,j,k);   
  //       }
  //     }
  //   }
    
    
  //   //Cells
  //   for(int k=myGrid.nB3; k<=myGrid.nE3;k++)
  //   {  
  //     for(int j=myGrid.nB2; j<=myGrid.nE2;j++)
  //     {  
  //       for(int i=myGrid.nB1; i<=myGrid.nE1;i=i+4)
  //       { 
  //         for(int index=0;index<VECT_LENGTH;index++)
  //         {   
            

  //           x = (static_cast<dataType1>(i +index)  + static_cast<dataType1>(n1*coord[0]) + delx - static_cast<dataType1>(n1Centre)) ;
  //           y = (static_cast<dataType1>(j)         + static_cast<dataType1>(n2*coord[1]) + delx - static_cast<dataType1>(n2Centre)) ;
  //           z = (static_cast<dataType1>(k)         + static_cast<dataType1>(n3*coord[2])        - static_cast<dataType1>(n3Centre)) ;

  //           // ///////First Vortex Ring
  //           z = z - (distanceBetweenRingsByR0/2.0)*vortexRadius;
  //           y = y - axialDistance;


  //           phi = atan2(y,x);
  //           sigma = sqrt(z*z + (sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi))*(sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi)));

            
  //           sigmaBysigma0 = sigma/sigma0;
            
  //           uSigma = (gamma0/(2.0*M_PI *sigma * sigma))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));



  //           phi = atan2(y,x);
  //           zeta = atan2(z,(sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi)));

  //           rho[index] = 1.0;
  //           uX[index] = - uSigma*sigma*sin(zeta)* cos(phi);
  //           uY[index] = - uSigma*sigma*sin(zeta)* sin(phi);
  //           uZ[index] =   uSigma*sigma*cos(zeta);
  //           theta[index] = lbModel.theta0;

  //           //---------Second Vortex Ring
  //           z = z + (distanceBetweenRingsByR0)*vortexRadius;
  //           y = y + axialDistance;


  //           phi = atan2(y,x);
  //           sigma = sqrt(z*z + (sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi))*(sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi)));
            
  //           sigmaBysigma0 = sigma/(vortexCoreRatio*sigma0);

  //           uSigma = -(gamma0/(2.0*M_PI*sigma *sigma ))*(1.0 - exp( - sigmaBysigma0* sigmaBysigma0 ));
            


  //           phi = atan2(y,x);
  //           zeta = atan2(z,(sqrt(x*x + y*y) - vortexRadius + perturbationAmplitude * sin(perturbationWaveNumber*phi)));

  //           rho[index] = 1.0;
  //           uX[index] += - uSigma*sigma*sin(zeta)* cos(phi);
  //           uY[index] += - uSigma*sigma*sin(zeta)* sin(phi);
  //           uZ[index] +=   uSigma*sigma*cos(zeta);
  //           theta[index] = lbModel.theta0;

  //         }
  //         getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta); 
  //         copyToCell(lbModel,myGrid,VECT_LENGTH,i,j,k);  
  //       }
  //     }
  //   }
  // }   


      template <int N,int numblock, typename dataType1>
  void initialConditions(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,dataType1 u_inlet,int FLUID,int nP2, int *coord)
  {
    dataType1 *rho,*uX,*uY,*uZ,*theta; 
    rho   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    theta = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    
    dataType1 halfY =  myGrid.m2*nP2*0.5;
    
    for(int k=0; k<myGrid.n3;k++)
    {  
      for(int j=0; j<myGrid.n2;j++)
      {  
        for(int i=0; i<myGrid.n1;i=i+4)
        {
          for(int index=0;index<VECT_LENGTH;index++)
          {      
            dataType1 yGlobal = (static_cast<dataType1>(j) + myGrid.m2*coord[1]) - halfY - myGrid.nB2; //  /static_cast<dataType1>(n2*nP2);
                      
            if(marker(i+index,j,k,0,0,0) != FLUID)
            {
              rho[index]   = 3.0;
              uX[index]    = 0.0;
              uY[index]    = 0.0;
              uZ[index]    = 0.0;
              theta[index] = lbModel.theta0;             
            }
            else
            {
              rho[index]   = 1.0;
              uX[index]    = u_inlet*(1.0 - (yGlobal*yGlobal)/(halfY*halfY) ) ;//0.0;//0.0;//0.0;//u_inlet;
              uY[index]    = 0.0;
              uZ[index]    = 0.0;
              theta[index] = lbModel.theta0;    
            }
          }
          getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta); 
          copyToNode(lbModel,myGrid,VECT_LENGTH,i,j,k);
        }
      }          
    }
    
    for(int k=0; k<myGrid.n3;k++)
    {  
      for(int j=0; j<myGrid.n2;j++)
      {  
        for(int i=0; i<myGrid.n1;i=i+4)
        {
          for(int index=0;index<VECT_LENGTH;index++)
          {       
            dataType1 yGlobal = (static_cast<dataType1>(j) + myGrid.m2*coord[1]) + 0.5 - halfY - myGrid.nB2; //  /static_cast<dataType1>(n2*nP2);                     
            if(marker(i+index,j,k,0,1,0) != FLUID)
            {
              rho[index]   = 3.0;
              uX[index]    = 0.0;
              uY[index]    = 0.0;
              uZ[index]    = 0.0;
              theta[index] = lbModel.theta0;             
            }
            else
            {
              rho[index]   = 1.0;
              uX[index]    = u_inlet*(1.0 - (yGlobal*yGlobal)/(halfY*halfY) ) ;;//0.0;//u_inlet;//0.0;//u_inlet;//0.0;//u_inlet;
              uY[index]    = 0.0;
              uZ[index]    = 0.0;
              theta[index] = lbModel.theta0;             
            }
          }
          getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta); 
          copyToCell(lbModel,myGrid,VECT_LENGTH,i,j,k);
        }
      }          
    } 
    
    
  }
  

template <int N,int numblock, typename dataType1>
void initializeVortexRingWithPerturbation(
    lbmRD3Q41<dataType1> &lbModel,
    gridBCC3D<N, numblock, dataType1> &myGrid,
    int VECT_LENGTH,
    dataType1 u_inlet,
    dataType1 gamma0,
    dataType1 sigma0,
    dataType1 vortexCoreRatio,
    dataType1 vortexRadius,
    dataType1 distanceBetweenRingsByR0,
    dataType1 perturbationAmplitude,
    dataType1 perturbationWaveNumber,
    dataType1 axialDistance,
    int *coord,
    int nP1,
    int nP2,
    int nP3)
{
    dataType1 x,y,z;

    int n1 = myGrid.m1;
    int n2 = myGrid.m2;
    int n3 = myGrid.m3;

    dataType1 *rho,*uX,*uY,*uZ,*theta;

    rho   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1),32);
    uX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1),32);
    uY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1),32);
    uZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1),32);
    theta = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1),32);


    // =========================================================
    // PERTURBATION PARAMETERS FROM MISHRA et al. (2021)
    // =========================================================

    const int nModes = 20;
    const int nSym = 5;

    dataType1 amplitudeRing1[nModes];
    dataType1 amplitudeRing2[nModes];

    dataType1 phaseRing1[nModes];
    dataType1 phaseRing2[nModes];

    // Fixed seed: identical perturbation arrays on every MPI rank.
    std::mt19937 generator(12345);

    // Gaussian amplitudes with variance = 3 x 10^-3.
    std::normal_distribution<double> gaussian(
        0.0, std::sqrt(3.0e-3));

    // Random phases between 0 and 2*pi.
    std::uniform_real_distribution<double> uniformPhase(
        0.0, 2.0*M_PI);

    for(int q=0; q<nModes; q++)
    {
        amplitudeRing1[q] = static_cast<dataType1>(gaussian(generator));
        phaseRing1[q] = static_cast<dataType1>(uniformPhase(generator));

        amplitudeRing2[q] = static_cast<dataType1>(gaussian(generator));
        phaseRing2[q] = static_cast<dataType1>(uniformPhase(generator));
    }


    // =========================================================
    // LOCAL LAMBDA: AZIMUTHAL PERTURBATION
    // =========================================================

    auto calculatePerturbation =
        [&](dataType1 phi,
            dataType1 *amplitude,
            dataType1 *phase) -> dataType1
    {
        dataType1 deltaR = 0.0;

        for(int q=1; q<=nModes; q++)
        {
            int m = q*nSym;

            deltaR += amplitude[q-1] *
                      std::sin(m*(phi + phase[q-1]));
        }

        // Convert normalized radial perturbation into lattice units.
        return vortexRadius*deltaR;
    };


    // =========================================================
    // LOCAL LAMBDA: LAMB-OSEEN VELOCITY
    // =========================================================

    auto lambOseenVelocity =
        [](dataType1 gamma,
           dataType1 sigma,
           dataType1 coreRadius) -> dataType1
    {
        dataType1 sigma2 = sigma*sigma;
        dataType1 core2 = coreRadius*coreRadius;

        if(sigma2 < 16.0*
           std::numeric_limits<dataType1>::epsilon()*core2)
        {
            return gamma/(2.0*M_PI*core2);
        }

        return (gamma/(2.0*M_PI*sigma2))*
               (-std::expm1(-sigma2/core2));
    };


    // Old arguments retained for compatibility.
    // The paper-based perturbation replaces these two parameters.

    (void)perturbationAmplitude;
    (void)perturbationWaveNumber;
    (void)u_inlet;


    // =========================================================
    // GRID CENTRE
    // =========================================================

    dataType1 sigma = 0.0;
    dataType1 uSigma = 0.0;
    dataType1 zeta = 0.0;
    dataType1 phi = 0.0;

    dataType1 deltaR = 0.0;
    dataType1 radialOffset = 0.0;

    int n1Centre = n1*nP1/2;
    int n2Centre = n2*nP2/2;
    int n3Centre = n3*nP3/2;

    dataType1 delx = 0.250;

    x = static_cast<dataType1>(n1Centre)-3.5-delx;
    y = static_cast<dataType1>(n2Centre)-3.5-delx;
    z = static_cast<dataType1>(n3Centre)-3.5;


    // =========================================================
    // INITIAL RING CENTRES
    // =========================================================

    z = z-(distanceBetweenRingsByR0/2.0)*vortexRadius;

    if(coord[0]==0 && coord[1]==0 && coord[2]==0)
    {
        std::cout<<"Centre of First Ring : ("
                 <<x<<","<<y<<","<<z<<")"<<std::endl;
    }

    z = z+(distanceBetweenRingsByR0)*vortexRadius;

    if(coord[0]==0 && coord[1]==0 && coord[2]==0)
    {
        std::cout<<"Centre of Second Ring : ("
                 <<x<<","<<y<<","<<z<<")"<<std::endl;
    }


    // =========================================================
    // NODE INITIALIZATION
    // =========================================================

    for(int k=myGrid.nB3; k<=myGrid.nE3; k++)
    {
        for(int j=myGrid.nB2; j<=myGrid.nE2; j++)
        {
            for(int i=myGrid.nB1; i<=myGrid.nE1; i=i+4)
            {
                for(int index=0; index<VECT_LENGTH; index++)
                {
                    x = static_cast<dataType1>(i+index)
                        -0.5
                        +static_cast<dataType1>(n1*coord[0])
                        +delx-static_cast<dataType1>(n1Centre);

                    y = static_cast<dataType1>(j)
                        -0.5
                        +static_cast<dataType1>(n2*coord[1])
                        +delx-static_cast<dataType1>(n2Centre);

                    z = static_cast<dataType1>(k)
                        -0.5
                        +static_cast<dataType1>(n3*coord[2])
                        -static_cast<dataType1>(n3Centre);


                    // -------------------------------------------------
                    // FIRST VORTEX RING (+Gamma)
                    // -------------------------------------------------

                    z = z-(distanceBetweenRingsByR0/2.0)*vortexRadius;
                    y = y-axialDistance;

                    phi = std::atan2(y,x);

                    deltaR = calculatePerturbation(
                        phi,amplitudeRing1,phaseRing1);

                    radialOffset =
                        std::sqrt(x*x+y*y)-vortexRadius-deltaR;

                    sigma = std::sqrt(
                        z*z+radialOffset*radialOffset);

                    uSigma = lambOseenVelocity(
                        gamma0,sigma,sigma0);

                    zeta = std::atan2(z,radialOffset);

                    rho[index] = 1.0;

                    uX[index] =
                        -uSigma*sigma*std::sin(zeta)*std::cos(phi);

                    uY[index] =
                        -uSigma*sigma*std::sin(zeta)*std::sin(phi);

                    uZ[index] =
                         uSigma*sigma*std::cos(zeta);

                    theta[index] = lbModel.theta0;


                    // -------------------------------------------------
                    // SECOND VORTEX RING (-Gamma)
                    // -------------------------------------------------

                    z = z+(distanceBetweenRingsByR0)*vortexRadius;
                    y = y+axialDistance;

                    phi = std::atan2(y,x);

                    deltaR = calculatePerturbation(
                        phi,amplitudeRing2,phaseRing2);

                    radialOffset =
                        std::sqrt(x*x+y*y)-vortexRadius-deltaR;

                    sigma = std::sqrt(
                        z*z+radialOffset*radialOffset);

                    uSigma = lambOseenVelocity(
                        -gamma0,sigma,vortexCoreRatio*sigma0);

                    zeta = std::atan2(z,radialOffset);

                    uX[index] +=
                        -uSigma*sigma*std::sin(zeta)*std::cos(phi);

                    uY[index] +=
                        -uSigma*sigma*std::sin(zeta)*std::sin(phi);

                    uZ[index] +=
                         uSigma*sigma*std::cos(zeta);

                    theta[index] = lbModel.theta0;
                }

                getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta);

                copyToNode(lbModel,myGrid,VECT_LENGTH,i,j,k);
            }
        }
    }


    // =========================================================
    // CELL INITIALIZATION
    // =========================================================

    for(int k=myGrid.nB3; k<=myGrid.nE3; k++)
    {
        for(int j=myGrid.nB2; j<=myGrid.nE2; j++)
        {
            for(int i=myGrid.nB1; i<=myGrid.nE1; i=i+4)
            {
                for(int index=0; index<VECT_LENGTH; index++)
                {
                    x = static_cast<dataType1>(i+index)
                        +static_cast<dataType1>(n1*coord[0])
                        +delx-static_cast<dataType1>(n1Centre);

                    y = static_cast<dataType1>(j)
                        +static_cast<dataType1>(n2*coord[1])
                        +delx-static_cast<dataType1>(n2Centre);

                    z = static_cast<dataType1>(k)
                        +static_cast<dataType1>(n3*coord[2])
                        -static_cast<dataType1>(n3Centre);


                    // -------------------------------------------------
                    // FIRST VORTEX RING (+Gamma)
                    // -------------------------------------------------

                    z = z-(distanceBetweenRingsByR0/2.0)*vortexRadius;
                    y = y-axialDistance;

                    phi = std::atan2(y,x);

                    deltaR = calculatePerturbation(
                        phi,amplitudeRing1,phaseRing1);

                    radialOffset =
                        std::sqrt(x*x+y*y)-vortexRadius-deltaR;

                    sigma = std::sqrt(
                        z*z+radialOffset*radialOffset);

                    uSigma = lambOseenVelocity(
                        gamma0,sigma,sigma0);

                    zeta = std::atan2(z,radialOffset);

                    rho[index] = 1.0;

                    uX[index] =
                        -uSigma*sigma*std::sin(zeta)*std::cos(phi);

                    uY[index] =
                        -uSigma*sigma*std::sin(zeta)*std::sin(phi);

                    uZ[index] =
                         uSigma*sigma*std::cos(zeta);

                    theta[index] = lbModel.theta0;


                    // -------------------------------------------------
                    // SECOND VORTEX RING (-Gamma)
                    // -------------------------------------------------

                    z = z+(distanceBetweenRingsByR0)*vortexRadius;
                    y = y+axialDistance;

                    phi = std::atan2(y,x);

                    deltaR = calculatePerturbation(
                        phi,amplitudeRing2,phaseRing2);

                    radialOffset =
                        std::sqrt(x*x+y*y)-vortexRadius-deltaR;

                    sigma = std::sqrt(
                        z*z+radialOffset*radialOffset);

                    uSigma = lambOseenVelocity(
                        -gamma0,sigma,vortexCoreRatio*sigma0);

                    zeta = std::atan2(z,radialOffset);

                    uX[index] +=
                        -uSigma*sigma*std::sin(zeta)*std::cos(phi);

                    uY[index] +=
                        -uSigma*sigma*std::sin(zeta)*std::sin(phi);

                    uZ[index] +=
                         uSigma*sigma*std::cos(zeta);

                    theta[index] = lbModel.theta0;
                }

                getFEq(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta);

                copyToCell(lbModel,myGrid,VECT_LENGTH,i,j,k);
            }
        }
    }


    // =========================================================
    // FREE MEMORY
    // =========================================================

    _mm_free(rho);
    _mm_free(uX);
    _mm_free(uY);
    _mm_free(uZ);
    _mm_free(theta);
}

  
  template void initialConditions(lbmRD3Q41<double> &lbModel, gridBCC3D<4, 11, double> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,double u_inlet,int FLUID,int nP2, int *coord);      
//   // Explicit definitions
//   template void initialConditions(lbmRD3Q41<double> &lbModel, gridBCC3D<4, 11, double> &myGrid,gridBCC3D<1, 1, int> &marker,int VECT_LENGTH,double u_inlet,int FLUID,double *,double *,double *,double *,double *);  
  template void initializeVortexRing(lbmRD3Q41<double> &lbModel, gridBCC3D<4, 11, double> &myGrid,int VECT_LENGTH,double u_inlet, double gamma0, double sigma0, double vortexRadius, double distanceBetweenRingsByR0,int *coord,int nP1,int nP2,int nP3);

  template void initializeVortexRingWithPerturbation(lbmRD3Q41<double> &lbModel, gridBCC3D<4, 11, double> &myGrid,int VECT_LENGTH,double u_inlet, double gamma0, double sigma0, double vortexCoreRatio, double vortexRadius, double distanceBetweenRingsByR0,double perturbationAmplitude, double perturbationWaveNumber , double axialDistance,
                                                    int *coord,int nP1,int nP2,int nP3);

