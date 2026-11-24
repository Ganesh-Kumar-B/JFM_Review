#include"inletOutlet.h"

template <int N,int numblock, typename dataType1>
void X1BeginInlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid, dataType1 u_inlet, dataType1 cs,int step,int VECT_LENGTH,dataType1  *rho,dataType1 *uX,dataType1 *uY,dataType1 *uZ,dataType1 *theta,dataType1 *Pxx,dataType1 *Pyy,dataType1 *Pzz,dataType1 *Pxy,dataType1 *Pyz,dataType1 *Pzx, dataType1  *rhoI,dataType1 *uXI,dataType1 *uYI,dataType1 *uZI,dataType1 *thetaI,dataType1 *PxxI,dataType1 *PyyI,dataType1 *PzzI,dataType1 *PxyI,dataType1 *PyzI,dataType1 *PzxI,dataType1 *grad)    
{
//     dataType1 grad[lbModel.dvN];      
    for (int k =0; k <  myGrid.n3; k++) 
    {
        for (int j =0; j <  myGrid.n2; j++)  
        {        
            copyFromNode(lbModel,myGrid,VECT_LENGTH,myGrid.nB1,j,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx);  
            
            for(int i=0;i<2;i++)
            {
                uXI   [i] = u_inlet/rho[i];
                double diff = rho[i] * (lbModel.theta0 - theta[i]);
                PxxI  [i] = Pxx[i] - rho[i] * uX[i]*uX[i] + diff + rho[i]* uXI[i] * uXI[i] ; 
                PyyI  [i] = Pyy[i] - rho[i] * uY[i]*uY[i] + diff                            ;
                PzzI  [i] = Pzz[i] - rho[i] * uZ[i]*uZ[i] + diff                            ;
                PxyI  [i] = Pxy[i] - rho[i] * uX[i]*uY[i]                                   ;
                PyzI  [i] = Pyz[i] - rho[i] * uY[i]*uZ[i]                                   ;
                PzxI  [i] = Pzx[i] - rho[i] * uZ[i]*uX[i]                                   ;
            }
            
            getGradThermalSinglePoint(lbModel, rho[0],uXI[0],0.0,0.0,lbModel.theta0,PxxI[0],PyyI[0],PzzI[0],PxyI[0],PyzI[0],PzxI[0],grad);
            copyFromArrayToNode(lbModel,grad, myGrid,myGrid.nB1-2,j,k);
            
            getGradThermalSinglePoint(lbModel, rho[1],uXI[1],0.0,0.0,lbModel.theta0,PxxI[1],PyyI[1],PzzI[1],PxyI[1],PyzI[1],PzxI[1],grad);
            copyFromArrayToNode(lbModel,grad, myGrid,myGrid.nB1-1,j,k);
        }
    }
    
    
    for (int k =0; k <  myGrid.n3; k++) 
    {
        for (int j =0; j <  myGrid.n2; j++)  
        {        
            
            copyFromCell(lbModel,myGrid,VECT_LENGTH,myGrid.nB1,j,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx);  
            
            for(int i=0;i<2;i++)
            {
                uXI   [i] = u_inlet/rho[i];
                double diff = rho[i] * (lbModel.theta0 - theta[i]);
                PxxI  [i] = Pxx[i] - rho[i] * uX[i]*uX[i] + diff + rho[i]* uXI[i] * uXI[i]  ; 
                PyyI  [i] = Pyy[i] - rho[i] * uY[i]*uY[i] + diff                            ;
                PzzI  [i] = Pzz[i] - rho[i] * uZ[i]*uZ[i] + diff                            ;
                PxyI  [i] = Pxy[i] - rho[i] * uX[i]*uY[i]                                   ;
                PyzI  [i] = Pyz[i] - rho[i] * uY[i]*uZ[i]                                   ;
                PzxI  [i] = Pzx[i] - rho[i] * uZ[i]*uX[i]                                   ;
            }
            
            getGradThermalSinglePoint(lbModel, rho[0],uXI[0],0.0,0.0,lbModel.theta0,PxxI[0],PyyI[0],PzzI[0],PxyI[0],PyzI[0],PzxI[0],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,myGrid.nB1-2,j,k);
            
            getGradThermalSinglePoint(lbModel, rho[1],uXI[1],0.0,0.0,lbModel.theta0,PxxI[1],PyyI[1],PzzI[1],PxyI[1],PyzI[1],PzxI[1],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,myGrid.nB1-1,j,k);
        }
    }
} 

template <int N,int numblock, typename dataType1>
void X1EndOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH,dataType1  *rho,dataType1 *uX,dataType1 *uY,dataType1 *uZ,dataType1 *theta,dataType1 *Pxx,dataType1 *Pyy,dataType1 *Pzz,dataType1 *Pxy,dataType1 *Pyz,dataType1 *Pzx,dataType1 *grad)
{
    
    for (int k =0; k <  myGrid.n3; k++) 
    {
        for (int j =0; j <  myGrid.n2; j++) 
        {           
            copyFromNode(lbModel,myGrid,VECT_LENGTH,myGrid.nE1-1,j,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToNode(lbModel,grad, myGrid,myGrid.nE1+1,j,k);
            
            getGradThermalSinglePoint(lbModel, rho[1], uX[1],uY[1],uZ[1],theta[1],Pxx[1],Pyy[1],Pzz[1],Pxy[1],Pyz[1],Pzx[1],grad);
            copyFromArrayToNode(lbModel,grad, myGrid,myGrid.nE1+2,j,k);
        }
    }
    
    for (int k =0; k <  myGrid.n3; k++) 
    {
        for (int j =0; j <  myGrid.n2; j++) 
        {           
            copyFromCell(lbModel,myGrid,VECT_LENGTH,myGrid.nE1-1,j,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,myGrid.nE1+1,j,k);
            
            getGradThermalSinglePoint(lbModel, rho[1], uX[1],uY[1],uZ[1],theta[1],Pxx[1],Pyy[1],Pzz[1],Pxy[1],Pyz[1],Pzx[1],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,myGrid.nE1+2,j,k);
        }
    }
    
}     

template <int N,int numblock, typename dataType1>
void X2BeginOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH)
{
    //Outlet
    dataType1 *rho,*uX,*uY,*uZ,*theta,*Pxx,*Pyy,*Pzz,*Pxy,*Pyz,*Pzx; 
    dataType1 *rhoI,*uXI,*uYI,*uZI,*thetaI,*PxxI,*PyyI,*PzzI,*PxyI,*PyzI,*PzxI; 
    rho   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              rhoI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uXI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uYI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uZI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    theta = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              thetaI = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32); 
    Pxx   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PxxI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pyy   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PyyI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pzz   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PzzI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pxy   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PxyI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pyz   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PyzI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32); 
    Pzx   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PzxI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);   
    
    dataType1 grad[lbModel.dvN];       
    
    for (int k =0; k <  myGrid.n3; k++) 
    {
        for (int i =0; i <  myGrid.n1; i++) 
        {           
            copyFromNode(lbModel,myGrid,VECT_LENGTH,i,myGrid.nB2,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0] ,grad);
            copyFromArrayToNode(lbModel,grad, myGrid,i,myGrid.nB2-1,k);
            
            copyFromNode(lbModel,myGrid,VECT_LENGTH,i,myGrid.nB2+1,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel,  rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0] ,grad);
            copyFromArrayToNode(lbModel,grad, myGrid,i,myGrid.nB2-2,k);
            //             myGrid(i,myGrid.nB2-2,k,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO) = grad[3];
        }
    }
    
    for (int k =0; k <  myGrid.n3; k++) 
    {
        for (int i =0; i <  myGrid.n1; i++) 
        {           
            copyFromCell(lbModel,myGrid,VECT_LENGTH,i,myGrid.nB2,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0] ,grad);
            copyFromArrayToCell(lbModel,grad, myGrid,i,myGrid.nB2-1,k);
            
            copyFromCell(lbModel,myGrid,VECT_LENGTH,i,myGrid.nB2+1,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,i,myGrid.nB2-2,k);
            //            myGrid(i,myGrid.nB2-2,k,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO) = grad[3];
        }
    }
}     


template <int N,int numblock, typename dataType1>
void X2EndOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH)
{
    //Outlet
    dataType1 *rho,*uX,*uY,*uZ,*theta,*Pxx,*Pyy,*Pzz,*Pxy,*Pyz,*Pzx; 
    dataType1 *rhoI,*uXI,*uYI,*uZI,*thetaI,*PxxI,*PyyI,*PzzI,*PxyI,*PyzI,*PzxI; 
    rho   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              rhoI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uXI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uYI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uZI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    theta = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              thetaI = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32); 
    Pxx   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PxxI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pyy   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PyyI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pzz   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PzzI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pxy   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PxyI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pyz   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PyzI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32); 
    Pzx   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PzxI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);   
    
    dataType1 grad[lbModel.dvN];       
    
    for (int k =0; k <  myGrid.n3; k++) 
    {
        for (int i =0; i <  myGrid.n1; i++) 
        {           
            copyFromNode(lbModel,myGrid,VECT_LENGTH,i,myGrid.nE2,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToNode(lbModel,grad, myGrid,i,myGrid.nE2+1,k);
            
            copyFromNode(lbModel,myGrid,VECT_LENGTH,i,myGrid.nE2-1,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToNode(lbModel,grad, myGrid,i,myGrid.nE2+2,k);
            //             myGrid(i,myGrid.nE2+2,k,lbModel.G2,myGrid.node[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO) = grad[7];
        }
    }
    
    for (int k =0; k <  myGrid.n3; k++) 
    {
        for (int i =0; i <  myGrid.n1; i++) 
        {           
            copyFromCell(lbModel,myGrid,VECT_LENGTH,i,myGrid.nE2,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,i,myGrid.nE2+1,k);
            
            copyFromCell(lbModel,myGrid,VECT_LENGTH,i,myGrid.nE2-1,k);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,i,myGrid.nE2+2,k);
            //             myGrid(i,myGrid.nE2+2,k,lbModel.G2,myGrid.cell[lbModel.G2],lbModel.G2_DV_ZERO_M2_ZERO) = grad[7];
        }
    }
}     

template <int N,int numblock, typename dataType1>
void X3BeginOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH)
{
    //Outlet
    dataType1 *rho,*uX,*uY,*uZ,*theta,*Pxx,*Pyy,*Pzz,*Pxy,*Pyz,*Pzx; 
    dataType1 *rhoI,*uXI,*uYI,*uZI,*thetaI,*PxxI,*PyyI,*PzzI,*PxyI,*PyzI,*PzxI; 
    rho   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              rhoI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uXI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uYI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uZI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    theta = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              thetaI = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32); 
    Pxx   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PxxI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pyy   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PyyI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pzz   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PzzI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pxy   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PxyI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pyz   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PyzI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32); 
    Pzx   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PzxI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);   
    
    dataType1 grad[lbModel.dvN];       
    
    for (int j =0; j <  myGrid.n2; j++) 
    {
        for (int i =0; i <  myGrid.n1; i++) 
        {           
            copyFromNode(lbModel,myGrid,VECT_LENGTH,i,j,myGrid.nB3);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0] ,grad);
            copyFromArrayToNode(lbModel,grad, myGrid,i,j,myGrid.nB3-1);
            
            copyFromNode(lbModel,myGrid,VECT_LENGTH,i,j,myGrid.nB3+1);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel,  rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0] ,grad);
            copyFromArrayToNode(lbModel,grad, myGrid,i,j,myGrid.nB3-2);
            //             myGrid(i,myGrid.nB2-2,k,lbModel.G1,myGrid.node[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO) = grad[3];
        }
    }
    
    for (int j =0; j <  myGrid.n2; j++) 
    {
        for (int i =0; i <  myGrid.n1; i++)  
        {           
            copyFromCell(lbModel,myGrid,VECT_LENGTH,i,j,myGrid.nB3);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0] ,grad);
            copyFromArrayToCell(lbModel,grad, myGrid,i,j,myGrid.nB3-1);
            
            copyFromCell(lbModel,myGrid,VECT_LENGTH,i,j,myGrid.nB3+1);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,i,j,myGrid.nB3-2);
            //            myGrid(i,myGrid.nB2-2,k,lbModel.G1,myGrid.cell[lbModel.G1],lbModel.G1_DV_ZERO_P2_ZERO) = grad[3];
        }
    }
}     


template <int N,int numblock, typename dataType1>
void X3EndOutlet(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int VECT_LENGTH)
{
    //Outlet
    dataType1 *rho,*uX,*uY,*uZ,*theta,*Pxx,*Pyy,*Pzz,*Pxy,*Pyz,*Pzx; 
    dataType1 *rhoI,*uXI,*uYI,*uZI,*thetaI,*PxxI,*PyyI,*PzzI,*PxyI,*PyzI,*PzxI; 
    rho   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              rhoI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uX    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uXI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uY    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uYI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    uZ    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              uZI    = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    theta = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              thetaI = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32); 
    Pxx   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PxxI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pyy   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PyyI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pzz   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PzzI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pxy   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PxyI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);       
    Pyz   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PyzI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32); 
    Pzx   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);              PzxI   = (dataType1*) _mm_malloc(VECT_LENGTH*sizeof(dataType1), 32);   
    
    dataType1 grad[lbModel.dvN];       
    
    for (int j =0; j <  myGrid.n2; j++) 
    {
        for (int i =0; i <  myGrid.n1; i++)   
        {           
            copyFromNode(lbModel,myGrid,VECT_LENGTH,i,j,myGrid.nE3);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToNode(lbModel,grad, myGrid,i,j,myGrid.nE3+1);
            
            copyFromNode(lbModel,myGrid,VECT_LENGTH,i,j,myGrid.nE3-1);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToNode(lbModel,grad, myGrid,i,j,myGrid.nE3+2);
        }
    }
    
    for (int j =0; j <  myGrid.n2; j++) 
    {
        for (int i =0; i <  myGrid.n1; i++)  
        {           
            copyFromCell(lbModel,myGrid,VECT_LENGTH,i,j,myGrid.nE3);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,i,j,myGrid.nE3+1);
            
            copyFromCell(lbModel,myGrid,VECT_LENGTH,i,j,myGrid.nE3-1);
            getGrad11Moment(lbModel,VECT_LENGTH,rho,uX,uY,uZ,theta,Pxx,Pyy,Pzz,Pxy,Pyz,Pzx); 
            getGradThermalSinglePoint(lbModel, rho[0], uX[0],uY[0],uZ[0],theta[0],Pxx[0],Pyy[0],Pzz[0],Pxy[0],Pyz[0],Pzx[0],grad);
            copyFromArrayToCell(lbModel,grad, myGrid,i,j,myGrid.nE3+2);
        }
    }
}   


// Explicit declarations
template void X1BeginInlet<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &, double , double ,int ,int,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double * );
template void X1EndOutlet<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *,double *);
template void X2BeginOutlet<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int );
template void X2EndOutlet<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int );
template void X3BeginOutlet<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int );
template void X3EndOutlet<4,11,double>(lbmRD3Q41<double> &, gridBCC3D<4,11,double> &,int );

