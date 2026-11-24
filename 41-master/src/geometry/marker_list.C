#include"marker_list.h"


template <int N,int numblock, typename dataType1>
void markSphere_list(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord,latticeInfo &simParam)
{
    dataType1 radius2 = (RADIUS)*(RADIUS);
    int n1 = simParam.n1 +  4*simParam.nGhost1; 
    int n2 = simParam.n2 +  4*simParam.nGhost2; 
    int n3 = simParam.n3 +  4*simParam.nGhost3; 
    dataType1 x1(0.0),y1(0.0),z1(0.0);
    dataType1 x1by2(0.0),y1by2(0.0),z1by2(0.0);
    dataType1 vel[41];
    int addAPoint = 0;
    
    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
               addAPoint=0;
 
               dataType1 iGlobal = (dataType1) i + (dataType1)(simParam.n1 *coord[0]) ; 
               dataType1 jGlobal = (dataType1) j + (dataType1)(simParam.n2 *coord[1]) ; 
               dataType1 kGlobal = (dataType1) k + (dataType1)(simParam.n3 *coord[2]) ;
               
               dataType1 x = iGlobal - XCENTER;
               dataType1 y = jGlobal - YCENTER;
               dataType1 z = kGlobal - ZCENTER;
 
              if(x*x+y*y+z*z > radius2)
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x + lbModel.cx[dvIndex];
                  y1    = y + lbModel.cy[dvIndex];
                  z1    = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;
                  
                  
                  if(x1*x1+y1*y1+z1*z1 <= radius2)
                    addAPoint=1;
                  
                  if(x1by2*x1by2+y1by2*y1by2+z1by2*z1by2 <= radius2)
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(x1*x1+y1*y1+z1*z1 <= radius2)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if(x1by2*x1by2+y1by2*y1by2+z1by2*z1by2 <= radius2)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                
                
                nodeMarker.push_back(newMarker) ;  
               }
             }
           }   
           

    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
                addAPoint=0;

                dataType1 iGlobal = (dataType1) i + (dataType1)(simParam.n1 *coord[0]) ; 
                dataType1 jGlobal = (dataType1) j + (dataType1)(simParam.n2 *coord[1]) ; 
                dataType1 kGlobal = (dataType1) k + (dataType1)(simParam.n3 *coord[2]) ;
                
                dataType1 x = iGlobal - XCENTER + 0.5;
                dataType1 y = jGlobal - YCENTER + 0.5;
                dataType1 z = kGlobal - ZCENTER + 0.5;

//                 dataType1 normX   = 0.0;
//                 dataType1 normY   = 0.0;
//                 dataType1 normZ   = 0.0;
                
              if(x*x+y*y+z*z > radius2)
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(x1*x1+y1*y1+z1*z1 <= radius2)
                    addAPoint=1;

                  if(x1by2*x1by2+y1by2*y1by2+z1by2*z1by2 <= radius2)
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(x1*x1+y1*y1+z1*z1 <= radius2)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if(x1by2*x1by2+y1by2*y1by2+z1by2*z1by2 <= radius2)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);
                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                  
                
                cellMarker.push_back(newMarker) ;  
               }
             }
           }   
           
                  
}


// template <int N,int numblock, typename dataType1>
// void markPipe_list(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord,latticeInfo &simParam)
// {
//     dataType1 radius2 = (RADIUS)*(RADIUS);
//     int n1 = simParam.n1 +  4*simParam.nGhost1; 
//     int n2 = simParam.n2 +  4*simParam.nGhost2; 
//     int n3 = simParam.n3 +  4*simParam.nGhost3; 
//     dataType1 x1(0.0),y1(0.0),z1(0.0);
//     dataType1 x1by2(0.0),y1by2(0.0),z1by2(0.0);
//     dataType1 vel[41];
//     int addAPoint = 0;
//     
//     for(int k=4; k<simParam.n3+4;k++)
//         for(int j=4; j<simParam.n2+4;j++)
//             for(int i=4; i<simParam.n1+4;i++)
//             {
//                addAPoint=0;
//  
//                dataType1 iGlobal = (dataType1) i + (dataType1)(simParam.n1 *coord[0]) ; 
//                dataType1 jGlobal = (dataType1) j + (dataType1)(simParam.n2 *coord[1]) ; 
//                dataType1 kGlobal = (dataType1) k + (dataType1)(simParam.n3 *coord[2]) ;
//                
//                dataType1 x = iGlobal - XCENTER;
//                dataType1 y = jGlobal - YCENTER;
//                dataType1 z = kGlobal - ZCENTER;
//  
//               if(y*y+z*z > radius2)
//               {
//                for(int group=1;group<numblock;group++)
//                {
//                 for(int dv=0;dv<N;dv++)
//                 {
//                   int dvIndex = (group-1)*N + dv + 1;  
//                   x1    = x + lbModel.cx[dvIndex];
//                   y1    = y + lbModel.cy[dvIndex];
//                   z1    = z + lbModel.cz[dvIndex];
//                   
//                   x1by2 = x + lbModel.cx[dvIndex]*0.5;
//                   y1by2 = y + lbModel.cy[dvIndex]*0.5;
//                   z1by2 = z + lbModel.cz[dvIndex]*0.5;
//                   
//                   
//                   if(y1*y1+z1*z1 <= radius2)
//                     addAPoint=1;
//                   
//                   if(y1by2*y1by2+z1by2*z1by2 <= radius2)
//                     addAPoint=1;
//                   
//                   if(addAPoint==1)
//                    break;                  
//                  }
//                  if(addAPoint==1)
//                   break;                  
//                }
// 
//                if(addAPoint==1)
//                {
//                 markerList<N,numblock,dataType1> newMarker ;
//                 newMarker.fluidToSolid       = 1;
//                 newMarker.x                  = i ;
//                 newMarker.y                  = j ;
//                 newMarker.z                  = k ;
//                 
//                 
//                 for(int group=1;group<numblock;group++)
//                 {
//                  for(int dv=0;dv<N;dv++)
//                  {
//                   int dvIndex = (group-1)*N + dv + 1;  
//                   x1 = x + lbModel.cx[dvIndex];
//                   y1 = y + lbModel.cy[dvIndex];
//                   z1 = z + lbModel.cz[dvIndex];
// 
//                   x1by2 = x + lbModel.cx[dvIndex]*0.5;
//                   y1by2 = y + lbModel.cy[dvIndex]*0.5;
//                   z1by2 = z + lbModel.cz[dvIndex]*0.5;
// 
//                   if(y1*y1+z1*z1 <= radius2)
//                   {
//                    newMarker.groupFtoS[group]   = 1;
//                    newMarker.velFtoS[group][dv] = 1;
//                   }
//                   
//                   if(y1by2*y1by2+z1by2*z1by2 <= radius2)
//                   {
//                    newMarker.groupFtoS[group]   = 1;
//                    newMarker.velFtoS[group][dv] = 1;
//                   }
//                  }
//                 }
// 
//                 
//                 dataType1 normX   = x;
//                 dataType1 normY   = y;
//                 dataType1 normZ   = z;
//                 dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);
// 
//                 newMarker.normx   = normX/normMag ;
//                 newMarker.normy   = normY/normMag ;
//                 newMarker.normz   = normZ/normMag ;                
//                 
//                 nodeMarker.push_back(newMarker) ;  
//                }
//              }
//            }   
//            
// 
//     for(int k=4; k<simParam.n3+4;k++)
//         for(int j=4; j<simParam.n2+4;j++)
//             for(int i=4; i<simParam.n1+4;i++)
//             {
//                 addAPoint=0;
// 
//                 dataType1 iGlobal = (dataType1) i + (dataType1)(simParam.n1 *coord[0]) ; 
//                 dataType1 jGlobal = (dataType1) j + (dataType1)(simParam.n2 *coord[1]) ; 
//                 dataType1 kGlobal = (dataType1) k + (dataType1)(simParam.n3 *coord[2]) ;
//                 
//                 dataType1 x = iGlobal - XCENTER + 0.5;
//                 dataType1 y = jGlobal - YCENTER + 0.5;
//                 dataType1 z = kGlobal - ZCENTER + 0.5;
// 
// //                 dataType1 normX   = 0.0;
// //                 dataType1 normY   = 0.0;
// //                 dataType1 normZ   = 0.0;
//                 
//               if(y*y+z*z > radius2)
//               {
//                for(int group=1;group<numblock;group++)
//                {
//                 for(int dv=0;dv<N;dv++)
//                 {
//                   int dvIndex = (group-1)*N + dv + 1;  
//                   x1 = x + lbModel.cx[dvIndex];
//                   y1 = y + lbModel.cy[dvIndex];
//                   z1 = z + lbModel.cz[dvIndex];
//                   
//                   x1by2 = x + lbModel.cx[dvIndex]*0.5;
//                   y1by2 = y + lbModel.cy[dvIndex]*0.5;
//                   z1by2 = z + lbModel.cz[dvIndex]*0.5;
// 
//                   if(y1*y1+z1*z1 <= radius2)
//                     addAPoint=1;
// 
//                   if(y1by2*y1by2+z1by2*z1by2 <= radius2)
//                     addAPoint=1;
//                   
//                   if(addAPoint==1)
//                    break;                  
//                  }
//                  if(addAPoint==1)
//                   break;                  
//                }
// 
//                if(addAPoint==1)
//                {
//                 markerList<N,numblock,dataType1> newMarker ;
//                 newMarker.fluidToSolid       = 1;
//                 newMarker.x                  = i ;
//                 newMarker.y                  = j ;
//                 newMarker.z                  = k ;
//                 
//                 for(int group=1;group<numblock;group++)
//                 {
//                  for(int dv=0;dv<N;dv++)
//                  {
//                   int dvIndex = (group-1)*N + dv + 1;  
//                   x1 = x + lbModel.cx[dvIndex];
//                   y1 = y + lbModel.cy[dvIndex];
//                   z1 = z + lbModel.cz[dvIndex];
//                   
//                   x1by2 = x + lbModel.cx[dvIndex]*0.5;
//                   y1by2 = y + lbModel.cy[dvIndex]*0.5;
//                   z1by2 = z + lbModel.cz[dvIndex]*0.5;
// 
//                   if(y1*y1+z1*z1 <= radius2)
//                   {
//                    newMarker.groupFtoS[group]   = 1;
//                    newMarker.velFtoS[group][dv] = 1;
//                   }
//                   
//                   if(y1by2*y1by2+z1by2*z1by2 <= radius2)
//                   {
//                    newMarker.groupFtoS[group]   = 1;
//                    newMarker.velFtoS[group][dv] = 1;
//                   }
//                  }
//                 }
// 
//                 dataType1 normX   = x;
//                 dataType1 normY   = y;
//                 dataType1 normZ   = z;
//                 dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);
//                 newMarker.normx   = normX/normMag ;
//                 newMarker.normy   = normY/normMag ;
//                 newMarker.normz   = normZ/normMag ;                  
//                 
//                 cellMarker.push_back(newMarker) ;  
//                }
//              }
//            }   
//            
//                   
// }


template <int N,int numblock, typename dataType1>
void markPipe_list(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord,latticeInfo &simParam)
{
    dataType1 radius2 = (RADIUS)*(RADIUS);
    int n1 = simParam.n1 +  4*simParam.nGhost1; 
    int n2 = simParam.n2 +  4*simParam.nGhost2; 
    int n3 = simParam.n3 +  4*simParam.nGhost3; 
    dataType1 x1(0.0),y1(0.0),z1(0.0);
    dataType1 x1by2(0.0),y1by2(0.0),z1by2(0.0);
    dataType1 vel[41];
    int addAPoint = 0;
    
    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
               addAPoint=0;
 
               dataType1 iGlobal = (dataType1) i + (dataType1)(simParam.n1 *coord[0]) ; 
               dataType1 jGlobal = (dataType1) j + (dataType1)(simParam.n2 *coord[1]) ; 
               dataType1 kGlobal = (dataType1) k + (dataType1)(simParam.n3 *coord[2]) ;
               
               dataType1 x = iGlobal - XCENTER;
               dataType1 y = jGlobal - YCENTER;
               dataType1 z = kGlobal - ZCENTER;
 
              if(y*y+z*z <= radius2)
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x + lbModel.cx[dvIndex];
                  y1    = y + lbModel.cy[dvIndex];
                  z1    = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;
                  
                  
                  if(y1*y1+z1*z1 > radius2)
                    addAPoint=1;
                  
                  if(y1by2*y1by2+z1by2*z1by2 > radius2)
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(y1*y1+z1*z1 > radius2)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if(y1by2*y1by2+z1by2*z1by2 > radius2)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                
                
                nodeMarker.push_back(newMarker) ;  
               }
             }
           }   
           

    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
                addAPoint=0;

                dataType1 iGlobal = (dataType1) i + (dataType1)(simParam.n1 *coord[0]) ; 
                dataType1 jGlobal = (dataType1) j + (dataType1)(simParam.n2 *coord[1]) ; 
                dataType1 kGlobal = (dataType1) k + (dataType1)(simParam.n3 *coord[2]) ;
                
                dataType1 x = iGlobal - XCENTER + 0.5;
                dataType1 y = jGlobal - YCENTER + 0.5;
                dataType1 z = kGlobal - ZCENTER + 0.5;

//                 dataType1 normX   = 0.0;
//                 dataType1 normY   = 0.0;
//                 dataType1 normZ   = 0.0;
                
              if(y*y+z*z <= radius2)
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(y1*y1+z1*z1 > radius2)
                    addAPoint=1;

                  if(y1by2*y1by2+z1by2*z1by2 > radius2)
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(y1*y1+z1*z1 > radius2)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if(y1by2*y1by2+z1by2*z1by2 > radius2)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);
                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                  
                
                cellMarker.push_back(newMarker) ;  
               }
             }
           }   
           
                  
}

template <int N,int numblock, typename dataType1>
void markTopandBottomWall(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, int *coord,latticeInfo &simParam)
{
    int n1 = simParam.n1 +  4*simParam.nGhost1; 
    int n2 = simParam.n2 +  4*simParam.nGhost2; 
    int n3 = simParam.n3 +  4*simParam.nGhost3; 
    dataType1 x1(0.0),y1(0.0),z1(0.0);
    dataType1 x1by2(0.0),y1by2(0.0),z1by2(0.0);
    dataType1 vel[41];
    int addAPoint = 0;
    
    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
               addAPoint=0;
 
               int iGlobal =  i + (simParam.n1 *coord[0]) ; 
               int jGlobal =  j + (simParam.n2 *coord[1]) ; 
               int kGlobal =  k + (simParam.n3 *coord[2]) ;
               
               dataType1 x = iGlobal;
               dataType1 y = jGlobal;
               dataType1 z = kGlobal;
 
              if(y < (simParam.n2*simParam.nP2+4))
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x + lbModel.cx[dvIndex];
                  y1    = y + lbModel.cy[dvIndex];
                  z1    = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;
                  
                  
                  if(y1 >=(dataType1)(simParam.n2*simParam.nP2+4))
                    addAPoint=1;
                  
                  if(y1by2 >= (dataType1)(simParam.n2*simParam.nP2+4))
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(y1 >= (simParam.n2*simParam.nP2+4))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if(y1by2 >= (dataType1)(simParam.n2*simParam.nP2+4))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                
                
                nodeMarker.push_back(newMarker) ;  
               }
             }
           }  
           
           
   for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
               addAPoint=0;
 
               int iGlobal =  i + (simParam.n1 *coord[0]) ; 
               int jGlobal =  j + (simParam.n2 *coord[1]) ; 
               int kGlobal =  k + (simParam.n3 *coord[2]) ;
               
               dataType1 x = iGlobal+0.5;
               dataType1 y = jGlobal+0.5;
               dataType1 z = kGlobal+0.5;
 
              if(y < (simParam.n2*simParam.nP2+4))
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x + lbModel.cx[dvIndex];
                  y1    = y + lbModel.cy[dvIndex];
                  z1    = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;
                  
                  
                  if(y1 >=(dataType1)(simParam.n2*simParam.nP2+4))
                    addAPoint=1;
                  
                  if(y1by2 >= (dataType1)(simParam.n2*simParam.nP2+4))
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(y1 >= (simParam.n2*simParam.nP2+4))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if(y1by2 >= (dataType1)(simParam.n2*simParam.nP2+4))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                
                
                cellMarker.push_back(newMarker) ;  
               }
             }
           }  
           
           
    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
               addAPoint=0;
 
               int iGlobal =  i + (simParam.n1 *coord[0]) ; 
               int jGlobal =  j + (simParam.n2 *coord[1]) ; 
               int kGlobal =  k + (simParam.n3 *coord[2]) ;
               
               dataType1 x = iGlobal;
               dataType1 y = jGlobal;
               dataType1 z = kGlobal;
 
              if(y >= 4)
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x + lbModel.cx[dvIndex];
                  y1    = y + lbModel.cy[dvIndex];
                  z1    = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;
                  
                  
                  if(y1 < 4.0)
                    addAPoint=1;
                  
                  if(y1by2 < 4.0)
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(y1 < 4.0)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if(y1by2 < 4.0)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                
                
                nodeMarker.push_back(newMarker) ;  
               }
             }
           }   
           
    
    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
               addAPoint=0;
 
               int iGlobal =  i + (simParam.n1 *coord[0]) ; 
               int jGlobal =  j + (simParam.n2 *coord[1]) ; 
               int kGlobal =  k + (simParam.n3 *coord[2]) ;
               
               dataType1 x = iGlobal + 0.5;
               dataType1 y = jGlobal + 0.5;
               dataType1 z = kGlobal + 0.5;
 
              if(y >= 4)
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x + lbModel.cx[dvIndex];
                  y1    = y + lbModel.cy[dvIndex];
                  z1    = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;
                  
                  
                  if(y1 < 4.0)
                    addAPoint=1;
                  
                  if(y1by2 < 4.0)
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if(y1 < 4.0)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if(y1by2 < 4.0)
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                
                
                cellMarker.push_back(newMarker) ;  
               }
             }
           }   
           
        
    
}


template <int N,int numblock, typename dataType1>
void markBump(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, int *coord,latticeInfo &simParam,int pointX,int pointY,int pointZ)
{
    int n1 = simParam.n1 +  4*simParam.nGhost1; 
    int n2 = simParam.n2 +  4*simParam.nGhost2; 
    int n3 = simParam.n3 +  4*simParam.nGhost3; 
    dataType1 x1(0.0),y1(0.0),z1(0.0);
    dataType1 x1by2(0.0),y1by2(0.0),z1by2(0.0);
    dataType1 vel[41];
    int addAPoint = 0;
    
    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
               addAPoint=0;
 
               int iGlobal =  i + (simParam.n1 *coord[0]) ; 
               int jGlobal =  j + (simParam.n2 *coord[1]) ; 
               int kGlobal =  k + (simParam.n3 *coord[2]) ;
               
               dataType1 x = iGlobal;
               dataType1 y = jGlobal;
               dataType1 z = kGlobal;
 
              if( (x<(simParam.n1*simParam.nP1+4)) && (y < (simParam.n2*simParam.nP2+4)) && (z<(simParam.n3*simParam.nP3+4)) )
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x + lbModel.cx[dvIndex];
                  y1    = y + lbModel.cy[dvIndex];
                  z1    = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;
                  
                  
                  if((x1==pointX)&&(y1 <=(dataType1)(pointY))&&(z1==pointZ))
                    addAPoint=1;
                  
                  if((x1by2==pointX)&&(y1by2 <=(dataType1)(pointY))&&(z1by2==pointZ))
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if((x1==pointX)&&(y1<=(dataType1)(pointY))&&(z1==pointZ))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if((x1by2==pointX)&&(y1by2 <=(dataType1)(pointY))&&(z1by2==pointZ))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                
                
                nodeMarker.push_back(newMarker) ;  
               }
             }
           }  
           
               
    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
            {
               addAPoint=0;
 
               int iGlobal =  i + (simParam.n1 *coord[0]) ; 
               int jGlobal =  j + (simParam.n2 *coord[1]) ; 
               int kGlobal =  k + (simParam.n3 *coord[2]) ;
               
               dataType1 x = iGlobal+0.5;
               dataType1 y = jGlobal+0.5;
               dataType1 z = kGlobal+0.5;
 
              if( (x<(simParam.n1*simParam.nP1+4)) && (y < (simParam.n2*simParam.nP2+4)) && (z<(simParam.n3*simParam.nP3+4)) )
              {
               for(int group=1;group<numblock;group++)
               {
                for(int dv=0;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x + lbModel.cx[dvIndex];
                  y1    = y + lbModel.cy[dvIndex];
                  z1    = z + lbModel.cz[dvIndex];
                  
                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;
                  
                  
                  if((x1==pointX)&&(y1 <=(dataType1)(pointY))&&(z1==pointZ))
                    addAPoint=1;
                  
                  if((x1by2==pointX)&&(y1by2 <=(dataType1)(pointY))&&(z1by2==pointZ))
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<numblock;group++)
                {
                 for(int dv=0;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x + lbModel.cx[dvIndex];
                  y1 = y + lbModel.cy[dvIndex];
                  z1 = z + lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if((x1==pointX)&&(y1<=(dataType1)(pointY))&&(z1==pointZ))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                  if((x1by2==pointX)&&(y1by2 <=(dataType1)(pointY))&&(z1by2==pointZ))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                 }
                }

                
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx   = normX/normMag ;
                newMarker.normy   = normY/normMag ;
                newMarker.normz   = normZ/normMag ;                
                
                cellMarker.push_back(newMarker) ;  
               }
             }
           }  
           
            
}


template <int N,int numblock, typename dataType1>
void markDiffuseList(std::vector< markerList<N,numblock,dataType1> > &diffuseListNode, std::vector< markerList<N,numblock,dataType1> > &diffuseListCell,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord,latticeInfo &simParam)
{
    dataType1 radius2 = (RADIUS)*(RADIUS);
    int addAPoint = 0;
     dataType1 x1(0.0),y1(0.0),z1(0.0);
    dataType1 x1by2(0.0),y1by2(0.0),z1by2(0.0);
    dataType1 vel[41];
    
    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
             {
                addAPoint=0;

                dataType1 iGlobal = (dataType1) i + (dataType1)(simParam.n1 *coord[0]) ; 
                dataType1 jGlobal = (dataType1) j + (dataType1)(simParam.n2 *coord[1]) ; 
                dataType1 kGlobal = (dataType1) k + (dataType1)(simParam.n3 *coord[2]) ;
                
                dataType1 x = iGlobal - XCENTER;
                dataType1 y = jGlobal - YCENTER;
                dataType1 z = kGlobal - ZCENTER;

              if(x*x+y*y+z*z > radius2)
              {
               for(int group=1;group<3;group++)
               {
                for(int dv=1;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x - 0.5*lbModel.cx[dvIndex];
                  y1    = y - 0.5*lbModel.cy[dvIndex];
                  z1    = z - 0.5*lbModel.cz[dvIndex];
                  
                  x1by2 = x + 0.5*lbModel.cx[dvIndex];
                  y1by2 = y + 0.5*lbModel.cy[dvIndex];
                  z1by2 = z + 0.5*lbModel.cz[dvIndex];
                  
                  
                  if( (x1*x1+y1*y1+z1*z1 > radius2) && (x1by2*x1by2+y1by2*y1by2+z1by2*z1by2 <= radius2))
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<3;group++)
                {
                 for(int dv=1;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x - 0.5*lbModel.cx[dvIndex];
                  y1 = y - 0.5*lbModel.cy[dvIndex];
                  z1 = z - 0.5*lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if( (x1*x1+y1*y1+z1*z1 > radius2) && (x1by2*x1by2+y1by2*y1by2+z1by2*z1by2 <= radius2))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                 }
                }
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx                  = normX/normMag ;
                newMarker.normy                  = normY/normMag ;
                newMarker.normz                  = normZ/normMag ;                
                
                diffuseListNode.push_back(newMarker) ;  
               }
             }
           }   
       

    for(int k=4; k<simParam.n3+4;k++)
        for(int j=4; j<simParam.n2+4;j++)
            for(int i=4; i<simParam.n1+4;i++)
             {
                addAPoint=0;

                dataType1 iGlobal = (dataType1) i + (dataType1)(simParam.n1 *coord[0]) ; 
                dataType1 jGlobal = (dataType1) j + (dataType1)(simParam.n2 *coord[1]) ; 
                dataType1 kGlobal = (dataType1) k + (dataType1)(simParam.n3 *coord[2]) ;
                
                dataType1 x = iGlobal - XCENTER;
                dataType1 y = jGlobal - YCENTER;
                dataType1 z = kGlobal - ZCENTER;

              if(x*x+y*y+z*z > radius2)
              {
               for(int group=1;group<3;group++)
               {
                for(int dv=1;dv<N;dv++)
                {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1    = x - 0.5*lbModel.cx[dvIndex];
                  y1    = y - 0.5*lbModel.cy[dvIndex];
                  z1    = z - 0.5*lbModel.cz[dvIndex];
                  
                  x1by2 = x + 0.5*lbModel.cx[dvIndex];
                  y1by2 = y + 0.5*lbModel.cy[dvIndex];
                  z1by2 = z + 0.5*lbModel.cz[dvIndex];
                  
                  
                  if( (x1*x1+y1*y1+z1*z1 > radius2) && (x1by2*x1by2+y1by2*y1by2+z1by2*z1by2 <= radius2))
                    addAPoint=1;
                  
                  if(addAPoint==1)
                   break;                  
                 }
                 if(addAPoint==1)
                  break;                  
               }

               if(addAPoint==1)
               {
                markerList<N,numblock,dataType1> newMarker ;
                newMarker.fluidToSolid       = 1;
                newMarker.x                  = i ;
                newMarker.y                  = j ;
                newMarker.z                  = k ;
                
                
                for(int group=1;group<3;group++)
                {
                 for(int dv=1;dv<N;dv++)
                 {
                  int dvIndex = (group-1)*N + dv + 1;  
                  x1 = x - 0.5*lbModel.cx[dvIndex];
                  y1 = y - 0.5*lbModel.cy[dvIndex];
                  z1 = z - 0.5*lbModel.cz[dvIndex];

                  x1by2 = x + lbModel.cx[dvIndex]*0.5;
                  y1by2 = y + lbModel.cy[dvIndex]*0.5;
                  z1by2 = z + lbModel.cz[dvIndex]*0.5;

                  if( (x1*x1+y1*y1+z1*z1 > radius2) && (x1by2*x1by2+y1by2*y1by2+z1by2*z1by2 <= radius2))
                  {
                   newMarker.groupFtoS[group]   = 1;
                   newMarker.velFtoS[group][dv] = 1;
                  }
                  
                 }
                }
                dataType1 normX   = x;
                dataType1 normY   = y;
                dataType1 normZ   = z;
                dataType1 normMag = std::sqrt(normX*normX + normY*normY + normZ*normZ);

                newMarker.normx                  = normX/normMag ;
                newMarker.normy                  = normY/normMag ;
                newMarker.normz                  = normZ/normMag ;                
                
                diffuseListCell.push_back(newMarker) ;  
               }
             }
           }   
       
           
       
}

template void markSphere_list<4,11,double>(std::vector<markerList<4,11,double> > &, std::vector<markerList<4,11,double> > & ,lbmRD3Q41<double> &,int,double,double,double,double,int *,latticeInfo &);           


template void markPipe_list<4,11,double>(std::vector<markerList<4,11,double> > &, std::vector<markerList<4,11,double> > & ,lbmRD3Q41<double> &,int,double,double,double,double,int *,latticeInfo &);  


template void markDiffuseList<4,11,double>(std::vector<markerList<4,11,double> > &, std::vector<markerList<4,11,double> > & ,lbmRD3Q41<double> &,int,double,double,double,double,int *,latticeInfo &);     

template void markTopandBottomWall<4,11,double>(std::vector< markerList<4,11,double> > &nodeMarker, std::vector< markerList<4,11,double> > &cellMarker,lbmRD3Q41<double> &lbModel, int SOLID, int *coord,latticeInfo &simParam);

template void markBump<4,11,double>(std::vector< markerList<4,11,double> > &nodeMarker, std::vector< markerList<4,11,double> > &cellMarker,lbmRD3Q41<double> &lbModel, int SOLID, int *coord,latticeInfo &simParam,int pointX,int pointY,int pointZ);
