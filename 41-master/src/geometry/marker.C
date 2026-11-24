#include"marker.h"

void initializeMarker(gridBCC3D<1, 1, int> &marker, PANINI_INT FLUID)
{
    // Initisalise everything as Fluid --> Including Ghost Markers
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                marker(i,j,k,0,0,0) = FLUID;  
                marker(i,j,k,0,1,0) = FLUID;  
            }
}

inline void markAhmedBody(gridBCC3D<1, 1, int> &marker,procInfo3D  CartersianGrid3D,int SOLID,int FLUID,int n1,int n2,int n3,int XCENTER,int YCENTER, int ZCENTER)
{
    int iGlobal,jGlobal,kGlobal; 
    // Notation: 
    // XYZ axes labelling is different from that of Ahmed's paper
    // X direction is same where as Y and Z directions are interchanged
    
    // Dimensions of Ahmed Body(in mm) 
    // Length(X)  = 1044 
    // Breadth(Y) = 288
    // Height(Z)  = 389
    
    // Inclination in XZ plane:
    // Charectrerized by angle, Lx, Lz
    // tan(theta) = Lz/Lx 
    
    // There are curves in the rear end of the body
    // Radius in XZ plane = 100
    // Radius in XY Direction = 100 
    
    // Geometry Generation Procedure:
    // 1) Create a Cuboid with L,B and H dimensions.
    // 2) Ignoring the curves in XZ plane. Generate the incline first by considering Lx and Lz and extend it in Y direction.
    // 3) Generate Curves in XZ direction
    // 4) Generate Curves in XY direction and extend it in Z direction  
    
    // Original Dimensions(mm)            Nearest '00
    //  double length = 1044;                1000
    //  double breadth = 288;                 300
    //  double height = 389;                  400  
    //  double radiusOfCurve = 100;           100
    //  double alpha = 25; 
    //  double LX = 201.200;                  200
    //  double LZ = 93.82;                    100
    
    //Scaled Parameters  
    int length = 200;
    int breadth = 60;
    int height = 80;
    
    int radiusOfCurve = 20;
    double LX = 40;
    double LZ = 20;
    
    
    int lengthBy2  = length/2;
    int breadthBy2 = breadth/2;
    int heightBy2 = height/2;
    
    int lengthBy2Squared = lengthBy2*lengthBy2;
    int breadthBy2Squared = breadthBy2*breadthBy2;
    int heightBy2Squared = heightBy2*heightBy2;
    
    int radiusOfCurveSquared = radiusOfCurve*radiusOfCurve;
    
    int C1 = XCENTER-lengthBy2+radiusOfCurve;
    int C2 = ZCENTER-heightBy2+radiusOfCurve;
    
    int C3 = C1;  // C3 = C1 as they are in the same line 
    int C4 = ZCENTER+heightBy2-radiusOfCurve;
    
    
    int C5 = C1;
    int C6 = YCENTER-breadthBy2+radiusOfCurve;
    
    int C7 = C1;   
    int C8 = YCENTER+breadthBy2-radiusOfCurve;
    
    
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                // Step 1 --> Create a Cuboid
                iGlobal = i + n1*CartersianGrid3D.coordinates[0];
                jGlobal = j + n2*CartersianGrid3D.coordinates[1];
                kGlobal = k + n3*CartersianGrid3D.coordinates[2];
                
                if( ((iGlobal-XCENTER)*(iGlobal-XCENTER) <= lengthBy2Squared) && ((jGlobal-YCENTER)*(jGlobal-YCENTER) <= breadthBy2Squared) && ((kGlobal-ZCENTER)*(kGlobal-ZCENTER) <= heightBy2Squared))
                    marker(i,j,k,0,0,0) = SOLID;
                if( ((iGlobal+0.5-XCENTER)*(iGlobal+0.5-XCENTER) <= lengthBy2Squared) && ((jGlobal+0.5-YCENTER)*(jGlobal+0.5-YCENTER) <= breadthBy2Squared) && ((kGlobal+0.5-ZCENTER)*(kGlobal+0.5-ZCENTER) <= heightBy2Squared))
                    marker(i,j,k,0,1,0) = SOLID;   
                
                //    Step 2 --> Cut a slice with LX and LZ dimensions on one end
                if( (iGlobal > XCENTER+lengthBy2-LX) && (iGlobal <= XCENTER+lengthBy2) && (kGlobal>= (int)(ZCENTER+heightBy2-LZ+((LZ/LX)*(XCENTER+lengthBy2-iGlobal))))  && (kGlobal<=ZCENTER+heightBy2) ) 
                    marker(i,j,k,0,0,0) = FLUID;
                if( (iGlobal+0.5 > XCENTER+lengthBy2-LX) && (iGlobal+0.5 <= XCENTER+lengthBy2) && (kGlobal+0.5 >= (int)(ZCENTER+heightBy2-LZ+((LZ/LX)*(lengthBy2-iGlobal-0.5+XCENTER))))  && (kGlobal+0.5<=ZCENTER+heightBy2) ) 
                    marker(i,j,k,0,1,0) = FLUID;   
                
                // Step 3 --> Cut Arcs in the XZ Plane
                // Bottom left Arc
                if( (iGlobal<C1)&&(iGlobal>=XCENTER-lengthBy2) && (kGlobal<C2) &&(kGlobal>=ZCENTER-heightBy2) && (((iGlobal-C1)*(iGlobal-C1))+((kGlobal-C2)*(kGlobal-C2)) >= radiusOfCurveSquared) )
                    marker(i,j,k,0,0,0) = FLUID;
                if( (iGlobal+0.5<C1) &&(iGlobal+0.5>=XCENTER-lengthBy2) && (kGlobal+0.5<C2) &&(kGlobal+0.5>=ZCENTER-heightBy2)&& (((iGlobal+0.5-C1)*(iGlobal+0.5-C1))+((kGlobal+0.5-C2)*(kGlobal+0.5-C2))>=radiusOfCurveSquared)  )
                    marker(i,j,k,0,1,0) = FLUID;   
                // Top left Arc
                if( (iGlobal<C3)&&(iGlobal>=XCENTER-lengthBy2) && (kGlobal>C4)&&(kGlobal<=ZCENTER+heightBy2) && (((iGlobal-C3)*(iGlobal-C3))+((kGlobal-C4)*(kGlobal-C4))>radiusOfCurveSquared) )
                    marker(i,j,k,0,0,0) = FLUID;
                if( (iGlobal+0.5<C3)&&(iGlobal+0.5>=XCENTER-lengthBy2) && (kGlobal+0.5>C4)&&(kGlobal+0.5<=ZCENTER+heightBy2) && (((iGlobal+0.5-C3)*(iGlobal+0.5-C3))+((kGlobal+0.5-C4)*(kGlobal+0.5-C4))>radiusOfCurveSquared) )
                    marker(i,j,k,0,1,0) = FLUID;   
                
                //Step-4 --->  Cut arcs in the XY Plane 
                // Bottom Left Arc
                if( (iGlobal<C5)&&(iGlobal>=XCENTER-lengthBy2) && (jGlobal<C6) &&(j>=YCENTER-breadthBy2) && (((iGlobal-C5)*(iGlobal-C5))+((jGlobal-C6)*(jGlobal-C6)) >= radiusOfCurveSquared) )
                    marker(i,j,k,0,0,0) = FLUID;
                if( (iGlobal+0.5<C5)&&(iGlobal+0.5>=XCENTER-lengthBy2) && (jGlobal+0.5<C6) &&(jGlobal+0.5>=YCENTER-breadthBy2) && (((iGlobal+0.5-C5)*(iGlobal+0.5-C5))+((jGlobal+0.5-C6)*(jGlobal+0.5-C6)) >= radiusOfCurveSquared) )
                    marker(i,j,k,0,1,0) = FLUID;   
                // Top left Arc
                if( (iGlobal<C7)&&(iGlobal>=XCENTER-lengthBy2) && (jGlobal>C8)&&(jGlobal<=YCENTER+breadthBy2) && (((iGlobal-C7)*(iGlobal-C7))+((jGlobal-C8)*(jGlobal-C8))>radiusOfCurveSquared) )
                    marker(i,j,k,0,0,0) = FLUID;
                if( (iGlobal+0.5<C7)&&(iGlobal+0.5>=XCENTER-lengthBy2) && (jGlobal+0.5>C8)&&(jGlobal+0.5<=YCENTER+breadthBy2) && (((iGlobal+0.5-C7)*(iGlobal+0.5-C7))+((jGlobal+0.5-C8)*(jGlobal+0.5-C8))>radiusOfCurveSquared) )
                    marker(i,j,k,0,1,0) = FLUID;   
            } 
}  


void markTopAndBottomWalls(gridBCC3D<1, 1, int> &marker, PANINI_INT FLUID, PANINI_INT SOLID, int *coord,int nP1,int nP2,int nP3)
{
    int topWall    = nP2*marker.m2 + marker.nB2 - 1  ;
    int bottomWall = marker.nB2;
    
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                int jGlobal = j + marker.m2*coord[1] ; 
                
                if( (jGlobal == bottomWall) || (jGlobal == topWall) )
                    marker(i,j,k,0,0,0) = SOLID;
                if( (jGlobal == bottomWall) || (jGlobal == topWall) )
                    marker(i,j,k,0,1,0) = SOLID;
            }    
}


void markPipe(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, double XCENTER,double YCENTER, double ZCENTER, double RADIUS, int *coord)
{
    double radius2 = RADIUS*RADIUS; 
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                //           dataType1 iGlobal = (dataType1) i + (dataType1)(marker.m1) *coord[0] ; 
                double jGlobal = (double) j + (double)(marker.m2) *coord[1] ; 
                double kGlobal = (double) k + (double)(marker.m3) *coord[2] ; 
                if( (jGlobal-YCENTER)*(jGlobal-YCENTER) + (kGlobal-ZCENTER)*(kGlobal-ZCENTER) > radius2)
                    marker(i,j,k,0,0,0) = SOLID;
                if( (jGlobal+0.5-YCENTER)*(jGlobal+0.5-YCENTER) + (kGlobal+0.5-ZCENTER)*(kGlobal+0.5-ZCENTER) > radius2)
                    marker(i,j,k,0,1,0) = SOLID;
            }
}


//    template <typename dataType1>
inline void markSinglePoint(gridBCC3D<1, 1, int> &marker, PANINI_INT FLUID, PANINI_INT SOLID, int *coord,int nP1,int nP2)
{
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {   
                int iGlobal =  i + (int)(marker.m1) *coord[0] ; 
                int jGlobal =  j + (int)(marker.m2) *coord[1] ; 
                int kGlobal =  k + (int)(marker.m3) *coord[2] ; 
                
                if(iGlobal == 5 && jGlobal == 7 && kGlobal == 7)
                    marker(i,j,k,0,0,0) = SOLID;
                
                if(iGlobal == 13 &&  jGlobal == 7 && kGlobal == 7)
                    marker(i,j,k,0,0,0) = SOLID;
                
                
            }
            //             marker(i,j,k,0,1,0) = SOLID;
}   


inline void checkMarker(gridBCC3D<1, 1, int> &marker, PANINI_INT FLUID, PANINI_INT SOLID,int myRank)
{
    // Initisalise everything as Fluid --> Including Ghost Markers
    //   std::cout<<marker(0,0,0,0,0,0) <<std::endl;
    //            abort();
    
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                if(marker(i,j,k,0,0,0) != FLUID && marker(i,j,k,0,0,0) != SOLID)
                {
                    
                    std::cout<<i<<"  "<<j<<"  "<<k<<"  "<<myRank<<std::endl;
                    abort();
                }
                marker(i,j,k,0,1,0) = FLUID;  
            }
}


template <typename dataType1>
inline void markSphere(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS)
{
    dataType1 radius2 = RADIUS*RADIUS; 
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                if( (i-XCENTER)*(i-XCENTER) + (j-YCENTER)*(j-YCENTER)/* + (k-ZCENTER)*(k-ZCENTER) */<= radius2)
                    marker(i,j,k,0,0,0) = SOLID;
                if( (i+0.5-XCENTER)*(i+0.5-XCENTER) + (j+0.5-YCENTER)*(j+0.5-YCENTER)/* + (k+0.5-ZCENTER)*(k+0.5-ZCENTER) */<= radius2)
                    marker(i,j,k,0,1,0) = SOLID;
            }
}

template <typename dataType1>
inline void markSphereParallel(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord)
{
    dataType1 radius2 = RADIUS*RADIUS; 
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                dataType1 iGlobal = (dataType1) i + (dataType1)(marker.m1) *coord[0] ; 
                dataType1 jGlobal = (dataType1) j + (dataType1)(marker.m2) *coord[1] ; 
                dataType1 kGlobal = (dataType1) k + (dataType1)(marker.m3) *coord[2] ; 
                if( (iGlobal-XCENTER)*(iGlobal-XCENTER) + (jGlobal-YCENTER)*(jGlobal-YCENTER) + (kGlobal-ZCENTER)*(kGlobal-ZCENTER) < radius2)
                    marker(i,j,k,0,0,0) = SOLID;
                if( (iGlobal+0.5-XCENTER)*(iGlobal+0.5-XCENTER) + (jGlobal+0.5-YCENTER)*(jGlobal+0.5-YCENTER) + (kGlobal+0.5-ZCENTER)*(kGlobal+0.5-ZCENTER) < radius2)
                    marker(i,j,k,0,1,0) = SOLID;
            }
}


void markSphereIntParallel(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, double XCENTER,double YCENTER, double ZCENTER, double RADIUS, int *coord)
{
    double radius2 = (RADIUS)*(RADIUS); 
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                double iGlobal = (int) i + (int)(marker.m1) *coord[0] ; 
                double jGlobal = (int) j + (int)(marker.m2) *coord[1] ; 
                double kGlobal = (int) k + (int)(marker.m3) *coord[2] ; 
                if((double) (((double)iGlobal-(double)XCENTER)*((double)iGlobal-(double)XCENTER) + ((double)jGlobal-(double)YCENTER)*((double)jGlobal-(double)YCENTER)) + ((double)kGlobal-(double)ZCENTER)*((double)kGlobal-(double)ZCENTER) <= radius2)
                    marker(i,j,k,0,0,0) = SOLID;
                if( (double)((double)iGlobal+0.5-(double)XCENTER)*(double)((double)iGlobal+0.5-(double)XCENTER) + (double)((double)jGlobal+0.5-(double)YCENTER)*(double)((double)jGlobal+0.5-(double)YCENTER) + (double)((double)kGlobal+0.5-(double)ZCENTER)*(double)((double)kGlobal+0.5-(double)ZCENTER) <= radius2)
                    marker(i,j,k,0,1,0) = SOLID;
            }
}


template <typename dataType1>
inline void markHollowCube(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord)
{
    
    int XWALL1 = 30;	
    int XWALL2 = 80;
    int YWALL1 = 30;
    int YWALL2 = 80;
    int ZWALL1 = 30;
    int ZWALL2 = 80;
    
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                int iGlobal = (int) i + (int)(marker.m1) * coord[0] ; 
                int jGlobal = (int) j + (int)(marker.m2) * coord[1] ; 
                int kGlobal = (int) k + (int)(marker.m3) * coord[2] ; 
                
                // XWALL
                if( (jGlobal>=YWALL1 && jGlobal<=YWALL2) && (kGlobal>=ZWALL1 && kGlobal<=ZWALL2) ) 
                {
                    if(iGlobal == XWALL1)
                    {
                        marker(i,j,k,0,0,0) = SOLID;
                    }
                    if(iGlobal == XWALL2)
                    { 
                        marker(i,j,k,0,0,0) = SOLID;
                    }
                }
                // YWALL
                if( (iGlobal>=XWALL1 && iGlobal<=XWALL2) && (kGlobal>=ZWALL1 && kGlobal<=ZWALL2) ) 
                {
                    if(jGlobal == YWALL1)
                    {
                        marker(i,j,k,0,0,0) = SOLID;
                    }
                    if(jGlobal == YWALL2)
                    {
                        marker(i,j,k,0,0,0) = SOLID;
                    }
                }
                // ZWALL
                if( (iGlobal>=XWALL1 && iGlobal<=XWALL2) && (jGlobal>=YWALL1 && jGlobal<=YWALL2) ) 
                {
                    if(kGlobal == ZWALL1)
                    {
                        marker(i,j,k,0,0,0) = SOLID;
                    }
                    if(kGlobal == ZWALL2)
                    {
                        marker(i,j,k,0,0,0) = SOLID;
                    }
                }    
            }
            
            for(int k=0; k<marker.n3;k++)
                for(int j=0; j<marker.n2;j++)
                    for(int i=0; i<marker.n1;i++)
                    {
                        int iGlobal = (int) i + (int)(marker.m1) * coord[0] ; 
                        int jGlobal = (int) j + (int)(marker.m2) * coord[1] ; 
                        int kGlobal = (int) k + (int)(marker.m3) * coord[2] ;      
                        
                        // XWALL
                        if( (jGlobal>=YWALL1 && jGlobal<=YWALL2-1) && (kGlobal>=ZWALL1 && kGlobal<=ZWALL2-1) ) 
                        {
                            if(iGlobal == XWALL1)
                            {
                                marker(i,j,k,0,1,0) = SOLID;
                            }
                            if(iGlobal == XWALL2-1)
                            { 
                                marker(i,j,k,0,1,0) = SOLID;
                            }
                        }
                        // YWALL
                        if( (iGlobal>=XWALL1 && iGlobal<=XWALL2-1) && (kGlobal>=ZWALL1 && kGlobal<=ZWALL2-1) ) 
                        {
                            if(jGlobal == YWALL1)
                            {
                                marker(i,j,k,0,1,0) = SOLID;
                            }
                            if(jGlobal == YWALL2-1)
                            {
                                marker(i,j,k,0,1,0) = SOLID;
                            }
                        }
                        // ZWALL
                        if( (iGlobal>=XWALL1 && iGlobal<=XWALL2-1) && (jGlobal>=YWALL1 && jGlobal<=YWALL2-1) ) 
                        {
                            if(kGlobal == ZWALL1)
                            {
                                marker(i,j,k,0,1,0) = SOLID;
                            }
                            if(kGlobal == ZWALL2-1)
                            {
                                marker(i,j,k,0,1,0) = SOLID;
                            }
                        }    
                    }
}


template <typename dataType1>
inline void markNodePoint(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, PANINI_INT FLUID, dataType1 i1,dataType1 i2, dataType1 i3)
{
    marker(i1,i2,i3,0,0,0) = SOLID;
}

template <typename dataType1>
inline void updateSphereMarker(gridBCC3D<1, 1, int> &marker, PANINI_INT SOLID, PANINI_INT FLUID, dataType1 U_SPHERE, dataType1 &XCENTER,dataType1 &YCENTER, dataType1 &ZCENTER, dataType1 RADIUS, dataType1 dt, int step)
{
    dataType1 radius2 = RADIUS*RADIUS; 
    dataType1 distancePerTimeStep = dt*U_SPHERE;
    //   std::cout<<step<<"   "<<dt<<"   "<<U_SPHERE<<"   "<<distancePerTimeStep<<"    "<<XCENTER<<"   ";
    
    XCENTER = XCENTER + distancePerTimeStep;
    //   std::cout<<XCENTER<<std::endl;
    //  int countNode(0),countCell(0);
    for(int k=0; k<marker.n3;k++)
        for(int j=0; j<marker.n2;j++)
            for(int i=0; i<marker.n1;i++)
            {
                if( (i-XCENTER)*(i-XCENTER) + (j-YCENTER)*(j-YCENTER) + (k-ZCENTER)*(k-ZCENTER) <= radius2)
                    marker(i,j,k,0,0,0) = SOLID;
                else
                    marker(i,j,k,0,0,0) = FLUID;
                
                if( (i+0.5-XCENTER)*(i+0.5-XCENTER) + (j+0.5-YCENTER)*(j+0.5-YCENTER) + (k+0.5-ZCENTER)*(k+0.5-ZCENTER) <= radius2)
                    marker(i,j,k,0,1,0) = SOLID;
                else
                    marker(i,j,k,0,1,0) = FLUID;
            }
}

template <int N,int numblock, typename dataType1>
inline void printPopulationBeforeAdvection(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int Group, int vel,std::ofstream &file)
{
    //    int j=3;int i=3;
    for(int k=myGrid.nB3+2; k<=myGrid.nE3-2;k++)
        for(int j=myGrid.nB2+2; j<=myGrid.nE2-2;j++)
            for(int i=myGrid.nB1+2; i<=myGrid.nE1-2;i++)
            {  
                file<< myGrid(i,j,k,Group,myGrid.node[Group],vel) <<std::endl; 
            }
}   

template <int N,int numblock, typename dataType1>
inline void printPopulationAfterAdvection(lbmRD3Q41<dataType1> &lbModel, gridBCC3D<N, numblock, dataType1> &myGrid,int Group, int vel,std::ofstream &file)
{
    //    int j=3;int i=3;
    
    for(int k=myGrid.nB3+2+lbModel.cz[(Group-1)*4+1+vel]; k<=myGrid.nE3-2+lbModel.cz[(Group-1)*4+1+vel];k++)
        for(int j=myGrid.nB2+2+lbModel.cy[(Group-1)*4+1+vel]; j<=myGrid.nE2-2+lbModel.cy[(Group-1)*4+1+vel];j++)
            for(int i=myGrid.nB1+2+lbModel.cx[(Group-1)*4+1+vel]; i<=myGrid.nE1-2+lbModel.cx[(Group-1)*4+1+vel];i++)
            {  
                file<< myGrid(i,j,k,Group,myGrid.node[Group],vel) <<std::endl; 
            }
}   


// inline void markPipe(gridBCC3D<1, 1, int> &marker, int SOLID, double XCENTER,double YCENTER, double ZCENTER, double   RADIUS, int *coord);
// void markTopAndBottomWalls(gridBCC3D<1, 1, int>&, int, int, int*, int, int, int);
// void markTopAndBottomWalls(gridBCC3D<1, 1, int>&, int, int, int*, int, int, int);
