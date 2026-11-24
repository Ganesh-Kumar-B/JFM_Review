#ifndef _MARKER_LINK_H_
#define _MARKER_LINK_H_

#include<mpi.h>
#include<iostream>
#include<fstream>
#include<iomanip>
#include<cmath>
#include<vector>
#include"../grid/latticeDescriptor.h"
#include"../grid/gridBCC3DBasic.h"
#include"../etc/paniniAliases.h"
#include"../lattice/D3RQ41.h"
#include"../etc/simdHelper.h"
#include"../communication/procInfo3D.h"

template <int N,int numBlock,typename dataType1>
struct markerList
{
  int fluidToSolid;
  int solidToFluid;
  int x;
  int y;
  int z;
  
  dataType1 normx;
  dataType1 normy;
  dataType1 normz;
  
  int groupFtoS[numBlock];
  int groupStoF[numBlock];
  int velFtoS[numBlock][N];
//   int velStoF[numBlock][N];
  dataType1 f[numBlock][N];

  markerList()
  {
   fluidToSolid = 0;   
   solidToFluid = 0; 
   for(int i=0;i<numBlock;i++)
   {
    groupFtoS[i] = 0;
    groupStoF[i] = 0;
    for(int index=0;index<N;index++)
    {
     velFtoS[i][index] = 0;
//      velStoF[i][index] = 0;
     f[i][index]       = 0.0;
    }
   }
  }
};

template <int N,int numblock, typename dataType1>
void markSphere_list(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord,latticeInfo &simParam);

template <int N,int numblock, typename dataType1>
void markPipe_list(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord,latticeInfo &simParam);

template <int N,int numblock, typename dataType1>
void markDiffuseList(std::vector< markerList<N,numblock,dataType1> > &diffuseListNode, std::vector< markerList<N,numblock,dataType1> > &diffuseListCell,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, dataType1 XCENTER,dataType1 YCENTER, dataType1 ZCENTER, dataType1 RADIUS, int *coord,latticeInfo &simParam);

template <int N,int numblock, typename dataType1>
void markTopandBottomWall(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, int *coord,latticeInfo &simParam);

template <int N,int numblock, typename dataType1>
void markBump(std::vector< markerList<N,numblock,dataType1> > &nodeMarker, std::vector< markerList<N,numblock,dataType1> > &cellMarker,lbmRD3Q41<dataType1> &lbModel, PANINI_INT SOLID, int *coord,latticeInfo &simParam,int pointX,int pointY,int pointZ);
#endif
