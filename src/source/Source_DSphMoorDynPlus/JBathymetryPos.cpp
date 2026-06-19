//HEAD_DSCODES
/*
 <DUALSPHYSICS>  Copyright (c) 2020 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
 as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
 
 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

 You should have received a copy of the GNU Lesser General Public License along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JBathymetryPos.cpp \brief Implements the class \ref JBathymetryPos.

#include "JBathymetryPos.h"
#include "Functions.h"
#include "JTrianglesMesh.h"
#include "JSpVtkShape.h"
#include "FunGeo3d.h"
#include "JDataArrays.h"
#include "JSpVtkData.h"

#include <algorithm>
#include <climits>
#include <cfloat>
#include <cstring>
#include <cmath>

using namespace std;

//##############################################################################
//# JBathymetryPos
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JBathymetryPos::JBathymetryPos(){
  ClassName="JBathymetryPos";
  PosZ=NULL;
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JBathymetryPos::~JBathymetryPos(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JBathymetryPos::Reset(){
  PosMin=PosMax=TDouble3(0);
  ZminDef=0;
  Scell=0;
  AllocMemory(0,0);
}

//==============================================================================
/// Allocates memory.
//==============================================================================
void JBathymetryPos::AllocMemory(unsigned ncx,unsigned ncy){
  //-Frees allocated memory.
  Ncx=Ncy=0;
  delete[] PosZ; PosZ=NULL;
  //-Allocates requested memory.
  if(ncx && ncy){
    Ncx=ncx;
    Ncy=ncy;
    try{
      PosZ=new double[ncx*ncy];
    }
    catch(const std::bad_alloc){
      Run_Exceptioon(fun::PrintStr(
        "Could not allocate the requested memory (%u x %u).",Ncx,Ncy));
    }
  }
}

//==============================================================================
/// Returns cell according position.
//==============================================================================
tuint2 JBathymetryPos::GetCell(double px,double py)const{
  const double dx=(px-PosMin.x)/Scell;
  const double dy=(py-PosMin.y)/Scell;
  const unsigned cx=(dx>=0? unsigned(dx): UINT_MAX);
  const unsigned cy=(dy>=0? unsigned(dy): UINT_MAX);
  return(cx>=Ncx || cy>=Ncy? TUint2(UINT_MAX): TUint2(cx,cy));
}

//==============================================================================
/// Returns cell according position and fit to domain.
//==============================================================================
tuint2 JBathymetryPos::GetCellFit(double px,double py)const{
  const double dx=(px-PosMin.x)/Scell;
  const double dy=(py-PosMin.y)/Scell;
  const unsigned cx=(dx>=0? unsigned(dx): 0);
  const unsigned cy=(dy>=0? unsigned(dy): 0);
  return(TUint2((cx<Ncx? cx: Ncx-1),(cy<Ncy? cy: Ncy-1)));
}

//==============================================================================
/// Returns minimum and maximum cells of triangle.
//==============================================================================
void JBathymetryPos::GetTriangleCells(tuint3 tri,const tfloat3* vpos
  ,tuint2& cmin,tuint2& cmax)const
{
  const tdouble3 p1=ToTDouble3(vpos[tri.x]);
  const tdouble3 p2=ToTDouble3(vpos[tri.y]);
  const tdouble3 p3=ToTDouble3(vpos[tri.z]);
  const tdouble3 pmin=MinValues(p1,MinValues(p2,p3));
  const tdouble3 pmax=MaxValues(p1,MaxValues(p2,p3));
  cmin=GetCellFit(pmin);
  cmax=GetCellFit(pmax);
}

//==============================================================================
/// Calculates and returns planes of triangle
//==============================================================================
void JBathymetryPos::CalcTrianglePlanes(tuint3 tri,const tfloat3* vpos
  ,tplane3d& pla,tplane3d& pla1,tplane3d& pla2,tplane3d& pla3)const
{
  tdouble3 p1=ToTDouble3(vpos[tri.x]);
  tdouble3 p2=ToTDouble3(vpos[tri.y]);
  tdouble3 p3=ToTDouble3(vpos[tri.z]);
  pla=fgeo::Plane3Pt(p1,p2,p3);
  p1.z=p2.z=p3.z=0;
  const tdouble3 nor=fgeo::VecUnitary(fgeo::ProductVec(p1-p2,p2-p3));
  const tdouble3 p1n=p1+nor;
  const tdouble3 p2n=p2+nor;
  pla1=fgeo::Plane3Pt(p1,p2,p1n);
  pla2=fgeo::Plane3Pt(p2,p3,p2n);
  pla3=fgeo::Plane3Pt(p3,p1,p1n);
}

//==============================================================================
/// Configures object from triangles mesh.
//==============================================================================
void JBathymetryPos::Config(const JTrianglesMesh& tmesh,double scell,double zmindef){
  Reset();
  Scell=scell;
  ZminDef=zmindef;
  if(Scell<=0)Run_Exceptioon("Bathymetry cell size must be greater than zero.");
  //-Compute number of cells.
  PosMin=ToTDouble3(tmesh.GetPosMin());
  PosMax=ToTDouble3(tmesh.GetPosMax());
  const tdouble3 psize=PosMax-PosMin;
  //printf("PosMin-Max:(%g,%g,%g)-(%g,%g,%g)  Size:(%g,%g,%g)\n"
  // ,PosMin.x,PosMin.y,PosMin.z,PosMax.x,PosMax.y,PosMax.z,psize.x,psize.y,psize.z);
  const unsigned ncx=max(1u,unsigned(ceil(psize.x/scell)))+1;
  const unsigned ncy=max(1u,unsigned(ceil(psize.y/scell)))+1;
  const unsigned nct=ncx*ncy;
  //-Allocates memory and set default value.
  AllocMemory(ncx,ncy);
  //printf("Cells:%u x %u = %u\n",Ncx,Ncy,nct);
  for(unsigned c=0;c<nct;c++)PosZ[c]=ZminDef;
  //-Compute PosZ[] starting from triangles.
  const unsigned ntri=tmesh.GetTriCount();
  const tuint3*  vtri=tmesh.GetTriangles();
  const unsigned nver=tmesh.GetVertsCount();
  const tfloat3* vver=tmesh.GetVerts();
  for(unsigned ct=0;ct<ntri;ct++){
    const tuint3 tri=vtri[ct];
    tuint2 cmin,cmax;
    GetTriangleCells(tri,vver,cmin,cmax);
    tplane3d pla,pla1,pla2,pla3;
    CalcTrianglePlanes(tri,vver,pla,pla1,pla2,pla3);
    for(unsigned cy=cmin.y;cy<=cmax.y;cy++){
      const double py=PosMin.y+Scell*cy;
      for(unsigned cx=cmin.x;cx<=cmax.x;cx++){
        const tdouble3 ps=TDouble3(PosMin.x+Scell*cx,py,0);
        bool posin=(fgeo::PlanePoint(pla1,ps)<=0);
        posin=posin && (fgeo::PlanePoint(pla2,ps)<=0);
        posin=posin && (fgeo::PlanePoint(pla3,ps)<=0);
        if(posin){
          const double pz=(pla.c!=0? (-(pla.a*ps.x+pla.b*ps.y+pla.d)/pla.c): ZminDef);
          const unsigned cc=cy*Ncx+cx;
          if(PosZ[cc]==ZminDef || (PosZ[cc]<pz && pz!=ZminDef))PosZ[cc]=pz;
        }
      }
    }
  }
  //-Saves VTK with points (debug).
  if(0)SaveVtkPoints("DG_PointsZ.vtk");
}

//==============================================================================
/// Returns Z according to position (X,Y) without interpolation.
//==============================================================================
double JBathymetryPos::GetPosz(unsigned cx,unsigned cy)const{
  return(cx>=Ncx || cy>=Ncy? ZminDef: PosZ[cy*Ncx+cx]);
}

//==============================================================================
/// Returns Z according to position (X,Y) without interpolation.
//==============================================================================
double JBathymetryPos::GetPosz(double px,double py)const{
  const tuint2 cmin=GetCell(px,py);
  return(GetPosz(cmin.x,cmin.y));
}

//==============================================================================
/// Returns Z according to position (X,Y) with interpolation.
//==============================================================================
double JBathymetryPos::GetPoszInterpolate(double px,double py)const{
  const tuint2 cmin=GetCell(px,py);
  if(cmin.x==UINT_MAX || cmin.y==UINT_MAX)return ZminDef;
  const double p1=GetPosz(cmin.x,cmin.y);
  const double p2=(cmin.x+1<=Ncx? GetPosz(cmin.x+1,cmin.y  ): p1);
  const double p3=(cmin.y+1<=Ncy? GetPosz(cmin.x  ,cmin.y+1): p1);
  const double p4=(cmin.x+1<=Ncx && cmin.y+1<=Ncy? GetPosz(cmin.x+1,cmin.y+1): (cmin.x+1<=Ncx? p2: p1));
  const double pxmin=PosMin.x+Scell*cmin.x;
  const double pymin=PosMin.y+Scell*cmin.y;
  const double fx=(px-pxmin)/Scell;
  const double fy=(py-pymin)/Scell;
  const double pz_y1=(p2-p1)*fx+p1;
  const double pz_y2=(p4-p3)*fx+p3;
  const double pz=(pz_y2-pz_y1)*fy+pz_y1;
  return(pz);
}

//==============================================================================
/// Saves VTK with points (debug).
//==============================================================================
void JBathymetryPos::SaveVtkPoints(std::string file)const{
  const unsigned np=Ncx*Ncy;
  if(!np)Run_ExceptioonFile("Points data is not available.",file);
  JDataArrays arrays;
  tfloat3* pos =arrays.CreateArrayPtrFloat3("Pos" ,np);
  float*   posz=arrays.CreateArrayPtrFloat ("PosZ",np);
  for(unsigned cy=0;cy<Ncy;cy++)for(unsigned cx=0;cx<Ncx;cx++){
    const unsigned cc=cy*Ncx+cx;
    const tdouble3 ps=TDouble3(PosMin.x+Scell*cx,PosMin.y+Scell*cy,PosZ[cc]);
    pos[cc]=ToTFloat3(ps);
    posz[cc]=float(ps.z);
  }
  JSpVtkData::Save(file,arrays,"Pos");

}

//==============================================================================
/// Saves VTK with bottom positions according to user configuration (debug).
//==============================================================================
void JBathymetryPos::SaveVtkBottom(std::string file,tdouble3 pmin,tdouble3 pmax
  ,double dp,bool interpolate)const
{
  if(!PosZ)Run_ExceptioonFile("Points data is not available.",file);
  const tdouble3 psize=pmax-pmin;
  //printf("Domain:(%g,%g,%g)-(%g,%g,%g)  Size:(%g,%g,%g)\n"
  // ,pmin.x,pmin.y,pmin.z,pmax.x,pmax.y,pmax.z,psize.x,psize.y,psize.z);
  const unsigned ncx=max(1u,unsigned(ceil(psize.x/dp)))+1;
  const unsigned ncy=max(1u,unsigned(ceil(psize.y/dp)))+1;
  const unsigned np=ncx*ncy;
  JDataArrays arrays;
  tfloat3* pos =arrays.CreateArrayPtrFloat3("Pos" ,np);
  float*   posz=arrays.CreateArrayPtrFloat ("PosZ",np);
  for(unsigned cy=0;cy<ncy;cy++)for(unsigned cx=0;cx<ncx;cx++){
    const unsigned cc=cy*ncx+cx;
    const double px=pmin.x+dp*cx;
    const double py=pmin.y+dp*cy;
    const double pz=(interpolate? GetPoszInterpolate(px,py): GetPosz(px,py));
    pos[cc]=ToTFloat3(TDouble3(px,py,pz));
    posz[cc]=float(pz);
  }
  JSpVtkData::Save(file,arrays,"Pos");

}


