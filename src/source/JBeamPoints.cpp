//HEAD_DSTOOLS
/*
<DUALSPHYSICS> Copyright (c) 2025 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

This file is part of DualSPHysics. 

DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/


/// \file JBeamPoints.cpp \brief Implements the class \ref JBeamPoints.

#include "JBeamPoints.h"
#include "Functions.h"
#include "FunGeo3d.h"

#include <cstring>
#include <climits>
#include <algorithm>

using namespace std;

#pragma warning(disable:4018) //Cancels signed/unsigned mismatch.

#define BEAM_NORMALMODESMOOTH //-Use smooth mode since non-smooth mode is not finished!

//##############################################################################
//# JBeamPoints
//##############################################################################

//==============================================================================
/// Computes scalar bending moments from rotations and element lengths.
//==============================================================================
static void ComputeBendingMomentComponent(const unsigned nodcount,const bool paf
  ,const bool pbf,const double young,const double inertia,const double* beamdx
  ,const double* relrot,double* bendingm)
{
  for(unsigned idn=0;idn<nodcount;idn++)bendingm[idn]=0;
  const auto safevalue=[](double v){ return(fun::IsNAN(v)||fun::IsInfinity(v)? 0.: v); };
  const auto elemstiffness=[&](unsigned iseg){
    const unsigned id=std::min(iseg,nodcount-1);
    const double dx=beamdx[id];
    return(dx? young*inertia/dx: 0.);
  };

  //-A fixed support imposes zero rotation and therefore provides the maximum
  // stiffness at the boundary node. A free support cannot transmit moment.
  if(paf) bendingm[0]=safevalue(2.*elemstiffness(0)*relrot[0]);
  else    bendingm[0]=0.;

  for(unsigned idn=1;idn+1<nodcount;idn++){
    const double kpre=elemstiffness(idn-1);
    const double kpos=elemstiffness(idn);
    const double bendpre=kpre*(relrot[idn]-relrot[idn-1]);
    const double bendpos=kpos*(relrot[idn+1]-relrot[idn]);
    bendingm[idn]=safevalue(0.5*(bendpre+bendpos));
  }

  if(pbf) bendingm[nodcount-1]=safevalue(-2.*elemstiffness(nodcount-2)*relrot[nodcount-1]);
  else    bendingm[nodcount-1]=0.;
}

//==============================================================================
/// Computes a stable orthonormal section basis from a tangent vector.
//==============================================================================
static void ComputeStableBasis3D(const tdouble3 &tangent,tdouble3 &vec1,tdouble3 &vec2){
  const tdouble3 dirx=TDouble3(1,0,0);
  const tdouble3 diry=TDouble3(0,1,0);
  const tdouble3 dirz=TDouble3(0,0,1);
  tdouble3 t=fgeo::VecUnitary(tangent);
  if(fun::IsEqual(t,TDouble3(0,0,0),DBL_EPSILON))t=dirx;

  //-Prefer global Y as reference because X/Z beams keep the legacy section
  // convention. For beams close to Y, use global Z so size.z remains vertical.
  tdouble3 ref=diry;
  if(std::abs(fgeo::ProductScalar(t,ref))>0.9)ref=dirz;
  if(std::abs(fgeo::ProductScalar(t,ref))>0.9)ref=dirx;

  vec2=fgeo::VecUnitary(ref-t*fgeo::ProductScalar(ref,t));
  if(fun::IsEqual(vec2,TDouble3(0,0,0),DBL_EPSILON)){
    vec2=fgeo::VecUnitary(fgeo::ProductVec(dirx,t));
    if(fun::IsEqual(vec2,TDouble3(0,0,0),DBL_EPSILON))
      vec2=fgeo::VecUnitary(fgeo::ProductVec(dirz,t));
  }
  vec1=fgeo::VecUnitary(fgeo::ProductVec(t,vec2));
  vec2=fgeo::VecUnitary(fgeo::ProductVec(vec1,t));
}

//==============================================================================
/// Computes the tangent vector in a given node.
//==============================================================================
tdouble3 JBeamPoints::ComputeNodeTangent(unsigned cnod,unsigned nodcount,const tdouble3* nodpos){
  if(cnod>=nodcount)fun::Run_ExceptioonFun("Node number is invalid.");
  const tdouble3 pt   =nodpos[cnod];
  const tdouble3 ptpre=(cnod>0?          nodpos[cnod-1]: pt);
  const tdouble3 ptpos=(cnod+1<nodcount? nodpos[cnod+1]: pt);
  tdouble3 tangent=fgeo::VecUnitary(ptpos-ptpre);
  if(fun::IsEqual(tangent,TDouble3(0,0,0),DBL_EPSILON)){
    if(cnod>0) tangent=fgeo::VecUnitary(pt-ptpre);
    if(fun::IsEqual(tangent,TDouble3(0,0,0),DBL_EPSILON) && cnod+1<nodcount) tangent=fgeo::VecUnitary(ptpos-pt);
    if(fun::IsEqual(tangent,TDouble3(0,0,0),DBL_EPSILON)) tangent=TDouble3(1,0,0);
  }
  return tangent;
}

//==============================================================================
/// Returns space vectors in nodes.
//==============================================================================
void JBeamPoints::ComputeNodeVectors2D(unsigned cnod,unsigned nodcount
  ,const tdouble3* nodpos,const tdouble3 dir,tdouble3 &vec1,tdouble3 &vec2)
{
  tdouble3 tangent=ComputeNodeTangent(cnod,nodcount,nodpos);
  // project to XZ plane (Y is up) for 2D behaviour
  tangent.y=0.0;
  if(fun::IsEqual(tangent,TDouble3(0,0,0),DBL_EPSILON)) tangent=TDouble3(1,0,0);
  tangent=fgeo::VecUnitary(tangent);
  vec1=TDouble3(-tangent.z,0.0,tangent.x);
  vec2=TDouble3(0.0,1.0,0.0);
}

//==============================================================================
/// Returns space vectors in nodes.
//==============================================================================
void JBeamPoints::ComputeNodeVectors3D(unsigned cnod,unsigned nodcount
  ,const tdouble3* nodpos,const tdouble3 dir,tdouble3 &vec1,tdouble3 &vec2)
{ 
  ComputeStableBasis3D(ComputeNodeTangent(cnod,nodcount,nodpos),vec1,vec2);
}

//==============================================================================
/// Returns space vectors in nodes.
//==============================================================================
void JBeamPoints::ComputeAllNodeVectors(const unsigned nodcount,const tdouble3* nodpos
    ,tdouble3* vec1,tdouble3* vec2,bool simulate2d){
  if (simulate2d)ComputeAllNodeVectors2D(nodcount,nodpos,vec1,vec2);
  else           ComputeAllNodeVectors3D(nodcount,nodpos,vec1,vec2);
}

//==============================================================================
/// Returns space vectors in nodes.
//==============================================================================
void JBeamPoints::ComputeAllNodeVectors2D(const unsigned nodcount,const tdouble3* nodpos
  ,tdouble3* vec1,tdouble3* vec2){ 
  tdouble3 dir=fgeo::VecUnitary(nodpos[nodcount-1]-nodpos[0]);
  for(unsigned cn=0;cn<nodcount;cn++){
    ComputeNodeVectors2D(cn,nodcount,nodpos,dir,vec1[cn],vec2[cn]);
  }
}

//==============================================================================
/// Returns space vectors in nodes.
//==============================================================================
void JBeamPoints::ComputeAllNodeVectors3D(const unsigned nodcount,const tdouble3* nodpos
  ,tdouble3* vec1,tdouble3* vec2){ 
  if(!nodcount)return;
  tdouble3 tangent=ComputeNodeTangent(0,nodcount,nodpos);
  ComputeStableBasis3D(tangent,vec1[0],vec2[0]);
  for(unsigned cn=1;cn<nodcount;cn++){
    tangent=ComputeNodeTangent(cn,nodcount,nodpos);
    tdouble3 v1=fgeo::VecUnitary(vec1[cn-1]-tangent*fgeo::ProductScalar(vec1[cn-1],tangent));
    if(fun::IsEqual(v1,TDouble3(0,0,0),DBL_EPSILON))
      v1=fgeo::VecUnitary(fgeo::ProductVec(tangent,vec2[cn-1]));
    if(fun::IsEqual(v1,TDouble3(0,0,0),DBL_EPSILON))
      ComputeStableBasis3D(tangent,v1,vec2[cn]);
    else vec2[cn]=fgeo::VecUnitary(fgeo::ProductVec(v1,tangent));
    vec1[cn]=v1;
  }
}

//==============================================================================
/// Computes particles data in beam starting from initial particles data.
//==============================================================================
void JBeamPoints::ComputePartDataNode(const unsigned nodcount,const tdouble3* nodpos
    ,unsigned np,const tdouble3* pos,const tfloat3* nor,unsigned* partnodnum
    ,tfloat3* partnodpos,tfloat3* partnodnor,bool simulate2d){
  if(simulate2d)ComputePartDataNode2D(nodcount,nodpos,np,pos,nor,partnodnum,partnodpos,partnodnor);
  else          ComputePartDataNode3D(nodcount,nodpos,np,pos,nor,partnodnum,partnodpos,partnodnor);
}

//==============================================================================
/// Computes particles data in beam starting from initial particles data.
//==============================================================================
void JBeamPoints::ComputePartDataNode2D(const unsigned nodcount,const tdouble3* nodpos
  ,unsigned np,const tdouble3* pos,const tfloat3* nor
  ,unsigned* partnodnum,tfloat3* partnodpos,tfloat3* partnodnor){ 
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  const bool normals=(nor!=NULL && partnodnor!=NULL);
  const tdouble3 p1=nodpos[0];
  const tdouble3 p1vec=nodpos[1]-p1;
  const tdouble3 plast=nodpos[nodcount-1];
  const double dnode=fgeo::PointDist(p1vec);
  if(dnode<=DBL_EPSILON) fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");
  const double invdnode=1.0/dnode;
  const tplane3d pla=fgeo::PlanePtVec(p1,p1vec);
  const double dismax=fgeo::PlaneDistSign(pla,plast);
  const double tolerance=dnode*0.000001;
  tdouble3 vec1,vec2;
  tdouble3 dir=fgeo::VecUnitary(plast-p1);
  ComputeNodeVectors2D(0,nodcount,nodpos,dir,vec1,vec2);
  const tplane3d plavec1=fgeo::PlanePtVec(p1,vec1);
  const unsigned maxcn=(nodcount>=2)? nodcount-2u : 0u;
  for(unsigned p=0;p<np;p++){
    const tdouble3 ps=pos[p];
    unsigned cn=0; double localz=0.0;
    ComputeNodeIndexLocalZ(pla,dismax,tolerance,dnode,invdnode,maxcn,ps,cn,localz);
    const double localx=fgeo::PlaneDistSign(plavec1,ps);
    const tdouble3 psn=TDouble3(localx,0.0,localz);
    partnodpos[p]=ToTFloat3(psn);
    partnodnum[p]=cn;

    if(normals){
      const tfloat3 nn=nor[p];
      if(nn!=TFloat3(0)){
        const tdouble3 psg=ps+ToTDouble3(nn);
        const double distg=fgeo::PlaneDistSign(pla,psg);
        const tdouble3 psgn=TDouble3(fgeo::PlaneDistSign(plavec1,psg),0.0,(distg-dnode*double(cn))*invdnode);
        partnodnor[p]=ToTFloat3(psgn);
      }
      else partnodnor[p]=TFloat3(FLT_MAX);
    }
  }
}

//==============================================================================
/// Computes particles data in beam starting from initial particles data.
//==============================================================================
void JBeamPoints::ComputePartDataNode3D(const unsigned nodcount,const tdouble3* nodpos
  ,unsigned np,const tdouble3* pos,const tfloat3* nor
  ,unsigned* partnodnum,tfloat3* partnodpos,tfloat3* partnodnor)
{ 
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  const bool normals=(nor!=NULL && partnodnor!=NULL);
  const tdouble3 p1=nodpos[0];
  const tdouble3 p1vec=nodpos[1]-p1;
  const tdouble3 plast=nodpos[nodcount-1];
  const double dnode=fgeo::PointDist(p1vec);
  if(dnode<=DBL_EPSILON) fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");
  const double invdnode=1.0/dnode;
  const tplane3d pla=fgeo::PlanePtVec(p1,p1vec);
  const double dismax=fgeo::PlaneDistSign(pla,plast);
  const double tolerance=dnode*0.000001;
  tdouble3 vec1,vec2;
  tdouble3 dir=fgeo::VecUnitary(plast-p1);
  ComputeNodeVectors3D(0,nodcount,nodpos,dir,vec1,vec2);
  const tplane3d plavec1=fgeo::PlanePtVec(p1,vec1);
  const tplane3d plavec2=fgeo::PlanePtVec(p1,vec2);
  const unsigned maxcn=(nodcount>=2)? nodcount-2u : 0u;
  for(unsigned p=0;p<np;p++){
    const tdouble3 ps=pos[p];
    unsigned cn=0; double localz=0.0;
    ComputeNodeIndexLocalZ(pla,dismax,tolerance,dnode,invdnode,maxcn,ps,cn,localz);
    const double localx=fgeo::PlaneDistSign(plavec1,ps);
    const double localy=fgeo::PlaneDistSign(plavec2,ps);
    const tdouble3 psn=TDouble3(localx, localy, localz);
    partnodpos[p]=ToTFloat3(psn);
    partnodnum[p]=cn;

    if(normals){
      const tfloat3 nn=nor[p];
      if(nn!=TFloat3(0)){
        const tdouble3 psg=ps+ToTDouble3(nn);
        const double distg=fgeo::PlaneDistSign(pla,psg);
        const tdouble3 psgn=TDouble3(fgeo::PlaneDistSign(plavec1,psg)
          ,fgeo::PlaneDistSign(plavec2,psg),(distg-dnode*double(cn))*invdnode);
        partnodnor[p]=ToTFloat3(psgn);
      }
      else partnodnor[p]=TFloat3(FLT_MAX);
    }
  }
}
//==============================================================================
/// Computes current particles data starting from nodes positions
//==============================================================================
void JBeamPoints::ComputePartData2D(const unsigned nodcount,const tdouble3* nodpos
  ,const tdouble3* nodvec1,const tdouble3* nodvec2
  ,unsigned np,const unsigned* partnodnum,const tfloat3* partnodpos
  ,const tfloat3* partnodnor,tdouble3* pos,tfloat3* nor)
{ 
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  const bool normals=(nor!=NULL && partnodnor!=NULL);
  for(unsigned p=0;p<np;p++){
    //const bool DG=(p==215);
    const tfloat3 pnp=partnodpos[p];
    const unsigned cn=partnodnum[p];
    const tdouble3 pn1=nodpos[cn];
    const tdouble3 pn2=nodpos[cn+1];
    const tdouble3 pn1b=pn1+nodvec1[cn  ]*pnp.x;
    const tdouble3 pn2b=pn2+nodvec1[cn+1]*pnp.x;
    const tdouble3 ps=pn1b + (pn2b-pn1b)*pnp.z;
    pos[p]=ps;
    //if(DG)printf("\nB-> pos[%d]:(%f,%f,%f) cn:%d dis0:%f dis1:%f\n",p,ps.x,ps.y,ps.z,cn,pnp.z,pnp.x);
    if(normals){
      const tfloat3 pnpg=partnodnor[p];
      //if(DG)printf("B---> Normal: dis0:%f dis1:%f\n",pnpg.z,pnpg.x);
      if(pnpg.x!=FLT_MAX){
        #ifdef BEAM_NORMALMODESMOOTH
          const tdouble3 pn1bg=pn1+nodvec1[cn  ]*pnpg.x;
          const tdouble3 pn2bg=pn2+nodvec1[cn+1]*pnpg.x;
          const tdouble3 psg=pn1bg + (pn2bg-pn1bg)*pnpg.z;
          nor[p]=ToTFloat3(psg-ps);
        #else 
          const tdouble3 v0=fgeo::VecUnitary(pn2b-pn1b);
          const tdouble3 v1=TDouble3(v0.z,0,-v0.x);
          nor[p]=ToTFloat3(v1*(pnpg.x-pnp.x) + v0*(pnpg.z-pnp.z));
        #endif    
      }
      else nor[p]=TFloat3(0,0,0);
    }
  }
}

//==============================================================================
/// Computes the rotation on each node according to the displacement.
//==============================================================================
void JBeamPoints::ComputeBeamRot(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const tdouble3 size,double* beamrot,double* beamdx,bool simulate2d)
{
  if(simulate2d)ComputeBeamRot2D(nodcount,nodinitpos,nodpos,size,beamrot,beamdx);
  else{
    tdouble3* beamrot3d=new tdouble3[nodcount];
    ComputeBeamRot3D(nodcount,nodinitpos,nodpos,size,beamrot3d,beamdx);
    for(unsigned idn=0;idn<nodcount;idn++)
      beamrot[idn]=sqrt(beamrot3d[idn].y*beamrot3d[idn].y+beamrot3d[idn].z*beamrot3d[idn].z);
    delete[] beamrot3d; beamrot3d=NULL;
  }
}

//==============================================================================
/// Computes the rotation on each node according to the displacement in 2D.
//==============================================================================
void JBeamPoints::ComputeBeamRot2D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const tdouble3 size,double* beamrot,double* beamdx) 
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");

  //-Compute relative rotations for each node
  for(unsigned idn=0;idn<nodcount;idn++) {
    const tdouble3 pt=nodpos[idn]; //-Node position
    const tdouble3 ptpre=(idn>0?         nodpos[idn-1]:pt); //-Previous node position
    const tdouble3 ptpos=(idn+1<nodcount?nodpos[idn+1]:pt); //-Next node position
    const tdouble3 pt0=nodinitpos[idn]; //-Next node position
    const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Next initial node position
    const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt); //-Next node position
    const tdouble3 seg0=(idn>=nodcount-1? pt0-ptpre0: ptpos0-pt0);
    tdouble3 axis0=fgeo::VecUnitary(seg0);
    axis0.y=0.0;
    if(fun::IsEqual(axis0,TDouble3(0),DBL_EPSILON))axis0=TDouble3(1,0,0);
    axis0=fgeo::VecUnitary(axis0);
    const tdouble3 trans0=TDouble3(-axis0.z,0.0,axis0.x);
    double dx=fgeo::ProductScalar(seg0,axis0);
    const double dz=fgeo::ProductScalar((idn>=nodcount-1? pt-ptpre: pt-ptpos),trans0);
    dx=std::abs(dx);
    double rphi=dx?std::asin(dz/dx):0;
    if(fun::IsNAN(rphi)||fun::IsInfinity(rphi))rphi=0;
    beamrot[idn]=rphi;
    if(beamdx)beamdx [idn]=dx; 
  }
}

//==============================================================================
/// Computes the rotation on each node according to the displacement in 3D.
//==============================================================================
void JBeamPoints::ComputeBeamRot3D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const tdouble3 size,tdouble3* beamrot,double* beamdx)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  const tdouble3 dir0=fgeo::VecUnitary(nodinitpos[nodcount-1]-nodinitpos[0]);
  for(unsigned idn=0;idn<nodcount;idn++){
    const tdouble3 pt   =nodpos[idn];
    const tdouble3 ptpre=(idn>0?          nodpos[idn-1]:pt);
    const tdouble3 ptpos=(idn+1<nodcount? nodpos[idn+1]:pt);
    const tdouble3 pt0   =nodinitpos[idn];
    const tdouble3 ptpre0=(idn>0?          nodinitpos[idn-1]:pt0);
    const tdouble3 ptpos0=(idn+1<nodcount? nodinitpos[idn+1]:pt0);
    const tdouble3 seg0=(idn>=nodcount-1? pt0-ptpre0: ptpos0-pt0);
    const tdouble3 seg =(idn>=nodcount-1? pt -ptpre : ptpos -pt );
    const tdouble3 axis=fgeo::VecUnitary(seg0);
    tdouble3 vec1,vec2;
    ComputeNodeVectors3D(idn,nodcount,nodinitpos,dir0,vec1,vec2);
    const double dx=fgeo::PointDist(seg0);
    const double sx=fgeo::ProductScalar(seg,axis);
    const double sy=fgeo::ProductScalar(seg,vec1);
    const double sz=fgeo::ProductScalar(seg,vec2);
    const double roty=sx? atan2(sz,sx): 0.;   //-Bending about local Y-like axis.
    const double rotz=sx? -atan2(sy,sx): 0.;  //-Bending about local Z-like axis.
    beamrot[idn]=TDouble3(0
      ,(fun::IsNAN(roty)||fun::IsInfinity(roty)? 0.: roty)
      ,(fun::IsNAN(rotz)||fun::IsInfinity(rotz)? 0.: rotz));
    if(beamdx)beamdx[idn]=dx;
  }
}

//==============================================================================
/// Computes the bending moment on each node according to the displacement.
//==============================================================================
void JBeamPoints::ComputeBendingMoment(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const bool paf,const bool pbf,const tdouble3 size
  ,const double young,double* bendingm,bool simulate2d)
{
  if(simulate2d)ComputeBendingMoment2D(nodcount,nodinitpos,nodpos,paf,pbf,size,young,bendingm);
  else{
    tdouble3* bendingm3d=new tdouble3[nodcount];
    ComputeBendingMoment3D(nodcount,nodinitpos,nodpos,paf,pbf,size,young,bendingm3d);
    for(unsigned idn=0;idn<nodcount;idn++)
      bendingm[idn]=sqrt(bendingm3d[idn].y*bendingm3d[idn].y+bendingm3d[idn].z*bendingm3d[idn].z);
    delete[] bendingm3d; bendingm3d=NULL;
  }
}

//==============================================================================
/// Computes the bending moment on each node according to the displacement in 2D.
//==============================================================================
void JBeamPoints::ComputeBendingMoment2D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const bool paf,const bool pbf,const tdouble3 size
  ,const double young,double* bendingm) 
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");

  //-Arrays for beam rotations and displacement
  double* beamrot=new double[nodcount];
  double* beamdx =new double[nodcount];
  memset(beamrot,0,sizeof(double)*nodcount);
  memset(beamdx ,0,sizeof(double)*nodcount);

  //-Compute rotations amd displacements.
  ComputeBeamRot2D(nodcount,nodinitpos,nodpos,size,beamrot,beamdx);

  // Beam along X-axis
  const double sy=size.y; // width  (in Y)
  const double sz=size.z; // height (in Z)

  // Second moments of area for a rectangular section (Y-Z plane)
  const double Iyy=sy*(sz*sz*sz)/12.0;  //<Bending about Y-axis
  const double Izz=sz*(sy*sy*sy)/12.0;  //<Bending about Z-axis

  //===================================
  //----------------------------
  //- Node A: Fixed
  //- Node B: Free
  //----------------------------
  if(paf && !pbf){
    //-Compute total rotations and bending moment.
    for(int idn=nodcount-1;idn>=0;idn--){
      //-Initial positions
      const tdouble3 pt0   =nodinitpos[idn];                        //<Initial node position
      const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Next initial node position
      const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt0); //<Next initial node position
      //-Node rotations
      const double rot   =beamrot[idn];                         //<Node rotation
      const double rotpre=(idn>0?          beamrot[idn-1]:rot); //<Previous node rotation
      const double rotpos=(idn+1<nodcount? beamrot[idn+1]:rot); //<Next node rotation
      double phi=(rot-rotpre); //<Converts relative rotations to total rotations along the beam (backward).
      if(!idn           ) phi=paf?rotpos:0;
      if(idn>=nodcount-1) phi=pbf?rotpre:0;
      if(fun::IsNAN(phi)||fun::IsInfinity(phi))phi=0;
      beamrot[idn]=phi;
      const double dx=beamdx[idn];
      const double k=young*Iyy/dx; //<Stiffness of the beam.
      double bendnod=phi*k; //<Bending moment along the beam length.
      if(!idn           ) bendnod=paf?bendnod*2:0;
      if(idn>=nodcount-1) bendnod=pbf?bendnod*2:0;
      if(fun::IsNAN(bendnod)||fun::IsInfinity(bendnod))bendnod=0;
      bendingm[idn]=bendnod;
    }
    //-Interpolate
    for(unsigned idn=0;idn<nodcount;idn++) {
      //-Node rotations
      const double bend =bendingm[idn];                         //<Node rotation
      const double bendpre=(idn>0?          bendingm[idn-1]:bend); //<Previous node rotation
      const double bendpos=(idn+1<nodcount? bendingm[idn+1]:bend); //<Next node rotation
      double intbend=idn>=nodcount-1?(bend+bendpre)/2:(bend+bendpos)/2; //<Linear interpolation of the rotations.
      if(fun::IsNAN(intbend)||fun::IsInfinity(intbend))intbend=0;
      if(idn>=nodcount-1 && !pbf)intbend=0; 
      bendingm[idn]=intbend;
    }
  }
  //----------------------------
  //- Node A: Free
  //- Node B: Fixed
  //----------------------------
  if(!paf && pbf){
    //-Compute total rotations and bending moment.
    for(unsigned idn=0;idn<nodcount;idn++){
      //-Initial positions
      const tdouble3 pt0   =nodinitpos[idn];                        //<Initial node position
      const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Next initial node position
      const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt0); //<Next initial node position
      //-Node rotations
      const double rot   =beamrot[idn];                         //<Node rotation
      const double rotpre=(idn>0?          beamrot[idn-1]:rot); //<Previous node rotation
      const double rotpos=(idn+1<nodcount? beamrot[idn+1]:rot); //<Next node rotation
      double phi=-(rot-rotpos); //<Converts relative rotations to total rotations along the beam (backward). //Negative because it goes on the contrary direction.
      if(!idn           ) phi=paf?rotpos:0;
      if(idn>=nodcount-1) phi=pbf?rotpre:0;
      if(fun::IsNAN(phi)||fun::IsInfinity(phi))phi=0;
      beamrot[idn]=phi;
      const double dx=beamdx[idn];
      const double k=young*Iyy/dx; //<Stiffness of the beam.
      double bendnod=phi*k; //<Bending moment along the beam length.
      if(!idn           ) bendnod=paf?bendnod*2:0;
      if(idn>=nodcount-1) bendnod=pbf?bendnod*2:0;
      if(fun::IsNAN(bendnod)||fun::IsInfinity(bendnod))bendnod=0;
      bendingm[idn]=bendnod;
    }
    //-Interpolate
    for(unsigned idn=0;idn<nodcount;idn++) {
      //-Node rotations
      const double bend =bendingm[idn];                         //<Node rotation
      const double bendpre=(idn>0?          bendingm[idn-1]:bend); //<Previous node rotation
      const double bendpos=(idn+1<nodcount? bendingm[idn+1]:bend); //<Next node rotation
      double intbend=idn>=nodcount-1?(bend+bendpre)/2:(bend+bendpos)/2; //<Linear interpolation of the rotations.
      if(fun::IsNAN(intbend)||fun::IsInfinity(intbend))intbend=0;
      if(!idn && !pbf)intbend=0; 
      bendingm[idn]=intbend;
    }
  }
  //----------------------------
  //- Node A: Fixed
  //- Node B: Fixed
  //----------------------------
  else if(paf && pbf){
    //-Compute total rotations and bending moment.
    {
      //-From the middle to the first element (backward)
      for(int idn=nodcount/2;idn>=0;idn--){
        //-Initial positions
        const tdouble3 pt0   =nodinitpos[idn];                        //<Initial node position
        const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Next initial node position
        const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt0); //<Next initial node position
        //-Node rotations
        const double rot   =beamrot[idn];                         //<Node rotation
        const double rotpre=(idn>0?          beamrot[idn-1]:rot); //<Previous node rotation
        const double rotpos=(idn+1<nodcount? beamrot[idn+1]:rot); //<Next node rotation
        double phi=(rot-rotpre); //<Converts relative rotations to total rotations along the beam (backward).
        if(!idn           ) phi=paf?rotpos*2:0;
        if(idn>=nodcount-1) phi=pbf?rotpre*2:0;
        if(fun::IsNAN(phi)||fun::IsInfinity(phi))phi=0;
        beamrot[idn]=phi;
        const double dx=beamdx[idn];
        const double k=young*Iyy/dx; //<Stiffness of the beam.
        double bendnod=phi*k; //<Bending moment along the beam length.
        if(!idn           ) bendnod=paf?bendnod*2:0;
        if(idn>=nodcount-1) bendnod=pbf?bendnod*2:0;
        if(fun::IsNAN(bendnod)||fun::IsInfinity(bendnod))bendnod=0;
        bendingm[idn]=bendnod;
      }
      //-From the middle to the las element (forward)
      for(unsigned idn=nodcount/2+1;idn<nodcount;idn++){
        //-Initial positions
        const tdouble3 pt0   =nodinitpos[idn];                        //<Initial node position
        const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Next initial node position
        const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt0); //<Next initial node position
        //-Node rotations
        const double rot   =beamrot[idn];                         //<Node rotation
        const double rotpre=(idn>0?          beamrot[idn-1]:rot); //<Previous node rotation
        const double rotpos=(idn+1<nodcount? beamrot[idn+1]:rot); //<Next node rotation
        double phi=-(rot-rotpos); //<Converts relative rotations to total rotations along the beam (backward).
        if(!idn           ) phi=paf?rotpos*2:0;
        if(idn>=nodcount-1) phi=pbf?rotpre*2:0;
        if(fun::IsNAN(phi)||fun::IsInfinity(phi))phi=0;
        beamrot[idn]=phi;
        const double dx=beamdx[idn];
        const double k=young*Iyy/dx; //<Stiffness of the beam.
        double bendnod=phi*k; //<Bending moment along the beam length.
        if(!idn           ) bendnod=paf?bendnod*2:0;
        if(idn>=nodcount-1) bendnod=pbf?bendnod*2:0;
        if(fun::IsNAN(bendnod)||fun::IsInfinity(bendnod))bendnod=0;
        bendingm[idn]=bendnod;
      }
      //-Interpolate bending moments.
      for(unsigned idn=0;idn<nodcount;idn++) {
        //-Node rotations
        const double bend =bendingm[idn];                         //<Node rotation
        const double bendpre=(idn>0?          bendingm[idn-1]:bend); //<Previous node rotation
        const double bendpos=(idn+1<nodcount? bendingm[idn+1]:bend); //<Next node rotation
        double intbend=idn>=nodcount-1?(bend+bendpre)/2:(bend+bendpos)/2; //<Linear interpolation of the rotations.
        if(fun::IsNAN(intbend)||fun::IsInfinity(intbend))intbend=0;
        if(idn>=nodcount-1 && !pbf)intbend=0; 
        bendingm[idn]=intbend;
      }
    }
  }
  //----------------------------
  //- Node A: Free
  //- Node B: Free
  //----------------------------
  if(!paf && !pbf){
    //-Compute total rotations and bending moment.
    {
      //-From the middle to the first element (backward)
      for(int idn=nodcount/2;idn>=0;idn--){
        //-Initial positions
        const tdouble3 pt0   =nodinitpos[idn];                        //<Initial node position
        const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Next initial node position
        const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt0); //<Next initial node position
        //-Node rotations
        const double rot   =beamrot[idn];                         //<Node rotation
        const double rotpre=(idn>0?          beamrot[idn-1]:rot); //<Previous node rotation
        const double rotpos=(idn+1<nodcount? beamrot[idn+1]:rot); //<Next node rotation
        double phi=(rot-rotpre); //<Converts relative rotations to total rotations along the beam (backward).
        if(!idn           ) phi=paf?rotpos*2:0;
        if(idn>=nodcount-1) phi=pbf?rotpre*2:0;
        if(fun::IsNAN(phi)||fun::IsInfinity(phi))phi=0;
        beamrot[idn]=phi;
        const double dx=beamdx[idn];
        const double k=young*Iyy/dx; //<Stiffness of the beam.
        double bendnod=phi*k; //<Bending moment along the beam length.
        if(!idn           ) bendnod=paf?bendnod*2:0;
        if(idn>=nodcount-1) bendnod=pbf?bendnod*2:0;
        if(fun::IsNAN(bendnod)||fun::IsInfinity(bendnod))bendnod=0;
        bendingm[idn]=bendnod;
      }
      //-From the middle to the las element (forward)
      for(unsigned idn=nodcount/2+1;idn<nodcount;idn++){
        //-Initial positions
        const tdouble3 pt0   =nodinitpos[idn];                        //<Initial node position
        const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Previous initial node position
        const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt0); //<Next initial node position
        //-Node rotations
        const double rot   =beamrot[idn];                         //<Node rotation
        const double rotpre=(idn>0?          beamrot[idn-1]:rot); //<Previous node rotation
        const double rotpos=(idn+1<nodcount? beamrot[idn+1]:rot); //<Next node rotation
        double phi=-(rot-rotpos); //<Converts relative rotations to total rotations along the beam (backward).
        if(!idn           ) phi=paf?rotpos*2:0;
        if(idn>=nodcount-1) phi=pbf?rotpre*2:0;
        if(fun::IsNAN(phi)||fun::IsInfinity(phi))phi=0;
        beamrot[idn]=phi;
        const double dx=beamdx[idn];
        const double k=young*Iyy/dx; //<Stiffness of the beam.
        double bendnod=phi*k; //<Bending moment along the beam length.
        if(!idn           ) bendnod=paf?bendnod*2:0;
        if(idn>=nodcount-1) bendnod=pbf?bendnod*2:0;
        if(fun::IsNAN(bendnod)||fun::IsInfinity(bendnod))bendnod=0;
        bendingm[idn]=bendnod;
      }
      //-Interpolate bending moments.
      for(unsigned idn=0;idn<nodcount;idn++) {
        //-Node rotations
        const double bend =bendingm[idn];                         //<Node rotation
        const double bendpre=(idn>0?          bendingm[idn-1]:bend); //<Previous node rotation
        const double bendpos=(idn+1<nodcount? bendingm[idn+1]:bend); //<Next node rotation
        double intbend=idn>=nodcount-1?(bend+bendpre)/2:(bend+bendpos)/2; //<Linear interpolation of the rotations.
        if(fun::IsNAN(intbend)||fun::IsInfinity(intbend))intbend=0;
        if(!idn            && !paf)intbend=0; 
        if(idn>=nodcount-1 && !pbf)intbend=0; 
        bendingm[idn]=intbend;
      }
    }
  }

  //-For debug
  //if(1){
  //  for(unsigned idn=0;idn<nodcount;idn++) {
  //    const tdouble3 pt=nodpos[idn]; //-Node position
  //    const double rot=beamrot[idn]; //-Node position
  //    const double bmoment=bendingm[idn]; //-Node position
  //    printf("Data for node: %d\n",idn);
  //    printf("   POS: (%s) \n",fun::Double3gStr(pt).c_str());
  //    printf("   ROT: (%g) \n",rot);
  //    printf("   bmoment=%g \n\n",bmoment);
  //  }
  //  getchar();
  //}
  delete[] beamrot; beamrot=NULL;
  delete[] beamdx;  beamdx=NULL;
}

//==============================================================================
/// Computes biaxial bending moment on each node according to the displacement in 3D.
//==============================================================================
void JBeamPoints::ComputeBendingMoment3D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const bool paf,const bool pbf,const tdouble3 size
  ,const double young,tdouble3* bendingm)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  tdouble3* beamrot=new tdouble3[nodcount];
  double* beamdx=new double[nodcount];
  double* roty=new double[nodcount];
  double* rotz=new double[nodcount];
  double* bendy=new double[nodcount];
  double* bendz=new double[nodcount];
  memset(beamrot,0,sizeof(tdouble3)*nodcount);
  memset(beamdx ,0,sizeof(double  )*nodcount);
  memset(roty   ,0,sizeof(double  )*nodcount);
  memset(rotz   ,0,sizeof(double  )*nodcount);
  memset(bendy  ,0,sizeof(double  )*nodcount);
  memset(bendz  ,0,sizeof(double  )*nodcount);

  ComputeBeamRot3D(nodcount,nodinitpos,nodpos,size,beamrot,beamdx);
  for(unsigned idn=0;idn<nodcount;idn++){
    roty[idn]=beamrot[idn].y;
    rotz[idn]=beamrot[idn].z;
  }

  const double sy=size.y;
  const double sz=size.z;
  const double Iyy=sy*(sz*sz*sz)/12.0;
  const double Izz=sz*(sy*sy*sy)/12.0;
  ComputeBendingMomentComponent(nodcount,paf,pbf,young,Iyy,beamdx,roty,bendy);
  ComputeBendingMomentComponent(nodcount,paf,pbf,young,Izz,beamdx,rotz,bendz);
  for(unsigned idn=0;idn<nodcount;idn++)bendingm[idn]=TDouble3(0,bendy[idn],bendz[idn]);

  delete[] beamrot; beamrot=NULL;
  delete[] beamdx;  beamdx =NULL;
  delete[] roty;    roty   =NULL;
  delete[] rotz;    rotz   =NULL;
  delete[] bendy;   bendy  =NULL;
  delete[] bendz;   bendz  =NULL;
}

//==============================================================================
/// Computes the stress on a particle according to the bending moment of each node.
//==============================================================================
//void JBeamPoints::ComputeBeamStress(const unsigned nodcount,const unsigned idn,const double* bendingm,const tdouble3 posp
//  ,const tdouble3 size,const tfloat3 relpos,double &beamstress,bool simulate2d)
//{
//  if(simulate2d)ComputeBeamStress2D(nodcount,idn,bendingm,posp,size,relpos,beamstress);
//  else ComputeBeamStress3D(nodcount,idn,(const tdouble3*)bendingm,posp,size,relpos,beamstress);
//}

//==============================================================================
/// Computes the stress on a particle according to the bending moment of each node. in 2D.
//==============================================================================
void JBeamPoints::ComputeBeamStress2D(const unsigned nodcount,const unsigned idn
  ,const double* bendingm,const tdouble3 posp,const tdouble3 size
  ,const tfloat3 relpos,double &beamstress)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(idn<0 || idn>=nodcount)fun::Run_ExceptioonFun("Not enough idn is out of the range.");

  //-Current rotations
  const double bend   =bendingm[idn];                         //<Node rotation
  const double bendpos=(idn+1<nodcount?bendingm[idn+1]:bend); //<Next node rotation
  //-Linear interpolation of the angle for a particle.
  const double bendp=bend+relpos.x*(bendpos-bend); //<Interpolate angle.
  //-Computes the distances.
  const double dz=relpos.z; //<Distance in Z to the axis.
  //-Gets the size of the beam.
  const double sx=size.x;
  const double sy=size.y;
  const double sz=size.z;
  //-Computes the moments of inertia.
  const double Ixx=sx*(sz*sz*sz)/12; //<First moment of inertia
  const double Iyy=sy*(sz*sz*sz)/12; //<Second moment of inertia
  const double Izz=sz*(sx*sx*sx)/12; //<Third moment of inertia
  //-Computes the stess.
  beamstress=Iyy?-bendp/Iyy*dz:0;//<Beam stress
  if(fun::IsInfinity(beamstress)||fun::IsNAN(beamstress))beamstress=0;

  //-For debug
  //if(1){
  //  if(beamstress){
  //    printf("Data for particle: %s\n",fun::Double3gStr(posp).c_str());
  //    printf("   bend: (%g,%g) \n",bend,bendpos);
  //    printf("   posp: (%s) \n",fun::Double3gStr(posp).c_str());
  //    printf("   relpos: (%s) \n",fun::Float3gStr(relpos).c_str());
  //    printf("   sx=%g, sy=%g, sz=%g \n",sx,sy,sz);
  //    printf("   Ixx=%g, Iyy=%g, Izz=%g \n",Ixx,Iyy,Izz);
  //    printf("   dz=%g, beamstress=%g \n\n",dz,beamstress);
  //    getchar();
  //  }
  //}
}

//==============================================================================
/// Computes the stress on a particle according to biaxial bending moment in 3D.
//==============================================================================
void JBeamPoints::ComputeBeamStress3D(const unsigned nodcount,const unsigned idn
  ,const tdouble3* bendingm,const tdouble3 posp,const tdouble3 size
  ,const tfloat3 relpos,double &beamstress)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(idn>=nodcount)fun::Run_ExceptioonFun("Node id is out of the range.");

  const tdouble3 bend   =bendingm[idn];
  const tdouble3 bendpos=(idn+1<nodcount? bendingm[idn+1]: bend);
  const double s=relpos.x;
  const tdouble3 bendp=bend+(bendpos-bend)*s;

  const double y=relpos.y;
  const double z=relpos.z;
  const double sy=size.y;
  const double sz=size.z;
  const double Iyy=sy*(sz*sz*sz)/12.0;
  const double Izz=sz*(sy*sy*sy)/12.0;
  const double stressy=(Iyy? -bendp.y/Iyy*z: 0.);
  const double stressz=(Izz?  bendp.z/Izz*y: 0.);
  beamstress=stressy+stressz;
  if(fun::IsInfinity(beamstress)||fun::IsNAN(beamstress))beamstress=0;
}

//==============================================================================
/// Computes the the relative position of a given particle to the beam axis.
//==============================================================================
void JBeamPoints::ComputePartRelPos(const unsigned nodcount,const tdouble3* nodpos
  ,const unsigned np,const unsigned* partnodnum,const tdouble3* initpos,tfloat3* relpos
  ,bool simulate2d)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!simulate2d){
    const tdouble3 dir=fgeo::VecUnitary(nodpos[nodcount-1]-nodpos[0]);
    for(unsigned p=0;p<np;p++){
      const tdouble3 posp=initpos[p];
      const unsigned idn=partnodnum[p];
      const tdouble3 pt=nodpos[idn];
      const tdouble3 ptpos=(idn+1<nodcount? nodpos[idn+1]: pt);
      const tdouble3 axis=fgeo::VecUnitary(ptpos-pt);
      tdouble3 vec1,vec2;
      ComputeNodeVectors3D(idn,nodcount,nodpos,dir,vec1,vec2);
      const tdouble3 r=posp-pt;
      const double seglen=fgeo::PointDist(ptpos-pt);
      const double s=(seglen? fgeo::ProductScalar(r,axis)/seglen: 0.);
      relpos[p]=TFloat3(float(s),float(fgeo::ProductScalar(r,vec1)),float(fgeo::ProductScalar(r,vec2)));
    }
    return;
  }
  for(unsigned p=0;p<np;p++) {
    //-Particle data.
    const tdouble3 posp=initpos[p];   //<Particle position.
    const unsigned idn=partnodnum[p]; //<Node id.

    //-Current positions
    const tdouble3 pt   =nodpos[idn];                        //<Node position
    const tdouble3 ptpos=(idn+1<nodcount? nodpos[idn+1]:pt); //<Next node position
    const double tol=1e-5;//<Tolerance to set 0
    tdouble3 axis=fgeo::VecUnitary(ptpos-pt);
    axis.y=0.0;
    if(fun::IsEqual(axis,TDouble3(0),DBL_EPSILON))axis=TDouble3(1,0,0);
    axis=fgeo::VecUnitary(axis);
    const tdouble3 trans=TDouble3(-axis.z,0.0,axis.x);
    const tdouble3 r=posp-pt;
    const double seglen=fgeo::ProductScalar(ptpos-pt,axis);
    tfloat3 relp=TFloat3(float(seglen? fgeo::ProductScalar(r,axis)/seglen: 0.)
      ,float(posp.y-pt.y),float(fgeo::ProductScalar(r,trans)));
    relp.x=std::abs(relp.x)<tol?0:relp.x;
    relp.y=std::abs(relp.y)<tol?0:relp.y;
    relp.z=std::abs(relp.z)<tol?0:relp.z;
    relpos[p]=relp;
  }
}

//==============================================================================
/// Shared helper: compute node index and local z (clamped) for a particle position
//==============================================================================
void JBeamPoints::ComputeNodeIndexLocalZ(const tplane3d &pla,const double dismax,const double tolerance
  ,const double dnode,const double invdnode,const unsigned maxcn,const tdouble3 &ps,unsigned &cn,double &localz){
  double dist=fgeo::PlaneDistSign(pla,ps);
  if(dist<0 && dist>-tolerance) dist=0; // precision adjust
  if(dist>dismax && dist<=dismax+tolerance) dist=dismax; // precision adjust
  if(dist<0 || dist>dismax) fun::Run_ExceptioonFun("Particles outside the beam.");
  cn=(unsigned)(dist*invdnode);
  if(cn > maxcn) cn=maxcn;
  localz=(dist-dnode*(double)cn) * invdnode;
  if(localz < 0.0) localz=0.0; else if(localz>1.0) localz=1.0;
}
