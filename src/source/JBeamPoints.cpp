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
////==============================================================================
////==============================================================================
//void JBeamPoints::ComputeSpaceVectors(unsigned cnod,unsigned nodcount
//  ,const tdouble3* nodpos,tdouble3 &vec1,tdouble3 &vec2)
//{ 
//  if(cnod>=nodcount)fun::Run_ExceptioonFun("Node number is invalid.");
//  const tdouble3 pt   =nodpos[cnod];
//  const tdouble3 ptpre=(cnod>0?          nodpos[cnod-1]: pt);
//  const tdouble3 ptpos=(cnod+1<nodcount? nodpos[cnod+1]: pt);
//  const tdouble3 vecnext=fgeo::VecUnitary(ptpos-ptpre);
//  vec1=fgeo::VecOrthogonal2(vecnext,1,true);
//  vec2=fgeo::VecOrthogonal2(vecnext,1,false);
//}

//==============================================================================
/// Returns space vectors in nodes.
//==============================================================================
void JBeamPoints::ComputeNodeVectors2D(unsigned cnod,unsigned nodcount
  ,const tdouble3* nodpos,const tdouble3 dir,tdouble3 &vec1,tdouble3 &vec2)
{ 
  if(cnod>=nodcount)fun::Run_ExceptioonFun("Node number is invalid.");
  const tdouble3 pt   =nodpos[cnod]; //-Node position
  const tdouble3 ptpre=(cnod>0?          nodpos[cnod-1]: pt); //-Previous node position
  const tdouble3 ptpos=(cnod+1<nodcount? nodpos[cnod+1]: pt); //-Next node position
  double x=ptpre.x-ptpos.x; //-Distance in X
  double z=ptpre.z-ptpos.z; //-Distance in Z
  double mod=sqrt(x*x+z*z); //-Module
  x=x/mod; z=z/mod;
  vec1.x=-z;
  vec1.y=0;
  vec1.z=x;
  //vec2=fgeo::ProductVec(ptpos-ptpre,vec1);
  vec2=TDouble3(0,1,0);
}

//==============================================================================
/// Returns space vectors in nodes.
//==============================================================================
void JBeamPoints::ComputeNodeVectors3D(unsigned cnod,unsigned nodcount
  ,const tdouble3* nodpos,const tdouble3 dir,tdouble3 &vec1,tdouble3 &vec2)
{ 
  if(cnod>=nodcount)fun::Run_ExceptioonFun("Node number is invalid.");
  const tdouble3 pt   =nodpos[cnod]; //-Node position
  const tdouble3 ptpre=(cnod>0?          nodpos[cnod-1]: pt); //-Previous node position
  const tdouble3 ptpos=(cnod+1<nodcount? nodpos[cnod+1]: pt); //-Next node position

  const double x0=ptpre.x-ptpos.x; //-Distance in X
  const double y0=ptpre.y-ptpos.y; //-Distance in Y
  const double z0=ptpre.z-ptpos.z; //-Distance in Z
  const double xx0=x0*x0;
  const double yy0=y0*y0;
  const double zz0=z0*z0;
  double x,y,z;
  //- Vector 1
  double mod=sqrt(xx0+zz0); //-Module
  x=!mod?0:x0/mod; z=!mod?0:z0/mod;
  vec1.x=-z;
  vec1.y=0;
  vec1.z=x;
  //- Vector 2
  double mod2=sqrt(yy0+zz0); //-Module
  y=!mod2?0:y0/mod2; z=!mod2?0:z0/mod2;
  //vec2.x=0;
  //vec2.y=-z;
  //vec2.z=y;
  vec2=TDouble3(0,1,0);
  //printf("NodVec1=(%g,%g,%g);NodVec1=(%g,%g,%g)\n", vec1.x, vec1.y, vec1.z, vec2.x, vec2.y, vec2.z);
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
  ,tdouble3* vec1,tdouble3* vec2)
{ 
  tdouble3 dir=fgeo::VecUnitary(nodpos[nodcount-1]-nodpos[0]);
  for(unsigned cn=0;cn<nodcount;cn++){
    ComputeNodeVectors2D(cn,nodcount,nodpos,dir,vec1[cn],vec2[cn]);
  }
}

//==============================================================================
/// Returns space vectors in nodes.
//==============================================================================
void JBeamPoints::ComputeAllNodeVectors3D(const unsigned nodcount,const tdouble3* nodpos
  ,tdouble3* vec1,tdouble3* vec2)
{ 
  tdouble3 dir=fgeo::VecUnitary(nodpos[nodcount-1]-nodpos[0]);
  for(unsigned cn=0;cn<nodcount;cn++){
    ComputeNodeVectors3D(cn,nodcount,nodpos,dir,vec1[cn],vec2[cn]);
  }
}

//==============================================================================
/// Computes particles data in beam starting from initial particles data.
//==============================================================================
void JBeamPoints::ComputePartDataNode(const unsigned nodcount,const tdouble3* nodpos
    ,unsigned np,const tdouble3* pos,const tfloat3* nor,unsigned* partnodnum
    ,tfloat3* partnodpos,tfloat3* partnodnor,bool simulate2d)
{
  if(simulate2d)ComputePartDataNode2D(nodcount,nodpos,np,pos,nor,partnodnum,partnodpos,partnodnor);
  else          ComputePartDataNode3D(nodcount,nodpos,np,pos,nor,partnodnum,partnodpos,partnodnor);
}

//==============================================================================
/// Computes particles data in beam starting from initial particles data.
//==============================================================================
void JBeamPoints::ComputePartDataNode2D(const unsigned nodcount,const tdouble3* nodpos
  ,unsigned np,const tdouble3* pos,const tfloat3* nor
  ,unsigned* partnodnum,tfloat3* partnodpos,tfloat3* partnodnor)
{ 
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  const bool normals=(nor!=NULL && partnodnor!=NULL);
  const tdouble3 p1=nodpos[0];
  const tdouble3 p1vec=nodpos[1]-p1;
  const tdouble3 plast=nodpos[nodcount-1];
  const double dnode=fgeo::PointDist(p1vec);
  const tplane3d pla=fgeo::PlanePtVec(p1,p1vec);
  const double dismax=fgeo::PlaneDistSign(pla,plast);
  const double tolerance=dnode*0.000001;
  tdouble3 vec1,vec2;
  tdouble3 dir=fgeo::VecUnitary(plast-p1);
  ComputeNodeVectors2D(0,nodcount,nodpos,dir,vec1,vec2);
  const tplane3d plavec1=fgeo::PlanePtVec(p1,vec1);
  //printf("dismax:%g\n",dismax);
  for(unsigned p=0;p<np;p++){
    //const bool DG=(p==215);
    const tdouble3 ps=pos[p];
    double dist=fgeo::PlaneDistSign(pla,ps);
    if(dist<0 && dist>-tolerance)dist=0; //-Ajuste por error de precision.
    if(dist>dismax && dist<=dismax+tolerance)dist=dismax; //-Ajuste por error de precision.
    if(dist<0 || dist>dismax)fun::Run_ExceptioonFun("Particles outside the beam.");
    unsigned cn=unsigned(dist/dnode);
    if(cn>=nodcount-2)cn=nodcount-2;
    const tdouble3 psn=TDouble3(fgeo::PlaneDistSign(plavec1,ps), 0, (dist-dnode*cn)/dnode);
    partnodpos[p]=ToTFloat3(psn);
    partnodnum[p]=cn;
    //if(DG)printf("A-> pos[%d]:(%f,%f,%f) cn:%d dis0:%f dis1:%f\n",p,ps.x,ps.y,ps.z,cn,psn.z,psn.x);
    if(normals){
      const tfloat3 nn=nor[p];
      if(nn!=TFloat3(0)){
          const tdouble3 psg=ps+ToTDouble3(nn); //-Ghost position.
          double distg=fgeo::PlaneDistSign(pla,psg);
          const tdouble3 psgn=TDouble3(fgeo::PlaneDistSign(plavec1,psg), 0, (distg-dnode*cn)/dnode);
          partnodnor[p]=ToTFloat3(psgn);
        //if(DG)printf("A---> nor[%d]:(%f,%f,%f) dis0:%f dis1:%f\n",p,nn.x,nn.y,nn.z,psgn.z,psgn.x);
      }
      else partnodnor[p]=TFloat3(FLT_MAX);
    }
    //printf("pos[%d]:(%9f,%g,%9f) dist:%5g  node:%u -> (%f,%g,%f)\n",p,ps.x,ps.y,ps.z,dist,cn,psn.x,psn.y,psn.z);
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
  const tplane3d pla=fgeo::PlanePtVec(p1,p1vec);
  const double dismax=fgeo::PlaneDistSign(pla,plast);
  const double tolerance=dnode*0.000001;
  tdouble3 vec1,vec2;
  tdouble3 dir=fgeo::VecUnitary(plast-p1);
  ComputeNodeVectors3D(0,nodcount,nodpos,dir,vec1,vec2);
  const tplane3d plavec1=fgeo::PlanePtVec(p1,vec1);
  const tplane3d plavec2=fgeo::PlanePtVec(p1,vec2);
  //printf("dismax:%g\n",dismax);
  for(unsigned p=0;p<np;p++){
    //const bool DG=(p==215);
    const tdouble3 ps=pos[p];
    double dist=fgeo::PlaneDistSign(pla,ps);
    if(dist<0 && dist>-tolerance)dist=0; //-Ajuste por error de precision.
    if(dist>dismax && dist<=dismax+tolerance)dist=dismax; //-Ajuste por error de precision.
    if(dist<0 || dist>dismax)fun::Run_ExceptioonFun("Particles outside the beam.");
    unsigned cn=unsigned(dist/dnode);
    if(cn>=nodcount-2)cn=nodcount-2;
    const tdouble3 psn=TDouble3(fgeo::PlaneDistSign(plavec1,ps), fgeo::PlaneDistSign(plavec2,ps), (dist-dnode*cn)/dnode);
    partnodpos[p]=ToTFloat3(psn);
    partnodnum[p]=cn;
    //if(DG)printf("A-> pos[%d]:(%f,%f,%f) cn:%d dis0:%f dis1:%f\n",p,ps.x,ps.y,ps.z,cn,psn.z,psn.x);
    if(normals){
      const tfloat3 nn=nor[p];
      if(nn!=TFloat3(0)){
        const tdouble3 psg=ps+ToTDouble3(nn); //-Ghost position.
        double distg=fgeo::PlaneDistSign(pla,psg);
        const tdouble3 psgn=TDouble3(fgeo::PlaneDistSign(plavec1,psg), fgeo::PlaneDistSign(plavec2,ps), (distg-dnode*cn)/dnode);
        partnodnor[p]=ToTFloat3(psgn);
        //if(DG)printf("A---> nor[%d]:(%f,%f,%f) dis0:%f dis1:%f\n",p,nn.x,nn.y,nn.z,psgn.z,psgn.x);
      }
      else partnodnor[p]=TFloat3(FLT_MAX);
    }
    //if(DG)printf("pos[%d]:(%9f,%g,%9f) dist:%5g  node:%u -> (%f,%g,%f)\n",p,ps.x,ps.y,ps.z,dist,cn,psn.x,psn.y,psn.z);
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
void JBeamPoints::ComputeBeamRot(const unsigned nodcount,const tdouble3* nodinitpos,const tdouble3* nodpos,const tdouble3 size,double* beamrot,bool simulate2d)
{
  if(simulate2d)ComputeBeamRot2D(nodcount,nodinitpos,nodpos,size,beamrot);
}

//==============================================================================
/// Computes the rotation on each node according to the displacement in 2D.
//==============================================================================
void JBeamPoints::ComputeBeamRot2D(const unsigned nodcount,const tdouble3* nodinitpos,const tdouble3* nodpos,const tdouble3 size,double* beamrot) 
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");

  //-Initial positions
  const tdouble3 ptfirst0 =nodinitpos[0];
  const tdouble3 ptlast0  =nodinitpos[nodcount-1];
  tdouble3 dir0=fgeo::VecUnitary(ptlast0-ptfirst0); //-Vector of direction normalized. | Vector de direccion normalizado.

  //-Gets the size of the beam.
  const double sx=size.x;
  const double sy=size.y;
  const double sz=size.z;

  //-Computes the moments of inertia.
  const double Ixx=sx*(sz*sz*sz)/12;
  const double Iyy=sy*(sz*sz*sz)/12; //<Second moment of inertia
  const double Izz=sz*(sx*sx*sx)/12;

  //-Compute relative rotations for each node
  for(unsigned idn=0;idn<nodcount;idn++) {
    const tdouble3 pt=nodpos[idn]; //-Node position
    const tdouble3 ptpre=(idn>0?         nodpos[idn-1]:pt); //-Previous node position
    const tdouble3 ptpos=(idn+1<nodcount?nodpos[idn+1]:pt); //-Next node position
    const tdouble3 pt0=nodinitpos[idn]; //-Next node position
    const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Next initial node position
    const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt); //-Next node position
    double dx=0,dz=0;
    if(idn>=nodcount-1){
      JBeamPoints::GetDistanceX(dir0,pt0  ,ptpre0,dx);
      JBeamPoints::GetDistanceZ(dir0,ptpre,pt    ,dz);
    }
    else{
      JBeamPoints::GetDistanceX(dir0,pt0  ,ptpos0,dx);
      JBeamPoints::GetDistanceZ(dir0,ptpos,pt    ,dz);
    }
    dx=std::abs(dx);
    double rphi=dx?std::asin(dz/dx):0;
    if(fun::IsNAN(rphi)||fun::IsInfinity(rphi))rphi=0;
    beamrot[idn]=rphi;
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
}

//==============================================================================
/// Computes the bending moment on each node according to the displacement in 2D.
//==============================================================================
void JBeamPoints::ComputeBendingMoment2D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const bool paf,const bool pbf,const tdouble3 size
  ,const double young,double* bendingm) 
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");

  //-Initial positions
  const tdouble3 ptfirst0 =nodinitpos[0];
  const tdouble3 ptlast0  =nodinitpos[nodcount-1];
  tdouble3 dir0=fgeo::VecUnitary(ptlast0-ptfirst0); //-Vector of direction normalized. | Vector de direccion normalizado.

  double* beamrot=new double[nodcount];
  double* beamdx =new double[nodcount];
  memset(beamrot,0,sizeof(double)*nodcount);
  memset(beamdx ,0,sizeof(double)*nodcount);

  //tdouble3 dirdtv=fgeo::VecUnitary(nodpos[0]-nodpos[nodcount-1]); //-Vector of direction normalized. | Vector de direccion normalizado.

  //-Gets the size of the beam.
  const double sx=size.x;
  const double sy=size.y;
  const double sz=size.z;

  //-Computes the moments of inertia.
  const double Ixx=sx*(sz*sz*sz)/12;
  const double Iyy=sy*(sz*sz*sz)/12; //<Second moment of inertia
  const double Izz=sz*(sx*sx*sx)/12;

  //-Compute relative rotations for each node
  for(unsigned idn=0;idn<nodcount;idn++) {
    const tdouble3 pt=nodpos[idn]; //-Node position
    const tdouble3 ptpre=(idn>0?         nodpos[idn-1]:pt); //-Previous node position
    const tdouble3 ptpos=(idn+1<nodcount?nodpos[idn+1]:pt); //-Next node position
    const tdouble3 pt0=nodinitpos[idn]; //-Next node position
    const tdouble3 ptpre0=(idn>0         ?nodinitpos[idn-1]:pt0); //<Next initial node position
    const tdouble3 ptpos0=(idn+1<nodcount?nodinitpos[idn+1]:pt); //-Next node position
    double dx=0,dz=0;
    if(idn>=nodcount-1){
      JBeamPoints::GetDistanceX(dir0,pt0  ,ptpre0,dx);
      JBeamPoints::GetDistanceZ(dir0,ptpre,pt    ,dz);
    }
    else{
      JBeamPoints::GetDistanceX(dir0,pt0  ,ptpos0,dx);
      JBeamPoints::GetDistanceZ(dir0,ptpos,pt    ,dz);
    }
    dx=std::abs(dx);
    double rphi=dx?std::asin(dz/dx):0;
    if(fun::IsNAN(rphi)||fun::IsInfinity(rphi))rphi=0;
    beamrot[idn]=rphi;
    beamdx [idn]=dx; 
  }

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
/// Computes the stress on a particle according to the bending moment of each node.
//==============================================================================
void JBeamPoints::ComputeBeamStress(const unsigned nodcount,const unsigned idn,const double* bendingm,const tdouble3 posp
  ,const tdouble3 size,const tfloat3 relpos,double &beamstress,bool simulate2d)
{
  if(simulate2d)ComputeBeamStress2D(nodcount,idn,bendingm,posp,size,relpos,beamstress);
  //else        ComputeBeamStress3D(nodcount,idn,bendingm,posp,size,relpos,beamstress);
}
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
/// Computes the the relative position of a given particle to the beam axis.
//==============================================================================
void JBeamPoints::ComputePartRelPos(const unsigned nodcount,const tdouble3* nodpos
  ,const unsigned np,const unsigned* partnodnum,const tdouble3* initpos,tfloat3* relpos)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  tdouble3 dir=fgeo::VecUnitary(nodpos[nodcount-1]-nodpos[0]); //-Vector of direction normalized. | Vector de direccion normalizado.
  for(unsigned p=0;p<np;p++) {
    //-Particle data.
    const tdouble3 posp=initpos[p];   //<Particle position.
    const unsigned idn=partnodnum[p]; //<Node id.

    //-Current positions
    const tdouble3 pt   =nodpos[idn];                        //<Node position
    const tdouble3 ptpos=(idn+1<nodcount? nodpos[idn+1]:pt); //<Next node position
    const double tol=1e-5;//<Tolerance to set 0
    if (fun::IsEqual(dir,TDouble3(1,0,0),DBL_EPSILON)) {
      float pt0x   =(float)(posp.x-pt.x);
      float ptpos0x=(float)(ptpos.x-pt.x);
      float relx   =pt0x/ptpos0x;
      tfloat3 relp =TFloat3(relx,(float)(posp.y-pt.y),(float)(posp.z-pt.z));
      relp.x=std::abs(relx  )<tol?0:relx;
      relp.y=std::abs(relp.y)<tol?0:relp.y;
      relp.z=std::abs(relp.z)<tol?0:relp.z;
      relpos[p]=relp;    
    }
    else if (fun::IsEqual(dir,TDouble3(0,0,1),DBL_EPSILON)) {
      float pt0z   =(float)(posp.z-pt.z );
      float ptpos0z=(float)(ptpos.z-pt.z);
      float relz   =pt0z/ptpos0z;
      tfloat3 relp =TFloat3((float)(posp.x-pt.x),(float)(posp.y-pt.y),relz);
      relp.z=std::abs(relp.x)<tol?0:relp.x;
      relp.y=std::abs(relp.y)<tol?0:relp.y;
      relp.x=std::abs(relz  )<tol?0:relz;
      relpos[p]=relp;
    }
    else fun::Run_ExceptioonFun(fun::PrintStr("Only (%s) and (%s) directions are available yet. Given: (%s)"
      ,fun::Double3gStr(TDouble3(1,0,0)).c_str(),fun::Double3gStr(TDouble3(0,0,1)).c_str(),fun::Double3gStr(dir).c_str()));
  }
}
//------------------------------
//------------------------------
//-Transform from local to global coordinates
void JBeamPoints::GetDistance(const unsigned nodcount,const tdouble3* nodinitpos,const tdouble3 node1,const tdouble3 node2,double &dx,double &dy,double &dz){
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  //-Initial positions
  const tdouble3 ptfirst =nodinitpos[0];
  const tdouble3 ptlast  =nodinitpos[nodcount-1];
  tdouble3 dir=fgeo::VecUnitary(ptlast-ptfirst); //-Vector of direction normalized. | Vector de direccion normalizado.
  JBeamPoints::GetDistance(dir,node1,node2,dx,dy,dz);
}

void JBeamPoints::GetDistanceX(const unsigned nodcount,const tdouble3* nodinitpos,const tdouble3 node1,const tdouble3 node2,double &dx){
  double dy=0,dz=0;;
  JBeamPoints::GetDistance(nodcount,nodinitpos,node1,node2,dx,dy,dz);
}

void JBeamPoints::GetDistanceY(const unsigned nodcount,const tdouble3* nodinitpos,const tdouble3 node1,const tdouble3 node2,double &dy){
  double dx=0,dz=0;;
  JBeamPoints::GetDistance(nodcount,nodinitpos,node1,node2,dx,dy,dz);
}

void JBeamPoints::GetDistanceZ(const unsigned nodcount,const tdouble3* nodinitpos,const tdouble3 node1,const tdouble3 node2,double &dz){
  double dx=0,dy=0;;
  JBeamPoints::GetDistance(nodcount,nodinitpos,node1,node2,dx,dy,dz);
}

void JBeamPoints::GetDistance(const tdouble3 dir,const tdouble3 node1,const tdouble3 node2,double &dx,double &dy,double &dz){
  if (fun::IsEqual(dir,TDouble3(1,0,0),DBL_EPSILON)) {
    dx=node2.x-node1.x; dy=node2.y-node1.y; dz=node2.z-node1.z;
  }
  else if (fun::IsEqual(dir,TDouble3(0,0,1),DBL_EPSILON)) {
    dx=node2.z-node1.z; dy=node2.y-node1.y; dz=node2.x-node1.x;
  }
  else fun::Run_ExceptioonFun(fun::PrintStr("Only (%s) and (%s) directions are available yet. Given: (%s)"
   ,fun::Double3gStr(TDouble3(1,0,0)).c_str(),fun::Double3gStr(TDouble3(0,0,1)).c_str(),fun::Double3gStr(dir).c_str()));
}

void JBeamPoints::GetDistanceX(const tdouble3 dir,const tdouble3 node1,const tdouble3 node2,double &dx){
  double dy=0,dz=0;;
  JBeamPoints::GetDistance(dir,node1,node2,dx,dy,dz);
}

void JBeamPoints::GetDistanceY(const tdouble3 dir,const tdouble3 node1,const tdouble3 node2,double &dy){
  double dx=0,dz=0;;
  JBeamPoints::GetDistance(dir,node1,node2,dx,dy,dz);
}

void JBeamPoints::GetDistanceZ(const tdouble3 dir,const tdouble3 node1,const tdouble3 node2,double &dz){
  double dx=0,dy=0;;
  JBeamPoints::GetDistance(dir,node1,node2,dx,dy,dz);
}

void JBeamPoints::GetSize(const unsigned nodcount,const tdouble3* nodinitpos,double &sx,double &sy,double &sz){
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  //-Initial positions
  const tdouble3 ptfirst =nodinitpos[0];
  const tdouble3 ptlast  =nodinitpos[nodcount-1];
  tdouble3 dir=fgeo::VecUnitary(ptlast-ptfirst); //-Vector of direction normalized. | Vector de direccion normalizado.
  if (fun::IsEqual(dir,TDouble3(1,0,0),DBL_EPSILON)) {
    sx=sx; sy=sy; sz=sz;
  }
  else if (fun::IsEqual(dir,TDouble3(0,0,1),DBL_EPSILON)) {
    const double sxx=sx;
    sx=sz; sy=sy; sz=sxx;
  }
  else fun::Run_ExceptioonFun(fun::PrintStr("Only (%s) and (%s) directions are available yet. Given: (%s)"
    ,fun::Double3gStr(TDouble3(1,0,0)).c_str(),fun::Double3gStr(TDouble3(0,0,1)).c_str(),fun::Double3gStr(dir).c_str()));
}