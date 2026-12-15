//HEAD_DSTOOLS
/*
<DUALSPHYSICS> Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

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

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <vector>


//##############################################################################
//# JBeamPoints
//##############################################################################
// Local beam-frame convention used in this file:
// - local x or s is the axial coordinate in the current segment.
// - local y is the first section coordinate, aligned with vec1/ey.
// - local z is the second section coordinate, aligned with vec2/ez.
// - relpos is the stress format: relpos.x=s, relpos.y=local y, relpos.z=local z.
// - partnodpos is the geometry format: partnodpos.x=local y, partnodpos.y=local z,
//   partnodpos.z=s. Do not pass partnodpos directly to ComputeBeamStress.


//==============================================================================
/// Returns true when a floating-point value is finite.
//==============================================================================
static bool IsFiniteValue(const double v){
  return(!fun::IsNAN(v) && !fun::IsInfinity(v));
}

//==============================================================================
/// Returns zero for invalid floating-point values.
//==============================================================================
static double GetSafeValue(const double v){
  return(IsFiniteValue(v)? v: 0.);
}

//==============================================================================
/// Removes round-off stress that only becomes visible with automatic colour maps.
//==============================================================================
static double GetCleanStressValue(const double v,double tol=1e-9){
  const double sv=GetSafeValue(v);
  return(std::abs(sv)<tol? 0.: sv);
}

//==============================================================================
/// Clamps a local segment coordinate after rejecting real out-of-range values.
//==============================================================================
static double ClampBeamSegmentS(const double s,const double tol,const char* msg){
  if(!IsFiniteValue(s))fun::Run_ExceptioonFun("Beam local coordinate is invalid.");
  if(s<-tol || s>1.+tol)fun::Run_ExceptioonFun(msg);
  return(fun::Clamp01(s));
}

//==============================================================================
/// Computes one segment local section frame at the given local coordinate.
//==============================================================================
static void ComputeSegmentLocalFrame(const unsigned seg,const unsigned nodcount
  ,const tdouble3* nodpos,const tdouble3* vec1n,const tdouble3* vec2n
  ,const double s,const bool simulate2d,tdouble3& tangent,tdouble3& vec1,tdouble3& vec2)
{
  if(!nodpos || !vec1n || !vec2n)fun::Run_ExceptioonFun("Invalid beam local frame input.");
  if(seg+1>=nodcount)fun::Run_ExceptioonFun("Invalid beam segment.");
  const tdouble3 chord=nodpos[seg+1]-nodpos[seg];
  tangent=fgeo::VecUnitary(chord);
  if(simulate2d)tangent.y=0.;
  if(!JBeamPoints::IsValidSectionVector(tangent))tangent=TDouble3(1,0,0);
  tangent=fgeo::VecUnitary(tangent);

  vec1=JBeamPoints::ProjectSectionVector(vec1n[seg]*(1.-s)+vec1n[seg+1]*s,tangent);
  if(!JBeamPoints::IsValidSectionVector(vec1))vec1=JBeamPoints::ProjectSectionVector(vec1n[seg],tangent);
  if(!JBeamPoints::IsValidSectionVector(vec1))vec1=vec1n[seg];
  if(simulate2d)vec1.y=0.;
  if(!JBeamPoints::IsValidSectionVector(vec1))vec1=TDouble3(-tangent.z,0.,tangent.x);
  vec1=fgeo::VecUnitary(vec1);

  if(simulate2d)vec2=TDouble3(0,1,0);
  else{
    vec2=fgeo::VecUnitary(fgeo::ProductVec(vec1,tangent));
    if(!JBeamPoints::IsValidSectionVector(vec2)){
      vec2=JBeamPoints::ProjectSectionVector(vec2n[seg]*(1.-s)+vec2n[seg+1]*s,tangent);
      if(!JBeamPoints::IsValidSectionVector(vec2))vec2=vec2n[seg];
    }
    if(!JBeamPoints::IsValidSectionVector(vec2))vec2=fgeo::VecUnitary(fgeo::ProductVec(vec1,tangent));
  }
}

//==============================================================================
/// Computes Euler-Bernoulli bending stiffness for one beam element.
//==============================================================================
static double ComputeBeamElementStiffness(const unsigned iseg,const unsigned nodcount
  ,const double* beamdx,const double young,const double inertia)
{
  const unsigned id=std::min(iseg,nodcount-1);
  const double dx=beamdx[id];
  return(dx? young*inertia/dx: 0.);
}

//==============================================================================
/// Computes element tangent rotations in the XZ plane from nodal displacements.
//==============================================================================
static void ComputeElementRot2D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,std::vector<double>& elemrot,std::vector<double>& elemdx)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  elemrot.assign(nodcount-1,0.);
  elemdx .assign(nodcount-1,0.);
  double refang=0.;
  for(unsigned seg=0;seg+1<nodcount;seg++){
    tdouble3 seg0=nodinitpos[seg+1]-nodinitpos[seg];
    seg0.y=0.;
    tdouble3 axis0=fgeo::VecUnitary(seg0);
    if(fun::IsEqual(axis0,TDouble3(0),DBL_EPSILON))axis0=TDouble3(1,0,0);
    axis0=fgeo::VecUnitary(axis0);
    const tdouble3 trans0=TDouble3(-axis0.z,0.,axis0.x);
    const double dx=std::abs(fgeo::ProductScalar(seg0,axis0));
    if(dx<=DBL_EPSILON)fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");

    tdouble3 segnow=nodpos[seg+1]-nodpos[seg];
    segnow.y=0.;
    const double sx=fgeo::ProductScalar(segnow,axis0);
    const double sz=fgeo::ProductScalar(segnow,trans0);
    double rphi=std::atan2(sz,sx);
    if(seg)rphi=JBeamPoints::UnwrapAngle(rphi,refang);
    refang=rphi;
    elemrot[seg]=GetSafeValue(rphi);
    elemdx [seg]=dx;
  }
}

//==============================================================================
/// Converts element rotations to nodal rotations using the same convention as
/// nodal Chrono rotations: end nodes use their adjacent element and internal
/// nodes use the mean of both adjacent element tangents.
//==============================================================================
static void ComputeNodeRotFromElementRot2D(const unsigned nodcount
  ,const std::vector<double>& elemrot,const std::vector<double>& elemdx
  ,double* beamrot,double* beamdx)
{
  if(!beamrot)fun::Run_ExceptioonFun("Invalid beam rotation output.");
  if(elemrot.size()+1!=nodcount || elemdx.size()+1!=nodcount)
    fun::Run_ExceptioonFun("Invalid beam element rotation data.");
  for(unsigned idn=0;idn<nodcount;idn++){
    if(!idn)beamrot[idn]=elemrot[0];
    else if(idn+1>=nodcount)beamrot[idn]=elemrot[nodcount-2];
    else beamrot[idn]=0.5*(elemrot[idn-1]+elemrot[idn]);
    if(beamdx)beamdx[idn]=(idn+1<nodcount? elemdx[idn]: elemdx[nodcount-2]);
  }
}

//==============================================================================
/// Computes scalar bending moments from rotations and element lengths.
//==============================================================================
static void ComputeBendingMomentComponent(const unsigned nodcount,const bool paf
  ,const bool pbf,const double young,const double inertia,const double* beamdx
  ,const double* relrot,double* bendingm)
{
  for(unsigned idn=0;idn<nodcount;idn++)bendingm[idn]=0;

  //-A fixed support imposes zero rotation and therefore provides the maximum
  // stiffness at the boundary node. A free support cannot transmit moment.
  //-The factor 2 at fixed ends is kept as the current beam model convention.
  if(paf) bendingm[0]=GetSafeValue(2.*ComputeBeamElementStiffness(0,nodcount,beamdx,young,inertia)*relrot[0]);
  else    bendingm[0]=0.;

  for(unsigned idn=1;idn+1<nodcount;idn++){
    const double kpre=ComputeBeamElementStiffness(idn-1,nodcount,beamdx,young,inertia);
    const double kpos=ComputeBeamElementStiffness(idn  ,nodcount,beamdx,young,inertia);
    const double bendpre=kpre*(relrot[idn]-relrot[idn-1]);
    const double bendpos=kpos*(relrot[idn+1]-relrot[idn]);
    bendingm[idn]=GetSafeValue(0.5*(bendpre+bendpos));
  }

  if(pbf) bendingm[nodcount-1]=GetSafeValue(-2.*ComputeBeamElementStiffness(nodcount-2,nodcount,beamdx,young,inertia)*relrot[nodcount-1]);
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
/// Computes partnodpos local coordinates using one beam segment.
/// partnodpos format: x=offset along vec1, y=offset along vec2, z=s.
/// This is not the stress relpos format, where x=s, y=local y and z=local z.
//==============================================================================
static tfloat3 ComputeLocalOnSegment(unsigned seg,const unsigned nodcount
  ,const tdouble3* nodpos,const tdouble3* vec1,const tdouble3* vec2
  ,const tdouble3& ps,bool simulate2d)
{
  if(seg+1>=nodcount)fun::Run_ExceptioonFun("Invalid beam segment.");
  const tdouble3 p0=nodpos[seg];
  const tdouble3 p1=nodpos[seg+1];
  const tdouble3 chord=p1-p0;
  const double len2=fgeo::ProductScalar(chord,chord);
  if(len2<=DBL_EPSILON)fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");
  const double s=fun::Clamp01(fgeo::ProductScalar(ps-p0,chord)/len2);
  const tdouble3 center=p0+chord*s;
  tdouble3 tangent,v1,v2;
  ComputeSegmentLocalFrame(seg,nodcount,nodpos,vec1,vec2,s,simulate2d,tangent,v1,v2);
  const tdouble3 rel=ps-center;
  const double localx=fgeo::ProductScalar(rel,v1);
  double localy=0.;
  if(!simulate2d)localy=fgeo::ProductScalar(rel,v2);
  return(TFloat3(float(localx),float(localy),float(s)));
}

//==============================================================================
/// Finds the closest beam segment to a point.
//==============================================================================
static unsigned FindNearestBeamSegment(const unsigned nodcount,const tdouble3* nodpos
  ,const tdouble3& ps,bool simulate2d)
{
  unsigned bestseg=0;
  double bestdist=DBL_MAX;
  bool found=false;
  for(unsigned seg=0;seg+1<nodcount;seg++){
    const tdouble3 p0=nodpos[seg];
    const tdouble3 p1=nodpos[seg+1];
    const tdouble3 chord=p1-p0;
    const double len2=fgeo::ProductScalar(chord,chord);
    if(len2<=DBL_EPSILON)continue;
    const double s=fun::Clamp01(fgeo::ProductScalar(ps-p0,chord)/len2);
    const tdouble3 center=p0+chord*s;
    tdouble3 rel=ps-center;
    if(simulate2d)rel.y=0.;
    const double dist=fgeo::ProductScalar(rel,rel);
    if(!found || dist<bestdist){
      found=true;
      bestdist=dist;
      bestseg=seg;
    }
  }
  if(!found)fun::Run_ExceptioonFun("Invalid beam geometry.");
  return(bestseg);
}

//==============================================================================
/// Computes particles local beam coordinates using 2D or 3D segment frames.
//==============================================================================
static void ComputePartDataNodeImpl(const unsigned nodcount,const tdouble3* nodpos
  ,unsigned np,const tdouble3* pos,const tfloat3* nor
  ,unsigned* partnodnum,tfloat3* partnodpos,tfloat3* partnodnor,bool simulate2d)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  const bool normals=(nor!=NULL && partnodnor!=NULL);
  std::vector<tdouble3> vec1(nodcount);
  std::vector<tdouble3> vec2(nodcount);
  if(simulate2d)JBeamPoints::ComputeAllNodeVectors2D(nodcount,nodpos,vec1.data(),vec2.data());
  else          JBeamPoints::ComputeAllNodeVectors3D(nodcount,nodpos,vec1.data(),vec2.data());

  for(unsigned p=0;p<np;p++){
    const tdouble3 ps=pos[p];
    const unsigned cn=FindNearestBeamSegment(nodcount,nodpos,ps,simulate2d);
    partnodpos[p]=ComputeLocalOnSegment(cn,nodcount,nodpos,vec1.data(),vec2.data(),ps,simulate2d);
    partnodnum[p]=cn;

    if(normals){
      const tfloat3 nn=nor[p];
      if(nn!=TFloat3(0)){
        const tdouble3 psg=ps+ToTDouble3(nn);
        partnodnor[p]=ComputeLocalOnSegment(cn,nodcount,nodpos,vec1.data(),vec2.data(),psg,simulate2d);
      }
      else partnodnor[p]=TFloat3(FLT_MAX);
    }
  }
}

//==============================================================================
/// Computes particles data in beam from the closest segment of the current beam.
//==============================================================================
void JBeamPoints::ComputePartDataNode2D(const unsigned nodcount,const tdouble3* nodpos
  ,unsigned np,const tdouble3* pos,const tfloat3* nor
  ,unsigned* partnodnum,tfloat3* partnodpos,tfloat3* partnodnor){
  ComputePartDataNodeImpl(nodcount,nodpos,np,pos,nor,partnodnum,partnodpos,partnodnor,true);
}

//==============================================================================
/// Computes particles data in beam from the closest segment of the current beam.
//==============================================================================
void JBeamPoints::ComputePartDataNode3D(const unsigned nodcount,const tdouble3* nodpos
  ,unsigned np,const tdouble3* pos,const tfloat3* nor
  ,unsigned* partnodnum,tfloat3* partnodpos,tfloat3* partnodnor)
{ 
  ComputePartDataNodeImpl(nodcount,nodpos,np,pos,nor,partnodnum,partnodpos,partnodnor,false);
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
    const tfloat3 pnp=partnodpos[p];
    const unsigned cn=partnodnum[p];
    if(cn+1>=nodcount)fun::Run_ExceptioonFun("Beam particle segment id is out of range.");
    const tdouble3 pn1=nodpos[cn];
    const tdouble3 pn2=nodpos[cn+1];
    const tdouble3 pn1b=pn1+nodvec1[cn  ]*pnp.x;
    const tdouble3 pn2b=pn2+nodvec1[cn+1]*pnp.x;
    const tdouble3 ps=pn1b + (pn2b-pn1b)*pnp.z;
    pos[p]=ps;
    if(normals){
      const tfloat3 pnpg=partnodnor[p];
      if(pnpg.x!=FLT_MAX){
        const tdouble3 pn1bg=pn1+nodvec1[cn  ]*pnpg.x;
        const tdouble3 pn2bg=pn2+nodvec1[cn+1]*pnpg.x;
        const tdouble3 psg=pn1bg + (pn2bg-pn1bg)*pnpg.z;
        nor[p]=ToTFloat3(psg-ps);
      }
      else nor[p]=TFloat3(0,0,0);
    }
  }
}

//==============================================================================
/// Computes the rotation on each node according to the displacement in 2D.
//==============================================================================
void JBeamPoints::ComputeBeamRot2D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,double* beamrot,double* beamdx)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodinitpos || !nodpos || !beamrot)fun::Run_ExceptioonFun("Invalid beam rotation input.");

  std::vector<double> elemrot;
  std::vector<double> elemdx;
  ComputeElementRot2D(nodcount,nodinitpos,nodpos,elemrot,elemdx);
  ComputeNodeRotFromElementRot2D(nodcount,elemrot,elemdx,beamrot,beamdx);
}

//==============================================================================
/// Computes the rotation on each node according to the displacement in 2D.
//==============================================================================
void JBeamPoints::ComputeBeamRot(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,double* beamrot,double* beamdx)
{
  ComputeBeamRot2D(nodcount,nodinitpos,nodpos,beamrot,beamdx);
}

//==============================================================================
/// Computes the rotation on each node according to the displacement in 3D.
//==============================================================================
void JBeamPoints::ComputeBeamRot3D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,tdouble3* beamrot,double* beamdx)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodinitpos || !nodpos || !beamrot)fun::Run_ExceptioonFun("Invalid beam rotation input.");
  std::vector<tdouble3> vec1n(nodcount);
  std::vector<tdouble3> vec2n(nodcount);
  ComputeAllNodeVectors3D(nodcount,nodinitpos,vec1n.data(),vec2n.data());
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
    vec1=ProjectSectionVector(vec1n[idn],axis);
    if(!IsValidSectionVector(vec1))vec1=vec1n[idn];
    vec2=ProjectSectionVector(vec2n[idn],axis);
    if(!IsValidSectionVector(vec2))vec2=vec2n[idn];
    const double dx=fgeo::PointDist(seg0);
    if(dx<=DBL_EPSILON)fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");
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
/// Computes 2D bending rotations from Chrono node rotations.
//==============================================================================
void JBeamPoints::ComputeBeamRot2DFromNodeRot(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble4* nodinitrot,const tdouble4* nodrot,double* beamrot,double* beamdx)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodinitpos || !nodinitrot || !nodrot || !beamrot)fun::Run_ExceptioonFun("Invalid beam rotation input.");
  double refang=0.;
  for(unsigned idn=0;idn<nodcount;idn++){
    const tdouble3 pt0=nodinitpos[idn];
    const tdouble3 ptpre0=(idn>0?          nodinitpos[idn-1]:pt0);
    const tdouble3 ptpos0=(idn+1<nodcount? nodinitpos[idn+1]:pt0);
    tdouble3 seg0=(idn>=nodcount-1? pt0-ptpre0: ptpos0-pt0);
    tdouble3 axis0=fgeo::VecUnitary(seg0);
    axis0.y=0.;
    if(fun::IsEqual(axis0,TDouble3(0),DBL_EPSILON))axis0=TDouble3(1,0,0);
    axis0=fgeo::VecUnitary(axis0);
    const tdouble3 trans0=TDouble3(-axis0.z,0.,axis0.x);
    double dx=fgeo::ProductScalar(seg0,axis0);
    dx=std::abs(dx);
    if(dx<=DBL_EPSILON)fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");

    const tdouble4 qrel=ComputeRelativeNodeRotation(idn,nodrot,nodinitrot);
    tdouble3 rtangent=QuatRotate(qrel,axis0);
    rtangent.y=0.;
    if(!IsValidSectionVector(rtangent))rtangent=axis0;
    rtangent=fgeo::VecUnitary(rtangent);
    double rphi=std::atan2(fgeo::ProductScalar(rtangent,trans0),fgeo::ProductScalar(rtangent,axis0));
    if(idn)rphi=UnwrapAngle(rphi,refang);
    refang=rphi;
    beamrot[idn]=GetSafeValue(rphi);
    if(beamdx)beamdx[idn]=dx;
  }
}

//==============================================================================
/// Computes 3D bending rotations from Chrono node rotations.
//==============================================================================
void JBeamPoints::ComputeBeamRot3DFromNodeRot(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble4* nodinitrot,const tdouble4* nodrot,tdouble3* beamrot,double* beamdx)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodinitpos || !nodinitrot || !nodrot || !beamrot)fun::Run_ExceptioonFun("Invalid beam rotation input.");
  std::vector<tdouble3> vec1n(nodcount);
  std::vector<tdouble3> vec2n(nodcount);
  ComputeAllNodeVectors3D(nodcount,nodinitpos,vec1n.data(),vec2n.data());
  double refy=0.;
  double refz=0.;
  for(unsigned idn=0;idn<nodcount;idn++){
    const tdouble3 pt0=nodinitpos[idn];
    const tdouble3 ptpre0=(idn>0?          nodinitpos[idn-1]:pt0);
    const tdouble3 ptpos0=(idn+1<nodcount? nodinitpos[idn+1]:pt0);
    const tdouble3 seg0=(idn>=nodcount-1? pt0-ptpre0: ptpos0-pt0);
    const tdouble3 axis0=fgeo::VecUnitary(seg0);
    if(!IsValidSectionVector(axis0))fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");
    tdouble3 vec1=ProjectSectionVector(vec1n[idn],axis0);
    if(!IsValidSectionVector(vec1))vec1=vec1n[idn];
    tdouble3 vec2=ProjectSectionVector(vec2n[idn],axis0);
    if(!IsValidSectionVector(vec2))vec2=vec2n[idn];
    const double dx=fgeo::PointDist(seg0);
    if(dx<=DBL_EPSILON)fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");

    const tdouble4 qrel=ComputeRelativeNodeRotation(idn,nodrot,nodinitrot);
    tdouble3 rtangent=fgeo::VecUnitary(QuatRotate(qrel,axis0));
    if(!IsValidSectionVector(rtangent))rtangent=axis0;
    const double sx=fgeo::ProductScalar(rtangent,axis0);
    double roty=std::atan2(fgeo::ProductScalar(rtangent,vec2),sx);
    double rotz=-std::atan2(fgeo::ProductScalar(rtangent,vec1),sx);
    if(idn){
      roty=UnwrapAngle(roty,refy);
      rotz=UnwrapAngle(rotz,refz);
    }
    refy=roty;
    refz=rotz;
    beamrot[idn]=TDouble3(0,GetSafeValue(roty),GetSafeValue(rotz));
    if(beamdx)beamdx[idn]=dx;
  }
}

//==============================================================================
/// Computes the rotation on each node according to the displacement in 3D.
//==============================================================================
void JBeamPoints::ComputeBeamRot(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,tdouble3* beamrot,double* beamdx)
{
  ComputeBeamRot3D(nodcount,nodinitpos,nodpos,beamrot,beamdx);
}

//==============================================================================
/// Computes the bending moment on each node according to the displacement in 2D.
//==============================================================================
void JBeamPoints::ComputeBendingMoment2D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const bool paf,const bool pbf,const tdouble3 inertia
  ,const double young,double* bendingm)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodinitpos || !nodpos || !bendingm)fun::Run_ExceptioonFun("Invalid bending moment input.");

  //-2D beams are evaluated in the XZ plane. bendingm2D is the moment
  // associated with inertia.y, and relpos.z is the stress lever arm.
  std::vector<double> beamrot(nodcount,0.);
  std::vector<double> beamdx(nodcount,0.);
  ComputeBeamRot2D(nodcount,nodinitpos,nodpos,beamrot.data(),beamdx.data());
  ComputeBendingMomentComponent(nodcount,paf,pbf,young,inertia.y,beamdx.data(),beamrot.data(),bendingm);
}

//==============================================================================
/// Computes biaxial bending moment on each node according to the displacement in 3D.
//==============================================================================
void JBeamPoints::ComputeBendingMoment3D(const unsigned nodcount,const tdouble3* nodinitpos
  ,const tdouble3* nodpos,const bool paf,const bool pbf,const tdouble3 inertia
  ,const double young,tdouble3* bendingm)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodinitpos || !nodpos || !bendingm)fun::Run_ExceptioonFun("Invalid bending moment input.");

  //-3D beams use tangent as longitudinal axis. bendingm.y is associated with
  // inertia.y and bendingm.z with inertia.z.
  std::vector<tdouble3> beamrot(nodcount,TDouble3(0));
  std::vector<double> beamdx(nodcount,0.);
  std::vector<double> roty(nodcount,0.);
  std::vector<double> rotz(nodcount,0.);
  std::vector<double> bendy(nodcount,0.);
  std::vector<double> bendz(nodcount,0.);

  ComputeBeamRot3D(nodcount,nodinitpos,nodpos,beamrot.data(),beamdx.data());
  for(unsigned idn=0;idn<nodcount;idn++){
    roty[idn]=beamrot[idn].y;
    rotz[idn]=beamrot[idn].z;
  }

  ComputeBendingMomentComponent(nodcount,paf,pbf,young,inertia.y,beamdx.data(),roty.data(),bendy.data());
  ComputeBendingMomentComponent(nodcount,paf,pbf,young,inertia.z,beamdx.data(),rotz.data(),bendz.data());
  for(unsigned idn=0;idn<nodcount;idn++)bendingm[idn]=TDouble3(0,bendy[idn],bendz[idn]);
}

//==============================================================================
/// Computes bending moment using Chrono node rotations in 2D.
//==============================================================================
void JBeamPoints::ComputeBendingMoment2DFromNodeRot(const unsigned nodcount
  ,const tdouble3* nodinitpos,const tdouble4* nodinitrot,const tdouble4* nodrot
  ,const bool paf,const bool pbf,const tdouble3 inertia,const double young
  ,double* bendingm)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodinitpos || !nodinitrot || !nodrot || !bendingm)fun::Run_ExceptioonFun("Invalid bending moment input.");

  std::vector<double> beamrot(nodcount,0.);
  std::vector<double> beamdx(nodcount,0.);
  ComputeBeamRot2DFromNodeRot(nodcount,nodinitpos,nodinitrot,nodrot,beamrot.data(),beamdx.data());
  ComputeBendingMomentComponent(nodcount,paf,pbf,young,inertia.y,beamdx.data(),beamrot.data(),bendingm);
}

//==============================================================================
/// Computes biaxial bending moment using Chrono node rotations in 3D.
//==============================================================================
void JBeamPoints::ComputeBendingMoment3DFromNodeRot(const unsigned nodcount
  ,const tdouble3* nodinitpos,const tdouble4* nodinitrot,const tdouble4* nodrot
  ,const bool paf,const bool pbf,const tdouble3 inertia,const double young
  ,tdouble3* bendingm)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodinitpos || !nodinitrot || !nodrot || !bendingm)fun::Run_ExceptioonFun("Invalid bending moment input.");

  std::vector<tdouble3> beamrot(nodcount,TDouble3(0));
  std::vector<double> beamdx(nodcount,0.);
  std::vector<double> roty(nodcount,0.);
  std::vector<double> rotz(nodcount,0.);
  std::vector<double> bendy(nodcount,0.);
  std::vector<double> bendz(nodcount,0.);

  ComputeBeamRot3DFromNodeRot(nodcount,nodinitpos,nodinitrot,nodrot,beamrot.data(),beamdx.data());
  for(unsigned idn=0;idn<nodcount;idn++){
    roty[idn]=beamrot[idn].y;
    rotz[idn]=beamrot[idn].z;
  }
  ComputeBendingMomentComponent(nodcount,paf,pbf,young,inertia.y,beamdx.data(),roty.data(),bendy.data());
  ComputeBendingMomentComponent(nodcount,paf,pbf,young,inertia.z,beamdx.data(),rotz.data(),bendz.data());
  for(unsigned idn=0;idn<nodcount;idn++)bendingm[idn]=TDouble3(0,bendy[idn],bendz[idn]);
}

//==============================================================================
/// Computes the stress on a particle according to the bending moment of each node. in 2D.
/// 2D convention: beam lies in XZ, Y is out of plane. relpos.x=s is the
/// longitudinal coordinate in the segment and relpos.z is the section lever arm.
//==============================================================================
void JBeamPoints::ComputeBeamStress2D(const unsigned nodcount,const unsigned idn
  ,const double* bendingm,const tdouble3 posp,const tdouble3 inertia
  ,const tfloat3 relpos,double &beamstress)
{
  (void)posp;
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!bendingm)fun::Run_ExceptioonFun("Invalid bending moment input.");
  const unsigned seg=idn;
  if(seg+1>=nodcount) fun::Run_ExceptioonFun("Beam stress segment id is out of range.");

  //-relpos format for stress: x=s along segment, y=local y, z=local z.
  // Do not pass partnodpos here; partnodpos uses x/y=offsets and z=s.
  //-Expected formula:
  // M = bendingm[seg] + s * (bendingm[seg+1] - bendingm[seg])
  // stress = -M * z / inertia.y
  const double s=relpos.x;
  const double y=relpos.y;
  const double z=relpos.z;
  (void)y;
  if(!IsFiniteValue(s)||!IsFiniteValue(z))  fun::Run_ExceptioonFun("Beam stress local coordinate is invalid.");
  if(s<-1e-6 || s>1.+1e-6) fun::Run_ExceptioonFun("Beam stress local coordinate is out of range.");
  const double sc=ClampBeamSegmentS(s,1e-6,"Beam stress local coordinate is out of range.");
  const double bend=bendingm[seg];
  const double bendpos=bendingm[seg+1];
  const double bendp=bend+sc*(bendpos-bend);
  const double Iyy=inertia.y;
  beamstress=GetCleanStressValue(Iyy? -bendp/Iyy*z: 0.);
}

//==============================================================================
/// Computes the stress on a particle according to the bending moment of each node. in 2D.
//==============================================================================
void JBeamPoints::ComputeBeamStress(const unsigned nodcount,const unsigned idn
  ,const double* bendingm,const tdouble3 posp,const tdouble3 inertia
  ,const tfloat3 relpos,double &beamstress)
{
  ComputeBeamStress2D(nodcount,idn,bendingm,posp,inertia,relpos,beamstress);
}

//==============================================================================
/// Computes the stress on a particle according to biaxial bending moment in 3D.
/// 3D convention: tangent is longitudinal, relpos.y follows vec1 and relpos.z
/// follows vec2. inertia.y is paired with relpos.z, inertia.z with relpos.y.
//==============================================================================
void JBeamPoints::ComputeBeamStress3D(const unsigned nodcount,const unsigned idn
  ,const tdouble3* bendingm,const tdouble3 posp,const tdouble3 inertia
  ,const tfloat3 relpos,double &beamstress)
{
  (void)posp;
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!bendingm)fun::Run_ExceptioonFun("Invalid bending moment input.");
  const unsigned seg=idn;
  if(seg+1>=nodcount) fun::Run_ExceptioonFun("Beam stress segment id is out of range.");

  //-relpos format for stress: x=s along segment, y=local y, z=local z.
  // Do not pass partnodpos here; partnodpos uses x/y=offsets and z=s.
  //-Expected formula:
  // M = bendingm[seg] + s * (bendingm[seg+1] - bendingm[seg])
  // stress = -M.y * z / inertia.y + M.z * y / inertia.z
  const double s=relpos.x;
  const double y=relpos.y;
  const double z=relpos.z;
  if(!IsFiniteValue(s)||!IsFiniteValue(y)||!IsFiniteValue(z)) fun::Run_ExceptioonFun("Beam stress local coordinate is invalid.");
  if(s<-1e-6 || s>1.+1e-6) fun::Run_ExceptioonFun("Beam stress local coordinate is out of range.");
  const double sc=ClampBeamSegmentS(s,1e-6,"Beam stress local coordinate is out of range.");
  const tdouble3 bend=bendingm[seg];
  const tdouble3 bendpos=bendingm[seg+1];
  const tdouble3 bendp=bend+(bendpos-bend)*sc;
  const double Iyy=inertia.y;
  const double Izz=inertia.z;
  const double stressy=(Iyy? -bendp.y/Iyy*z: 0.);
  const double stressz=(Izz?  bendp.z/Izz*y: 0.);
  beamstress=GetCleanStressValue(stressy+stressz);
}

//==============================================================================
/// Computes the stress on a particle according to biaxial bending moment in 3D.
//==============================================================================
void JBeamPoints::ComputeBeamStress(const unsigned nodcount,const unsigned idn
  ,const tdouble3* bendingm,const tdouble3 posp,const tdouble3 inertia
  ,const tfloat3 relpos,double &beamstress)
{
  ComputeBeamStress3D(nodcount,idn,bendingm,posp,inertia,relpos,beamstress);
}

//==============================================================================
/// Computes the relative position of a given particle to the beam axis for stress.
/// relpos format: x=s, y=local y and z=local z. This intentionally differs from
/// partnodpos, whose x/y are section offsets and z is the longitudinal coordinate.
//==============================================================================
void JBeamPoints::ComputePartRelPos(const unsigned nodcount,const tdouble3* nodpos
  ,const unsigned np,const unsigned* partnodnum,const tdouble3* initpos,tfloat3* relpos
  ,bool simulate2d)
{
  if(nodcount<2)fun::Run_ExceptioonFun("Not enough nodes available.");
  if(!nodpos || !partnodnum || !initpos || !relpos)fun::Run_ExceptioonFun("Invalid beam particle relative-position input.");
  std::vector<tdouble3> vec1n(nodcount);
  std::vector<tdouble3> vec2n(nodcount);
  if(simulate2d)ComputeAllNodeVectors2D(nodcount,nodpos,vec1n.data(),vec2n.data());
  else          ComputeAllNodeVectors3D(nodcount,nodpos,vec1n.data(),vec2n.data());

  for(unsigned p=0;p<np;p++) {
    //-Particle data.
    const tdouble3 posp=initpos[p];   //<Particle position.
    const unsigned idn=partnodnum[p]; //<Node id.
    if(idn+1>=nodcount)fun::Run_ExceptioonFun("Beam particle segment id is out of range.");

    //-Current positions
    const tdouble3 pt   =nodpos[idn];                        //<Node position
    const tdouble3 ptpos=nodpos[idn+1];                       //<Next node position
    const tdouble3 chord=ptpos-pt;
    double seglen=fgeo::PointsDist(pt,ptpos);
    if(simulate2d){
      const tdouble3 chordxz=TDouble3(chord.x,0.,chord.z);
      seglen=fgeo::PointDist(chordxz);
    }
    if(seglen<=DBL_EPSILON)fun::Run_ExceptioonFun("Invalid node spacing (zero or too small).");
    const tdouble3 r=posp-pt;
    tdouble3 axis=fgeo::VecUnitary(simulate2d? TDouble3(chord.x,0.,chord.z): chord);
    if(!IsValidSectionVector(axis))axis=TDouble3(1,0,0);
    const double sraw=fgeo::ProductScalar(r,axis)/seglen;
    const double s=ClampBeamSegmentS(sraw,1e-5,"Beam particle local coordinate is out of range.");
    const tdouble3 center=pt+chord*s;
    tdouble3 tangent,vec1,vec2;
    ComputeSegmentLocalFrame(idn,nodcount,nodpos,vec1n.data(),vec2n.data(),s,simulate2d,tangent,vec1,vec2);
    const tdouble3 rel=posp-center;

    //-relpos is stress-local: x=s, y=local y, z=local z.
    // 2D: local z is the transverse lever arm in XZ; local y is out of plane.
    // 3D: local y follows vec1, local z follows vec2.
    tfloat3 relp=(simulate2d?
      TFloat3(float(s),float(posp.y-center.y),float(fgeo::ProductScalar(rel,vec1))):
      TFloat3(float(s),float(fgeo::ProductScalar(rel,vec1)),float(fgeo::ProductScalar(rel,vec2))));
    const double tol=1e-5;//<Tolerance to set 0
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

//==============================================================================
/// Normalizes a quaternion stored as (e0,e1,e2,e3).
//==============================================================================
tdouble4 JBeamPoints::QuatNormalize(const tdouble4& q){
  const double qmod=sqrt(q.x*q.x+q.y*q.y+q.z*q.z+q.w*q.w);
  return(qmod>DBL_EPSILON? TDouble4(q.x/qmod,q.y/qmod,q.z/qmod,q.w/qmod): TDouble4(1,0,0,0));
}

//==============================================================================
/// Returns the conjugate of a quaternion stored as (e0,e1,e2,e3).
//==============================================================================
tdouble4 JBeamPoints::QuatConjugate(const tdouble4& q){
  return(TDouble4(q.x,-q.y,-q.z,-q.w));
}

//==============================================================================
/// Multiplies two quaternions stored as (e0,e1,e2,e3).
//==============================================================================
tdouble4 JBeamPoints::QuatMultiply(const tdouble4& a,const tdouble4& b){
  return(TDouble4(
    a.x*b.x - a.y*b.y - a.z*b.z - a.w*b.w,
    a.x*b.y + a.y*b.x + a.z*b.w - a.w*b.z,
    a.x*b.z - a.y*b.w + a.z*b.x + a.w*b.y,
    a.x*b.w + a.y*b.z - a.z*b.y + a.w*b.x));
}

//==============================================================================
/// Returns a vector projected on the plane normal to tangent.
//==============================================================================
tdouble3 JBeamPoints::ProjectSectionVector(const tdouble3& v,const tdouble3& tangent){
  return(fgeo::VecUnitary(v-tangent*fgeo::ProductScalar(v,tangent)));
}

//==============================================================================
/// Returns whether the vector is usable as a section axis.
//==============================================================================
bool JBeamPoints::IsValidSectionVector(const tdouble3& v){
  return(!fun::IsEqual(v,TDouble3(0),DBL_EPSILON));
}

//==============================================================================
/// Rotates a vector using a quaternion stored as (e0,e1,e2,e3).
//==============================================================================
tdouble3 JBeamPoints::QuatRotate(const tdouble4& q,const tdouble3& v){
  const tdouble4 qn=QuatNormalize(q);
  const double s=qn.x;
  const tdouble3 u=TDouble3(qn.y,qn.z,qn.w);
  const tdouble3 uv=fgeo::ProductVec(u,v);
  const tdouble3 uuv=fgeo::ProductVec(u,uv);
  return(v + uv*(2.*s) + uuv*2.);
}

//==============================================================================
/// Rotates a vector around a unit axis using Rodrigues' formula.
//==============================================================================
tdouble3 JBeamPoints::RotateAroundAxis(const tdouble3& v,const tdouble3& axis,double angle){
  const tdouble3 ax=fgeo::VecUnitary(axis);
  if(!IsValidSectionVector(ax))return(v);
  const double ca=cos(angle);
  const double sa=sin(angle);
  return(v*ca + fgeo::ProductVec(ax,v)*sa + ax*(fgeo::ProductScalar(ax,v)*(1.-ca)));
}

//==============================================================================
/// Returns the signed angle from a to b around tangent after planar projection.
//==============================================================================
double JBeamPoints::SignedAngleAroundTangent(const tdouble3& a,const tdouble3& b,const tdouble3& tangent){
  const tdouble3 av=ProjectSectionVector(a,tangent);
  const tdouble3 bv=ProjectSectionVector(b,tangent);
  if(!IsValidSectionVector(av) || !IsValidSectionVector(bv))return(0.);
  const double s=fgeo::ProductScalar(tangent,fgeo::ProductVec(av,bv));
  const double c=fgeo::ProductScalar(av,bv);
  return(atan2(s,c));
}

//==============================================================================
/// Keeps angle continuous with respect to a reference angle.
//==============================================================================
double JBeamPoints::UnwrapAngle(double angle,double ref){
  const double pi=acos(-1.);
  const double twopi=2.*pi;
  while(angle-ref> pi)angle-=twopi;
  while(angle-ref<-pi)angle+=twopi;
  return(angle);
}

//==============================================================================
/// Computes cumulative node distance along the beam.
//==============================================================================
void JBeamPoints::ComputeNodeArcLength(unsigned nodecount,const tdouble3* nodpos,std::vector<double>& spos){
  spos.assign(nodecount,0.);
  for(unsigned n=1;n<nodecount;n++){
    const double ds=fgeo::PointsDist(nodpos[n-1],nodpos[n]);
    spos[n]=spos[n-1]+(ds>DBL_EPSILON? ds: 1.);
  }
  if(nodecount>1 && spos[nodecount-1]<=DBL_EPSILON)
    for(unsigned n=0;n<nodecount;n++)spos[n]=double(n);
}

//==============================================================================
/// Interpolates sparse nodal twist angles along the beam.
//==============================================================================
void JBeamPoints::InterpolateTwistAngles(unsigned nodecount,const std::vector<double>& spos
  ,const std::vector<double>& rawang,const std::vector<unsigned>& active
  ,std::vector<double>& twist){
  twist.assign(nodecount,0.);
  if(active.empty() || !nodecount)return;
  const unsigned last=nodecount-1;
  if(active.size()==1){
    const unsigned ia=active[0];
    const double aa=rawang[ia];
    if(!ia){
      const double den=spos[last]-spos[0];
      for(unsigned n=0;n<nodecount;n++){
        const double f=(den>DBL_EPSILON? (spos[n]-spos[0])/den: 0.);
        twist[n]=aa*(1.-f);
      }
    }
    else if(ia==last){
      const double den=spos[last]-spos[0];
      for(unsigned n=0;n<nodecount;n++){
        const double f=(den>DBL_EPSILON? (spos[n]-spos[0])/den: 0.);
        twist[n]=aa*f;
      }
    }
    else{
      for(unsigned n=0;n<nodecount;n++){
        if(n<=ia){
          const double den=spos[ia]-spos[0];
          const double f=(den>DBL_EPSILON? (spos[n]-spos[0])/den: 0.);
          twist[n]=aa*f;
        }
        else{
          const double den=spos[last]-spos[ia];
          const double f=(den>DBL_EPSILON? (spos[n]-spos[ia])/den: 0.);
          twist[n]=aa*(1.-f);
        }
      }
    }
    return;
  }
  for(unsigned n=0;n<nodecount;n++){
    if(n<=active.front()){
      const unsigned ia=active.front();
      if(!ia)twist[n]=rawang[ia];
      else{
        const double den=spos[ia]-spos[0];
        const double f=(den>DBL_EPSILON? (spos[n]-spos[0])/den: 0.);
        twist[n]=rawang[ia]*f;
      }
    }
    else if(n>=active.back()){
      const unsigned ia=active.back();
      if(ia==last)twist[n]=rawang[ia];
      else{
        const double den=spos[last]-spos[ia];
        const double f=(den>DBL_EPSILON? (spos[n]-spos[ia])/den: 0.);
        twist[n]=rawang[ia]*(1.-f);
      }
    }
    else{
      unsigned ca=0;
      while(ca+1<active.size() && n>active[ca+1])ca++;
      const unsigned ia=active[ca];
      const unsigned ib=active[ca+1];
      const double den=spos[ib]-spos[ia];
      const double f=(den>DBL_EPSILON? (spos[n]-spos[ia])/den: 0.);
      twist[n]=rawang[ia]*(1.-f)+rawang[ib]*f;
    }
  }
}

//==============================================================================
/// Computes section vectors from Chrono node rotations when available.
//==============================================================================
void JBeamPoints::ComputeCurrentNodeVectors(unsigned nodecount,const tdouble3* nodpos,const tdouble4* nodrot
  ,const tdouble3* nodinitvec1,const tdouble3* nodinitvec2,const tdouble4* nodinitrot
  ,tdouble3* vec1,tdouble3* vec2,bool simulate2d,bool userot){
  JBeamPoints::ComputeAllNodeVectors(nodecount,nodpos,vec1,vec2,simulate2d);
  if(simulate2d || !userot || !nodrot || !nodinitrot || !nodinitvec1 || !nodinitvec2)return;
  std::vector<double> rawang(nodecount,0.);
  std::vector<unsigned> active;
  active.reserve(nodecount);
  const double atol=1e-8;
  for(unsigned n=0;n<nodecount;n++){
    const tdouble3 tangent=JBeamPoints::ComputeNodeTangent(n,nodecount,nodpos);
    const tdouble4 qnow=QuatNormalize(nodrot[n]);
    const tdouble4 qini=QuatNormalize(nodinitrot[n]);
    const tdouble4 qrel=QuatNormalize(QuatMultiply(qnow,QuatConjugate(qini)));
    tdouble3 v1=ProjectSectionVector(QuatRotate(qrel,nodinitvec1[n]),tangent);
    if(!IsValidSectionVector(v1)){
      const tdouble3 v2=ProjectSectionVector(QuatRotate(qrel,nodinitvec2[n]),tangent);
      if(IsValidSectionVector(v2))v1=fgeo::VecUnitary(fgeo::ProductVec(tangent,v2));
    }
    if(IsValidSectionVector(v1)){
      rawang[n]=SignedAngleAroundTangent(vec1[n],v1,tangent);
      if(!active.empty())rawang[n]=UnwrapAngle(rawang[n],rawang[active.back()]);
      if(std::fabs(rawang[n])>atol)active.push_back(n);
    }
  }
  if(active.empty())return;
  std::vector<double> spos,twist;
  ComputeNodeArcLength(nodecount,nodpos,spos);
  InterpolateTwistAngles(nodecount,spos,rawang,active,twist);
  for(unsigned n=0;n<nodecount;n++){
    const tdouble3 tangent=JBeamPoints::ComputeNodeTangent(n,nodecount,nodpos);
    tdouble3 v1=ProjectSectionVector(RotateAroundAxis(vec1[n],tangent,twist[n]),tangent);
    if(IsValidSectionVector(v1)){
      vec1[n]=v1;
      const tdouble3 v2=fgeo::VecUnitary(fgeo::ProductVec(v1,tangent));
      if(IsValidSectionVector(v2))vec2[n]=v2;
    }
  }
}

//==============================================================================
/// Computes reusable segment data for particle frame reconstruction.
//==============================================================================
void JBeamPoints::ComputeSegmentFrameData(unsigned nodecount,const tdouble3* nodpos,const tdouble4* nodrot
  ,const tdouble3* nodinitpos,const tdouble4* nodinitrot,bool userot
  ,tdouble3* segtan0,tdouble3* segtan1,double* seglen){
  if(!segtan0 || !segtan1 || !seglen)return;
  for(unsigned seg=0;seg+1<nodecount;seg++){
    const tdouble3 p0=nodpos[seg];
    const tdouble3 p1=nodpos[seg+1];
    tdouble3 tangent=fgeo::VecUnitary(p1-p0);
    if(!IsValidSectionVector(tangent))tangent=TDouble3(1,0,0);
    double len=fgeo::PointsDist(p0,p1);
    if(len<=DBL_EPSILON && nodinitpos)len=fgeo::PointsDist(nodinitpos[seg],nodinitpos[seg+1]);
    seglen [seg]=len;
    segtan0[seg]=(userot? ComputeRotatedSegmentTangent(seg,seg  ,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,userot): tangent);
    segtan1[seg]=(userot? ComputeRotatedSegmentTangent(seg,seg+1,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,userot): tangent);
  }
}

//==============================================================================
/// Returns the relative Chrono rotation of a node from its initial orientation.
//==============================================================================
tdouble4 JBeamPoints::ComputeRelativeNodeRotation(unsigned node,const tdouble4* nodrot,const tdouble4* nodinitrot){
  const tdouble4 qnow=QuatNormalize(nodrot[node]);
  const tdouble4 qini=QuatNormalize(nodinitrot[node]);
  return(QuatNormalize(QuatMultiply(qnow,QuatConjugate(qini))));
}

//==============================================================================
/// Computes a segment tangent using node rotation when available.
//==============================================================================
tdouble3 JBeamPoints::ComputeRotatedSegmentTangent(unsigned seg,unsigned node,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble4* nodrot,const tdouble3* nodinitpos
  ,const tdouble4* nodinitrot,bool userot){
  if(!nodpos || seg+1>=nodecount)return(TDouble3(1,0,0));
  const tdouble3 chord=nodpos[seg+1]-nodpos[seg];
  tdouble3 tangent=fgeo::VecUnitary(chord);
  if(!IsValidSectionVector(tangent))tangent=TDouble3(1,0,0);
  if(!userot || !nodrot || !nodinitrot || !nodinitpos || node>=nodecount)return(tangent);
  tdouble3 initseg=nodinitpos[seg+1]-nodinitpos[seg];
  tdouble3 inittangent=fgeo::VecUnitary(initseg);
  if(!IsValidSectionVector(inittangent))inittangent=tangent;
  const tdouble4 qrel=ComputeRelativeNodeRotation(node,nodrot,nodinitrot);
  tdouble3 rtangent=fgeo::VecUnitary(QuatRotate(qrel,inittangent));
  return(IsValidSectionVector(rtangent)? rtangent: tangent);
}

//==============================================================================
/// Computes a curved centerline point inside a segment using nodal rotations.
//==============================================================================
tdouble3 JBeamPoints::ComputeSegmentCenterPoint(unsigned seg,double localz,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble4* nodrot,const tdouble3* nodinitpos
  ,const tdouble4* nodinitrot,bool userot,tdouble3* tangentout){
  if(!nodpos || seg+1>=nodecount){
    if(tangentout)*tangentout=TDouble3(1,0,0);
    return(nodpos && nodecount? nodpos[std::min(seg,nodecount-1)]: TDouble3(0));
  }
  const double s=fun::Clamp01(localz);
  const tdouble3 p0=nodpos[seg];
  const tdouble3 p1=nodpos[seg+1];
  tdouble3 tangent=fgeo::VecUnitary(p1-p0);
  if(!IsValidSectionVector(tangent))tangent=TDouble3(1,0,0);
  tdouble3 center=p0+(p1-p0)*s;
  if(userot && nodrot && nodinitrot && nodinitpos && seg+1<nodecount){
    tdouble3 t0=ComputeRotatedSegmentTangent(seg,seg,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,userot);
    tdouble3 t1=ComputeRotatedSegmentTangent(seg,seg+1,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,userot);
    double len=fgeo::PointsDist(p0,p1);
    if(len<=DBL_EPSILON)len=fgeo::PointsDist(nodinitpos[seg],nodinitpos[seg+1]);
    const double s2=s*s;
    const double s3=s2*s;
    const double h00= 2.*s3-3.*s2+1.;
    const double h10=    s3-2.*s2+s;
    const double h01=-2.*s3+3.*s2;
    const double h11=    s3-   s2;
    center=p0*h00 + t0*(h10*len) + p1*h01 + t1*(h11*len);
    const tdouble3 deriv=p0*(6.*s2-6.*s) + t0*((3.*s2-4.*s+1.)*len)
      + p1*(-6.*s2+6.*s) + t1*((3.*s2-2.*s)*len);
    const tdouble3 htangent=fgeo::VecUnitary(deriv);
    if(IsValidSectionVector(htangent))tangent=htangent;
  }
  if(tangentout)*tangentout=tangent;
  return(center);
}

//==============================================================================
/// Computes a centerline point using precomputed segment data.
//==============================================================================
static tdouble3 ComputeSegmentCenterPointFast(unsigned seg,double localz,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble3* segtan0,const tdouble3* segtan1,const double* seglen
  ,bool userot,tdouble3* tangentout)
{
  if(!nodpos || seg+1>=nodecount){
    if(tangentout)*tangentout=TDouble3(1,0,0);
    return(nodpos && nodecount? nodpos[std::min(seg,nodecount-1)]: TDouble3(0));
  }
  const double s=fun::Clamp01(localz);
  const tdouble3 p0=nodpos[seg];
  const tdouble3 p1=nodpos[seg+1];
  tdouble3 tangent=fgeo::VecUnitary(p1-p0);
  if(!JBeamPoints::IsValidSectionVector(tangent))tangent=TDouble3(1,0,0);
  tdouble3 center=p0+(p1-p0)*s;
  if(userot && segtan0 && segtan1 && seglen){
    const tdouble3 t0=segtan0[seg];
    const tdouble3 t1=segtan1[seg];
    const double len=seglen[seg];
    if(len>DBL_EPSILON){
      const double s2=s*s;
      const double s3=s2*s;
      const double h00= 2.*s3-3.*s2+1.;
      const double h10=    s3-2.*s2+s;
      const double h01=-2.*s3+3.*s2;
      const double h11=    s3-   s2;
      center=p0*h00 + t0*(h10*len) + p1*h01 + t1*(h11*len);
      const tdouble3 deriv=p0*(6.*s2-6.*s) + t0*((3.*s2-4.*s+1.)*len)
        + p1*(-6.*s2+6.*s) + t1*((3.*s2-2.*s)*len);
      const tdouble3 htangent=fgeo::VecUnitary(deriv);
      if(JBeamPoints::IsValidSectionVector(htangent))tangent=htangent;
    }
  }
  if(tangentout)*tangentout=tangent;
  return(center);
}

//==============================================================================
/// Computes a planar particle point from beam local coordinates and nodal section frames.
//==============================================================================
tdouble3 JBeamPoints::ComputeBeamFramePoint2D(unsigned seg,const tfloat3& local,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble4* nodrot,const tdouble3* nodinitpos
  ,const tdouble4* nodinitrot,const tdouble3* vec1,const tdouble3* vec2,bool userot){
  (void)vec2;
  if(!nodpos || !vec1 || seg+1>=nodecount)
    return(nodpos && nodecount? nodpos[std::min(seg,nodecount-1)]: TDouble3(0));
  const double s=fun::Clamp01(double(local.z));
  tdouble3 tangent;
  const tdouble3 center=ComputeSegmentCenterPoint(seg,s,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,userot,&tangent);
  tdouble3 v10=ProjectSectionVector(vec1[seg],tangent);
  tdouble3 v11=ProjectSectionVector(vec1[seg+1],tangent);
  tdouble3 v1=ProjectSectionVector(v10*(1.-s)+v11*s,tangent);
  if(!IsValidSectionVector(v1))v1=ProjectSectionVector(vec1[seg]*(1.-s)+vec1[seg+1]*s,tangent);
  if(!IsValidSectionVector(v1))v1=ProjectSectionVector(vec1[seg],tangent);
  if(!IsValidSectionVector(v1))v1=vec1[seg];
  return(center + v1*double(local.x));
}

//==============================================================================
/// Computes a planar particle point using precomputed segment data.
//==============================================================================
tdouble3 JBeamPoints::ComputeBeamFramePoint2D(unsigned seg,const tfloat3& local,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble3* segtan0,const tdouble3* segtan1,const double* seglen
  ,const tdouble3* vec1,const tdouble3* vec2,bool userot){
  (void)vec2;
  if(!nodpos || !vec1 || seg+1>=nodecount)
    return(nodpos && nodecount? nodpos[std::min(seg,nodecount-1)]: TDouble3(0));
  const double s=fun::Clamp01(double(local.z));
  tdouble3 tangent;
  const tdouble3 center=ComputeSegmentCenterPointFast(seg,s,nodecount,nodpos,segtan0,segtan1,seglen,userot,&tangent);
  tdouble3 v10=ProjectSectionVector(vec1[seg],tangent);
  tdouble3 v11=ProjectSectionVector(vec1[seg+1],tangent);
  tdouble3 v1=ProjectSectionVector(v10*(1.-s)+v11*s,tangent);
  if(!IsValidSectionVector(v1))v1=ProjectSectionVector(vec1[seg]*(1.-s)+vec1[seg+1]*s,tangent);
  if(!IsValidSectionVector(v1))v1=ProjectSectionVector(vec1[seg],tangent);
  if(!IsValidSectionVector(v1))v1=vec1[seg];
  return(center + v1*double(local.x));
}

//==============================================================================
/// Computes a 3D particle point from beam local coordinates and nodal section frames.
//==============================================================================
tdouble3 JBeamPoints::ComputeBeamFramePoint3D(unsigned seg,const tfloat3& local,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble4* nodrot,const tdouble3* nodinitpos
  ,const tdouble4* nodinitrot,const tdouble3* vec1,const tdouble3* vec2,bool userot){
  if(!nodpos || !vec1 || !vec2 || seg+1>=nodecount)
    return(nodpos && nodecount? nodpos[std::min(seg,nodecount-1)]: TDouble3(0));
  const double s=fun::Clamp01(double(local.z));
  tdouble3 tangent;
  const tdouble3 center=ComputeSegmentCenterPoint(seg,s,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,userot,&tangent);
  tdouble3 v10=ProjectSectionVector(vec1[seg],tangent);
  tdouble3 v11=ProjectSectionVector(vec1[seg+1],tangent);
  tdouble3 v1=TDouble3(0);
  if(IsValidSectionVector(v10) && IsValidSectionVector(v11)){
    const double twist=SignedAngleAroundTangent(v10,v11,tangent);
    v1=ProjectSectionVector(RotateAroundAxis(v10,tangent,twist*s),tangent);
  }
  if(!IsValidSectionVector(v1))v1=ProjectSectionVector(vec1[seg]*(1.-s)+vec1[seg+1]*s,tangent);
  if(!IsValidSectionVector(v1))v1=ProjectSectionVector(vec1[seg],tangent);
  if(!IsValidSectionVector(v1))v1=vec1[seg];
  tdouble3 v2=fgeo::VecUnitary(fgeo::ProductVec(v1,tangent));
  if(!IsValidSectionVector(v2)){
    v2=ProjectSectionVector(vec2[seg]*(1.-s)+vec2[seg+1]*s,tangent);
    if(!IsValidSectionVector(v2))v2=vec2[seg];
  }
  return(center + v1*double(local.x) + v2*double(local.y));
}

//==============================================================================
/// Computes a 3D particle point using precomputed segment data.
//==============================================================================
tdouble3 JBeamPoints::ComputeBeamFramePoint3D(unsigned seg,const tfloat3& local,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble3* segtan0,const tdouble3* segtan1,const double* seglen
  ,const tdouble3* vec1,const tdouble3* vec2,bool userot){
  if(!nodpos || !vec1 || !vec2 || seg+1>=nodecount)
    return(nodpos && nodecount? nodpos[std::min(seg,nodecount-1)]: TDouble3(0));
  const double s=fun::Clamp01(double(local.z));
  tdouble3 tangent;
  const tdouble3 center=ComputeSegmentCenterPointFast(seg,s,nodecount,nodpos,segtan0,segtan1,seglen,userot,&tangent);
  tdouble3 v10=ProjectSectionVector(vec1[seg],tangent);
  tdouble3 v11=ProjectSectionVector(vec1[seg+1],tangent);
  tdouble3 v1=TDouble3(0);
  if(IsValidSectionVector(v10) && IsValidSectionVector(v11)){
    const double twist=SignedAngleAroundTangent(v10,v11,tangent);
    v1=ProjectSectionVector(RotateAroundAxis(v10,tangent,twist*s),tangent);
  }
  if(!IsValidSectionVector(v1))v1=ProjectSectionVector(vec1[seg]*(1.-s)+vec1[seg+1]*s,tangent);
  if(!IsValidSectionVector(v1))v1=ProjectSectionVector(vec1[seg],tangent);
  if(!IsValidSectionVector(v1))v1=vec1[seg];
  tdouble3 v2=fgeo::VecUnitary(fgeo::ProductVec(v1,tangent));
  if(!IsValidSectionVector(v2)){
    v2=ProjectSectionVector(vec2[seg]*(1.-s)+vec2[seg+1]*s,tangent);
    if(!IsValidSectionVector(v2))v2=vec2[seg];
  }
  return(center + v1*double(local.x) + v2*double(local.y));
}

//==============================================================================
/// Computes a particle point from beam local coordinates and nodal section frames.
//==============================================================================
tdouble3 JBeamPoints::ComputeBeamFramePoint(unsigned seg,const tfloat3& local,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble4* nodrot,const tdouble3* nodinitpos
  ,const tdouble4* nodinitrot,const tdouble3* vec1,const tdouble3* vec2,bool simulate2d,bool userot){
  return(simulate2d?
    ComputeBeamFramePoint2D(seg,local,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,vec1,vec2,userot):
    ComputeBeamFramePoint3D(seg,local,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,vec1,vec2,userot));
}

//==============================================================================
/// Computes a particle point using precomputed segment data.
//==============================================================================
tdouble3 JBeamPoints::ComputeBeamFramePoint(unsigned seg,const tfloat3& local,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble3* segtan0,const tdouble3* segtan1,const double* seglen
  ,const tdouble3* vec1,const tdouble3* vec2,bool simulate2d,bool userot){
  return(simulate2d?
    ComputeBeamFramePoint2D(seg,local,nodecount,nodpos,segtan0,segtan1,seglen,vec1,vec2,userot):
    ComputeBeamFramePoint3D(seg,local,nodecount,nodpos,segtan0,segtan1,seglen,vec1,vec2,userot));
}

//==============================================================================
/// Computes a 3D particle point from beam local coordinates and nodal section frames.
//==============================================================================
tdouble3 JBeamPoints::ComputeBeamFramePoint(unsigned seg,const tfloat3& local,unsigned nodecount
  ,const tdouble3* nodpos,const tdouble4* nodrot,const tdouble3* nodinitpos
  ,const tdouble4* nodinitrot,const tdouble3* vec1,const tdouble3* vec2,bool userot){
  return ComputeBeamFramePoint3D(seg,local,nodecount,nodpos,nodrot,nodinitpos,nodinitrot,vec1,vec2,userot);
}
