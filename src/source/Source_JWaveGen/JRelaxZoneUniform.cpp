/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 
 
 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

#include "JRelaxZoneUniform.h"
#include "JRelaxZonesGpu.h"
#include "OmpDefs.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "JXml.h"
#include "Functions.h"
#include "FunGeo3d.h"
#include "JDataArrays.h"
#include "JSpVtkShape.h"
#include "JLinearValue.h"
#include "JSaveCsv2.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <iostream>
#include <fstream>

using namespace std;

//##############################################################################
//# JRelaxZoneUniform
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JRelaxZoneUniform::JRelaxZoneUniform(bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp
  ,double start,double duration,float coefdt,float funalpha,float funbeta
  ,const JXml *sxml,TiXmlElement* lis)
  :UseGpu(usegpu),Log(log),Id(id),FluidBeginIdp(fluidbeginidp)
  ,Start(start),Duration(duration),TimeEnd(duration<=0? DBL_MAX: start+duration)
  ,CoefDt(coefdt),FunAlpha(funalpha),FunBeta(funbeta)
  ,FunCoefSub(CalcFunctionCoef(true,funalpha,funbeta))
  ,FunCoefDiv(CalcFunctionCoef(false,funalpha,funbeta))
{
  ClassName="JRelaxZoneUniform";
  RzUniformGpu=NULL;
  if(UseGpu)RzUniformGpu=new JRelaxZoneUniformGpu();
  TimeVelData=NULL;
  Reset();
  ReadXml(sxml,lis);
}
//==============================================================================
// Destructor.
//==============================================================================
JRelaxZoneUniform::~JRelaxZoneUniform(){
  DestructorActive=true;
  Reset();
  delete RzUniformGpu; RzUniformGpu=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZoneUniform::Reset(){
  CenPla=DomPla1=DomPla2=DomPla3=TPlane3f(0);
  DomSize1=DomSize2=DomSize3=0;
  Direction=TFloat3(35);
  Vel=0;
  delete TimeVelData; TimeVelData=NULL;
}

//==============================================================================
/// Returns simplified coefficients for updating velocity function.
//==============================================================================
double JRelaxZoneUniform::CalcFunctionCoef(bool coefsub,float alpha,float beta){
  //const float f=((tanh((v+alpha)*beta)-tanh((v-alpha)*beta)) - (tanh((1+alpha)*beta)-tanh((1-alpha)*beta))) / ((tanh(alpha*beta)-tanh(-alpha*beta)) - (tanh((1+alpha)*beta) - tanh((1-alpha)*beta)));
  const double AA=tanh((1+alpha)*beta);
  const double BB=tanh((1-alpha)*beta);
  const double CC=tanh(alpha*beta);
  const double DD=tanh(-alpha*beta);
  //const float f=((tanh((v+alpha)*beta)-tanh((v-alpha)*beta)) - (AA-BB)) / ((CC-DD)-(AA-BB))
  const double EE=AA-BB;
  const double FF=(CC-DD)-EE;
  //const float f=(( tanh((v+alpha)*beta) - tanh((v-alpha)*beta) ) - EE) / FF;
  return(coefsub? EE: FF);
}

//==============================================================================
/// Returns matrix for rotation in 3D.
//==============================================================================
JMatrix4d JRelaxZoneUniform::ReadRotate3D(const JXml *sxml,TiXmlElement* ele){
  double rotate=sxml->ReadElementDouble(ele,"rotateaxis","angle",true);
  string angunits=fun::StrLower(sxml->ReadElementStr(ele,"rotateaxis","anglesunits"));
  if(angunits=="radians")rotate=rotate*TODEG;
  else if(angunits!="degrees")sxml->ErrReadElement(ele,"rotate",false,"The value anglesunits must be \"degrees\" or \"radians\"."); 
  TiXmlElement* rot=ele->FirstChildElement("rotateaxis");
  tdouble3 pt1=sxml->ReadElementDouble3(rot,"point1");
  tdouble3 pt2=sxml->ReadElementDouble3(rot,"point2");
  const JMatrix4d m=JMatrix4d::MatrixRot(rotate,pt1,pt2);
  //ConfigInfo.push_back(fun::PrintStr("  rotate: angle:%g axis:%s",rotate,fun::Double3gRangeStr(pt1,pt2).c_str()));
  return(m);
}

//==============================================================================
/// Reads parameters in the XML node for <rz_uniform> or <rzwaves_uniform>.
//==============================================================================
void JRelaxZoneUniform::ReadXml(const JXml *sxml,TiXmlElement* lis){
  //-Loads velocity.
  if(sxml->ExistsElement(lis,"velocity") && sxml->ExistsElement(lis,"velocitytimes"))
    Run_ExceptioonFile("Several velocity definitions is invalid. Uses <velocity> or <velocitytimes> but not both.",sxml->ErrGetFileRow(sxml->GetFirstElement(lis,"velocity",false)));
  Vel=sxml->ReadElementFloat(lis,"velocity","value",true,0);
  if(sxml->ExistsElement(lis,"velocitytimes")){
    TimeVelData=new JLinearValue(1);
    TiXmlElement* xlis=lis->FirstChildElement("velocitytimes");
    if(xlis){
      TimeVelData->SetSize(50);
      TiXmlElement* elet=xlis->FirstChildElement("timevalue"); 
      while(elet){
        double t=sxml->GetAttributeDouble(elet,"time");
        double v=sxml->GetAttributeDouble(elet,"v");
        TimeVelData->AddTimeValue(t,v);
        elet=elet->NextSiblingElement("timevalue");
      }
    }
    Vel=(float)TimeVelData->GetValue(0);
  }

  //-Loads domain.
  TiXmlElement* ele=sxml->GetFirstElement(lis,"domainbox");
  tdouble3 boxpt=sxml->ReadElementDouble3(ele,"point");
  tdouble3 boxsize=sxml->ReadElementDouble3(ele,"size");
  Direction=sxml->ReadElementFloat3(ele,"direction");
  if((Direction.x!=0? 1: 0)+(Direction.y!=0? 1: 0)+(Direction.z!=0? 1: 0)!=1)
    Run_ExceptioonFile("Error reading xml - Attribute \'direction\' is invalid. missing. Only one axis can be set to non-zero",sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"direction",false)));
  const bool dirx=(Direction.x!=0);
  const bool diry=(Direction.y!=0);
  const bool dirz=(Direction.z!=0);
  if(dirx)Width=float(boxsize.x);
  else if(diry)Width=float(boxsize.y);
  else Width=float(boxsize.z);
  WidthHalf=Width/2;
  tdouble3 ptcen=boxpt+(boxsize/TDouble3(2));
  tdouble3 ptdir=ptcen+ToTDouble3(Direction);
  //-Creates points of box.
  tdouble3 points[12];
  points[0]=boxpt;
  points[1]=points[0]+TDouble3(boxsize.x,0,0);
  points[2]=points[1]+TDouble3(0,0,boxsize.z);
  points[3]=points[0]+TDouble3(0,0,boxsize.z);
  points[4]=points[0]+TDouble3(0,boxsize.y,0);
  points[5]=points[1]+TDouble3(0,boxsize.y,0);
  points[6]=points[2]+TDouble3(0,boxsize.y,0);
  points[7]=points[3]+TDouble3(0,boxsize.y,0);
  if(dirx){
    points[8] =points[0]+TDouble3(boxsize.x/2,0,0);
    points[9] =points[4]+TDouble3(boxsize.x/2,0,0);
    points[10]=points[7]+TDouble3(boxsize.x/2,0,0);
    points[11]=points[3]+TDouble3(boxsize.x/2,0,0);
  }
  if(diry){
    points[8] =points[0]+TDouble3(0,boxsize.y/2,0);
    points[9] =points[1]+TDouble3(0,boxsize.y/2,0);
    points[10]=points[2]+TDouble3(0,boxsize.y/2,0);
    points[11]=points[3]+TDouble3(0,boxsize.y/2,0);
  }
  if(dirz){
    points[8] =points[0]+TDouble3(0,0,boxsize.z/2);
    points[9] =points[1]+TDouble3(0,0,boxsize.z/2);
    points[10]=points[5]+TDouble3(0,0,boxsize.z/2);
    points[11]=points[4]+TDouble3(0,0,boxsize.z/2);
  }
  //-Applies rotation to box domain.
  double rotate=sxml->ReadElementDouble(ele,"rotateaxis","angle",true);
  if(rotate){
    //Run_ExceptioonFile("The rotateaxis option is no allowed for now...",sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"rotateaxis",false)));
    const JMatrix4d m=ReadRotate3D(sxml,ele);
    ptcen=m.MulPoint(ptcen);
    ptdir=m.MulPoint(ptdir);
    for(unsigned c=0;c<12;c++)points[c]=m.MulPoint(points[c]);
    Direction=ToTFloat3(ptdir-ptcen);
  }
  Direction=fgeo::VecUnitary(Direction);
  //-Creates VTK with box domain.
  JSpVtkShape ss;
  ss.AddBoxFront(points[0],points[1],points[2],points[3],points[4],points[5],points[6],points[7],0);
  ss.AddQuad(points[8],points[9],points[10],points[11]);
  ss.AddLine(ptcen,ptcen+(ToTDouble3(Direction)*TDouble3(Width*0.7)));
  const string fname=AppInfo.GetDirOut()+fun::PrintStr("CfgRZ_UniformDomain%d.vtk",Id);
  Log->AddFileInfo(fname,"Saves VTK file with application domain for Relaxation Zone (RZ).");
  ss.SaveVtk(fname);
  //-Defines final domain.
  Center=ToTFloat3(ptcen);
  CenPla=fgeo::PlanePtVec(Center,Direction);
  DomPla1=TPlane3f(fgeo::Plane3Pt(points[0],points[2],points[1])); 
  DomPla2=TPlane3f(fgeo::Plane3Pt(points[4],points[1],points[5])); 
  DomPla3=TPlane3f(fgeo::Plane3Pt(points[4],points[3],points[0])); 
  DomSize1=float(fgeo::PointsDist(points[0],points[4])*sqrt(DomPla1.a*DomPla1.a+DomPla1.b*DomPla1.b+DomPla1.c*DomPla1.c));
  DomSize2=float(fgeo::PointsDist(points[4],points[7])*sqrt(DomPla2.a*DomPla2.a+DomPla2.b*DomPla2.b+DomPla2.c*DomPla2.c));
  DomSize3=float(fgeo::PointsDist(points[4],points[5])*sqrt(DomPla3.a*DomPla3.a+DomPla3.b*DomPla3.b+DomPla3.c*DomPla3.c));
  //if(0){  //-For debug.
  //  const float dp=0.01f;
  //  unsigned nx=unsigned(0.8/dp)+1;
  //  unsigned ny=unsigned(0.8/dp)+1;
  //  unsigned nz=unsigned(0.3/dp)+1;
  //  unsigned np=nx*ny*nz;
  //  tfloat3 *pos=new tfloat3[np];
  //  unsigned *pin=new unsigned[np];
  //  unsigned cp=0;
  //  for(unsigned cz=0;cz<nz;cz++)for(unsigned cy=0;cy<ny;cy++)for(unsigned cx=0;cx<nx;cx++,cp++)pos[cp]=TFloat3(dp*cx,dp*cy,dp*cz);
  //  for(unsigned c=0;c<np;c++){
  //    const float pd1=fgeo::PlanePoint(DomPla1,pos[c]);
  //    const float pd2=fgeo::PlanePoint(DomPla2,pos[c]);
  //    const float pd3=fgeo::PlanePoint(DomPla3,pos[c]);
  //    pin[c]=(pd1>0 && pd1<DomSize1 && pd2>0 && pd2<DomSize2 && pd3>0 && pd3<DomSize3? 1: 0);
  //  }
  //  //-Saves VTK file and free memory.
  //  JDataArrays arrays;
  //  arrays.AddArray("Pos",np,pos,true);
  //  if(pin)arrays.AddArray("Pin",np,pin,true);
  //  JSpVtkData::Save(AppInfo.GetDirOut()+"_points.vtk",arrays,"Pos");
  //}
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JRelaxZoneUniform::GetConfig(std::vector<std::string> &lines,bool full)const{
  lines.push_back(fun::PrintStr("Velocity direction: (%g,%g,%g)",Direction.x,Direction.y,Direction.z));
  if(TimeVelData)lines.push_back(fun::PrintStr("Initial velocity: %g  (variable)",Vel));
  else           lines.push_back(fun::PrintStr("Velocity: %g  (fixed)",Vel));
  lines.push_back(fun::PrintStr("Center: (%g,%g,%g) (width: %g)",Center.x,Center.y,Center.z,Width));
  lines.push_back(fun::PrintStr("Start time: %g  (end: %g)",Start,TimeEnd));
  lines.push_back(fun::PrintStr("Function coefficients: psi:%g beta:%g (sub:%g div:%g)",FunAlpha,FunBeta,FunCoefSub,FunCoefDiv));
  lines.push_back(fun::PrintStr("CoefDt: %g",CoefDt));
}

//==============================================================================
/// Sets velocity of fluid.
//==============================================================================
void JRelaxZoneUniform::SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop)
{
  if(timestep>=Start && timestep<=TimeEnd){
    if(TimeVelData)Vel=(float)TimeVelData->GetValue(timestep);
    //-Calcula coeficientes iniciales.
    const double coeff=(CoefDt? dt*CoefDt: 1.);
    const tfloat3 vt=Direction*Vel;
    //-Upadates velocity of particles using function(alfa,beta).
    const int inp=int(n);
    #pragma omp parallel for schedule (static) if(inp>OMP_LIMIT_COMPUTEMEDIUM)
    for(int p=0;p<inp;p++){
      const unsigned p1=pini+unsigned(p);
      if(!idp || idp[p1]>=FluidBeginIdp){//-Descarta particulas floating.
        const tfloat3 ps=ToTFloat3(pos[p1]);
        const float pd1=fgeo::PlanePoint(DomPla1,ps);
        const float pd2=fgeo::PlanePoint(DomPla2,ps);
        const float pd3=fgeo::PlanePoint(DomPla3,ps);
        if(pd1>0 && pd1<DomSize1 && pd2>0 && pd2<DomSize2 && pd3>0 && pd3<DomSize3){
          const double pdis=fgeo::PlaneDistSign(CenPla,ps);
          const double vdis=pdis/WidthHalf;
          const double f1=(( tanh((vdis+FunAlpha)*FunBeta) - tanh((vdis-FunAlpha)*FunBeta) ) - FunCoefSub) / FunCoefDiv;
          const float f=float(f1*coeff);
          tfloat4 v=velrhop[p1];
          v.x=float(f*vt.x+(1.-f)*v.x);
          v.y=float(f*vt.y+(1.-f)*v.y);
          v.z=float(f*vt.z+(1.-f)*v.z);
          velrhop[p1]=v;
        }
      }
    }
  }
}

//==============================================================================
/// Sets velocity of fluid to generate waves (for GPU).
//==============================================================================
void JRelaxZoneUniform::SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop)
{
  if(timestep>=Start && timestep<=TimeEnd){
    if(TimeVelData)Vel=(float)TimeVelData->GetValue(timestep);
    //-Calcula coeficientes iniciales.
    const float coeff=float(CoefDt? dt*CoefDt: 1.);
    const tfloat3 vt=Direction*Vel;
    //-Upadates velocity of particles using function(alfa,beta).
    RzUniformGpu->SetFluidVelUniform(n,pini
      ,vt,TPlane3fToTFloat4(CenPla),TPlane3fToTFloat4(DomPla1),TPlane3fToTFloat4(DomPla2),TPlane3fToTFloat4(DomPla3)
      ,DomSize1,DomSize2,DomSize3,WidthHalf
      ,coeff,FunAlpha,FunBeta,FunCoefSub,FunCoefDiv
      ,FluidBeginIdp,posxy,posz,idp,velrhop);
  }
}



