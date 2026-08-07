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

#include "JRelaxZoneMeshdata.h"
#include "JRelaxZonesGpu.h"

#include "OmpDefs.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "JXml.h"
#include "Functions.h"
#include "FunGeo3d.h"
#include "JDataArrays.h"
#include "JSpVtkShape.h"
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
//# JRelaxZoneMeshdata
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JRelaxZoneMeshdata::JRelaxZoneMeshdata(bool usegpu,JLog2 *log,std::string dirdata
  ,word id,unsigned fluidbeginidp,double start,double duration,float coefdt
  ,float funalpha,float funbeta,const JXml *sxml,TiXmlElement* lis)
  :UseGpu(usegpu),Log(log),DirData(dirdata),Id(id),FluidBeginIdp(fluidbeginidp)
  ,Start(start),Duration(duration),TimeEnd(duration<=0? DBL_MAX: start+duration)
  ,CoefDt(coefdt),FunAlpha(funalpha),FunBeta(funbeta)
  ,FunCoefSub(CalcFunctionCoef(true,funalpha,funbeta))
  ,FunCoefDiv(CalcFunctionCoef(false,funalpha,funbeta))
{
  ClassName="JRelaxZoneMeshdata";
  MeshExt=NULL; 
  Reset();
  ReadXml(sxml,lis);
}
//==============================================================================
// Destructor.
//==============================================================================
JRelaxZoneMeshdata::~JRelaxZoneMeshdata(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZoneMeshdata::Reset(){
  CenPla=DomPla1=DomPla2=DomPla3=TPlane3f(0);
  DomSize1=DomSize2=DomSize3=0;
  Direction=TFloat3(0);
  BorderDamping=0;
  BorderDmp=TFloat3(0);
  delete MeshExt; MeshExt=NULL;
}

//==============================================================================
/// Returns simplified coefficients for updating velocity function.
//==============================================================================
double JRelaxZoneMeshdata::CalcFunctionCoef(bool coefsub,float alpha,float beta){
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
JMatrix4d JRelaxZoneMeshdata::ReadRotate3D(const JXml *sxml,TiXmlElement* ele){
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
void JRelaxZoneMeshdata::ReadXml(const JXml *sxml,TiXmlElement* lis){
  //-Loads domain.
  TiXmlElement* ele=sxml->GetFirstElement(lis,"domainbox");
  sxml->CheckElementNames(ele,true,"point size direction rotateaxis borderdamping");
  tdouble3 boxpt=sxml->ReadElementDouble3(ele,"point");
  tdouble3 boxsize=sxml->ReadElementDouble3(ele,"size");
  Direction=sxml->ReadElementFloat3(ele,"direction");
  BorderDamping=sxml->ReadElementFloat(ele,"borderdamping","size",true,0);
  if(BorderDamping<0)
    Run_ExceptioonFile("Size of borderdamping is invalid. It must be greater than or equal to zero."
      ,sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"borderdamping",false)));
  if((Direction.x!=0? 1: 0)+(Direction.y!=0? 1: 0)+(Direction.z!=0? 1: 0)!=1)
    Run_ExceptioonFile("Direction is invalid. Only one axis can be set to non-zero"
      ,sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"direction",false)));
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
  //-Creates border points inside the box.
  tdouble3 brpoints[8];
  memcpy(brpoints,points,sizeof(tdouble3)*8);
  if(BorderDamping){
    const int vx1[4]={0,3,7,4},vx2[4]={1,5,6,2};
    const int vy1[4]={0,1,2,3},vy2[4]={5,4,7,6};
    const int vz1[4]={0,4,5,1},vz2[4]={3,2,6,7};
    if(dirx){
      BorderDmp=TFloat3(BorderDamping,BorderDamping,0);  
      if(BorderDamping*3>=boxsize.y || BorderDamping*3>=boxsize.z)
        Run_ExceptioonFile("Size of borderdamping is too large for the size of box domain."
          ,sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"borderdamping",false)));
      for(unsigned c=0;c<4;c++){
        brpoints[vy1[c]].y+=BorderDamping;
        brpoints[vy2[c]].y-=BorderDamping;
        brpoints[vz1[c]].z+=BorderDamping;
        brpoints[vz2[c]].z-=BorderDamping;
      }
    }
    if(diry){
      BorderDmp=TFloat3(0,BorderDamping,BorderDamping);
      if(BorderDamping*3>=boxsize.x || BorderDamping*3>=boxsize.z)
        Run_ExceptioonFile("Size of borderdamping is too large for the size of box domain."
          ,sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"borderdamping",false)));
      for(unsigned c=0;c<4;c++){
        brpoints[vx1[c]].x+=BorderDamping;
        brpoints[vx2[c]].x-=BorderDamping;
        brpoints[vz1[c]].z+=BorderDamping;
        brpoints[vz2[c]].z-=BorderDamping;
      }
    }
    if(dirz){
      BorderDmp=TFloat3(BorderDamping,0,BorderDamping);
      if(BorderDamping*3>=boxsize.x || BorderDamping*3>=boxsize.y)
        Run_ExceptioonFile("Size of borderdamping is too large for the size of box domain."
          ,sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"borderdamping",false)));
      for(unsigned c=0;c<4;c++){
        brpoints[vx1[c]].x+=BorderDamping;
        brpoints[vx2[c]].x-=BorderDamping;
        brpoints[vy1[c]].y+=BorderDamping;
        brpoints[vy2[c]].y-=BorderDamping;
      }
    }
  }

  //-Applies rotation to box domain.
  double rotate=sxml->ReadElementDouble(ele,"rotateaxis","angle",true);
  if(rotate){
    //Run_ExceptioonFile("The rotateaxis option is no allowed for now...",sxml->ErrGetFileRow(sxml->GetFirstElement(ele,"rotateaxis",false)));
    const JMatrix4d m=ReadRotate3D(sxml,ele);
    ptcen=m.MulPoint(ptcen);
    ptdir=m.MulPoint(ptdir);
    for(unsigned c=0;c<12;c++)points[c]=m.MulPoint(points[c]);
    for(unsigned c=0;c<8 ;c++)brpoints[c]=m.MulPoint(brpoints[c]);
    Direction=ToTFloat3(ptdir-ptcen);
  }
  Direction=fgeo::VecUnitary(Direction);
  //-Creates VTK with box domain.
  JSpVtkShape ss;
  ss.AddBoxFront(brpoints[0],brpoints[1],brpoints[2],brpoints[3]
    ,brpoints[4],brpoints[5],brpoints[6],brpoints[7]);
  ss.AddQuad(points[8],points[9],points[10],points[11]);
  ss.AddLine(ptcen,ptcen+(ToTDouble3(Direction)*TDouble3(Width*0.7)));
  if(BorderDamping)ss.AddBoxSizeVecWire(points[0],points[1]-points[0]
    ,points[4]-points[0],points[3]-points[0]);
  const string fname=AppInfo.GetDirOut()+fun::PrintStr("CfgRZ_MeshdataDomain%d.vtk",Id);
  Log->AddFileInfo(fname,"Saves VTK file with application domain for Relaxation Zone (RZ).");
  ss.SaveVtk(fname);
  //-Defines final domain.
  Center=ToTFloat3(ptcen);
  CenPla=fgeo::PlaneNormalized(fgeo::PlanePtVec(Center,Direction));
  DomPla1=TPlane3f(fgeo::PlaneNormalized(fgeo::Plane3Pt(points[0],points[2],points[1]))); 
  DomPla2=TPlane3f(fgeo::PlaneNormalized(fgeo::Plane3Pt(points[4],points[1],points[5]))); 
  DomPla3=TPlane3f(fgeo::PlaneNormalized(fgeo::Plane3Pt(points[4],points[3],points[0]))); 
  //-Note that DomSize1,DomSize2,DomSize3 in axes (Y,Z,X).
  DomSize1=float(fgeo::PointsDist(points[0],points[4]));
  DomSize2=float(fgeo::PointsDist(points[4],points[7]));
  DomSize3=float(fgeo::PointsDist(points[4],points[5]));
  //-Create objecto to Load velocity configuration from <meshdata>.
  TiXmlElement* xmes=sxml->GetFirstElement(lis,"meshdata",false);
  MeshExt=new JRelaxZoneMeshdataExt(Id,AppInfo.GetFullName(),DirData,Direction,!UseGpu);
  MeshExt->Config(sxml,xmes);
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JRelaxZoneMeshdata::GetConfig(std::vector<std::string> &lines,bool full)const{
  lines.push_back(fun::PrintStr("Center: (%g,%g,%g) (width: %g)",Center.x,Center.y,Center.z,Width));
  lines.push_back(fun::PrintStr("RZ direction: (%g,%g,%g)",Direction.x,Direction.y,Direction.z));
  lines.push_back(fun::PrintStr("Border damping: %g",BorderDamping));
  lines.push_back(fun::PrintStr("Start time: %g  (end: %g)",Start,TimeEnd));
  lines.push_back(fun::PrintStr("Function coefficients: psi:%g beta:%g (sub:%g div:%g)",FunAlpha,FunBeta,FunCoefSub,FunCoefDiv));
  lines.push_back(fun::PrintStr("CoefDt: %g",CoefDt));
  //-Velocity configuration.
  MeshExt->GetConfig(lines);
}

//==============================================================================
/// Find fluid in RZ-Meshdata zones and compute rzfactor.
/// rzid is id+1 for selected particles and 0 for the unselected particles.
/// rzfactor is only computed for for selected particles.
//==============================================================================
void JRelaxZoneMeshdata::FindFluidVelOmp(double timestep,double dt,unsigned n
  ,unsigned pini,const tdouble3* pos,const unsigned* idp
  ,byte* rzid,float* rzfactor)
{
  //<vs_dbgjar_ini>
  //const bool DG=true;
  //if(DG){
  //  const double adp=0.002;
  //  const tdouble3 apt0=TDouble3(0.3+adp/2,0.1,0.02) -TDouble3(0,adp*10,adp*10);
  //  const tdouble3 asize=TDouble3(0,0.2,0.2) +(TDouble3(0,adp*10,adp*10)*2);
  //  const unsigned anx=unsigned(round(asize.x/adp))+1;
  //  const unsigned any=unsigned(round(asize.y/adp))+1;
  //  const unsigned anz=unsigned(round(asize.z/adp))+1;
  //  const unsigned ant=anx*any*anz;
  //  tdouble3* apos=new tdouble3[ant];
  //  byte* arzid=new byte[ant];
  //  float* arzfactor=new float[ant];
  //  memset(arzfactor,0,sizeof(float)*ant);
  //  unsigned ac=0;
  //  for(unsigned cz=0;cz<anz;cz++)for(unsigned cy=0;cy<any;cy++)for(unsigned cx=0;cx<anx;cx++){
  //    apos[ac++]=apt0+TDouble3(adp*cx,adp*cy,adp*cz);
  //  }
  //  //-Set arrays for debug.
  //  n=ant;
  //  pini=0;
  //  pos=(const tdouble3*)apos;
  //  idp=NULL;
  //  rzid=arzid;
  //  rzfactor=arzfactor;
  //}
  //const unsigned ap1=24;
  //<vs_dbgjar_end>
  const bool useborderdmp=(BorderDmp!=TFloat3(0));
  const tfloat3 borderdmp=BorderDmp;
  if(Id==0)memset(rzid+pini,0,sizeof(byte)*n); //-Initilise rzid[]=0
  if(InTime(timestep)){
    const byte id1=byte(Id+1);
    //-Calcula coeficientes iniciales.
    const double coeff=(CoefDt? dt*CoefDt: 1.);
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
          float fdmp=1;
          //-Updates fdmp according to BorderDamping when it is active.
          if(useborderdmp){
            //printf("---->borderdmp:(%g,%g,%g)\n",borderdmp.x,borderdmp.y,borderdmp.z);
            const float fr1=(borderdmp.x? (((DomSize1-pd1)<borderdmp.x? (DomSize1-pd1): pd1)/borderdmp.x): 1);
            const float fr2=(borderdmp.y? (((DomSize2-pd2)<borderdmp.y? (DomSize2-pd2): pd2)/borderdmp.y): 1);
            const float fr3=(borderdmp.z? (((DomSize3-pd3)<borderdmp.z? (DomSize3-pd3): pd3)/borderdmp.z): 1);
            fdmp=min(fr1,min(fr2,fr3));
            fdmp*=fdmp;
            //fdmp=pd1;
          }
          const double pdis=fgeo::PlanePoint(CenPla,ps);//fgeo::PlaneDistSign(CenPla,ps);
          const double vdis=pdis/WidthHalf;
          const double f1=(( tanh((vdis+FunAlpha)*FunBeta) - tanh((vdis-FunAlpha)*FunBeta) ) - FunCoefSub) / FunCoefDiv;
          const float f=float(f1*coeff);
          rzid[p1]=id1;
          rzfactor[p1]=(fdmp>=1? f: f*fdmp);
          //if(DG)rzfactor[p1]=(fdmp>=1? 1: fdmp);//<vs_dbgjar>
        }
      }
    }
  }
  //<vs_dbgjar_ini>
  //if(DG){
  //  JDataArrays arrays;
  //  arrays.AddArray("Pos",n,pos,false);
  //  arrays.AddArray("rzfactor",n,rzfactor,false);
  //  const string file=AppInfo.GetDirOut()+"__RZ_Border.vtk";
  //  JSpVtkData::Save(fun::FileNameSec(file,0),arrays,"Pos");
  //  JSpVtkData::Save(fun::FileNameSec(file,1),arrays,"Pos");
  //  JSpVtkData::Save(fun::FileNameSec(file,2),arrays,"Pos");
  //  Run_Exceptioon("Finito...");
  //}
  //<vs_dbgjar_end>
}

//==============================================================================
/// Sets velocity of fluid.
//==============================================================================
void JRelaxZoneMeshdata::SetFluidVelOmp(double timestep,unsigned n,unsigned pini
  ,const byte* rzid,const float* rzfactor,const tdouble3* pos,tfloat4* velrhop)
{
  if(InTime(timestep)){
    MeshExt->SetFluidVelOmp(timestep,n,pini,rzid,rzfactor,pos,velrhop);
    //const int inp=int(n);
    //#pragma omp parallel for schedule (static) if(inp>OMP_LIMIT_COMPUTEMEDIUM)
    //for(int p=0;p<inp;p++){
    //  const unsigned p1=pini+unsigned(p);
    //  if(rzid[p1]==id1){//-Only selected particles.
    //    const tfloat3 vt=Direction*1.f;
    //    const float f=rzfactor[p1];
    //    tfloat4 v=velrhop[p1];
    //    v.x=float(f*vt.x+(1.-f)*v.x);
    //    v.y=float(f*vt.y+(1.-f)*v.y);
    //    v.z=float(f*vt.z+(1.-f)*v.z);
    //    velrhop[p1]=v;
    //  }
    //}
  }
}

//==============================================================================
/// Find fluid in RZ-Meshdata zones and compute rzfactor (for GPU).
/// rzid is id+1 for selected particles and 0 for the unselected particles.
/// rzfactor is only computed for for selected particles.
//==============================================================================
void JRelaxZoneMeshdata::FindFluidVelGpu(double timestep,double dt,unsigned n
  ,unsigned pini,const tdouble2* posxy,const double* posz
  ,const unsigned* idp,byte* rzid,float* rzfactor)
{
  const tfloat3 borderdmp=BorderDmp;
  if(Id==0)MeshExt->InitFindGpu(n,pini,rzid); //-Initilise rzid[]=0
  if(InTime(timestep)){
    const float coeff=float(CoefDt? dt*CoefDt: 1.);
    MeshExt->FindFluidVelGpu(n,pini
      ,TPlane3fToTFloat4(CenPla),TPlane3fToTFloat4(DomPla1)
      ,TPlane3fToTFloat4(DomPla2),TPlane3fToTFloat4(DomPla3)
      ,DomSize1,DomSize2,DomSize3,BorderDmp,WidthHalf
      ,coeff,FunAlpha,FunBeta,FunCoefSub,FunCoefDiv
      ,FluidBeginIdp,posxy,posz,idp,rzid,rzfactor);
  }
}

//==============================================================================
/// Sets velocity of fluid to generate waves (for GPU).
//==============================================================================
void JRelaxZoneMeshdata::SetFluidVelGpu(double timestep,unsigned n,unsigned pini
  ,const byte* rzid,const float* rzfactor,const tdouble2* posxy,const double* posz
  ,tfloat4 *velrhop)
{
  if(InTime(timestep)){
    MeshExt->SetFluidVelGpu(timestep,n,pini,rzid,rzfactor,posxy,posz,velrhop);
  }
}


