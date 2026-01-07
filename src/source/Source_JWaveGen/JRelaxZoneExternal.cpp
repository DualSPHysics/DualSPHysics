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

#include "JRelaxZoneExternal.h"
#include "JRelaxZonesGpu.h"
#include "JRelaxZoneDrift.h"
#include "JRelaxZoneGridVel.h"
#include "JMLPistonDataXYZ.h"
#include "JMLPistonData.h"
#include "JWaveRegular.h"
#include "OmpDefs.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "JXml.h"
#include "Functions.h"
#include "FunctionsMath.h"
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
//# JRelaxZoneExternal
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JRelaxZoneExternal::JRelaxZoneExternal(bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp,double start,double duration
  ,double depth,double swl
  ,tdouble3 center,float width,tdouble3 motiondir
  ,JRelaxZoneDrift *driftobj
  ,tfloat3 coefdir,float coefdt
  ,float funalpha,float funbeta
  ,std::string filesname,unsigned inix,unsigned nx,unsigned iniy,unsigned ny
  ,bool loadvelz,tdouble3 movedata,double xmldpz,unsigned smooth)
  :UseGpu(usegpu),Log(log),Id(id),FluidBeginIdp(fluidbeginidp),Start(start),Duration(duration)
  ,Depth(depth),Swl(swl)
  ,Center(center),Width(width),MotionDir(motiondir)
  ,DriftObj(driftobj),DriftCorrection(driftobj? driftobj->GetCorrection(): 0),DriftSave(driftobj? driftobj->GetSaveDrift(): false)
  ,CoefDir(coefdir),CoefDt(coefdt)
  ,FunAlpha(funalpha),FunBeta(funbeta),FunCoefSub(CalcFunctionCoef(true,funalpha,funbeta)),FunCoefDiv(CalcFunctionCoef(false,funalpha,funbeta))
  ,FilesName(filesname),FilesXini(inix),FilesXcount(nx),FilesYini(iniy),FilesYcount(ny)
  ,LoadVelz(loadvelz && coefdir.z!=0),MoveData(movedata),XmlDpz(xmldpz),Smooth(smooth)
  ,WidthHalf(Width/2)
{
  ClassName="JRelaxZoneExternal";
  RzExternalGpu=NULL;
  if(UseGpu)RzExternalGpu=new JRelaxZonesExternalGpu();
  GridVel=NULL;
  Reset();
}
//==============================================================================
// Destructor.
//==============================================================================
JRelaxZoneExternal::~JRelaxZoneExternal(){
  DestructorActive=true;
  Reset();
  delete DriftObj; DriftObj=NULL;
  delete RzExternalGpu; RzExternalGpu=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZoneExternal::Reset(){
  TimeEnd=0;
  Dpz=0;
  delete GridVel; GridVel=NULL;
  if(RzExternalGpu)RzExternalGpu->FreeMemoryGpu();
}

//==============================================================================
/// Returns simplified coefficients for updating velocity function.
//==============================================================================
double JRelaxZoneExternal::CalcFunctionCoef(bool coefsub,float alpha,float beta){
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

////==============================================================================
//// Devuelve nombre base para ficheros.
////==============================================================================
//std::string JRelaxZoneExternal::GetFileNameBase()const{
//  return(Log->GetDirOut()+fun::PrintStr("JRelaxZoneExternal_id%04u",Id));
//}

//==============================================================================
// Configura tiempo maximo de simulacion (movimiento).
//==============================================================================
void JRelaxZoneExternal::ConfigTimeMax(double timemax){
  TimeEnd=(Duration<=0? DBL_MAX: Start+Duration);
  if(TimeEnd>timemax)TimeEnd=timemax;
}

//==============================================================================
// Comprueba configuracion.
//==============================================================================
void JRelaxZoneExternal::CheckConfig()const{
  if(MotionDir.y!=0 || MotionDir.z!=0)Run_Exceptioon("MotionDir is invalid. For now, only values are allowed in x.");
  if(CoefDir.z!=0 && !LoadVelz)Run_Exceptioon("coefdir.z is not zero but velocity in Z is not loaded (usevelz=false).");
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JRelaxZoneExternal::GetConfig(std::vector<std::string> &lines,bool full)const{
  lines.push_back(string("Type of wave: EXTERNAL-")+(FilesYcount>1? "TWOD": "ONED"));
  lines.push_back(fun::PrintStr("Movement direction: (%g,%g,%g)",MotionDir.x,MotionDir.y,MotionDir.z));
  lines.push_back(fun::PrintStr("Center: (%g,%g,%g) (width: %g)",Center.x,Center.y,Center.z,Width));
  lines.push_back(fun::PrintStr("Start time: %g  (end: %g)",Start,TimeEnd));
  lines.push_back(fun::PrintStr("Function coefficients: psi:%g beta:%g (sub:%g div:%g)",FunAlpha,FunBeta,FunCoefSub,FunCoefDiv));
  lines.push_back(fun::PrintStr("CoefDir: (%g,%g,%g)",CoefDir.x,CoefDir.y,CoefDir.z));
  lines.push_back(fun::PrintStr("CoefDt: %g",CoefDt));
  lines.push_back(fun::PrintStr("DriftCorrection: %g (%s)",DriftCorrection,(!DriftCorrection? "disabled": "active")));
  if(DriftCorrection)lines.push_back(fun::PrintStr("Depth: %g",Depth));
  if(DriftCorrection)lines.push_back(fun::PrintStr("SWL: %g",Swl));
  if(DriftCorrection)lines.push_back(fun::PrintStr("InitialRamp: %g",DriftObj->GetInitialRamp()));
  //lines.push_back(fun::PrintStr("SaveDriftData: %s",(DriftSave? "True": "False")));
  lines.push_back(fun::PrintStr("FilesName: %s",FilesName.c_str()));
  lines.push_back(fun::PrintStr("SelectedFilesX: %d (%02d - %02d)",FilesXcount,FilesXini,FilesXini+FilesXcount-1));
  lines.push_back(fun::PrintStr("SelectedFilesY: %d (%02d - %02d)",FilesYcount,FilesYini,FilesYini+FilesYcount-1));
  lines.push_back(fun::PrintStr("UseVelZ: %s",(LoadVelz? "True": "False")));
  lines.push_back(fun::PrintStr("Movement of data: (%g,%g,%g)",MoveData.x,MoveData.y,MoveData.z));
  lines.push_back(fun::PrintStr("Dp for Z points: %g (Dp x %g)",Dpz,XmlDpz));
  lines.push_back(fun::PrintStr("Smooth: %u",Smooth));
}

//==============================================================================
// Prepara movimiento de paddle.
//==============================================================================
void JRelaxZoneExternal::Init(std::string dircase,double timemax,double dp){
  ConfigTimeMax(timemax);
  Dpz=dp*XmlDpz;
  GridVel=new JRelaxZoneGridVel;
  GridVel->LoadDataFiles(dircase+FilesName,FilesXini,FilesXcount,FilesYini,FilesYcount,LoadVelz,TimeEnd,0);
  GridVel->Config(MoveData,Dpz);
  //-Prepares drift correction for external wave generation (SWASH).
  if(DriftCorrection)ConfigDrift();
}


//==============================================================================
// Returns pointer with time and zsurf in the point near to (x,y).
//==============================================================================
tdouble2* JRelaxZoneExternal::GetZsurfExternal(double x,double y,unsigned &nt){
  nt=0;
  const JMLPistonDataXYZ *dcol=GridVel->GetDataColsNear(x,y,GridVel->GetDpx());
  if(dcol==NULL)Run_Exceptioon(fun::PrintStr("No external data near generation center (%f,%f).",Center.x,Center.y));
  //Log->Printf("------> PosXY-> csv:(%f,%f) -> uso:(%f,%f)",dcol->GetPosX(),dcol->GetPosY(),dcol->GetPosX()+MoveData.x,dcol->GetPosY()+MoveData.y);
  const JMLPistonData *datax=dcol->GetDataX();
  if(datax==NULL)Run_Exceptioon("Zsurf data is not available.");
  const unsigned cpt=datax->GetPointsPerTime()-1;
  nt=datax->GetTimesCount();
  //Log->Printf("------> nt:%u  npt:%u  cpt:%u",nt,datax->GetPointsPerTime(),cpt);
  tdouble2* data=new tdouble2[nt];
  for(unsigned ct=0;ct<nt;ct++){
    data[ct]=TDouble2(datax->GetTime(ct),datax->GetPosz(ct,cpt));
    //Log->Printf("------> t[%u]:%f  z:%f",ct,datax->GetTime(ct),datax->GetPosz(ct,cpt));
  }
  return(data);
}

//==============================================================================
// Configures drift using zsurf from external data (SWASH).
//==============================================================================
void JRelaxZoneExternal::ConfigDrift(){
  //-Obtains zsurf data in the center of SourceGeneration.
  unsigned nt=0;
  tdouble2* data=GetZsurfExternal(Center.x,Center.y,nt);
  //-Saves CSV file with Eta from external data (SWASH).
  if(1){
    const string file=AppInfo.GetDirOut()+fun::PrintStr("RelaxZone_id%u_ExternalEta.csv",Id);
    Log->AddFileInfo(file,"Saves CSV file with Eta from external data.");
    jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
    //-Graba cabecera.
    scsv.SetHead();
    scsv << "Time [s];Eta [m]" << jcsv::Endl();
    //-Graba detalle.
    scsv.SetData();
    for(unsigned ct=0;ct<nt;ct++){
      scsv << fun::PrintStr("%f;%E",data[ct].x,data[ct].y) << jcsv::Endl();
    }
    scsv.SaveData(true);
  }
  //-Calcula datos de olas de una serie de elevacion.
  unsigned nwaves=0;
  StWvWavesData* waves=JWaveRegular::CalcWavesData(nt,data,nwaves);
  //-Prepares drift correction for these waves.
  DriftObj->ConfigWavesDrift(nwaves,waves,Start,TimeEnd-Start);
  //-Frees memory of waves.
  delete[] waves; waves=NULL;
}

//==============================================================================
/// Sets velocity of fluid to generate waves.
//==============================================================================
void JRelaxZoneExternal::SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop)
{
  if(timestep>=Start && timestep<=TimeEnd){
    const double timewave=timestep-Start;
    //-Calculates coefficients for drift correction according time.
    if(DriftCorrection)DriftObj->CalcIrregDriftXInit(timewave);
    //-Calcula coeficientes iniciales de overlapping.
    const tdouble3 coeff=TDouble3(CoefDt? dt*CoefDt: 1.)*ToTDouble3(CoefDir);
    //-Calcula velocidades de SWASH en puntos de referencia.
    GridVel->CalcVelTime(timewave,Smooth);
    //-Modifica velocidad de particulas.
    //if(svdata)SaveSetFluidVelDg(pih,coeff,timestep,dt,n,pini,pos,code,velrhop);
    const int inp=int(n);
    #pragma omp parallel for schedule (static) if(inp>OMP_LIMIT_COMPUTEMEDIUM)
    for(int p=0;p<inp;p++){
      const unsigned p1=pini+unsigned(p);
      if(!idp || idp[p1]>=FluidBeginIdp){//-Descarta particulas floating.
        const tdouble3 ps=pos[p1];
        const double px=ps.x-Center.x;
        const double vdis=px/WidthHalf;
        if(vdis>=-1 && vdis<=1){
          //const float f1=((tanh((vdis+FunAlpha)*FunBeta)-tanh((vdis-FunAlpha)*FunBeta)) - (tanh((1+FunAlpha)*FunBeta)-tanh((1-FunAlpha)*FunBeta))) / ((tanh(FunAlpha*FunBeta)-tanh(-FunAlpha*FunBeta)) - (tanh((1+FunAlpha)*FunBeta) - tanh((1-FunAlpha)*FunBeta)));
          const double f1=(( tanh((vdis+FunAlpha)*FunBeta) - tanh((vdis-FunAlpha)*FunBeta) ) - FunCoefSub) / FunCoefDiv;
          const tdouble3 f=TDouble3(f1)*coeff;
          //const tdouble3 f=TDouble3(cos(vdis*PIHALF))*coeff;
          tdouble3 vt=GridVel->CalcVelPoint(ps);
          if(DriftCorrection)vt.x-=DriftObj->CalcIrregDriftXFinal(ps.z-Swl)*DriftCorrection;
          tfloat4 v=velrhop[p1];
          v.x=float(f.x*vt.x+(1.-f.x)*v.x);
          v.z=float(f.z*vt.z+(1.-f.z)*v.z);
          velrhop[p1]=v;
        }
      }
    }
    ////-Saves drift data.  ->driftpdte
    //if(DriftSave){
    //  if(DriftObj->CheckTime(timestep))DriftObj->ComputeDriftOmp(timestep,n,pini,pos,code);
    //  if(svdata)DriftObj->SaveDriftData();
    //}
  }
}

//==============================================================================
/// Sets velocity of fluid to generate waves (for GPU).
//==============================================================================
void JRelaxZoneExternal::SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop)
{
  if(timestep>=Start && timestep<=TimeEnd){
    const double timewave=timestep-Start;
    //-Calculates coefficients for drift correction according time.
    if(DriftCorrection)DriftObj->CalcIrregDriftXInit(timewave);
    //-Calcula coeficientes iniciales de overlapping.
    const float coeffx=float((CoefDt? dt*CoefDt: 1.)*CoefDir.x);
    const float coeffz=float((CoefDt? dt*CoefDt: 1.)*CoefDir.z);
    //-Calcula velocidades de SWASH en puntos de referencia.
    GridVel->CalcVelTime(timewave,Smooth);
    //-Copia velocidades de SWASH en puntos de referencia a la GPU.
    RzExternalGpu->PrepareDataGpu(GridVel->GetNpTot(),LoadVelz,GridVel->GetVelX(),(LoadVelz? GridVel->GetVelZ(): NULL));
    //-Obtains drift correction coefficients.
    double fun=0,ctd=0,ctd2=0,ctd_2=0,ctd2_2=0;
    if(DriftCorrection)DriftObj->GetIrregDriftXCoefs(DriftCorrection,fun,ctd,ctd2,ctd_2,ctd2_2);
    //-Upadates velocity of particles using function(alfa,beta).
    RzExternalGpu->SetFluidVelExternal(n,pini,Center.x,WidthHalf,coeffx,coeffz
      ,FunAlpha,FunBeta,FunCoefSub,FunCoefDiv
      ,GridVel->GetPxmin(),GridVel->GetPymin(),GridVel->GetPzmin()
      ,GridVel->GetDpx(),GridVel->GetDpy(),GridVel->GetDpz()
      ,GridVel->GetNpx()-1,GridVel->GetNpy()-1,GridVel->GetNpz()-1
      ,FluidBeginIdp
      ,posxy,posz,idp,velrhop
      ,DriftCorrection>0,fun,ctd,ctd2,ctd_2,ctd2_2,Swl-Depth);
    ////-Saves drift data.  ->driftpdte
    //if(DriftSave){
    //  if(DriftObj->CheckTime(timestep))DriftObj->ComputeDriftGpu(timestep,n,pini,posxy,code);
    //  if(svdata)DriftObj->SaveDriftData();
    //}
  }
}



