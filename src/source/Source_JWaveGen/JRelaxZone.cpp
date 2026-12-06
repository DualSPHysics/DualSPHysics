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

#include "JRelaxZone.h"
#include "JRelaxZoneDrift.h"
#include "JRelaxZonesGpu.h"
#include "OmpDefs.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "JXml.h"
#include "Functions.h"
#include "FunctionsMath.h"
#include "JTimer.h"
#include "JTimeControl.h"
#include "JWaveRegular.h"
#include "JWaveSpectrum.h"
#include "JSaveCsv2.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <iostream>
#include <fstream>
#include <algorithm>


using namespace std;

//##############################################################################
//# JRelaxZone
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JRelaxZone::JRelaxZone(bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp
  ,TpWaves wavetype,bool wave2ndorder
  ,double gravity,double depth,double swl,double ramp,double start,double duration
  ,tdouble3 center,float width,tdouble3 motiondir
  ,JRelaxZoneDrift *driftobj
  ,tfloat3 coefdir,float coefdt
  ,float funalpha,float funbeta
  ,StWvSaveMotion svmotion)
  :UseGpu(usegpu),Log(log),Id(id),FluidBeginIdp(fluidbeginidp),WaveType(wavetype)
  ,Wave2ndOrder(wave2ndorder),Gravity(gravity),Depth(depth),Swl(swl)
  ,InitialRamp(ramp),Start(start),Duration(duration)
  ,Center(center),Width(width),MotionDir(motiondir)
  ,DriftObj(driftobj),DriftCorrection(driftobj? driftobj->GetCorrection(): 0),DriftSave(driftobj? driftobj->GetSaveDrift(): false)
  ,CoefDir(coefdir),CoefDt(coefdt)
  ,FunAlpha(funalpha),FunBeta(funbeta),FunCoefSub(CalcFunctionCoef(true,funalpha,funbeta)),FunCoefDiv(CalcFunctionCoef(false,funalpha,funbeta))
  ,SvMotion(svmotion),WidthHalf(Width/2)
{
  //Log->Print("JRelaxZone()");
  ClassName="JRelaxZone";
  DgNum=NULL; DgPos=NULL; DgVelSph=NULL; DgVelWave=NULL; DgVelFinal=NULL; DgVelPrc=NULL;
  Reset();
}
//==============================================================================
// Destructor.
//==============================================================================
JRelaxZone::~JRelaxZone(){
  DestructorActive=true;
  //Log->Print("~JRelaxZone()");
  delete DriftObj; DriftObj=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZone::Reset(){
  //Log->Print("JRelaxZone()::Reset()");
  TimeEnd=0;
  NumSetFluidVelDg=0;
  FreeMemoryDg();
}

//==============================================================================
/// Frees memory for debug VTK files (debug).
//==============================================================================
void JRelaxZone::FreeMemoryDg(){
  SizeDg=0;
  delete[] DgNum;      DgNum=NULL;
  delete[] DgPos;      DgPos=NULL;
  delete[] DgVelSph;   DgVelSph=NULL;
  delete[] DgVelWave;  DgVelWave=NULL;
  delete[] DgVelFinal; DgVelFinal=NULL;
  delete[] DgVelPrc;   DgVelPrc=NULL;
}

//==============================================================================
/// Allocates memory for debug VTK files (debug).
//==============================================================================
void JRelaxZone::AllocMemoryDg(unsigned size){
  if(size>SizeDg){
    FreeMemoryDg();
    SizeDg=size;
    try{
      DgNum     =new unsigned[SizeDg];
      DgPos     =new tfloat3[SizeDg];
      DgVelSph  =new tfloat3[SizeDg];
      DgVelWave =new tfloat3[SizeDg];
      DgVelFinal=new tfloat3[SizeDg];
      DgVelPrc  =new tfloat3[SizeDg];
    }
    catch(const std::bad_alloc){
      Run_Exceptioon("Could not allocate the requested memory.");
    }
  }
}

//==============================================================================
// Devuelve nombre base para ficheros.
//==============================================================================
std::string JRelaxZone::GetFileNameBase()const{
  return(AppInfo.GetDirOut()+fun::PrintStr("RelaxZone_id%u",Id));
}

//==============================================================================
// Configura tiempo maximo de simulacion (movimiento).
//==============================================================================
void JRelaxZone::ConfigTimeMax(double timemax){
  TimeEnd=(Duration<=0? DBL_MAX: Start+Duration);
  if(TimeEnd>timemax)TimeEnd=timemax;
}

//==============================================================================
// Comprueba configuracion.
//==============================================================================
void JRelaxZone::CheckConfig()const{
  if(MotionDir.y!=0 || MotionDir.z!=0)Run_Exceptioon("MotionDir is invalid. For now, only values are allowed in x.");
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JRelaxZone::GetConfig(std::vector<std::string> &lines,bool full)const{
  lines.push_back(string("Type of wave: ")+GetWaveTypeName(WaveType));
  lines.push_back(fun::PrintStr("Movement direction: (%g:%g:%g)",MotionDir.x,MotionDir.y,MotionDir.z));
  lines.push_back(fun::PrintStr("Center: (%g:%g:%g) (width: %g)",Center.x,Center.y,Center.z,Width));
  lines.push_back(fun::PrintStr("Start time: %g  (end: %g)",Start,TimeEnd));
  lines.push_back(fun::PrintStr("Gravity: %g [m/s^2]",Gravity));
  lines.push_back(fun::PrintStr("Depth: %g",Depth));
  lines.push_back(fun::PrintStr("Function coefficients: psi:%g beta:%g (sub:%g div:%g)",FunAlpha,FunBeta,FunCoefSub,FunCoefDiv));
  lines.push_back(fun::PrintStr("CoefDir: (%g:%g:%g)",CoefDir.x,CoefDir.y,CoefDir.z));
  lines.push_back(fun::PrintStr("CoefDt: %g",CoefDt));
  lines.push_back(fun::PrintStr("DriftCorrection: %g (%s)",DriftCorrection,(!DriftCorrection? "disabled": "active")));
  //lines.push_back(fun::PrintStr("SaveDriftData: %s",(DriftSave? "True": "False")));
}

//==============================================================================
/// Returns simplified coefficients for updating velocity function.
//==============================================================================
double JRelaxZone::CalcFunctionCoef(bool coefsub,float alpha,float beta){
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


//##############################################################################
//# JRelaxZoneRegular
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JRelaxZoneRegular::JRelaxZoneRegular(bool usegpu,JLog2 *log,word id,unsigned fluidbeginidp,TpWaves wavetype,bool wave2ndorder
  ,double gravity,double depth,double swl,double ramp,double start,double duration
  ,tdouble3 center,float width,tdouble3 motiondir
  ,JRelaxZoneDrift *driftobj
  ,tfloat3 coefdir,float coefdt
  ,float funalpha,float funbeta
  ,double waveheight,double waveperiod,double initialphase
  ,StWvSaveMotion svmotion)
  :JRelaxZone(usegpu,log,id,fluidbeginidp,wavetype,wave2ndorder,gravity,depth,swl
  ,ramp,start,duration,center,width,motiondir,driftobj,coefdir,coefdt,funalpha,funbeta,svmotion)
  ,WaveHeight(waveheight),WavePeriod(waveperiod),InitialPhase(initialphase)
{
  //Log->Print("JRelaxZoneRegular()");
  ClassName="JRelaxZoneRegular";
  RzRegGpu=NULL;
  if(UseGpu)RzRegGpu=new JRelaxZoneRegularGpu();
  WaveRegular=new JWaveRegular(Gravity,Depth,WaveHeight,WavePeriod,InitialPhase);
  Reset();
}

//==============================================================================
// Destructor.
//==============================================================================
JRelaxZoneRegular::~JRelaxZoneRegular(){
  DestructorActive=true;
  Reset();
  delete WaveRegular; WaveRegular=NULL;
  delete RzRegGpu; RzRegGpu=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZoneRegular::Reset(){
  //Log->Print("JRelaxZoneRegular::Reset()");
  JRelaxZone::Reset();
  Static=false;
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JRelaxZoneRegular::GetConfig(std::vector<std::string> &lines,bool full)const{
  JRelaxZone::GetConfig(lines,full);
  lines.push_back(fun::PrintStr("InitialPhase: %g times PI",InitialPhase/PI));
  lines.push_back(fun::PrintStr("InitialRamp: %g periods",InitialRamp/WavePeriod));
  lines.push_back(fun::PrintStr("WaveOrder: %s",(Wave2ndOrder? "2nd": "1st")));
  lines.push_back(fun::PrintStr("WaveHeight: %g [m]",WaveHeight));
  lines.push_back(fun::PrintStr("WavePeriod: %g [m]",WavePeriod));
  if(!Static){
    lines.push_back(fun::PrintStr("WaveLength: %g",WaveRegular->GetWaveLength()));
    JWaveRegular::RelativeDepth(Depth,WaveRegular->GetWaveLength(),lines);
    //-Criterios para Warnings...
    JWaveRegular::WarningCriteria(Depth,WaveHeight,WaveRegular->GetWaveLength(),lines);
    if(InitialPhase!=0 && !InitialRamp)lines.push_back("*** Attention: The use of InitialRamp is recommended when InitialPahse is not zero.");
  }
}

//==============================================================================
// Prepara movimiento de paddle.
//==============================================================================
void JRelaxZoneRegular::InitBasic(double timemax){
  ConfigTimeMax(timemax);
  Static=(!WaveHeight || !WavePeriod);
  if(Static)Run_Exceptioon("WaveHeight or WavePeriod is invalid.");
  if(SvMotion.ttime)SaveMotion(SvMotion);
  //DgSaveVtk();
}

//==============================================================================
// Calcula elevacion del fluido en el intante y posicion indicada.
//==============================================================================
double JRelaxZoneRegular::CalcElevation(double time,double x,bool order2)const{
  double ele=0;
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    ele=WaveRegular->CalcElevation(time,InitialRamp,x,order2);
  }
  return(ele);
}

//==============================================================================
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//==============================================================================
tdouble3 JRelaxZoneRegular::CalcVelocity(double time,double initialramp,double x,double z,bool order2)const{
  tdouble3 vel=TDouble3(0);
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    vel=WaveRegular->CalcVelocity(time,initialramp,x,z,order2);
  }
  return(vel);
}

//==============================================================================
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//==============================================================================
double JRelaxZoneRegular::CalcDriftX(double z)const{
  return(WaveRegular->CalcDriftX(z));
}

//==============================================================================
// Graba fichero csv con motion.
//==============================================================================
void JRelaxZoneRegular::SaveMotion(StWvSaveMotion sv){
  const bool o2=true;
  string file=GetFileNameBase()+".csv";
  Log->Print(fun::TextWithShortFileName("***Saving regular waves in ","",file,78));
  Log->AddFileInfo(file,"Saves elevation and fluid velocity for regular waves.");
  jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
  //-Graba cabecera.
  scsv.SetHead();
  //-Graba informacion general.
  std::vector<std::string> lines;
  GetConfig(lines);
  for(unsigned i=0;i<unsigned(lines.size());i++)scsv << lines[i] << jcsv::Endl();
  const bool svvel=(sv.zpos!=DBL_MAX);
  if(svvel)scsv << fun::PrintStr("SaveMotion: [time:%g [s]  dt:%g [s]  xpos:%g [m]  zpos:%g [m]]",sv.ttime,sv.dt,sv.xpos,sv.zpos) << jcsv::Endl();
  else     scsv << fun::PrintStr("SaveMotion: [time:%g [s]  dt:%g [s]  xpos:%g [m]]",sv.ttime,sv.dt,sv.xpos) << jcsv::Endl();
  scsv << jcsv::Endl(); 
  //-Graba movimiento.
  const double xpos=sv.xpos;
  const double zpos=sv.zpos;
  const double dt=sv.dt;
  const unsigned nt=unsigned((sv.ttime+dt*0.01)/dt);
  //-Graba cabecera de datos.
  scsv << "Time [s];Elevation_o1 [m]";
  if(o2)scsv << "Elevation_o2 [m]";
  if(svvel)scsv << "Velx_o1 [m/s];Velz_o1 [m/s]";
  if(svvel && o2)scsv << "Velx_o2 [m/s];Velz_o2 [m/s]";
  scsv << jcsv::Endl(); 
  //-Graba detalle.
  scsv.SetData();
  if(Start!=0){
    if(svvel)scsv << (o2? "0;0;0;0;0;0;0": "0;0;0;0") << jcsv::Endl(); 
    else     scsv << (o2? "0;0;0": "0;0") << jcsv::Endl(); 
  }
  JTimeControl tc(5,60);
  for(unsigned ct=0;ct<=nt;ct++){
    double t=Start+dt*ct;
    double ele1=CalcElevation(t,xpos,false);
    double ele2=(o2? CalcElevation(t,xpos,true): 0);
    tdouble3 vel1=TDouble3(0),vel2=TDouble3(0);
    if(svvel){
      vel1=CalcVelocity(t,InitialRamp,xpos,zpos,false);
      if(o2)vel2=CalcVelocity(t,InitialRamp,xpos,zpos,true);
    }
    if(o2){
      if(svvel)scsv << fun::PrintStr("%f;%f;%f;%f;%f;%f;%f",t,ele1,ele2,vel1.x,vel1.z,vel2.x,vel2.z) << jcsv::Endl();
      else scsv << fun::PrintStr("%f;%f;%f",t,ele1,ele2) << jcsv::Endl();
    }else{
      if(svvel)scsv << fun::PrintStr("%f;%f;%f;%f",t,ele1,vel1.x,vel1.z) << jcsv::Endl();
      else scsv << fun::PrintStr("%f;%f",t,ele1) << jcsv::Endl();
    }
    if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish(double(ct)/double(nt+1)));
  }
  //-Graba y cierra fichero.
  scsv.SaveData(true);
}

////==============================================================================
//// Genera ficheros VTK para debug.
////==============================================================================
//void JRelaxZoneRegular::DgSaveVtk()const{
//  //-Ajusta limites del dominio.
//  const double dp=0.01; //0.002;
//  const double dxh=WidthHalf*1.1;
//  const unsigned nxh=unsigned(ceil(dxh/dp))+1;
//  const unsigned nx=nxh+nxh+1;
//  const double xmin=Center.x-dp*nxh;
//  const double zmin=Swl-Depth;
//  const unsigned nz=unsigned(ceil((Depth+WaveHeight/2)/dp))+1;
//  //-Reserva memoria.
//  const unsigned np=nx*nz;
//  tfloat3 *pos =new tfloat3[np];
//  tfloat3 *vel =new tfloat3[np];
//  float   *fdis=new float[np];
//  float   *ffun=new float[np];
//  //-Asigna posiciones.
//  for(unsigned cz=0;cz<nz;cz++)for(unsigned cx=0;cx<nx;cx++){
//    unsigned p=cz*nx+cx;
//    pos[p]=ToTFloat3(TDouble3(xmin+dp*cx,0,zmin+dp*cz));
//    vel[p]=TFloat3(0);
//  }
//  //-Asigna factor.
//  const double pih=PI/2;
//  for(unsigned p=0;p<np;p++){
//    tdouble3 ps=ToTDouble3(pos[p]);
//    const double vdis=(ps.x-Center.x)/WidthHalf;
//    if(vdis>=-1 && vdis<=1){
//      fdis[p]=(float)vdis;
//      ffun[p]=(float)cos(vdis*pih);
//    }
//    else{
//      fdis[p]=0;
//      ffun[p]=1;
//    }
//  }
//
//  //-Generates VTK file initial.
//  JFormatFiles2::StScalarData fields[10];
//  unsigned nfields=0;
//  if(fdis){  fields[nfields]=JFormatFiles2::DefineField("fdis",JFormatFiles2::Float32,1,fdis);  nfields++;  }
//  if(ffun){  fields[nfields]=JFormatFiles2::DefineField("ffun",JFormatFiles2::Float32,1,ffun);  nfields++;  }
//  if(vel){   fields[nfields]=JFormatFiles2::DefineField("vel" ,JFormatFiles2::Float32,3,vel);   nfields++;  }
//  JFormatFiles2::SaveVtk(Log->GetDirOut()+"AWF_Factor.vtk",np,pos,nfields-1,fields);
//
//  //-Inicia simulacion de tiempo.
//  const double tini=0;
//  const double dt=0.01;
//  const double tfin=WavePeriod*2;
//  for(unsigned ct=0;dt*ct<tfin;ct++){
//    const double t=dt*ct;
//    for(unsigned p=0;p<np;p++){
//      tdouble3 ps=ToTDouble3(pos[p]);
//      tdouble3 v=CalcVelocity(t,ps.x-Center.x,ps.z-Swl,Wave2ndOrder);
//      vel[p]=ToTFloat3(v);
//    }
//    JFormatFiles2::SaveVtk(Log->GetDirOut()+fun::FileNameSec("AWF_Vel.vtk",ct),np,pos,1,fields+2);
//  }
//  //-Libera memoria.
//  delete[] pos;  pos=NULL;
//  delete[] vel;  vel=NULL;
//  delete[] fdis; fdis=NULL;
//  delete[] ffun; ffun=NULL;
//  //Run_Exceptioon("Stop...");
//}

////==============================================================================
///// Sets velocity of fluid to generate waves.
////==============================================================================
//void JRelaxZoneRegular::SaveSetFluidVelDg(double pih,tdouble3 coeff,double timestep,double dt,unsigned n,unsigned pini,const tdouble3 *pos,const typecode *code,const tfloat4 *velrhop){
//  //-Reserva memoria si fuese necesario.
//  AllocMemoryDg(n);
//  //-Selecciona particulas afectadas.
//  unsigned np=0;
//  for(unsigned p=0;p<n;p++){
//    const unsigned p1=pini+unsigned(p);
//    bool ok=true;
//    if(code){//-Descarta particulas floating o periodicas.
//      const typecode cod=code[p1];
//      ok=(CODE_IsNormal(cod) && CODE_IsFluid(cod));
//    }
//    if(ok){
//      const double px=pos[p1].x-Center.x;
//      const double vdis=px/WidthHalf;
//      if(vdis>=-1 && vdis<=1){
//        DgNum[np]=p1; 
//        np++;
//      }
//    }
//  }
//
//  //-Procesa particulas seleccionadas.
//  const int inp=int(np);
//  //#pragma omp parallel for schedule (static) if(inp>OMP_LIMIT_COMPUTEMEDIUM)
//  for(int p=0;p<inp;p++){
//    const unsigned p1=DgNum[p];
//    //Log->Printf("AAA_010 p:%u p1:%u",p,p1);
//    const tdouble3 ps=pos[p1];
//    const double px=ps.x-Center.x;
//    const double vdis=px/WidthHalf;
//    if(vdis>=-1 && vdis<=1){
//      const tdouble3 f=TDouble3(cos(vdis*pih))*coeff;
//      const tdouble3 vt=CalcVelocity(timestep,InitialRamp,px,ps.z-Swl,Wave2ndOrder);
//      tfloat4 v=velrhop[p1];
//      DgPos[p]=ToTFloat3(ps);
//      DgVelSph[p]=TFloat3(v.x,v.y,v.z);
//      DgVelWave[p]=ToTFloat3(vt);
//      v.x=float(f.x*vt.x+(1.-f.x)*v.x);
//      v.z=float(f.z*vt.z+(1.-f.z)*v.z);
//      DgVelFinal[p]=TFloat3(v.x,v.y,v.z);
//      DgVelPrc[p]=ToTFloat3(TDouble3((vt.x-v.x),0,(vt.z-v.z)));
//    }
//  }
//  //-Generates VTK file initial.
//  std::vector<JFormatFiles2::StScalarData> fields;
//  if(DgVelSph)  fields.push_back(JFormatFiles2::DefineField("vsph"  ,JFormatFiles2::Float32,3,DgVelSph));
//  if(DgVelWave) fields.push_back(JFormatFiles2::DefineField("vwave" ,JFormatFiles2::Float32,3,DgVelWave));
//  if(DgVelFinal)fields.push_back(JFormatFiles2::DefineField("vfinal",JFormatFiles2::Float32,3,DgVelFinal));
//  if(DgVelPrc)  fields.push_back(JFormatFiles2::DefineField("vdif"  ,JFormatFiles2::Float32,3,DgVelPrc));
//  JFormatFiles2::SaveVtk(AppInfo.GetDirOut()+fun::FileNameSec("DgPartVel.vtk",NumSetFluidVelDg),np,DgPos,fields);
//  NumSetFluidVelDg++;
//}

//==============================================================================
/// Sets velocity of fluid to generate waves.
//==============================================================================
void JRelaxZoneRegular::SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop)
{
  if(timestep>=Start && timestep<=TimeEnd){
    const double timewave=timestep-Start;
    //-Calcula coeficientes iniciales de overlapping.
    const tdouble3 coeff=TDouble3(CoefDt? dt*CoefDt: 1.)*ToTDouble3(CoefDir);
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
          tdouble3 vt=CalcVelocity(timestep,0,px,ps.z-Swl,Wave2ndOrder);
          if(DriftCorrection)vt.x-=WaveRegular->CalcDriftX(ps.z-Swl)*DriftCorrection;
          //-Applies the initial ramp to theoretical velocity.
          if(timewave<InitialRamp){
            const double framp=JWaveRegular::CalcFunRamp(timewave,InitialRamp);
            vt.x*=framp;
            vt.z*=framp;
          }
          //-Upadates velocity of particles using function(alfa,beta).
          tfloat4 v=velrhop[p1];
          v.x=float(f.x*vt.x+(1.-f.x)*v.x);
          v.z=float(f.z*vt.z+(1.-f.z)*v.z);
          velrhop[p1]=v;
        }
      }
    }
    ////-Saves drift data. ->driftpdte
    //if(DriftSave){
    //  if(DriftObj->CheckTime(timestep))DriftObj->ComputeDriftOmp(timestep,n,pini,pos,code);
    //  if(svdata)DriftObj->SaveDriftData();
    //}
  }
}

//==============================================================================
/// Sets velocity of fluid to generate waves (for GPU).
//==============================================================================
void JRelaxZoneRegular::SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop)
{
  if(timestep>=Start && timestep<=TimeEnd){
    const double timewave=timestep-Start;
    //-Calcula coeficientes iniciales de overlapping.
    const float coeffx=float((CoefDt? dt*CoefDt: 1.)*CoefDir.x);
    const float coeffz=float((CoefDt? dt*CoefDt: 1.)*CoefDir.z);
    const double wavelength=WaveRegular->GetWaveLength();
    //-Calcula coeficientes para generacion regular.
    const double kl=TWOPI/wavelength;  //-Wave number.
    const double sinhkld=sinh(kl*Depth);
    const double wpf=WaveHeight*PI/WavePeriod;
    const double cta=(TWOPI/WavePeriod)*timewave+InitialPhase;
    //-For 2n order.
    const double ce=Gravity*WavePeriod/TWOPI*tanh(kl*Depth); //-1st and 2nd order wave celerity.
    const double ct2=3./4.*(PI*WaveHeight/wavelength)*(PI*WaveHeight/wavelength)*ce;
    const double sinhkld4=(sinhkld*sinhkld*sinhkld*sinhkld);
    //-For SubDrift option.
    const double a=PI*WaveHeight/wavelength;
    const double si=sinh(2.*PI*Depth/wavelength);
    const double ctd=((a*a)*(wavelength/(WavePeriod*2.))/(si*si))*DriftCorrection;
    const double ctd2=4.*PI/wavelength;
    //driftx=ctd*cosh(ctd2*(Depth+z));

    //-Computes the initial ramp for theoretical velocity.
    double framp=1.;
    if(timewave<InitialRamp)framp=JWaveRegular::CalcFunRamp(timewave,InitialRamp);
    //-Upadates velocity of particles using function(alfa,beta).
    RzRegGpu->SetFluidVel(n,pini,Wave2ndOrder,DriftCorrection>0
      ,Center.x,WidthHalf,coeffx,coeffz
      ,FunAlpha,FunBeta,FunCoefSub,FunCoefDiv
      ,timewave,Swl,kl,sinhkld,wpf,cta,Depth,framp
      ,ct2,sinhkld4
      ,ctd,ctd2,FluidBeginIdp
      ,posxy,posz,idp,velrhop);
    ////-Saves drift data.  ->driftpdte
    //if(DriftSave){
    //  if(DriftObj->CheckTime(timestep))DriftObj->ComputeDriftGpu(timestep,n,pini,posxy,code);
    //  if(svdata)DriftObj->SaveDriftData();
    //}
  }
}


//##############################################################################
//# JRelaxZoneSpectrum
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JRelaxZoneSpectrum::JRelaxZoneSpectrum(bool useomp,bool usegpu,JLog2 *log,word id
  ,unsigned fluidbeginidp,TpWaves wavetype,bool wave2ndorder
  ,double gravity,double depth,double swl,double ramp,double start,double duration
  ,tdouble3 center,float width,tdouble3 motiondir
  ,JRelaxZoneDrift *driftobj
  ,tfloat3 coefdir,float coefdt
  ,float funalpha,float funbeta
  ,bool jonswap,double peakcoef,TpDiscret discret,double waveheights,double waveperiodp
  ,unsigned wavescount,unsigned randomseed,double serieini
  ,StWvSaveMotion svmotion,StWvSaveSerie svserie,StWvSaveSerieWaves svseriewaves,double calcserielength)
  :JRelaxZone(usegpu,log,id,fluidbeginidp,wavetype,wave2ndorder,gravity,depth,swl
  ,ramp,start,duration,center,width,motiondir,driftobj,coefdir,coefdt,funalpha,funbeta,svmotion)
  ,UseOmp(useomp),Jonswap(jonswap),Discret(discret),WaveHeights(waveheights),WavePeriodp(waveperiodp)
  ,PeakCoef(peakcoef),WavesCount(wavescount),RandomSeed(randomseed),SerieIni(serieini),SvSerie(svserie)
  ,SvSerieWaves(svseriewaves),CalcSerieLength(calcserielength)
{
  ClassName="JRelaxZoneSpectrum";
  RzIrregGpu=NULL;
  if(UseGpu)RzIrregGpu=new JRelaxZoneSpectrumGpu();
  Spectrum=new JWaveSpectrum(UseOmp,UseGpu,log,GetFileNameBase(),true,jonswap,discret,wave2ndorder,waveheights,waveperiodp,0,peakcoef,Gravity,depth,0);
  Reset();
}

//==============================================================================
// Destructor.
//==============================================================================
JRelaxZoneSpectrum::~JRelaxZoneSpectrum(){
  DestructorActive=true;
  Reset();
  delete Spectrum; Spectrum=NULL;
  delete RzIrregGpu; RzIrregGpu=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZoneSpectrum::Reset(){
  JRelaxZone::Reset();
  SerieLength=0; SerieLengthWaves=0;
  if(RzIrregGpu)RzIrregGpu->FreeMemoryGpu();
}

//==============================================================================
// Copia datos basicos de olas a la GPU.
//==============================================================================
void JRelaxZoneSpectrum::PrepareWaveDataGpu(){
  if(RzIrregGpu){
    double* kl=new double[WavesCount];
    const double* wl=Spectrum->GetWaveLength();
    for(unsigned c=0;c<WavesCount;c++)kl[c]=TWOPI/wl[c];
    RzIrregGpu->PrepareWaveDataGpu(WavesCount,kl,Spectrum->GetWaveAmp()
      ,Spectrum->GetWaveFang(),Spectrum->GetWavePhase());
    delete[] kl; kl=NULL;
  }
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JRelaxZoneSpectrum::GetConfig(std::vector<std::string> &lines,bool full)const{
  JRelaxZone::GetConfig(lines,full);
  string txmode=(UseOmp? "OpenMP": "Single core");
  if(UseGpu)txmode=txmode+" & GPU";
  lines.push_back(fun::PrintStr("Execution mode: %s",txmode.c_str()));
  lines.push_back(fun::PrintStr("InitialRamp: %g [s]",InitialRamp));
  lines.push_back(fun::PrintStr("Spectrum: %s",(Jonswap? "JONSWAP": "Pierson-Moskowitz")));
  lines.push_back(fun::PrintStr("Discretization: %s",GetNameDiscretization(Discret)));
  lines.push_back(fun::PrintStr("Number of basic waves: %u",WavesCount));
  lines.push_back(fun::PrintStr("Wave order generation: %s",(Wave2ndOrder? "2nd": "1st")));
  lines.push_back(fun::PrintStr("WaveHeight-significant: %g [m]",WaveHeights));
  lines.push_back(fun::PrintStr("WavePeriod-peak: %g [s]",WavePeriodp));
  if(Jonswap)lines.push_back(fun::PrintStr("Peak coefficient: %g",PeakCoef));
  else       lines.push_back(fun::PrintStr("Peak coefficient: NONE"));
  lines.push_back(fun::PrintStr("Random seed: %u",RandomSeed));
  lines.push_back(fun::PrintStr("Serie initial time: %g [s]",SerieIni));
  if(!SerieLength)lines.push_back("Minimum Serie length: ?");
  else{
    if(SerieLength==CalcSerieLength)lines.push_back(fun::PrintStr("Serie length: %g seconds  %u waves (minimum)",SerieLength,SerieLengthWaves));
    else lines.push_back(fun::PrintStr("Serie length: %g seconds  %u waves",SerieLength,SerieLengthWaves));
  }
  //-Criterios para Warnings...
  const double wavelength=JWaveRegular::CalcWaveLength(Gravity,Depth,WavePeriodp);
  JWaveRegular::WarningCriteria(Depth,WaveHeights,wavelength,lines);
}

//==============================================================================
// Prepara generacion.
//==============================================================================
void JRelaxZoneSpectrum::InitBasic(double timemax){
  if(Wave2ndOrder)Run_Exceptioon("2nd order wave is not available for irregular waves.");
  //-La clase JWaveSpectrum ya calcula la velocidad en x para piston irregular de 2nd orden,
  //pero esto solo se calcula en CPU, no en GPU. Y este calculo se tendria que hacer por particula.
  ConfigTimeMax(timemax);
  //-Prepara espectro.
  Spectrum->CreateWaves(WavesCount,RandomSeed);
  //-Prepares drift correction for irregular waves.
  if(DriftCorrection){
    Log->Print("***Calculating wave data for irregular drift correction...");
    const double duration=TimeEnd-Start;
    const double seriefin=SerieIni+duration+2.*Spectrum->GetWavePeriodp();
    unsigned nwaves=0;
    StWvWavesData* waves=Spectrum->CalcWavesData(SerieIni,seriefin,0,Wave2ndOrder,nwaves);
    for(unsigned c=0;c<nwaves;c++)waves[c].timeini-=SerieIni;
    DriftObj->ConfigWavesDrift(nwaves,waves,Start,duration);
    //-Frees memory of waves.
    delete[] waves; waves=NULL;
  }
  //-Calcula la longitud de la serie hasta un maximo de CalcSerieLength segundos.
  if(CalcSerieLength){
    Log->Print("***Computing series length...");
    SerieLength=0; SerieLengthWaves=0;
    Spectrum->CalcSerieLengthFast(CalcSerieLength,WaveHeights*0.001,SerieLength,SerieLengthWaves);
  }
  //-Graba ficheros del espectro.
  Spectrum->SaveCsvEnergy(GetFileNameBase()+"_Energy.csv");
  if(SvSerie.tmin<SvSerie.tmax)Spectrum->SaveCsvSerie(GetFileNameBase()+"_Serie.csv",false,SvSerie);
  if(SvSerieWaves.tmin<SvSerieWaves.tmax)Spectrum->SaveCsvSerieWaves(GetFileNameBase()+"_SerieWaves_o1.csv",SvSerieWaves,false);
  if(SvSerieWaves.tmin<SvSerieWaves.tmax)Spectrum->SaveCsvSerieWaves(GetFileNameBase()+"_SerieWaves_o2.csv",SvSerieWaves,true);
  if(SvMotion.ttime)SaveMotion(SvMotion);
}

//==============================================================================
// Graba fichero csv con motion.
//==============================================================================
void JRelaxZoneSpectrum::SaveMotion(StWvSaveMotion sv){
  const bool o2=true;
  string file=GetFileNameBase()+".csv";
  Log->Print(fun::TextWithShortFileName("***Saving irregular waves in ","",file,78));
  Log->AddFileInfo(file,"Saves motion paddle, elevation and fluid velocity for irregular waves.");
  jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
  //-Graba cabecera.
  scsv.SetHead();
  //-Graba informacion general.
  std::vector<std::string> lines;
  GetConfig(lines);
  for(unsigned i=0;i<unsigned(lines.size());i++)scsv << lines[i] << jcsv::Endl();
  const bool svvel=(sv.zpos!=DBL_MAX);
  if(svvel)scsv << fun::PrintStr("SaveMotion: [time:%g [s]  dt:%g [s]  xpos:%g [m]  zpos:%g [m]]",sv.ttime,sv.dt,sv.xpos,sv.zpos) << jcsv::Endl();
  else     scsv << fun::PrintStr("SaveMotion: [time:%g [s]  dt:%g [s]  xpos:%g [m]]",sv.ttime,sv.dt,sv.xpos) << jcsv::Endl();
  scsv << jcsv::Endl();
  //-Graba movimiento.
  const double xpos=sv.xpos;
  const double zpos=sv.zpos;
  const double dt=sv.dt;
  const unsigned nt=unsigned((sv.ttime+dt*0.01)/dt);
  //-Graba cabecera de datos.
  scsv << "Time [s];PistonPos [m];Elevation_o1 [m]";
  if(o2)scsv << "Elevation_o2 [m]";
  if(svvel)scsv << "Velx_o1 [m/s];Velz_o1 [m/s]";
  if(svvel && o2)scsv << "Velx_o2 [m/s];Velz_o2 [m/s]";
  scsv << jcsv::Endl(); 
  //-Graba detalle.
  scsv.SetData();
  if(Start!=0){
    if(svvel)scsv << (o2? "0;0;0;0;0;0;0;0": "0;0;0;0;0") << jcsv::Endl(); 
    else     scsv << (o2? "0;0;0;0": "0;0;0") << jcsv::Endl(); 
  }
  JTimeControl tc(5,60);
  for(unsigned ct=0;ct<=nt;ct++){
    double t=Start+dt*ct;
    double pos=CalcPosition(t,Wave2ndOrder);
    double ele1=CalcElevation(t,xpos,false);
    double ele2=(o2? CalcElevation(t,xpos,true): 0);
    tdouble3 vel1=TDouble3(0),vel2=TDouble3(0);
    if(svvel){
      vel1=CalcVelocity(t,InitialRamp,xpos,zpos,false);
      if(o2)vel2=CalcVelocity(t,InitialRamp,xpos,zpos,true);
    }
    if(o2){
      if(svvel)scsv << fun::PrintStr("%f;%f;%f;%f;%f;%f;%f;%f",t,pos,ele1,ele2,vel1.x,vel1.z,vel2.x,vel2.z) << jcsv::Endl();
      else scsv << fun::PrintStr("%f;%f;%f;%f",t,pos,ele1,ele2) << jcsv::Endl();
    }
    else{
      if(svvel)scsv << fun::PrintStr("%f;%f;%f;%f;%f",t,pos,ele1,vel1.x,vel1.z) << jcsv::Endl();
      else scsv << fun::PrintStr("%f;%f;%f",t,pos,ele1) << jcsv::Endl();
    }
    if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish(double(ct)/double(nt+1)));
  }
  //-Graba y cierra fichero.
  scsv.SaveData(true);
}

//==============================================================================
// Calcula posicion de paddle en el intante indicado.
//==============================================================================
double JRelaxZoneSpectrum::CalcPosition(double time,bool order2)const{
  double pos=0;
  if(time>=Start){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    pos=Spectrum->CalcPosition(SerieIni+time,order2);
    //-Aplica rampa inicial.
    if(time<InitialRamp)pos*=JWaveRegular::CalcFunRamp(time,InitialRamp);
  }
  return(pos);
}

//==============================================================================
// Calcula elevacion del fluido en el intante y posicion indicada.
//==============================================================================
double JRelaxZoneSpectrum::CalcElevation(double time,double x,bool order2)const{
  double ele=0;
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    ele=Spectrum->CalcElevation(SerieIni+time,x,order2);
    //-Aplica rampa inicial.
    if(time<InitialRamp)ele*=JWaveRegular::CalcFunRamp(time,InitialRamp);
  }
  return(ele);
}

//==============================================================================
// Calcula velocidad del fluido en el intante y posicion indicada.
//==============================================================================
tdouble3 JRelaxZoneSpectrum::CalcVelocity(double time,double initialramp,double x,double z,bool order2)const{
  tdouble3 vel=TDouble3(0);
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    vel=Spectrum->CalcVelocity(SerieIni+time,x,z,order2);
    //-Applies the initial ramp to theoretical velocity.
    if(time<initialramp){
      const double framp=JWaveRegular::CalcFunRamp(time,initialramp);
      vel.x*=framp;
      vel.z*=framp;
    }
  }
  return(vel);
}

//==============================================================================
/// Sets velocity of fluid to generate waves.
//==============================================================================
void JRelaxZoneSpectrum::SetFluidVelOmp(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble3 *pos,const unsigned *idp,tfloat4 *velrhop)
{
  if(timestep>=Start && timestep<=TimeEnd){
    const double timewave=timestep-Start;
    //-Calculates coefficients for drift correction according time.
    if(DriftCorrection)DriftObj->CalcIrregDriftXInit(timewave);
    //-Calcula coeficientes iniciales de overlapping.
    const tdouble3 coeff=TDouble3(CoefDt? dt*CoefDt: 1.)*ToTDouble3(CoefDir);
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
          tdouble3 vt=CalcVelocity(timestep,0,px,ps.z-Swl,Wave2ndOrder);
          if(DriftCorrection)vt.x-=DriftObj->CalcIrregDriftXFinal(ps.z-Swl)*DriftCorrection;
          //-Applies the initial ramp to theoretical velocity.
          if(timewave<InitialRamp){
            const double framp=JWaveRegular::CalcFunRamp(timewave,InitialRamp);
            vt.x*=framp;
            vt.z*=framp;
          }
          //-Upadates velocity of particles using function(alfa,beta).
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
void JRelaxZoneSpectrum::SetFluidVelGpu(double timestep,double dt,unsigned n,unsigned pini
  ,const tdouble2 *posxy,const double *posz,const unsigned *idp,tfloat4 *velrhop)
{
  if(timestep>=Start && timestep<=TimeEnd){
    if(Wave2ndOrder)Run_Exceptioon("2nd order irregular wave is not available for GPU.");
    const double timewave=timestep-Start;
    //-Calculates coefficients for drift correction according time.
    if(DriftCorrection)DriftObj->CalcIrregDriftXInit(timewave);
    //-Calcula coeficientes iniciales de overlapping.
    const float coeffx=float((CoefDt? dt*CoefDt: 1.)*CoefDir.x);
    const float coeffz=float((CoefDt? dt*CoefDt: 1.)*CoefDir.z);
    //-Copia datos de olas a GPU.
    if(!RzIrregGpu->GetWavesOnGpu())PrepareWaveDataGpu(); 
    //-Computes the initial ramp for theoretical velocity.
    double framp=1.;
    if(timewave<InitialRamp)framp=JWaveRegular::CalcFunRamp(timewave,InitialRamp);
    //-Obtains drift correction coefficients.
    double fun=0,ctd=0,ctd2=0,ctd_2=0,ctd2_2=0;
    if(DriftCorrection)DriftObj->GetIrregDriftXCoefs(DriftCorrection,fun,ctd,ctd2,ctd_2,ctd2_2);
    //-Upadates velocity of particles using function(alfa,beta).
    RzIrregGpu->SetFluidVelSpectrumSub(n,pini,Center.x,WidthHalf,coeffx,coeffz
      ,FunAlpha,FunBeta,FunCoefSub,FunCoefDiv
      ,timewave+SerieIni,Swl,Depth,framp,WavesCount
      ,FluidBeginIdp,posxy,posz,idp,velrhop
      ,DriftCorrection>0,fun,ctd,ctd2,ctd_2,ctd2_2);
    ////-Saves drift data.  ->driftpdte
    //if(DriftSave){
    //  if(DriftObj->CheckTime(timestep))DriftObj->ComputeDriftGpu(timestep,n,pini,posxy,code);
    //  if(svdata)DriftObj->SaveDriftData();
    //}
  }
}


