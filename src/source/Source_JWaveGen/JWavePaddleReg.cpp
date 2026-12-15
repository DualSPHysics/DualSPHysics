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

#include "JWavePaddleReg.h"
#include "JWaveRegular.h"
#include "JWaveAwasZsurf.h"
#include "JWaveFile.h"
#include "JMatrix4.h"
#include "Functions.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "JTimeControl.h"
#include "JSaveCsv2.h"
//
//#include <cstring>
//#include <cstdlib>
//#include <cmath>
//#include <cfloat>
//#include <climits>
//#include <iostream>
//#include <fstream>

using namespace std;

//##############################################################################
//# JWavePaddleRegular
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JWavePaddleRegular::JWavePaddleRegular(JLog2 *log,TpPaddle type,TpWaves wavetype,word mkbound
  ,double gravity,double depth,double variabledraft,bool wave2ndorder
  ,double ramp,double start,double duration
  ,const std::vector<StWvSaveMotion> &svmotion
  ,tdouble3 pistondir,tdouble3 flapaxis0,tdouble3 flapaxis1
  ,double waveheight,double waveperiod,double gainstroke,double initialphase
  ,std::string usefilename,double usefileswlmod)
  :JWavePaddle(log,type,wavetype,mkbound,gravity,depth,variabledraft,wave2ndorder
  ,ramp,start,duration,svmotion,pistondir,flapaxis0,flapaxis1)
  ,WaveHeight(waveheight),WavePeriod(waveperiod),GainStroke(gainstroke),InitialPhase(initialphase)
  ,UseFileName(usefilename),UseFileSwlMod(usefileswlmod)
{
  ClassName="JWavePaddleRegular";
  WaveRegular=new JWaveRegular(Gravity,Depth,WaveHeight,WavePeriod,InitialPhase);
  UseFile=NULL;
  Reset();
}

//==============================================================================
// Destructor.
//==============================================================================
JWavePaddleRegular::~JWavePaddleRegular(){ 
  DestructorActive=true;
  Reset(); 
  delete WaveRegular; WaveRegular=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWavePaddleRegular::Reset(){
  JWavePaddle::Reset();
  PistonAceMax=0;
  Static=true;
  Bisel=CtePos2nd=0;
  Stroke=Amplitude=0;
  delete UseFile; UseFile=NULL;
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JWavePaddleRegular::GetConfig(std::vector<std::string> &lines,bool full)const{
  JWavePaddle::GetConfig(lines,full);
  if(!Static)lines.push_back(fun::PrintStr("InitialPhase: %g times PI",InitialPhase/PI));
  if(!Static)lines.push_back(fun::PrintStr("InitialRamp: %g periods",InitialRamp/WavePeriod));
  lines.push_back(fun::PrintStr("WaveOrder: %s",(Wave2ndOrder? "2nd": "1st")));
  lines.push_back(fun::PrintStr("WaveHeight: %g [m]",WaveHeight));
  lines.push_back(fun::PrintStr("WavePeriod: %g [s]",WavePeriod));
  if(!UseFileName.empty())lines.push_back(fun::PrintStr("UseFile: %s",UseFileName.c_str()));
  if(!Static){
    lines.push_back(fun::PrintStr("WaveLength: %g [m]",WaveRegular->GetWaveLength()));
    JWaveRegular::RelativeDepth(Depth,WaveRegular->GetWaveLength(),lines);
    lines.push_back(fun::PrintStr("GainStroke: %g",GainStroke));
    lines.push_back(fun::PrintStr("Stroke: %g",Stroke));
    if(Type==PADDLE_Piston)lines.push_back(fun::PrintStr("Amplitude: %g [m]",Amplitude));
    else if(Type==PADDLE_Flap)lines.push_back(fun::PrintStr("Amplitude: %g (%g [deg])",Amplitude,Amplitude*TODEG));
    else lines.push_back("Amplitude: ???");
    //-Criterios para Warnings...
    JWaveRegular::WarningCriteria(Depth,WaveHeight,WaveRegular->GetWaveLength(),lines);
    if(InitialPhase!=0 && !InitialRamp)lines.push_back("*** Warning: The use of InitialRamp is recommended when InitialPahse is not zero.");
  }
  if(full){
    for(unsigned c=0;c<unsigned(ExtraInfo.size());c++)lines.push_back(ExtraInfo[c]);
    if(AwasZsurf)AwasZsurf->GetConfig(lines);
  }
}

//==============================================================================
// Prepara movimiento de paddle.
//==============================================================================
void JWavePaddleRegular::InitBasic(double timemax,double timeout){
  TimeMax=timemax; TimeOut=timeout;
  //if(Wave2ndOrder && VariableDraft!=0)Run_Exceptioon("Using 2nd order generation variabledraft must be zero.");
  if(Type!=PADDLE_Flap && VariableDraft!=0)Run_Exceptioon("Variabledraft is only allowed for flap paddle.");
  ConfigTimeMax(timemax);
  Static=(!WaveHeight || !WavePeriod);
  if(Type!=PADDLE_Piston && Type!=PADDLE_Flap)Run_Exceptioon("Paddle type is invalid.");
  //-Calcula stroke.
  if(!Static){
    const bool piston=(Type==PADDLE_Piston);
    Bisel=JWaveRegular::CalcBisel(piston,Depth,VariableDraft,WaveRegular->GetWaveLength());
    CtePos2nd=CalcCtePos2nd(piston,Depth,VariableDraft,WaveRegular->GetWaveLength(),WaveHeight);
    // Convert the waterline displacement to a flap angle at second-order accuracy.
    if(!piston)CtePos2nd/=(Depth-VariableDraft);
    Stroke=JWaveRegular::CalcStroke(WaveHeight,Bisel,GainStroke);
    if(Type==PADDLE_Piston)Amplitude=Stroke/2;
    else if(Type==PADDLE_Flap)Amplitude=atan((Stroke/2)/(Depth-VariableDraft)); //-Fixed error 11-11-2022
    //else if(Type==PADDLE_Flap)Amplitude=atan((Stroke/2)/(Depth+VariableDraft));
    SaveMotions();
    PistonAceMax=CalcPistonAceMax(WavePeriod,Amplitude);
  }
  if(!UseFileName.empty()){
    UseFile=new JWaveFile();
    UseFile->LoadFile(UseFileName,UseFileSwlMod);
  }
}

//==============================================================================
// Prepara movimiento de paddle con opcion de usar AWAS.
//==============================================================================
void JWavePaddleRegular::Init(double timemax,double timeout
  ,const StWvDimensions& awasdims0,const StWvDimensions& awasdimsbeg)
{
  InitBasic(timemax,timeout);
  if(AwasZsurf)AwasZsurf->Init(awasdims0,awasdimsbeg,PistonDir,Gravity,Depth
    ,Start,WaveHeight,WavePeriod,InitialPhase,InitialRamp
    ,WaveRegular->GetWaveLength(),Amplitude,PistonAceMax);
}

//==============================================================================
// Calcula posicion de paddle en el intante indicado.
//==============================================================================
double JWavePaddleRegular::CalcPosition(double time,bool order2)const{
  double pos=0;
  if(time>=Start){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    if(!UseFile){
      const double t=fmod(time,WavePeriod);
      const double phase=InitialPhase+TWOPI*t/WavePeriod;
      //-Amplitude = Stroke/2 = WaveHeight/(2*Bisel)
      pos=Amplitude*sin(phase);    //-1st order term.
      if(order2)pos+=CtePos2nd*sin(4.*PI*t/WavePeriod + 2.*InitialPhase); //-2nd order term (Madsen, 1971).
    }
    else pos=UseFile->GetXpos(time);
    //-Aplica rampa inicial.
    if(time<InitialRamp)pos*=JWaveRegular::CalcFunRamp(time,InitialRamp);;
  }
  return(pos);
}

//==============================================================================
// Calcula elevacion del fluido en el intante y posicion indicada.
//==============================================================================
double JWavePaddleRegular::CalcElevation(double time,double x,bool order2)const{
  double ele=0;
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    if(!UseFile)ele=WaveRegular->CalcElevation(time,InitialRamp,x,order2);
    else{
      ele=UseFile->GetZswl(time);
      if(time<InitialRamp)ele*=JWaveRegular::CalcFunRamp(time,InitialRamp);
    }
  }
  return(ele);
}

//==============================================================================
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//==============================================================================
tdouble3 JWavePaddleRegular::CalcVelocity(double time,double x,double z,bool order2)const{
  tdouble3 vel=TDouble3(0);
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    vel=WaveRegular->CalcVelocity(time,InitialRamp,x,z,order2);
  }
  return(vel);
}

//==============================================================================
// Saves CSV files with motion, elevation and velocity.
//==============================================================================
void JWavePaddleRegular::SaveMotions()const{
  const unsigned n=unsigned(VecSvMotion.size());
  if(n==1)SaveMotion(-1,VecSvMotion[0]);
  else for(unsigned c=0;c<n;c++)SaveMotion(c,VecSvMotion[c]);
}

//==============================================================================
// Saves CSV file with motion, elevation and velocity.
//==============================================================================
void JWavePaddleRegular::SaveMotion(int num,StWvSaveMotion sv
  ,std::string fname)const
{
  const bool o2=true;
  if(!sv.ttime)sv.ttime=TimeMax;
  if(!sv.dt)sv.dt=TimeOut;
  string file=fname;
  if(file.empty())file=(num>=0? fun::FileNameSec(GetFileNameBase()+".csv",unsigned(num)): GetFileNameBase()+".csv");
  Log->Print(fun::TextWithShortFileName("**Saving motion paddle in ","",file,78));
  Log->AddFileInfo(file,"Saves motion paddle, elevation and fluid velocity for regular waves.");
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
  scsv << "Time [s]" << (Type==PADDLE_Piston? "Position [m]": "Angle [deg]") << "Elevation_o1 [m]";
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
      vel1=CalcVelocity(t,xpos,zpos,false);
      if(o2)vel2=CalcVelocity(t,xpos,zpos,true);
    }
    if(o2){
      if(svvel)scsv << fun::PrintStr("%f;%f;%f;%f;%f;%f;%f;%f",t,pos,ele1,ele2,vel1.x,vel1.z,vel2.x,vel2.z) << jcsv::Endl();
      else scsv << fun::PrintStr("%f;%f;%f;%f",t,pos,ele1,ele2) << jcsv::Endl();
    }else{
      if(svvel)scsv << fun::PrintStr("%f;%f;%f;%f;%f",t,pos,ele1,vel1.x,vel1.z) << jcsv::Endl();
      else scsv << fun::PrintStr("%f;%f;%f",t,pos,ele1) << jcsv::Endl();
    }
    if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish(double(ct)/double(nt+1)));
  }
  //-Graba y cierra fichero.
  scsv.SaveData(true);
}

//==============================================================================
// Devuelve si es un movimiento lineal y los datos de movimiento para el intervalo indicado.
//==============================================================================
const StWvPaddleMotion& JWavePaddleRegular::GetMotion(bool svdata,double timestep
  ,double dt)
{
  MotionDat.type=(Type==PADDLE_Piston || Static? WvMOTT_Linear: WvMOTT_Matrix);
  if(Static){
    double mov1dt=0;
    if(AwasZsurf)mov1dt+=GetAwasCorrection(timestep,svdata,dt,mov1dt);
    MotionDat.linvel=(PistonDir*(mov1dt/dt));
  }
  else{
    const double pos0=(timestep==LastTime? LastPos: CalcPosition(timestep,Wave2ndOrder));
    LastTime=timestep+dt;
    LastPos=CalcPosition(LastTime,Wave2ndOrder);
    double mov1dt=(LastPos-pos0);
    if(MotionDat.type==WvMOTT_Linear){
      if(AwasZsurf){
        const double movawas=GetAwasCorrection(timestep,svdata,dt,mov1dt);
        //if(2.999<timestep && timestep<3.001)Log->Printf("-> t:%g+%g   mov1dt:%g + movawas:%g",timestep,dt,mov1dt,movawas);
        mov1dt+=movawas;
      }
      MotionDat.linmov=PistonDir*TDouble3(mov1dt);
      MotionDat.linvel=(PistonDir*(mov1dt/dt));
    }
    else MotionDat.matmov=(JMatrix4d::MatrixRot(mov1dt*TODEG,FlapAxis1,FlapAxis0)).GetMatrix4d();
  }
  return(MotionDat);
}

//==============================================================================
// Devuelve si es un movimiento lineal y los datos de movimiento para el intervalo indicado.
//==============================================================================
const StWvPaddleMotion& JWavePaddleRegular::GetMotionAce(bool svdata,double timestep,double dt){
  MotionDat.type=(Type==PADDLE_Piston || Static? WvMOTT_Linear: WvMOTT_Matrix);
  if(Static){
    double mov1dt=0;
    if(AwasZsurf)mov1dt+=GetAwasCorrection(timestep,svdata,dt,mov1dt);
    MotionDat.linvel=(PistonDir*(mov1dt/dt));
    MotionDat.linace=TDouble3(0);
  }
  else{
    const double pos0=(timestep==LastTime? LastPos: CalcPosition(timestep,Wave2ndOrder));
    LastTime=timestep+dt;
    LastPos=CalcPosition(LastTime,Wave2ndOrder);

    const double pos2=CalcPosition(LastTime+dt,Wave2ndOrder);
    double mov1dt=(LastPos-pos0);
    double mov2dt=(pos2-pos0);
    if(MotionDat.type==WvMOTT_Linear){
      if(AwasZsurf){
        const double movawas=GetAwasCorrection(timestep,svdata,dt,mov1dt);
        mov1dt+=movawas;
        mov2dt+=movawas;
      }
      MotionDat.linmov=PistonDir*TDouble3(mov1dt);
      MotionDat.linvel=(PistonDir*(mov2dt/(dt+dt)));
      MotionDat.linace=(PistonDir*((mov2dt-mov1dt-mov1dt)/(dt*dt)));
    }
    else{
      MotionDat.matmov =(JMatrix4d::MatrixRot(mov1dt*TODEG,FlapAxis1,FlapAxis0)).GetMatrix4d();
      MotionDat.matmov2=(JMatrix4d::MatrixRot(mov2dt*TODEG,FlapAxis1,FlapAxis0)).GetMatrix4d();
    }
  }
  return(MotionDat);
}

