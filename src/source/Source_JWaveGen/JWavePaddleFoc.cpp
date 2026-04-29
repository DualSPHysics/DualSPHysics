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

#include "JWavePaddleFoc.h"
#include "JWaveSpeFocused.h"
#include "JWaveRegular.h"
#include "JWaveAwasZsurf.h"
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
//# JWavePaddleFocused
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JWavePaddleFocused::JWavePaddleFocused(bool useomp,bool usegpu,JLog2 *log
  ,TpPaddle type,TpWaves wavetype,word mkbound
  ,double gravity,double depth,double variabledraft,bool wave2ndorder
  ,double ramp,double start,double duration
  ,const std::vector<StWvSaveMotion> &svmotion
  ,tdouble3 pistondir,tdouble3 flapaxis0,tdouble3 flapaxis1
  ,bool jonswap,TpDiscret discret,double waveheights,double waveperiodp
  ,double gainstroke,double peakcoef,unsigned wavescount,unsigned randomseed
  ,double xf,double fphase,double pretime,double wmaxnum,double wmaxtime
  ,double framptf,double framptr)
  :JWavePaddle(log,type,wavetype,mkbound,gravity,depth,variabledraft,wave2ndorder
  ,ramp,start,duration,svmotion,pistondir,flapaxis0,flapaxis1)
  ,UseOmp(useomp),UseGpu(usegpu),Jonswap(jonswap),Discret(discret)
  ,WaveHeights(waveheights),WavePeriodp(waveperiodp),GainStroke(gainstroke)
  ,PeakCoef(peakcoef),WavesCount(wavescount)
  ,RandomSeed(discret==DISCRET_Random? randomseed: 0)
  ,FocXf(xf),FocPhase(fphase),FocPreTime(pretime)
  ,FocWavesNum (JWaveSpeFocused::ComputeWaveMaxNum (waveperiodp,wmaxnum,wmaxtime))
  ,FocWavesTime(JWaveSpeFocused::ComputeWaveMaxTime(waveperiodp,wmaxnum,wmaxtime))
  ,FinalRampTf(ComputeFinalRampTf(framptf,framptr))
  ,FinalRampTr(ComputeFinalRampTr(framptf,framptr))
  ,FinalRampTi(ComputeFinalRampTi(framptf,framptr))
  ,SerieIni(0)
{
  ClassName="JWavePaddleFocused";
  FocSpectrum=new JWaveSpeFocused(UseOmp,UseGpu,log,GetFileNameBase()
    ,type==PADDLE_Piston,jonswap,discret,wave2ndorder
    ,waveheights,waveperiodp,gainstroke,peakcoef
    ,Gravity,depth,variabledraft);
  FocSpectrum->ConfigFocus(FocXf,FocPhase,FocPreTime,FocWavesNum,0);
  Reset();
}

//==============================================================================
// Destructor.
//==============================================================================
JWavePaddleFocused::~JWavePaddleFocused(){ 
  DestructorActive=true;
  Reset();
  delete FocSpectrum; FocSpectrum=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWavePaddleFocused::Reset(){
  JWavePaddle::Reset();
  PistonAceMax=0;
}

//==============================================================================
// Returns final time for paddle motion (def=DBL_MAX disabled).
//==============================================================================
double JWavePaddleFocused::ComputeFinalRampTf(double framptf,double framptr){
  if(framptf<=0)framptf=DBL_MAX;
  return(framptf);
}

//==============================================================================
// Returns ramp time before final time motion (def=0 disabled).
//==============================================================================
double JWavePaddleFocused::ComputeFinalRampTr(double framptf,double framptr){
  framptf=ComputeFinalRampTf(framptf,framptr);
  if(framptf<=0 || framptf==DBL_MAX || framptr<=0 || framptr>framptf)framptr=0;
  return(framptr);
}

//==============================================================================
// Returns initial time of final ramp for paddle motion (def=DBL_MAX disabled).
//==============================================================================
double JWavePaddleFocused::ComputeFinalRampTi(double framptf,double framptr){
  framptf=ComputeFinalRampTf(framptf,framptr);
  framptr=ComputeFinalRampTr(framptf,framptr);
  return(framptf!=DBL_MAX? framptf-framptr: DBL_MAX);
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JWavePaddleFocused::GetConfig(std::vector<std::string> &lines,bool full)const{
  JWavePaddle::GetConfig(lines,full);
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
  lines.push_back(fun::PrintStr("GainStroke: %g",GainStroke));
  if(Jonswap)lines.push_back(fun::PrintStr("Peak coefficient: %g",PeakCoef));
  else       lines.push_back(fun::PrintStr("Peak coefficient: NONE"));
  lines.push_back(fun::PrintStr("Random seed: %u",RandomSeed));
  lines.push_back(fun::PrintStr("Focused location: %g [m]",FocXf));
  lines.push_back(fun::PrintStr("Focused phase: %g [deg] (%g [rad])",FocPhase/TORAD,FocPhase));
  lines.push_back(fun::PrintStr("Focused reach time: %g [s]",FocSpectrum->GetFocTf()));
  lines.push_back(fun::PrintStr("Pre-time focused: %g [s]",FocPreTime));
  if(FinalRampTf!=DBL_MAX)lines.push_back(fun::PrintStr("Final motion time: %g [s]",FinalRampTf));
  else                    lines.push_back(string("Final motion time: NONE"));
  lines.push_back(fun::PrintStr("Final ramp: %g [s]",FinalRampTr));
  //lines.push_back(fun::PrintStr("Initial time cut: %g [s]",SerieIni));
  lines.push_back(fun::PrintStr("Max-wave config: %g [waves] (%g [s])",FocWavesNum,FocWavesTime));
  lines.push_back(fun::PrintStr("Max-wave Height: %g [m]",FocSpectrum->GetFocWaveMaxH()));
  //-Criterios para Warnings...
  const double wavelength=JWaveRegular::CalcWaveLength(Gravity,Depth,WavePeriodp);
  JWaveRegular::WarningCriteria(Depth,WaveHeights,wavelength,lines);
  if(full){
    for(unsigned c=0;c<unsigned(ExtraInfo.size());c++)lines.push_back(ExtraInfo[c]);
    if(AwasZsurf)AwasZsurf->GetConfig(lines);
  }
}

//==============================================================================
// Devuelve el Ace del piston en el instante indicado.
//==============================================================================
double JWavePaddleFocused::ComputeMotionAce(double time,double dtmin)const{
  const double px=FocSpectrum->CalcPosition(time,Wave2ndOrder);
  const double px2=FocSpectrum->CalcPosition(time+dtmin,Wave2ndOrder);
  const double px3=FocSpectrum->CalcPosition(time+dtmin+dtmin,Wave2ndOrder);
  const double v1=(px2-px)/dtmin;
  const double v2=(px3-px2)/dtmin;
  return((v2-v1)/dtmin);
}

//==============================================================================
// Devuelve el Ace maximo o minimo del piston en el intervalo indicado.
//==============================================================================
tdouble2 JWavePaddleFocused::ComputeMotionAceInterval(double dtmin,bool inc
  ,double t0,double t1,double ace0,double ace1)const
{
  //Log->Printf("==> inc:%d t0:%g:%g t1:%g:%g",(inc?1:0),t0,ace0,t1,ace1);
  const unsigned nc=20;
  double ace=0,t=0,dt=dtmin*2;
  for(unsigned c=0;c<nc;c++){
    const double dt=(t1-t0);
    if(dt>dtmin*2){
      t=(t0+t1)/2;
      ace=ComputeMotionAce(SerieIni+t,dtmin);
      if((inc && (ace0<ace)) || (!inc && (ace0>ace))){ ace0=ace; t0=t; }
      else{ ace1=ace; t1=t; }
      //Log->Printf("====> t:%g:%g",t,ace);
    }
  }
  if(inc){
    if(ace<ace0){ ace=ace0; t=t0; }
    if(ace<ace1){ ace=ace1; t=t1; }
  }
  else{
    if(ace>ace0){ ace=ace0; t=t0; }
    if(ace>ace1){ ace=ace1; t=t1; }
  }
  return(TDouble2(t,ace));
}

//==============================================================================
// Devuelve el AceMax del piston para el intervalo definido.
//==============================================================================
double JWavePaddleFocused::ComputeMotionAceMax(double serieini,double timemax)const{
  double acemax=0;
  Log->Print("**Calculating maximum acceleration for piston motion.");
  const double dt=WavePeriodp/20;
  const double dtmin=WavePeriodp/1000;
  const unsigned ndt=max(unsigned(timemax/dt)+1,3u);
  //Log->Printf("----> timemax:%f ndt:%u",timemax,ndt);
  //JSaveCsv sv(Log->GetDirOut()+"_AceMax.csv",false);
  //sv.AddHead("Time;Ace;Inc;Check");
  //JSaveCsv sv2(Log->GetDirOut()+"_AceMax2.csv",false);
  //sv2.AddHead("Time;AceMax");
  double ace0=ComputeMotionAce(SerieIni,dtmin);
  double ace1=ComputeMotionAce(SerieIni+dt,dtmin);
  if(acemax<fabs(ace0))acemax=fabs(ace0);
  if(acemax<fabs(ace1))acemax=fabs(ace1);
  bool inc1=(ace1>ace0);
  JTimeControl tc(5,60);
  for(unsigned ct=2;ct<ndt;ct++){
    const double t=dt*ct;
    double ace=ComputeMotionAce(SerieIni+t,dtmin);
    if(acemax<fabs(ace))acemax=fabs(ace);
    bool inc=(ace>ace1);
    bool check=(inc1!=inc);
    if(inc1!=inc){
      const double t0=dt*(ct-2),t1=dt*(ct-1);
      tdouble2 tace1=ComputeMotionAceInterval(dtmin,inc1,t0,t1,ace0,ace1); 
      tdouble2 tace2=ComputeMotionAceInterval(dtmin,inc1,t1,t,ace1,ace);
      if(inc1 && (tace1.y<tace2.y))tace1=tace2;
      if(!inc1 && (tace1.y>tace2.y))tace1=tace2;
      if(acemax<fabs(tace1.y))acemax=fabs(tace1.y);
      //sv2.AddValuesf("%20.12E;%20.12E",tace1.x,tace1.y); sv2.AddEndl();
    }
    //sv.AddValuesf("%20.12E;%20.12E;%d;%d",t,ace,(inc?1:0),(check?1:0)); sv.AddEndl();
    ace0=ace1; ace1=ace;
    inc1=inc;
    if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish(double(ct)/double(ndt)));
  }
  return(acemax);
}

//==============================================================================
// Prepara movimiento de paddle.
//==============================================================================
void JWavePaddleFocused::InitBasic(double timemax,double timeout){
  TimeMax=timemax; TimeOut=timeout;
  if(Type!=PADDLE_Flap && VariableDraft!=0)Run_Exceptioon("Variabledraft is only allowed for flap paddle.");
  //if(Type!=PADDLE_Piston && Wave2ndOrder)Run_Exceptioon("2nd order for irregular waves is only available for piston paddle.");
  //if(Wave2ndOrder && VariableDraft!=0)Run_Exceptioon("Using 2nd order generation variabledraft must be zero.");
  ConfigTimeMax(timemax);
  //-Prepara espectro.
  FocSpectrum->CreateWaves(WavesCount,RandomSeed);
  //-Calcula ace maxima de piston.
  //PistonAceMax=CalcPistonAceMax(WavePeriodp,WaveHeights,Depth)*2.5; //-Ajuste de 2.5 para irregulares.
  if(AwasZsurf!=NULL && Type==PADDLE_Piston)PistonAceMax=ComputeMotionAceMax(SerieIni,min(FinalRampTf,TimeEnd-Start));
  //-Graba ficheros del espectro.
  if(MkBound)FocSpectrum->SaveCsvEnergy(GetFileNameBase()+"_Energy.csv");
  //Spectrum->SaveCsvEnergyOld(GetFileNameBase()+"_Energy.csv",Spectrum->GetFreqMin(),Spectrum->GetFreqMax(),400);
  SaveMotions();
}

//==============================================================================
// Prepara movimiento de paddle con opcion de usar AWAS.
//==============================================================================
void JWavePaddleFocused::Init(double timemax,double timeout
  ,const StWvDimensions& awasdims0,const StWvDimensions& awasdimsbeg)
{
  InitBasic(timemax,timeout);
  if(AwasZsurf){
    //-Calcula amplitud teorica (de generacion regular) para determinar el limite de desplazamiento permitido en la correccion del drift. 
    const double wavelength=JWaveRegular::CalcWaveLength(Gravity,Depth,WavePeriodp);
    const double stroke=JWaveRegular::Calc_Stroke(Type==PADDLE_Piston,WaveHeights,WavePeriodp,Gravity,Depth,VariableDraft,wavelength,GainStroke);
    const double amplitude=stroke/2;
    AwasZsurf->Init(awasdims0,awasdimsbeg,PistonDir,Gravity,Depth,Start
      ,WaveHeights,WavePeriodp,DBL_MAX,InitialRamp,wavelength,amplitude,PistonAceMax);
  }
}

//==============================================================================
// Saves CSV files with motion, elevation and velocity.
//==============================================================================
void JWavePaddleFocused::SaveMotions()const{
  const unsigned n=unsigned(VecSvMotion.size());
  if(n==1)SaveMotion(-1,VecSvMotion[0]);
  else for(unsigned c=0;c<n;c++)SaveMotion(c,VecSvMotion[c]);
}

//==============================================================================
// Saves CSV file with motion, elevation and velocity.
//==============================================================================
void JWavePaddleFocused::SaveMotion(int num,StWvSaveMotion sv
  ,std::string fname)const
{
  const bool o2=true;
  if(!sv.ttime)sv.ttime=TimeMax;
  if(!sv.dt)sv.dt=TimeOut;
  string file=fname;
  if(file.empty())file=(num>=0? fun::FileNameSec(GetFileNameBase()+".csv",unsigned(num)): GetFileNameBase()+".csv");
  Log->Print(fun::TextWithShortFileName("**Saving motion paddle in ","",file,78));
  Log->AddFileInfo(file,"Saves motion paddle, elevation and fluid velocity for focused waves.");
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
  if(Start!=0){
    if(svvel)scsv << (o2? "0;0;0;0;0;0;0;0": "0;0;0;0;0") << jcsv::Endl(); 
    else     scsv << (o2? "0;0;0;0": "0;0;0") << jcsv::Endl(); 
  }
  //-Graba detalle.
  scsv.SetData();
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
      else     scsv << fun::PrintStr("%f;%f;%f;%f",t,pos,ele1,ele2) << jcsv::Endl();
    }
    else{
      if(svvel)scsv << fun::PrintStr("%f;%f;%f;%f;%f",t,pos,ele1,vel1.x,vel1.z) << jcsv::Endl();
      else     scsv << fun::PrintStr("%f;%f;%f",t,pos,ele1) << jcsv::Endl();
    }
    if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish(double(ct)/double(nt+1)));
  }
  //-Graba y cierra fichero.
  scsv.SaveData(true);
}

//==============================================================================
// Saves CSV file with wave energy density spectra of frequency range.
//==============================================================================
void JWavePaddleFocused::SaveEnergySpectra(std::string file){
  if(file.empty())file=GetFileNameBase()+"_Energy.csv";
  FocSpectrum->SaveCsvEnergy(file);
}

//==============================================================================
// Devuelve si es un movimiento lineal y los datos de movimiento para el intervalo indicado.
//==============================================================================
const StWvPaddleMotion& JWavePaddleFocused::GetMotion(bool svdata,double timestep,double dt){
  MotionDat.type=(Type==PADDLE_Piston? WvMOTT_Linear: WvMOTT_Matrix);
  double pos0=(timestep==LastTime? LastPos: CalcPosition(timestep,Wave2ndOrder));
  LastTime=timestep+dt;
  LastPos=CalcPosition(LastTime,Wave2ndOrder);
  double mov1dt=(LastPos-pos0);
  if(MotionDat.type==WvMOTT_Linear){
    if(AwasZsurf){
      const double movawas=GetAwasCorrection(timestep,svdata,dt,mov1dt);
      mov1dt+=movawas;
    }
    MotionDat.linmov=PistonDir*TDouble3(mov1dt);
    MotionDat.linvel=(PistonDir*(mov1dt/dt));
  }
  else MotionDat.matmov=(JMatrix4d::MatrixRot(mov1dt*TODEG,FlapAxis1,FlapAxis0)).GetMatrix4d();
  return(MotionDat);
}

//==============================================================================
// Devuelve si es un movimiento lineal y los datos de movimiento para el intervalo indicado.
//==============================================================================
const StWvPaddleMotion& JWavePaddleFocused::GetMotionAce(bool svdata,double timestep,double dt){
  MotionDat.type=(Type==PADDLE_Piston? WvMOTT_Linear: WvMOTT_Matrix);
  double pos0=(timestep==LastTime? LastPos: CalcPosition(timestep,Wave2ndOrder));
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
  return(MotionDat);
}

//==============================================================================
// Calcula posicion de paddle en el intante indicado.
//==============================================================================
double JWavePaddleFocused::CalcPosition(double time,bool order2)const{
  double pos=0;
  if(time>=Start){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    pos=FocSpectrum->CalcPosition(SerieIni+time,order2);
    //-Aplica rampa inicial.
    if(time<InitialRamp)pos*=JWaveRegular::CalcFunRamp(time,InitialRamp);
    if(time>FinalRampTi){
      if(time<FinalRampTf)pos*=JWaveRegular::CalcFunRamp(FinalRampTf-time,FinalRampTr);
      else pos=0;
    }
  }
  return(pos);
}

//==============================================================================
// Calcula elevacion del fluido en el intante y posicion indicada.
//==============================================================================
double JWavePaddleFocused::CalcElevation(double time,double x,bool order2)const{
  double ele=0;
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    ele=FocSpectrum->CalcElevation(SerieIni+time,x,order2);
    //-Aplica rampa inicial.
    if(time<InitialRamp)ele*=JWaveRegular::CalcFunRamp(time,InitialRamp);
  }
  return(ele);
}

//==============================================================================
// Calcula velocidad del fluido en el intante y posicion indicada.
//==============================================================================
tdouble3 JWavePaddleFocused::CalcVelocity(double time,double x,double z,bool order2)const{
  tdouble3 vel=TDouble3(0);
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    vel=FocSpectrum->CalcVelocity(SerieIni+time,x,z,order2);
    //-Applies the initial ramp to theoretical velocity.
    if(time<InitialRamp){
      const double framp=JWaveRegular::CalcFunRamp(time,InitialRamp);
      vel.x*=framp;
      vel.z*=framp;
    }
  }
  return(vel);
}


