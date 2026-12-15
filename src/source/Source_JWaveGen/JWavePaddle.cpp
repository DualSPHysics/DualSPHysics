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

#include "JWavePaddle.h"
#include "JWaveAwasZsurf.h"
#include "JWaveRegular.h"
#include "JXml.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "Functions.h"
#include "FunctionsMath.h"
#include "JMatrix4.h"
#include "JTimer.h"
#include "JWaveFile.h"
#include "JTimeControl.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <iostream>
#include <fstream>


using namespace std;

//##############################################################################
//# JWavePaddle
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JWavePaddle::JWavePaddle(JLog2 *log,TpPaddle type,TpWaves wavetype,word mkbound
  ,double gravity,double depth,double variabledraft,bool wave2ndorder
  ,double ramp,double start,double duration
  ,const std::vector<StWvSaveMotion> &svmotion
  ,tdouble3 pistondir,tdouble3 flapaxis0,tdouble3 flapaxis1)
  :Log(log),Type(type),WaveType(wavetype),MkBound(mkbound),Gravity(fabs(gravity))
  ,Depth(depth),VariableDraft(variabledraft),Wave2ndOrder(wave2ndorder)
  ,InitialRamp(ramp),Start(start),Duration(duration)
  ,PistonDir(pistondir),FlapAxis0(flapaxis0),FlapAxis1(flapaxis1)
{
  ClassName="JWavePaddle";
  AwasZsurf=NULL;
  Reset();
  //-Copy svmotion configurations.
  for(unsigned c=0;c<unsigned(svmotion.size());c++)VecSvMotion.push_back(svmotion[c]);
}
//==============================================================================
// Destructor.
//==============================================================================
JWavePaddle::~JWavePaddle(){ 
  DestructorActive=true;
  //Log->Printf("------------> ~JWavePaddle() Awas:%p",Awas);
  delete AwasZsurf; AwasZsurf=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWavePaddle::Reset(){
  ExtraInfo.clear();
  TimeMax=TimeOut=0;
  TimeEnd=0;
  memset(&MotionDat,0,sizeof(StWvPaddleMotion));
  LastTime=LastPos=0;//-Debe ser cero aunque suponga un salto cuando InitialPhase!=0 para que el calculo de elevacion sea correcto. 
}

//==============================================================================
// Define the object Awas-Vel for paddle.
//==============================================================================
void JWavePaddle::DefineAwasZsurf(const JXml *sxml,TiXmlElement* lis){
  if(VariableDraft)Run_Exceptioon("AWAS is not available when VariableDraft is not zero.");
  if(Type!=PADDLE_Piston)Run_Exceptioon("AWAS is only available when a piston is used.");
  if(PistonDir!=TDouble3(1,0,0))Run_Exceptioon("AWAS is only available when the piston movement is X=+1.");
  if(AwasZsurf)Run_Exceptioon("AWAS is already defined...");
  delete AwasZsurf; 
  AwasZsurf=new JWaveAwasZsurf(Log,MkBound,sxml,lis);
}

//==============================================================================
// Devuelve nombre base para ficheros.
//==============================================================================
std::string JWavePaddle::GetFileNameBase()const{
  return(AppInfo.GetDirOut()+fun::PrintStr("WavePaddle_mkb%04u",MkBound));
}

//==============================================================================
// Configura tiempo maximo de simulacion (movimiento).
//==============================================================================
void JWavePaddle::ConfigTimeMax(double timemax){
  TimeEnd=(Duration<=0? DBL_MAX: Start+Duration);
  if(TimeEnd>timemax)TimeEnd=timemax;
}

//==============================================================================
// Comprueba configuracion.
//==============================================================================
void JWavePaddle::CheckConfig()const{
  if(Type==PADDLE_Piston && (PistonDir==TDouble3(0) || (PistonDir.x!=PistonDir.x)))Run_Exceptioon("Movement direction of piston is invalid.");
  if(Type==PADDLE_Flap && FlapAxis0==FlapAxis1)Run_Exceptioon("Rotation axis of flap is invalid.");
}

//==============================================================================
// Introduce adicional informacion de configuracion.
//==============================================================================
void JWavePaddle::AddConfigInfo(std::string extrainfo){
  ExtraInfo.push_back(extrainfo);
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JWavePaddle::GetConfig(std::vector<std::string> &lines,bool full)const{
  string type=string("")+GetPaddleTypeName(Type)+" - "+GetWaveTypeName(WaveType);
  lines.push_back(string("Type of paddle: ")+type);
  if(Type==PADDLE_Piston)lines.push_back(fun::PrintStr("Movement direction: (%g:%g:%g) [m]",PistonDir.x,PistonDir.y,PistonDir.z));
  if(Type==PADDLE_Flap)lines.push_back(fun::PrintStr("Rotation axis: (%g:%g:%g)-(%g:%g:%g) [m]",FlapAxis0.x,FlapAxis0.y,FlapAxis0.z,FlapAxis1.x,FlapAxis1.y,FlapAxis1.z));
  lines.push_back(fun::PrintStr("Start time: %g [s]  (end: %g [s])",Start,TimeEnd));
  //lines.push_back(fun::PrintStr("Particles: %u - %u",IdBegin,IdBegin+Np-1));
  lines.push_back(fun::PrintStr("Gravity: %g [m/s^2]",Gravity));
  if(Type==PADDLE_Flap)lines.push_back(fun::PrintStr("Depth: %g [m]  (VariableDraft: %g [m])",Depth,VariableDraft));
  else lines.push_back(fun::PrintStr("Depth: %g [m]",Depth));
}

//==============================================================================
// Calcula CtePos2nd value (constante para calculo de posicion de piston para 2nd orden).
//==============================================================================
double JWavePaddle::CalcCtePos2nd(bool piston,double depth,double variabledraft,double wavelength,double waveheight){
  const double k=(TWOPI/wavelength); //-Wave number.
  const double kh=k*depth;
  const double bisel=JWaveRegular::CalcBisel(piston,depth,variabledraft,wavelength);
  //const double o2=(waveheight*waveheight)/(32.*depth)*(3.*cosh(kh)/(sinh(kh)*sinh(kh)*sinh(kh))-2./bisel);
  double meanStrokeRatio=1.;
  if(!piston){
    const double hingeToWaterline=depth-variabledraft;
    // Depth average of the normalized stroke, including the fixed sill of a raised flap.
    meanStrokeRatio=(variabledraft>0
      ? hingeToWaterline/(2.*depth)
      : 1.-depth/(2.*hingeToWaterline));
  }
  const double o2=(waveheight*waveheight)/(32.*depth*meanStrokeRatio)*(3.*cosh(kh)/(sinh(kh)*sinh(kh)*sinh(kh))-2./bisel);
  return(o2);
}

//==============================================================================
// Calcula maximum acceleration for piston movement.
//==============================================================================
double JWavePaddle::CalcPistonAceMax(double period,double amplitude){
  const double pulso=TWOPI/period;
  return(fabs(-amplitude*pulso*pulso*sin(pulso*period/4)));
}

//==============================================================================
// Calcula maximum acceleration for piston movement (only piston).
//==============================================================================
double JWavePaddle::CalcPistonAceMax(double gravity,double period,double height
  ,double depth,double gainstroke)
{
  const double wavelength=JWaveRegular::CalcWaveLength(gravity,depth,period);
  const double bisel=JWaveRegular::CalcBisel(true,depth,0,wavelength);
  const double stroke=JWaveRegular::CalcStroke(height,bisel,gainstroke);
  const double amplitude=stroke/2;
  return(CalcPistonAceMax(period,amplitude));
}

//==============================================================================
// Devuelve la correccion en desplazamiento segun el AWAS.
//==============================================================================
double JWavePaddle::GetAwasCorrection(double timestep,bool svdata,double dt,double xmov){
  double movawas=0;
  if(AwasZsurf){
    const double elevation=CalcElevation(timestep,AwasZsurf->GetGaugeXDist(),AwasZsurf->GetEle2ndOrder());
    movawas=AwasZsurf->GetPosCorrection(timestep,elevation,svdata,dt,xmov);
  }
  return(movawas);
}

