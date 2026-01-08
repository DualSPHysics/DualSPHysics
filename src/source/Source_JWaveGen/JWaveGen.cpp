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

#include "JWaveGen.h"
#include "JWavePaddles.h"
#include "JWavePaddle.h"
#include "JWaveAwasZsurf.h"
#include "JXml.h"
#include "JLog2.h"
#include "Functions.h"
#include <cmath>
#include <climits>
#include <cfloat>

using namespace std;
//==============================================================================
/// Constructor.
//==============================================================================
JWaveGen::JWaveGen(bool useomp,bool usegpu,JLog2* log,std::string dirdata
  ,const JXml* sxml,const std::string& place,tdouble3 gravity3)
  :UseOmp(useomp),UseGpu(usegpu)
{
  ClassName="JWaveGen";
  WavPad=NULL;
  Reset();
  const double gravity=(fabs(fabs(gravity3.z)-9.81)<0.000001? 9.81: fabs(gravity3.z)); //-Maintains compatibility with previous fixed value 9.81 (until v4.4.057).
  if(gravity3.x || gravity3.y)log->PrintfWarning("Gravity.x or Gravity.y are not zero but only gravity.z=%f is used for wave generation.",gravity);
  WavPad=new JWavePaddles(log,dirdata,UseOmp,UseGpu,gravity);
  WavPad->LoadXml(sxml,place);
  Count=WavPad->GetCount();
  Use_Awas=WavPad->UseAwas();
  Waves_Regular =WavPad->UseWavesType(WAVE_Regular);
  Waves_Spectrum=WavPad->UseWavesType(WAVE_Spectrum);
  Waves_Focused =WavPad->UseWavesType(WAVE_Focused);
  Waves_File    =WavPad->UseWavesType(WAVE_File);
  Waves_Solitary=WavPad->UseWavesType(WAVE_Solitary);
  CreatePaddleParts(Count);
}

//==============================================================================
/// Destructor.
//==============================================================================
JWaveGen::~JWaveGen(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWaveGen::Reset(){
  memset(&MotionNull,0,sizeof(StMotionData));
  MotionNull.ref=USHRT_MAX; MotionNull.type=MOTT_None;
  TimeMod=0;
  delete WavPad; WavPad=NULL;
  PaddleParts.clear();
  Count=0;
  Use_Awas=false;
  Waves_Regular=false;
  Waves_Spectrum=false;
  Waves_Focused=false;
  Waves_File=false;
  Waves_Solitary=false;
}

//==============================================================================
/// Creates list of paddles in vector PaddleParts.
//==============================================================================
void JWaveGen::CreatePaddleParts(unsigned n){
  StPaddleParts v;
  v.idxpaddle=0;
  v.mkbound=0;
  v.motionref=USHRT_MAX;
  v.idbegin=0;
  v.np=0;
  StMotionData m;
  memset(&m,0,sizeof(StMotionData));
  v.motiondata=m;
  v.gaugeswl=NULL;
  for(unsigned cp=0;cp<n;cp++){
    v.idxpaddle=cp;
    v.mkbound=WavPad->GetPaddle(cp)->GetMkBound();
    PaddleParts.push_back(v);
  }
}

//==============================================================================
/// Set paddle with the particle data.
//==============================================================================
bool JWaveGen::ConfigPaddleParts(word mkbound,word motionref,unsigned idbegin,unsigned np){
  bool ok=false;
  if(motionref>=255)Run_Exceptioon("The motionref value is invalid.");
  for(unsigned cp=0;cp<Count && !ok;cp++){
    if(PaddleParts[cp].motionref==USHRT_MAX && PaddleParts[cp].mkbound==mkbound){
      StPaddleParts& pp=PaddleParts[cp];
      pp.motionref=motionref;
      pp.idbegin=idbegin;
      pp.np=np;
      pp.motiondata.ref=motionref;
      pp.motiondata.mkbound=mkbound;
      pp.motiondata.idbegin=idbegin;
      pp.motiondata.count=np;
      ok=true;
    }
  }
  return(ok);
}

//==============================================================================
/// Devuelve Mkbound de paddle.
//==============================================================================
word JWaveGen::GetPaddleMkbound(unsigned cp)const{
  return(WavPad->GetPaddle(cp)->GetMkBound());
}

//==============================================================================
/// Prepares paddle movement.
//==============================================================================
void JWaveGen::InitPaddle(unsigned cp,double timemax,double timepart
  ,const StWvgDimensions& wdims0,const StWvgDimensions& wdimsbeg)
{
  if(cp>=Count)Run_Exceptioon("Paddle number is invalid.");
  if(PaddleParts[cp].motionref==USHRT_MAX)Run_Exceptioon("No moving particles associated with the paddle.");
  //-Initialise wave paddle with AWAS configuration.
  StWvDimensions awasdims0={wdims0.dp,wdims0.scell,wdims0.kernelh
    ,wdims0.massfluid,wdims0.domposmin,wdims0.domposmax
    ,wdims0.padposmin,wdims0.padposmax  
  };
  StWvDimensions awasdimsbeg={wdimsbeg.dp,wdimsbeg.scell,wdimsbeg.kernelh
    ,wdimsbeg.massfluid,wdimsbeg.domposmin,wdimsbeg.domposmax
    ,wdimsbeg.padposmin,wdimsbeg.padposmax  
  };
  WavPad->GetPaddle(cp)->Init(timemax,timepart,awasdims0,awasdimsbeg);
  const unsigned ip=PaddleParts[cp].idbegin,np=PaddleParts[cp].np;
  WavPad->GetPaddle(cp)->AddConfigInfo(fun::PrintStr("Particles: %u - %u (%u)",ip,ip+np-1,np));
}

//==============================================================================
/// Returns true when paddle uses AWAS.
//==============================================================================
bool JWaveGen::PaddleUseAwas(unsigned cp)const{ 
  return(cp<Count? WavPad->GetPaddle(cp)->GetAwasZsurf()!=NULL: false); 
}

//==============================================================================
/// Returns AWAS information to define gauge.
//==============================================================================
void JWaveGen::PaddleGetAwasInfo(unsigned cp,double coefmassdef,double massfluid
  ,double& masslimit,double& tstart,double& gdp,tdouble3& point0,tdouble3& point2)const
{
  masslimit=tstart=gdp=0;
  point0=point2=TDouble3(DBL_MAX);
  JWaveAwasZsurf* awas=WavPad->GetPaddle(cp)->GetAwasZsurf();
  if(awas){
    const double coefmass=(awas->GetCoefMassLimit()!=DBL_MAX? awas->GetCoefMassLimit(): coefmassdef);
    masslimit=(coefmass*massfluid);
    tstart=awas->GetStartAwas();
    gdp=awas->GetGaugeDp();
    point0=awas->GetGaugePosMin();
    point2=awas->GetGaugePosMax();
    awas->AddConfigInfo(fun::PrintStr("MassLimit: %f [kg] (%g*MassParticle)",masslimit,coefmass));
  }
}

//==============================================================================
/// Defines gauge for paddle AWAS.
//==============================================================================
void JWaveGen::PaddleGaugeInit(unsigned cp,void* gswl){
  if(cp>=Count)Run_Exceptioon("Paddle number is invalid.");
  PaddleParts[cp].gaugeswl=gswl;
}

//==============================================================================
/// Returns gauge for paddle AWAS (NULL when it is undefined).
//==============================================================================
void* JWaveGen::PaddleGaugeGet(unsigned cp)const{
  return(cp<Count? PaddleParts[cp].gaugeswl: NULL);
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void JWaveGen::VisuConfig(std::string txhead,std::string txfoot){
  WavPad->VisuConfig(txhead,txfoot);
}

//==============================================================================
/// Loads the last gauge results.
//==============================================================================
void JWaveGen::LoadLastGaugeResults(unsigned cp,double timestep
  ,const tfloat3& posswl,const tfloat3& point0)
{
  if(cp>=Count)Run_Exceptioon("Paddle number is invalid.");
  JWaveAwasZsurf* awas=WavPad->GetPaddle(cp)->GetAwasZsurf();
  awas->LoadLastGaugeResults(timestep,posswl,point0);
}

//==============================================================================
/// Returns new position for gauge.
//==============================================================================
void JWaveGen::GetUpdateGaugePoints(unsigned cp,bool updatepoints,tdouble3& point0
  ,tdouble3& point2)const
{
  if(cp>=Count)Run_Exceptioon("Paddle number is invalid.");
  JWaveAwasZsurf* awas=WavPad->GetPaddle(cp)->GetAwasZsurf();
  awas->UpdateGaugePoints(updatepoints,point0,point2);
}

//==============================================================================
/// Devuelve datos del movimiento lineal o matricial para el intervalo indicado.
/// Returns linear or matrix motion data for the specified interval.
//==============================================================================
const StMotionData& JWaveGen::GetMotion(bool svdata,unsigned cp,double timestep
  ,double dt)
{
  JWavePaddle* pa=WavPad->GetPaddle(cp);
  const double t=timestep+TimeMod;
  const double tini=pa->GetStart();
  const double tfin=(pa->GetDuration()? tini+pa->GetDuration(): DBL_MAX);
  if(t>=tini && t+dt<=tfin){
    const StWvPaddleMotion& mot=pa->GetMotion(svdata,t,dt);
    StMotionData& motiondata=PaddleParts[cp].motiondata;
    if(mot.type==WvMOTT_Linear){
      motiondata.type=MOTT_Linear;
      motiondata.linmov=mot.linmov;
      motiondata.linvel=mot.linvel;
    }
    else{
      motiondata.type=MOTT_Matrix;
      motiondata.matmov=mot.matmov;
    }
    return(motiondata);
  }
  return(GetMotionNull());
}

//==============================================================================
/// Devuelve datos del movimiento lineal o matricial para el intervalo indicado.
/// Returns linear or matrix motion data for the specified interval.
//==============================================================================
const StMotionData& JWaveGen::GetMotionAce(bool svdata,unsigned cp,double timestep
  ,double dt)
{
  JWavePaddle* pa=WavPad->GetPaddle(cp);
  const StWvPaddleMotion& mot=pa->GetMotionAce(svdata,timestep+TimeMod,dt);
  StMotionData& motiondata=PaddleParts[cp].motiondata;
  if(mot.type==WvMOTT_Linear){
    motiondata.type=MOTT_Linear;
    motiondata.linmov=mot.linmov;
    motiondata.linvel=mot.linvel;
    motiondata.linace=mot.linace;
  }
  else{
    motiondata.type=MOTT_Matrix;
    motiondata.matmov=mot.matmov;
    motiondata.matmov2=mot.matmov2;
  }
  return(motiondata);
}

