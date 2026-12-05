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

#include "JWavePaddleSol.h"
#include "Functions.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "JTimeControl.h"
#include "JSaveCsv2.h"
//
#include <cstring>
#include <cfloat>
#include <cmath>
//#include <cstdlib>
//#include <climits>
//#include <iostream>
//#include <fstream>

using namespace std;

//##############################################################################
//# JWavePaddleSolitary
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JWavePaddleSolitary::JWavePaddleSolitary(JLog2 *log,TpPaddle type,TpWaves wavetype,word mkbound
  ,TpSolitary theory,double gravity,double depth,const JWavePaddleSolitary::StSolWavesConfig &configwaves
  ,double start,tdouble3 pistondir
  ,const std::vector<StWvSaveMotion> &svmotion)
  :JWavePaddle(log,type,wavetype,mkbound,gravity,depth,0,false
  ,0,start,0,svmotion,pistondir,TDouble3(0),TDouble3(0))
  ,Theory(theory),WaveCount(configwaves.wavescount)
{
  ClassName="JWavePaddleSolitary";
  //-Basic vars.
  memset(StartCoef   ,0,sizeof(double)*MAXWAVES);
  memset(WaveHeight  ,0,sizeof(double)*MAXWAVES);
  memset(DurationCoef,0,sizeof(double)*MAXWAVES);
  for(unsigned w=0;w<WaveCount;w++){
    StartCoef   [w]=configwaves.startcoef[w];
    WaveHeight  [w]=configwaves.waveheight[w];
    DurationCoef[w]=configwaves.durationcoef[w];
  }
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWavePaddleSolitary::Reset(){
  JWavePaddle::Reset();
  memset(CteBeta     ,0,sizeof(double)*MAXWAVES);
  memset(CteCkdv     ,0,sizeof(double)*MAXWAVES);
  memset(CteTf       ,0,sizeof(double)*MAXWAVES);
  memset(WaveLength  ,0,sizeof(double)*MAXWAVES);
  memset(Celerity    ,0,sizeof(double)*MAXWAVES);
  memset(GenTime     ,0,sizeof(double)*MAXWAVES);
  memset(Stroke      ,0,sizeof(double)*MAXWAVES);
  memset(Amplitude   ,0,sizeof(double)*MAXWAVES);
  memset(TimeStart   ,0,sizeof(double)*MAXWAVES);
  memset(TimeOver    ,0,sizeof(double)*MAXWAVES);
  memset(TimeFinish  ,0,sizeof(double)*MAXWAVES);
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JWavePaddleSolitary::GetConfig(std::vector<std::string> &lines,bool full)const{
  JWavePaddle::GetConfig(lines,full);
  lines.push_back(string("WaveTheory: ")+GetSolitaryName(Theory));
  lines.push_back(fun::PrintStr("WaveCount: %u",WaveCount));
  if(WaveCount==1){
    lines.push_back(fun::PrintStr("WaveHeight: %g [m]"    ,WaveHeight  [0]));
    lines.push_back(fun::PrintStr("WaveLength: %g [m]"    ,WaveLength  [0]));
    lines.push_back(fun::PrintStr("Celerity: %g [m/s]"    ,Celerity    [0]));
    lines.push_back(fun::PrintStr("DurationCoef: %g"      ,DurationCoef[0]));
    lines.push_back(fun::PrintStr("GenerationTime: %g [s]",GenTime     [0]));
    lines.push_back(fun::PrintStr("Stroke: %g [m]"        ,Stroke      [0]));
    lines.push_back(fun::PrintStr("Amplitude: %g [m]"     ,Amplitude   [0]));
    lines.push_back(fun::PrintStr("TimeStart: %g [s]"     ,TimeStart   [0]));
    lines.push_back(fun::PrintStr("TimeOver: %g [s]"      ,TimeOver    [0]));
    lines.push_back(fun::PrintStr("TimeFinish: %g [s]"    ,TimeFinish  [0]));
  }
  else{
    const unsigned nfields=10;
    string values[nfields];
    string value[nfields];
    for(unsigned w=0;w<WaveCount;w++){
      value[0]=fun::DoubleStr(WaveHeight  [w]);
      value[1]=fun::DoubleStr(WaveLength  [w]);
      value[2]=fun::DoubleStr(Celerity    [w]);
      value[3]=fun::DoubleStr(DurationCoef[w]);
      value[4]=fun::DoubleStr(GenTime     [w]);
      value[5]=fun::DoubleStr(Stroke      [w]);
      value[6]=fun::DoubleStr(Amplitude   [w]);
      value[7]=fun::DoubleStr(TimeStart   [w]);
      value[8]=fun::DoubleStr(TimeOver    [w]);
      value[9]=fun::DoubleStr(TimeFinish  [w]);
      unsigned smax=0;
      for(unsigned c=0;c<nfields;c++){
        value[c]=value[c];
        smax=max(smax,unsigned(value[c].size()));
      }
      //-Inserta espacios para igualar tamanhos y guarda resultado.
      for(unsigned c=0;c<nfields;c++){
        while(unsigned(value[c].size())<smax)value[c]=string(" ")+value[c];
        values[c]=values[c]+(w? ",": "")+value[c];
      }
    }
    lines.push_back(string("WaveHeight....: ")+values[0]+" [m]");
    lines.push_back(string("WaveLength....: ")+values[1]+" [m]");
    lines.push_back(string("Celerity......: ")+values[2]+" [m/s]");
    lines.push_back(string("DurationCoef..: ")+values[3]+" [1]");
    lines.push_back(string("GenerationTime: ")+values[4]+" [s]");
    lines.push_back(string("Stroke........: ")+values[5]+" [m]");
    lines.push_back(string("Amplitude.....: ")+values[6]+" [m]");
    lines.push_back(string("TimeStart.....: ")+values[7]+" [s]");
    lines.push_back(string("TimeOver......: ")+values[8]+" [s]");
    lines.push_back(string("TimeFinish....: ")+values[9]+" [s]");
  }
  if(full){
    for(unsigned c=0;c<unsigned(ExtraInfo.size());c++)lines.push_back(ExtraInfo[c]);
  }
}

//==============================================================================
// Prepara movimiento de paddle.
//==============================================================================
void JWavePaddleSolitary::InitBasic(double timemax,double timeout){
  CheckConfig();
  if(Type!=PADDLE_Piston)Run_Exceptioon("Flap paddle is invalid for solitary wave generation.");
  if(Type!=PADDLE_Piston && Type!=PADDLE_Flap)Run_Exceptioon("Paddle type is invalid.");
  TimeMax=timemax; TimeOut=timeout;
  ConfigTimeMax(timemax);
  //-Calcula datos de ola.
  if(Theory==TPSOL_Serre || Theory==TPSOL_Goring || Theory==TPSOL_Clamond){
    for(unsigned w=0;w<WaveCount;w++){
      const double bb0=(Theory==TPSOL_Serre? 4.*Depth*Depth*(Depth+WaveHeight[w]): 4.*Depth*Depth*Depth);
      CteBeta[w]=2.*sqrt((WaveHeight[w]*3)/bb0);
      CteCkdv[w]=sqrt(Gravity*Depth)*(1.+WaveHeight[w]*0.5/Depth);
      WaveLength[w]=4.*PI/CteBeta[w];
      Celerity[w]=sqrt(Gravity*(WaveHeight[w]+Depth));
      if(Theory==TPSOL_Serre){
        Stroke[w]=4.*sqrt(WaveHeight[w]*(WaveHeight[w]+Depth)/3);
        CteTf[w]=2./(CteBeta[w]*CteCkdv[w]) * (3.8 + WaveHeight[w]/Depth)*DurationCoef[w]; 
      }
      else if(Theory==TPSOL_Goring){
        CteTf[w]=2./(CteBeta[w]*Celerity[w])*(3.8 + WaveHeight[w]/Depth)*DurationCoef[w];
        //Stroke[w]=4.*sqrt((WaveHeight[w]*Depth)/3);
        Stroke[w]=-2.*CalcGoringImplicitX(Depth,WaveHeight[w],0,CteBeta[w]/2.,Celerity[w],CteTf[w],0,0);
      }
      else if(Theory==TPSOL_Clamond){
        Stroke[w]=4.*sqrt((WaveHeight[w]*Depth)/3);
        CteTf[w]=2./(CteBeta[w]*CteCkdv[w]) * (3.8 + WaveHeight[w]/Depth)*DurationCoef[w]; 
      }
      Amplitude[w]=Stroke[w]/2.;
      GenTime[w]=CteTf[w]*2.;
      TimeStart[w]=(w==0? 0: TimeStart[w-1]+GenTime[w-1]*StartCoef[w]);
      TimeOver[w]=TimeFinish[w]=TimeStart[w]+GenTime[w];
      if(w)TimeOver[w-1]=min(TimeFinish[w-1],TimeStart[w]);
    }
    //-Comprueba solapamiento de mas de 2 olas.
    for(unsigned w=0;w<WaveCount;w++){
      unsigned nw=0;
      for(unsigned w2=w+1;w2<WaveCount;w2++)if(TimeStart[w2]<TimeFinish[w])nw++;
      //Log->Printf("------> w:%d nw:%d",w,nw);
      if(nw>1)Run_Exceptioon("Overlapping between three or more waves is not allowed.");
    }
  }
  else Run_Exceptioon("Theory for solitary wave is invalid.");
  SaveMotions();
}

//==============================================================================
// Prepara movimiento de paddle con opcion de usar AWAS.
//==============================================================================
void JWavePaddleSolitary::Init(double timemax,double timeout
  ,const StWvDimensions& awasdims0,const StWvDimensions& awasdimsbeg)
{
  InitBasic(timemax,timeout);
}



//==============================================================================
// Devuelve valor de desplazamiento calculado con la teoria de Goring de forma 
// implicita.
// Si amplitude es cero se calcula con la formula tipica.
// El valor de df se le resta a t0 (para usar t=[0,df*2].
// El valor de xmin se le resta a x (para obtener x=[0,stroke].
//==============================================================================
double JWavePaddleSolitary::CalcGoringImplicitX(double depth,double waveheight,double amplitude,double k,double c,double df,double xmin,double t0)const{
  const double t=t0-df;
  //printf("\nt:%f\n",t);
  const double a=waveheight/(depth*k);
  const double b=k*c*t;
  double x0=-(amplitude? amplitude: 2*sqrt(waveheight*depth/3.))*1.1;
  double x2=-x0;
  double rx0=a*tanh(b-k*x0);
  double rx2=a*tanh(b-k*x2);
  double er0=rx0-x0;
  double er2=rx2-x2;
  double x1=0;
  const unsigned nc=6; //-Suficiente para reducir el error a 1e16.
  for(unsigned c=0;c<nc;c++){
    //printf("x0:%f rx0:%f er0:%f aer0:%f\n",x0,rx0,er0,abs(er0));
    //printf("x2:%f rx2:%f er2:%f aer2:%f\n",x2,rx2,er2,abs(er2));
    const double fx1=-er0/(er2-er0);
    x1=fx1*(x2-x0)+x0;
    if(x1!=x1){
      x1=(abs(er0)<abs(er2)? x0: x2);
      c=nc;
    }
    else if(abs(er0)>abs(er2)){
      x0=x1;
      rx0=a*tanh(b-k*x0);
      er0=rx0-x0;
    }
    else{
      x2=x1;
      rx2=a*tanh(b-k*x2);
      er2=rx2-x2;
    }
  }
  //const double error=x1-(a*tanh(b-k*x1)); //-Error en calculo de X.
  return(x1-xmin);
}

//==============================================================================
// Calcula posicion de paddle para una ola empezando en t=0.
//==============================================================================
double JWavePaddleSolitary::CalcPositionWave(unsigned w,double time)const{
  double pos=0;
  if(time>GenTime[w])time=GenTime[w];
  if(Theory==TPSOL_Serre){
    const double aa=2.*WaveHeight[w]/CteBeta[w];
    const double th=tanh(CteBeta[w]*Celerity[w]*(time-CteTf[w])/2.);
    pos=aa * th /(Depth + WaveHeight[w]*(1-(th*th))) + Amplitude[w]; 
  }
  else if(Theory==TPSOL_Goring){
    pos=CalcGoringImplicitX(Depth,WaveHeight[w],Amplitude[w],CteBeta[w]/2.,Celerity[w],CteTf[w],-Amplitude[w],time);
  }
  else if(Theory==TPSOL_Clamond){
    pos=(Amplitude[w] * tanh(CteBeta[w] * CteCkdv[w] * (time-CteTf[w])/2.)) + Amplitude[w];
  }
  return(pos);
}

//==============================================================================
// Calcula posicion de paddle en el intante indicado.
//==============================================================================
double JWavePaddleSolitary::CalcPosition(double time)const{
  double pos=0;
  if(time>=Start){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    unsigned w=0;
    for(;w+1<WaveCount && time>=TimeStart[w+1];w++)pos+=Stroke[w];
//double pos0=pos,sw00=-1;
    const double sw=CalcPositionWave(w,time-TimeStart[w]);
    if(w && time>=TimeOver[w-1] && time<TimeFinish[w-1]){//-Solapamiento con la anterior.
      const double sw0=CalcPositionWave(w-1,time-TimeStart[w-1]);
//sw00=sw0;
      const double tfactor=(time-TimeOver[w-1])/(TimeFinish[w-1]-TimeOver[w-1]);
//      Log->Printf("+----------> tf:%f pos:%f sw:%f sw0:%f",tfactor,pos,sw,(sw0-Stroke[w-1]));
      pos+=(tfactor*(sw)+(1-tfactor)*(sw0-Stroke[w-1]));
    }
    else pos+=sw;
//    Log->Printf("+> t:%f w:%d, pos:%f (%f+%f) sw:%f sw0:%f",time,w,pos,pos0,pos-pos0,sw,sw00);
  }
  return(pos);
}

//==============================================================================
// Calcula elevacion del fluido en el intante y posicion indicada.
//==============================================================================
double JWavePaddleSolitary::CalcElevation(double time,double x,bool order2)const{
  double ele=0;
  if(WaveCount==1 && time>=Start && time<=TimeEnd){//-Solo cuando se trata de una ola.
    const unsigned w=0; //-Primera ola.
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    const double xx=x-Amplitude[w]; //-Calcula x respecto al centro de generacion de la ola.
    const double theta=Celerity[w]*(time-CteTf[w])-xx;
    const double cos_h=cosh(CteBeta[w]*theta/2.);
    ele=WaveHeight[w]/(cos_h*cos_h);
  }
  return(ele);
}

//==============================================================================
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//==============================================================================
tdouble3 JWavePaddleSolitary::CalcVelocity(double time,double x,double z)const{
  tdouble3 vel=TDouble3(0);
  if(time>=Start && time<=TimeEnd){
    time-=Start;
    if(Duration && time>Duration)time=Duration;
    Log->PrintWarning("CalcVelocity for solitary wave is not yet implemented...");
  }
  return(vel);
}

//==============================================================================
// Saves CSV files with motion, elevation and velocity.
//==============================================================================
void JWavePaddleSolitary::SaveMotions()const{
  const unsigned n=unsigned(VecSvMotion.size());
  if(n==1)SaveMotion(-1,VecSvMotion[0]);
  else for(unsigned c=0;c<n;c++)SaveMotion(c,VecSvMotion[c]);
}

//==============================================================================
// Saves CSV file with motion, elevation and velocity.
//==============================================================================
void JWavePaddleSolitary::SaveMotion(int num,StWvSaveMotion sv)const{
  if(!sv.ttime)sv.ttime=TimeMax;
  if(!sv.dt)sv.dt=TimeOut;
  const string file=(num>=0? fun::FileNameSec(GetFileNameBase()+".csv",unsigned(num)): GetFileNameBase()+".csv");
  Log->Print(fun::TextWithShortFileName("**Saving motion paddle in ","",file,78));
  Log->AddFileInfo(file,"Saves motion paddle, elevation and fluid velocity for solitary waves.");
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
  scsv << "Time [s]" << (Type==PADDLE_Piston? "Position [m]": "Angle [deg]") << "Elevation [m]";
  if(svvel)scsv << "Velx [m/s];Velz [m/s]";
  scsv << jcsv::Endl(); 
  //-Graba detalle.
  scsv.SetData();
  if(Start!=0){
    if(svvel)scsv << "0;0;0;0;0" << jcsv::Endl(); 
    else     scsv << "0;0;0" << jcsv::Endl(); 
  }
  JTimeControl tc(5,60);
  for(unsigned ct=0;ct<=nt;ct++){
    double t=Start+dt*ct;
    double pos=CalcPosition(t);
    double ele=CalcElevation(t,xpos,false);
    tdouble3 vel=TDouble3(0);
    if(svvel)vel=CalcVelocity(t,xpos,zpos);
    if(svvel)scsv << t << pos << ele << vel.x << vel.z << jcsv::Endl(); 
    else     scsv << t << pos << ele << jcsv::Endl(); 
    if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish(double(ct)/double(nt+1)));
  }
  //-Graba y cierra fichero.
  scsv.SaveData(true);
  //-Graba fichero con WaveHeight.
  SaveWaveHeight();
}

//==============================================================================
// Graba fichero csv con wave height in x domain.
//==============================================================================
void JWavePaddleSolitary::SaveWaveHeight()const{
  const string file=GetFileNameBase()+"_WaveHeight.csv";
  Log->Print(fun::TextWithShortFileName("**Saving wave height in ","",file,78));
  Log->AddFileInfo(file,"Saves solitary wave height.");
  jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
  //-Graba cabecera.
  scsv.SetHead();
  //-Graba informacion general.
  std::vector<std::string> lines;
  GetConfig(lines);
  for(unsigned i=0;i<unsigned(lines.size());i++)scsv << lines[i] << jcsv::Endl();
  scsv << jcsv::Endl();
  //-Graba wave height.
  if(WaveCount==1)scsv << "X [m];Elevation [m]" << jcsv::Endl();
  else{
    for(unsigned w=0;w<WaveCount;w++)scsv << fun::PrintStr("X%u [m];Elevation%u [m]",w+1,w+1);
    scsv << jcsv::Endl();
  }
  for(int c=-100;c<=100;c++){
    for(unsigned w=0;w<WaveCount;w++){
      const double x=WaveLength[w]/200*c;
      const double eta=WaveHeight[w]/pow(cosh(CteBeta[w]*(Celerity[w]*0-x)/2),2.);
      scsv << x << eta;
    }
    scsv << jcsv::Endl();
  }
  //-Graba y cierra fichero.
  scsv.SaveData(true);
}

//==============================================================================
// Devuelve datos del movimiento para el intervalo indicado.
//==============================================================================
const StWvPaddleMotion& JWavePaddleSolitary::GetMotion(bool svdata,double timestep,double dt){
  MotionDat.type=(Type==PADDLE_Piston? WvMOTT_Linear: WvMOTT_Matrix);
  const double pos0=(timestep==LastTime? LastPos: CalcPosition(timestep));
  //double pos0=CalcPosition(timestep);
  LastTime=timestep+dt;
  LastPos=CalcPosition(LastTime);
  const double mov1dt=(LastPos-pos0);
  if(MotionDat.type==WvMOTT_Linear){
    MotionDat.linmov=PistonDir*TDouble3(mov1dt);
    MotionDat.linvel=(PistonDir*(mov1dt/dt));
  }
  else Run_Exceptioon("Type of paddle invalid for solitary wave.");
  return(MotionDat);
}

//==============================================================================
// Devuelve datos del movimiento para el intervalo indicado.
//==============================================================================
const StWvPaddleMotion& JWavePaddleSolitary::GetMotionAce(bool svdata
  ,double timestep,double dt)
{
  MotionDat.type=(Type==PADDLE_Piston? WvMOTT_Linear: WvMOTT_Matrix);
  const double pos0=(timestep==LastTime? LastPos: CalcPosition(timestep));
  LastTime=timestep+dt;
  LastPos=CalcPosition(LastTime);
  const double pos2=CalcPosition(LastTime+dt);
  const double mov1dt=(LastPos-pos0);
  const double mov2dt=(pos2-pos0);
  if(MotionDat.type==WvMOTT_Linear){
    MotionDat.linmov=PistonDir*TDouble3(mov1dt);
    MotionDat.linvel=(PistonDir*(mov2dt/(dt+dt)));
    MotionDat.linace=(PistonDir*((mov2dt-mov1dt-mov1dt)/(dt*dt)));
  }
  else Run_Exceptioon("Type of paddle invalid for solitary wave.");
  return(MotionDat);
}




