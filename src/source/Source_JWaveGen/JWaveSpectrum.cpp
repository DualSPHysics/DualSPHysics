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

#include "JWaveSpectrum.h"
#include "JWaveSpectrumGpu.h"
#include "JWaveRegular.h"
#include "JWaveDiscretise.h"
#include "OmpDefs.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "Functions.h"
#include "FunctionsMath.h"
#include "JTimeControl.h"
#include "JReadCsv.h"
#include "JSaveCsv2.h"
#include "randomc.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <iostream>
#include <fstream>
#include <algorithm>

using namespace std;

//#define DBG_OLDCODE  //-Activa la generacion de 2nd orden antigua.
//#define DBG_USEDATA  //-Usa datos de olas predefinidos externamente (ver CreateWithData()).

//##############################################################################
//# JWaveSpectrum
//##############################################################################
//==============================================================================
// Constructor de objeto.
//==============================================================================
JWaveSpectrum::JWaveSpectrum(bool useomp,bool usegpu,JLog2 *log,std::string filename
  ,bool piston,bool jonswap,TpDiscret discret,bool wave2ndorder
  ,double waveheights,double waveperiodp,double gainstroke,double peakcoef
  ,double gravity,double depth,double variabledraft)
  :UseOmp(useomp),UseGpu(usegpu),Log(log),FileName(filename)
  ,Piston(piston),Jonswap(jonswap),Discret(discret),Wave2ndOrder(wave2ndorder)
  ,WaveHeights(waveheights),WavePeriodp(waveperiodp),GainStroke(gainstroke),PeakCoef(peakcoef)
  ,Gravity(fabs(gravity)),Depth(depth),VariableDraft(variabledraft),SqrtGDepth(sqrt(fabs(gravity)/depth))
{
  ClassName="JWaveSpectrum";
  WaveFreqSize=NULL; WaveFang=NULL; WaveAmp=NULL; WavePhase=NULL; WaveStroke=NULL; WaveLength=NULL;
  WaveCoefA=NULL;   WaveCoefB=NULL;  
  SizeWaveCoefs=0;  Order2Waves=NULL; Order2CoefsEta=NULL; Order2CoefsPos=NULL;
  SpectrumGpu=NULL;
  if(UseGpu)SpectrumGpu=new JWaveSpectrumGpu();
  Reset();
}

//==============================================================================
// Destructor.
//==============================================================================
JWaveSpectrum::~JWaveSpectrum(){
  DestructorActive=true;
  Reset();
  delete SpectrumGpu; SpectrumGpu=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWaveSpectrum::Reset(){
  RandomSeed=0;
  FreqMin=FreqMax=0;
  FreeMemoryWaves();
}

//==============================================================================
// Libera memoria de waves basicas.
//==============================================================================
void JWaveSpectrum::FreeMemoryWaves(){
  WaveCount=0;
  delete[] WaveFreqSize;   WaveFreqSize=NULL;
  delete[] WaveFang;       WaveFang=NULL;
  delete[] WaveAmp;        WaveAmp=NULL;
  delete[] WavePhase;      WavePhase=NULL;
  delete[] WaveStroke;     WaveStroke=NULL;
  delete[] WaveLength;     WaveLength=NULL;
  delete[] WaveCoefA;      WaveCoefA=NULL;
  delete[] WaveCoefB;      WaveCoefB=NULL;
  delete[] Order2Waves;    Order2Waves=NULL;  
  delete[] Order2CoefsEta; Order2CoefsEta=NULL;  
  delete[] Order2CoefsPos; Order2CoefsPos=NULL;  
  if(SpectrumGpu)SpectrumGpu->FreeMemoryGpu();
  SizeWaveCoefs=0;
}

//==============================================================================
// Libera memoria para waves basicas.
//==============================================================================
void JWaveSpectrum::AllocMemoryWaves(unsigned wavecount){
  FreeMemoryWaves();
  WaveCount=wavecount;
  try{
    WaveFreqSize=new double[WaveCount];
    WaveFang    =new double[WaveCount];
    WaveAmp     =new double[WaveCount];
    WavePhase   =new double[WaveCount];
    WaveStroke  =new double[WaveCount];
    WaveLength  =new double[WaveCount];
    WaveCoefA   =new double[WaveCount];
    WaveCoefB   =new double[WaveCount];
    SizeWaveCoefs=(WaveCount>1? (WaveCount-1)*(WaveCount-1) - (WaveCount-2)*(WaveCount-1)/2: 0);
    Order2Waves   =new StWvOrder2Waves[SizeWaveCoefs];
    Order2CoefsEta=new StWvCoefOrder2e[SizeWaveCoefs];
    Order2CoefsPos=new StWvCoefOrder2x[SizeWaveCoefs];
  }
  catch(const std::bad_alloc){
    Run_Exceptioon("Cannot allocate the requested memory.");
  }
  if(SpectrumGpu)SpectrumGpu->AllocMemoryGpu(SizeWaveCoefs);
}

//==============================================================================
// Crea olas base para generar serie irregular.
//==============================================================================
void JWaveSpectrum::CreateWaves(unsigned nwaves,unsigned randomseed){
  RandomSeed=randomseed;

  //-Reserva memoria para olas basicas.
  AllocMemoryWaves(nwaves);

  //-Discretiza el dominio de frecuencia segun Discret mode y obtiene frecuencia de cada ola.
  JWaveDiscretise wdiscret(Log,Jonswap,Discret,WaveHeights,WavePeriodp,PeakCoef);
  wdiscret.DiscretiseWaves(WaveCount,RandomSeed);
  FreqMin=wdiscret.GetFreqMin();
  FreqMax=wdiscret.GetFreqMax();
  const double* wavefs=wdiscret.GetWaveFreqSize();
  const double* wavef=wdiscret.GetWaveFreq();

  //-Asigna fases aleatorias.
  RandomSeed=randomseed;
  CRandomMersenne RanGen(RandomSeed);
  for(unsigned c=0;c<WaveCount;c++)WavePhase[c]=(RandomSeed? TWOPI*RanGen.Random(): 0);

  //-Calcula resto datos de la olas.
  for(unsigned c=0;c<WaveCount;c++){
    const double fs=wavefs[c];
    const double fi=wavef[c];
    WaveFang[c]    =TWOPI*fi;  //-Angular frequency of each linear component.
    const double sigma=JWaveDiscretise::CalcFrequencyEnergy(Jonswap,fi,WaveHeights,WavePeriodp,PeakCoef)*fs;
    WaveAmp[c]     =sqrt(2.*sigma);
    WaveCoefA[c]   =2.0*cos(WavePhase[c])*sqrt(sigma)/sqrt(2.); 
    WaveCoefB[c]   =2.0*sin(WavePhase[c])*sqrt(sigma)/sqrt(2.);
    //WaveSigma=CalcFrequencyEnergy(Jonswap,fi,WaveHeights,WavePeriodp,PeakCoef)*fs;
    //WavePhase[c]   =0; //TWOPI/nf*i;
    WaveLength[c]  =JWaveRegular::CalcWaveLength(Gravity,Depth,1./fi);
    WaveStroke[c]  =JWaveRegular::Calc_Stroke(Piston,WaveAmp[c]*2,1./fi,Gravity,Depth,VariableDraft,WaveLength[c],GainStroke);
    //Log->Printf("CreateWaves--> fi:%f T:%f",fi,1./fi);
    //Log->Printf("CreateWaves--> WavePhase:%f",WavePhase[c]);
    //Log->Printf("CreateWaves--> WaveStroke:%f",WaveStroke[c]);
    //Log->Printf("CreateWaves--> WaveLength:%f",WaveLength[c]);
  }

  #ifdef DBG_USEDATA
    CreateWithData();
  #endif
  //-Calcula coeficientes de 2nd orden para cada combinacion de olas.
  ComputeWaveCoefs();
  //if(1){ StWvSaveSerie sv={0,20.,0.04,0}; SaveCsvSerie(FileName+"_dg_Elevation.csv",true,sv); }
}

//==============================================================================
// Crea olas base a partir de datos (Debug).
//==============================================================================
void JWaveSpectrum::CreateWithData(){
  //const string filectes="D:/JAR/TallerC4/_DataCasesBi4_/IrregularNew/w3_2/components.csv";
  const string filectes="D:/JAR/TallerC4/_DataCasesBi4_/IrregularNew/w256/components.csv";
  JReadCsv csv;
  csv.LoadFile(filectes);
  const unsigned nrows=csv.Rows();
  const unsigned nw=nrows;
  Log->Print("\n**** Olas creadas a partir de fichero CSV con componentes ****");
  Log->Printf("CreateWithData> file:[%s]",filectes.c_str());
  Log->Printf("CreateWithData> Waves:%d \n",nw);
  if(WaveCount!=nw)Run_Exceptioon(fun::PrintStr("El numero de olas definidas en el CSV no coincide con el %d del XML.",WaveCount));
  //-Carga datos de fichero CSV.
  for(unsigned c=0;c<nw;c++){
    const unsigned r=c+1;
    WaveFreqSize[c]=0;
    WaveAmp     [c]=csv.GetValueDouble(r,1);
    WaveFang    [c]=csv.GetValueDouble(r,2);
    WaveLength  [c]=csv.GetValueDouble(r,3);
    WavePhase   [c]=csv.GetValueDouble(r,4);
    WaveStroke  [c]=csv.GetValueDouble(r,5);
    WaveCoefA   [c]=csv.GetValueDouble(r,6);
    WaveCoefB   [c]=csv.GetValueDouble(r,7);
    //-Da casi el mismo resultado.
    //const double sigma=WaveAmp[c]*WaveAmp[c]/2.;  
    //WaveCoefA[c]   =2.0*cos(WavePhase[c])*sqrt(sigma)/sqrt(2); 
    //WaveCoefB[c]   =2.0*sin(WavePhase[c])*sqrt(sigma)/sqrt(2);
  }
  /*
  const unsigned nw=30;
  const double fang  [nw]={3.3097,3.6117,3.9138,4.2158,4.5178,4.8199,5.1219,5.424,5.726,6.028,6.3301,6.6321,6.9342,7.2362,7.5382,7.8403,8.1423,8.4444,8.7464,9.0484,9.3505,9.6525,9.9546,10.257,10.559,10.861,11.163,11.465,11.767,12.069};
  const double amp   [nw]={0.0016976,0.0044655,0.0064257,0.0085541,0.012282,0.015533,0.013597,0.010243,0.0081919,0.0072043,0.0065943,0.0060758,0.0055937,0.0051458,0.0047337,0.0043573,0.0040149,0.0037042,0.0034227,0.0031675,0.0029362,0.0027264,0.0025358,0.0023624,0.0022045,0.0020604,0.0019288,0.0018083,0.0016978,0.0015963};
  const double phase [nw]={2.7409,2.2938,4.3906,0.90001,2.471,3.1728,5.1257,0.68855,5.5919,5.7939,3.8069,2.7842,4.6997,2.1374,3.6185,3.69,3.5728,0.93261,6.0591,3.6849,5.9777,3.6762,0.55608,1.5113,5.9375,0.68898,0.1551,5.3698,1.2782,0.48467};
  const double stroke[nw]={0.0058854,0.014057,0.018485,0.022609,0.029964,0.035123,0.0286,0.020109,0.015058,0.012438,0.010726,0.0093399,0.0081528,0.0071354,0.0062674,0.0055293,0.0049025,0.00437,0.0039172,0.0035312,0.0032009,0.002917,0.0026716,0.0024581,0.0022713,0.0021065,0.0019603,0.0018296,0.001712,0.0016057};
  const double length[nw]={2.9338,2.6612,2.4284,2.227,2.0506,1.8946,1.7554,1.6303,1.5171,1.414,1.3197,1.2332,1.1534,1.0797,1.0115,0.94825,0.88959,0.83516,0.78466,0.73783,0.69442,0.6542,0.61695,0.58248,0.55056,0.52101,0.49364,0.46827,0.44474,0.4229};
  */
  /*
  const unsigned nw=3;
  const double amp   [nw]={0.032313,0.01436,0.0067383};
  const double fang  [nw]={4.6689,7.6893,10.71};
  const double length[nw]={1.9703,0.97927,0.5355};
  const double phase [nw]={3.191,0.53731,1.6492};
  const double stroke[nw]={0.075858,0.018605,0.006914};
  const double a1[nw]={-0.032274,0.012337,-0.00052776};
  const double b1[nw]={-0.0015959,0.00735,0.0067176};
  if(WaveCount!=nw)Run_Exceptioon("El numero de olas no es 30.");
  Log->Print("\n**** Olas creadas a partir de datos fijos de CreateWithData() ****\n");
  memset(WaveFreqSize,0,sizeof(double)*WaveCount);
  memcpy(WaveFang  ,fang  ,sizeof(double)*WaveCount);
  memcpy(WaveAmp   ,amp   ,sizeof(double)*WaveCount);
  memcpy(WavePhase ,phase ,sizeof(double)*WaveCount);
  memcpy(WaveStroke,stroke,sizeof(double)*WaveCount);
  memcpy(WaveLength,length,sizeof(double)*WaveCount);
  memcpy(WaveCoefA,a1,sizeof(double)*WaveCount);
  memcpy(WaveCoefB,b1,sizeof(double)*WaveCount);
  */
}

//==============================================================================
// Genera CSV con wave energy density spectra de un rango de frecuencias.
//==============================================================================
void JWaveSpectrum::SaveCsvEnergy(std::string file){
  JWaveDiscretise wdiscret(Log,Jonswap,Discret,WaveHeights,WavePeriodp,PeakCoef);
  wdiscret.DiscretiseWaves(WaveCount,RandomSeed);
  wdiscret.SaveCsvEnergy(file);
}

//==============================================================================
// Genera CSV con la elevacion y movimiento de piston o flap de la serie de olas.
//==============================================================================
void JWaveSpectrum::SaveCsvSerie(std::string file,bool basicwaves,StWvSaveSerie sv){
  if(!WaveCount)Run_Exceptioon("Number of waves is undefined.");
  Log->Print(fun::TextWithShortFileName("**Saving elevation series in ","",file,78));
  if(!sv.dt)Run_Exceptioon("Dt value is invalid.");
  const bool o2=true;
  Log->AddFileInfo(file,"Saves elevation and paddle motion of a irregular wave serie.");
  jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
  //-Saves head.
  scsv.SetHead();
  //-Saves basic information.
  scsv << fun::PrintStr("Type of paddle: %s",(Piston? "Piston - Spectrum": "Flap - Spectrum")) << jcsv::Endl();
  scsv << fun::PrintStr("Spectrum: %s",(Jonswap? "JONSWAP": "Pierson-Moskowitz")) << jcsv::Endl();
  scsv << fun::PrintStr("Discretization: %s",GetNameDiscretization(Discret)) << jcsv::Endl();
  scsv << fun::PrintStr("Number of basic waves: %u",WaveCount) << jcsv::Endl();
  scsv << fun::PrintStr("Wave order generation: %s",(Wave2ndOrder? "2nd": "1st")) << jcsv::Endl();
  scsv << fun::PrintStr("WaveHeight-significant: %g [m]",WaveHeights) << jcsv::Endl();
  scsv << fun::PrintStr("WavePeriod-peak: %g [s]",WavePeriodp) << jcsv::Endl();
  scsv << fun::PrintStr("GainStroke: %g",GainStroke) << jcsv::Endl();
  if(Jonswap)scsv << fun::PrintStr("Peak coefficient: %g",PeakCoef) << jcsv::Endl();
  else       scsv << fun::PrintStr("Peak coefficient: NONE") << jcsv::Endl();
  scsv << fun::PrintStr("Random seed: %u",RandomSeed) << jcsv::Endl();
  scsv << fun::PrintStr("Frequency range: %g - %g [Hz]",FreqMin,FreqMax) << jcsv::Endl();
  scsv << fun::PrintStr("Gravity: %g [m/s^2]",Gravity) << jcsv::Endl();
  if(Piston)scsv << fun::PrintStr("Depth: %g [m]",Depth) << jcsv::Endl();
  else      scsv << fun::PrintStr("Depth: %g [m]  (VariableDraft: %g [m])",Depth,VariableDraft) << jcsv::Endl();
  scsv << fun::PrintStr("SaveSerie: [tmin:%g [s]  tmax:%g [s]  dt:%g [s]  xpos:%g [m]]",sv.tmin,sv.tmax,sv.dt,sv.xpos) << jcsv::Endl();
  scsv << jcsv::Endl();
  //-Saves head line.
  scsv << "Time [s]";
  if(basicwaves)for(unsigned c=0;c<WaveCount;c++)scsv << fun::PrintStr("elevation_%d [m]",c);
  if(o2)scsv << "elevation_o1 [m]" << "elevation_o2 [m]";
  else  scsv << "elevation_o1 [m]";
  if(Piston)scsv << "pistonpos [m]" << jcsv::Endl();
  else      scsv << "flapangle [deg]" << jcsv::Endl();
  //-Saves data.
  JTimeControl tc(5,60);
  //JTimer timer; timer.Start();  
  for(double t=sv.tmin;t<sv.tmax+sv.dt;t+=sv.dt){
    scsv << jcsv::Fmt(jcsv::TpDouble1) << t;
    if(basicwaves)for(unsigned c=0;c<WaveCount;c++){
      double elevation=WaveAmp[c]*cos(WaveFang[c]*t+WavePhase[c]);   //<---Estaba mal, usaba sin() en lugar de cos().
      scsv << elevation;
    }
    const double eta1=CalcElevation(t,sv.xpos,false);
    const double eta2=(o2? CalcElevation(t,sv.xpos,true): 0);
    const double mov=CalcPosition(t,Wave2ndOrder);
    scsv << jcsv::Fmt(jcsv::TpDouble1,"%20.12E");
    if(o2)scsv << eta1 << eta2 << mov << jcsv::Endl();
    else  scsv << eta1 << mov << jcsv::Endl();
    if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish((t-sv.tmin)/(sv.tmax+sv.dt-sv.tmin)));
  }
  //timer.Stop(); printf("\n===> Time of operation: %.3f sec.\n",timer.GetSecs());
  scsv.SaveData(true);
}

//==============================================================================
// Devuelve array (con memoria dinamica) con los datos de las olas de la serie
// indicada.
//==============================================================================
StWvWavesData* JWaveSpectrum::CalcWavesData(double timemin,double timemax
  ,double xpos,bool order2,unsigned &nwaves)const
{
  if(!WaveCount)Run_Exceptioon("Number of waves is undefined.");
  const double timedt=WavePeriodp/1000;
  unsigned sizedata=1000;
  StWvWavesData* waves=new StWvWavesData[sizedata];
  unsigned count=0;
  bool first=true;
  double hmin=DBL_MAX,hmax=-DBL_MAX;
  double e0=CalcElevation(timemin,xpos,order2);
  JTimeControl tc(5,60);
  for(double t=timemin;t<timemax+timedt;t+=timedt){
    const double e1=CalcElevation(t,xpos,order2);
    const bool wavenew=(e0<e1 && e0<=0 && e1>=0);
    if(e0<e1 && e0<=0 && e1>=0){
      const double tini=fmath::InterpolationLinear(0,e0,e1,t-timedt,t);
      if(!first){
        waves[count].waveperiod=tini-waves[count].timeini;
        waves[count].waveheight=hmax-hmin;
        count++;
        if(count>=sizedata){
          sizedata+=1000;
          StWvWavesData* waves0=waves;
          waves=new StWvWavesData[sizedata];
          memcpy(waves,waves0,sizeof(StWvWavesData)*count);
          delete[] waves0;
        }
      }
      else first=false;
      waves[count].timeini=tini;
      hmin=hmax=e1;
    }
    else{
      if(hmin>e1)hmin=e1;
      if(hmax<e1)hmax=e1;
    }
    e0=e1;
    if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish((t-timemin)/(timemax+timedt-timemin)));
  }
  if(!count){ delete[] waves; waves=NULL; }
  nwaves=count;
  return(waves);
}

//==============================================================================
// Genera CSV con la altura y periodo de las olas de la serie.
//==============================================================================
void JWaveSpectrum::SaveCsvSerieWaves(std::string file,StWvSaveSerieWaves sv,bool order2){
  if(!WaveCount)Run_Exceptioon("Number of waves is undefined.");
  Log->Print(fun::TextWithShortFileName("**Saving wave series in ","",file,78));
  if(order2)Log->AddFileInfo(file,"Saves height and period of a irregular waves serie (2nd order theory).");
  else      Log->AddFileInfo(file,"Saves height and period of a irregular waves serie (1st order theory).");
  jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
  //-Graba cabecera.
  scsv.SetHead();
  //-Graba informacion general.
  scsv << fun::PrintStr("Type of paddle: %s",(Piston? "Piston - Spectrum": "Flap - Spectrum")) << jcsv::Endl();
  scsv << fun::PrintStr("Spectrum: %s",(Jonswap? "JONSWAP": "Pierson-Moskowitz")) << jcsv::Endl();
  scsv << fun::PrintStr("Discretization: %s",GetNameDiscretization(Discret)) << jcsv::Endl();
  scsv << fun::PrintStr("Number of basic waves: %u",WaveCount) << jcsv::Endl();
  scsv << fun::PrintStr("WaveHeight-significant: %g [m]",WaveHeights) << jcsv::Endl();
  scsv << fun::PrintStr("WavePeriod-peak: %g [s]",WavePeriodp) << jcsv::Endl();
  if(Jonswap)scsv << fun::PrintStr("Peak coefficient: %g",PeakCoef) << jcsv::Endl();
  else       scsv << fun::PrintStr("Peak coefficient: NONE") << jcsv::Endl();
  scsv << fun::PrintStr("Random seed: %u",RandomSeed) << jcsv::Endl();
  scsv << fun::PrintStr("Frequency range: %g - %g [Hz]",FreqMin,FreqMax) << jcsv::Endl();
  scsv << fun::PrintStr("Gravity: %g [m/s^2]",Gravity) << jcsv::Endl();
  if(Piston)scsv << fun::PrintStr("Depth: %g [m]",Depth) << jcsv::Endl();
  else      scsv << fun::PrintStr("Depth: %g [m]  (VariableDraft: %g [m])",Depth,VariableDraft) << jcsv::Endl();
  scsv << fun::PrintStr("SaveSerieWaves: [tmin:%g [s]  tmax:%g [s]  xpos:%g [m]  order:%u]",sv.tmin,sv.tmax,sv.xpos,(order2? 2: 1)) << jcsv::Endl();
  scsv << jcsv::Endl();
  //-Graba cabecera de datos.
  scsv << "wave;timeini [s];height [m];period [s]" << jcsv::Endl();
  //-Graba detalle.
  scsv.SetData();
  //-Obtiene informacion de olas.
  unsigned nwaves=0;
  StWvWavesData* waves=CalcWavesData(sv.tmin,sv.tmax,sv.xpos,order2,nwaves);
  //-Graba info de olas.
  scsv << jcsv::Fmt(jcsv::TpDouble1,"%20.12E");
  for(unsigned c=0;c<nwaves;c++){
    scsv << c+1 << waves[c].timeini << waves[c].waveheight << waves[c].waveperiod << jcsv::Endl();
  }
  //-Libera info de olas y cierra fichero.
  delete[] waves; waves=NULL;
  scsv.SaveData(true);
}

//==============================================================================
// Genera CSV con wave energy density spectra de un rango de frecuencias.
//==============================================================================
void JWaveSpectrum::SaveCsvSerieLength(std::string file,unsigned randomseed,double timemax,double errmax,unsigned wavesini,unsigned wavesfin,unsigned wavesinc){
  Log->AddFileInfo(file,"Saves waves serie length without repetitions according to the number of waves.");
  jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
  //-Graba cabecera.
  scsv.SetHead();
  //-Graba informacion general.
  scsv << fun::PrintStr("Spectrum: %s",(Jonswap? "JONSWAP": "Pierson-Moskowitz")) << jcsv::Endl();
  scsv << fun::PrintStr("Discretization: %s",GetNameDiscretization(Discret)) << jcsv::Endl();
  scsv << fun::PrintStr("Number of basic waves: %u",WaveCount) << jcsv::Endl();
  scsv << fun::PrintStr("WaveHeight-significant: %g [m]",WaveHeights) << jcsv::Endl();
  scsv << fun::PrintStr("WavePeriod-peak: %g [s]",WavePeriodp) << jcsv::Endl();
  if(Jonswap)scsv << fun::PrintStr("Peak coefficient: %g",PeakCoef) << jcsv::Endl();
  else       scsv << fun::PrintStr("Peak coefficient: NONE") << jcsv::Endl();
  scsv << fun::PrintStr("Random seed: %u",randomseed) << jcsv::Endl();
  scsv << fun::PrintStr("Frequency range: %g - %g [Hz]",FreqMin,FreqMax) << jcsv::Endl();
  scsv << jcsv::Endl();
  //-Graba cabecera de datos.
  scsv << "Waves;SerieLength(s)" << jcsv::Endl();
  //-Graba detalle.
  scsv.SetData();
  scsv << jcsv::Fmt(jcsv::TpUnsigned1,"%2u");
  for(unsigned w=wavesini;w<=wavesfin;w+=wavesinc){
    CreateWaves(w,randomseed);
    scsv << w << CalcSerieLength(timemax,errmax) << jcsv::Endl();
  }
  //-Graba y cierra fichero.
  scsv.SaveData(true);
}

//==============================================================================
// Calcula coeficientes para generacion de 2nd orden.
//==============================================================================
StWvCoefOrder2 JWaveSpectrum::CalcCoefficientsOrder2(unsigned m
  ,unsigned n)const
{
  StWvCoefOrder2 ret;
  if(Piston){//-For Piston. 
    //-For water surface elevation.
    const double dnm=WaveFang[n]-WaveFang[m];                // dnm(n,m)
    const double kLm=TWOPI/WaveLength[m];                    // kL(m)
    const double kLn=TWOPI/WaveLength[n];                    // kL(n)
    const double dkL=kLn-kLm;                                // dkL(n,m)

    const double dn=WaveFang[n]/(TWOPI)*sqrt(Depth/Gravity); // D(n)
    const double dm=WaveFang[m]/(TWOPI)*sqrt(Depth/Gravity); // D(m)

    const double g3=2.0*PI*PI*(dn-dm)*(dn-dm)*dkL*Depth;     // g3(n,m)
    const double g2=dkL*Depth*(dn-dm)*(kLn*Depth*dm+kLm*Depth*dn)*fmath::coth(dkL*Depth)/(2.0*dm*dn);      // g2(n,m)
    const double g1=4.0*PI*PI*dn*dm*dkL*Depth*cosh(dkL*Depth)/(cosh(kLn*Depth+kLm*Depth)-cosh(dkL*Depth)); // g1(n,m)
    const double gnm=(g1+g2-g3)/(4.0*PI*PI*(dn-dm)*(dn-dm)*fmath::coth(dkL*Depth)-dkL*Depth)/Depth;        // gnm(n,m)

    const double aa=(WaveCoefA[m]*WaveCoefA[n]+WaveCoefB[m]*WaveCoefB[n]);    // aa(n,m)
    const double bb=(WaveCoefA[m]*WaveCoefB[n]-WaveCoefA[n]*WaveCoefB[m]);    // bb(n,m)

    //-For piston displacement.
    const double Ldnm=JWaveRegular::CalcWaveLength(Gravity,Depth,(TWOPI/dnm)); // Ldnm(n,m)
    const double deltak=TWOPI/Ldnm;                      // deltak(n,m)

    const double pm=0.5*(sinh((kLm+deltak)*Depth)/(kLm+deltak)+sinh((kLm-deltak)*Depth)/(kLm-deltak));                         // pm(n)
    const double jm=(cosh(kLm  *Depth)*sinh(kLm  *Depth)+(kLm  *Depth))*kLm  /(2.0*sinh(kLm  *Depth)*kLm  *sinh(kLm  *Depth)); // jm(n)
    const double im=WaveFang[m]*kLm  *pm   /(2.0*sinh(kLm  *Depth));                                                           // im(n)

    const double pn=0.5*(sinh((kLn  +deltak      )*Depth)/(kLn  +deltak      )+sinh((kLn  -deltak     )*Depth)/(kLn  -deltak      ));  // pn(n)
    const double jn=(cosh(kLn  *Depth)*sinh(kLn  *Depth)+(kLn  *Depth))*kLn  /(2.0*sinh(kLn  *Depth)*kLn  *sinh(kLn  *Depth)); // jn(n)
    const double in=WaveFang[n]*kLn  *pn   /(2.0*sinh(kLn  *Depth));            // in(n)

    const double knm=(deltak*deltak)/(dnm     *deltak     *sinh(deltak     *Depth));  // knm(n,m)
    const double f12=knm     *(im   *jn   +in   *jm   );                              // f12(n,m)

    const double a11=dkL     *Depth+deltak     *Depth; // a11(n,m)
    const double b11=dkL     *Depth-deltak     *Depth; // b11(n,m)

    const double f11=gnm     *(deltak*deltak)*((dkL     -deltak     )*sinh(a11     )+(dkL     +deltak     )*sinh(b11     ))/(2.0*( (dkL*dkL)  -(deltak*deltak) )*sinh(dkL     *Depth)*deltak     *sinh(deltak     *Depth)); // f11(n,m)
  
    const double f1=f11     +f12;              // f1(n,m)

    //aa,bb,dnm,gnm,dkL -> eta_it(n-m)=gnm*aa*cos(dnm*time(j)-x*dkL)+gnm*bb*sin(dnm*time(j)-x*dkL); 
    //aa,bb,dnm,f1      -> e_it(n-m)  =f1*((-1.0)*bb*cos(dnm*time(j))+aa*sin(dnm*time(j)));

    ret.aa=aa;
    ret.bb=bb;
    ret.dnm=dnm;
    ret.f1=f1;
    ret.gnm=gnm;
    ret.dkl=dkL;
  }
  else{//-For Flap.
    //-For water surface elevation.
    const double dnm=WaveFang[n]-WaveFang[m];                // dnm(n,m)
    const double kLm=TWOPI/WaveLength[m];                    // kL(m)
    const double kLn=TWOPI/WaveLength[n];                    // kL(n)
    const double dkL=kLn-kLm;                                // dkL(n,m)

    const double dn=WaveFang[n]/(TWOPI)*sqrt(Depth/Gravity); // D(n)
    const double dm=WaveFang[m]/(TWOPI)*sqrt(Depth/Gravity); // D(m)

    const double g3=2.0*PI*PI*(dn-dm)*(dn-dm)*dkL*Depth;     // g3(n,m)
    const double g2=dkL*Depth*(dn-dm)*(kLn*Depth*dm+kLm*Depth*dn)*fmath::coth(dkL*Depth)/(2.0*dm*dn);      // g2(n,m)
    const double g1=4.0*PI*PI*dn*dm*dkL*Depth*cosh(dkL*Depth)/(cosh(kLn*Depth+kLm*Depth)-cosh(dkL*Depth)); // g1(n,m)
    const double gnm=(g1+g2-g3)/(4.0*PI*PI*(dn-dm)*(dn-dm)*fmath::coth(dkL*Depth)-dkL*Depth)/Depth;        // gnm(n,m)

    const double aa=(WaveCoefA[m]*WaveCoefA[n]+WaveCoefB[m]*WaveCoefB[n]);    // aa(n,m)
    const double bb=(WaveCoefA[m]*WaveCoefB[n]-WaveCoefA[n]*WaveCoefB[m]);    // bb(n,m)

    //-For piston displacement.
    const double Ldnm=JWaveRegular::CalcWaveLength(Gravity,Depth,(TWOPI/dnm)); // Ldnm(n,m)
    const double deltak=TWOPI/Ldnm;                      // deltak(n,m)


    double gamma1m=1;
    double gamma2m=1;
    double delta1m=0;
    double delta2m=0;
    double betam=1;

    double gamma1n=1;
    double gamma2n=1;
    double delta1n=0;
    double delta2n=0;
    double betan=1;

    double betap=1;

    // Sand and Donslund use a hinge offset that is positive downwards from the bed.
    const double hingeOffsetDown=-VariableDraft;
    if(hingeOffsetDown<0){
      gamma1m=cosh((kLm+deltak)*hingeOffsetDown)-(Depth+hingeOffsetDown)*(kLm+deltak)*sinh((kLm+deltak)*hingeOffsetDown);
      gamma2m=cosh((kLm-deltak)*hingeOffsetDown)-(Depth+hingeOffsetDown)*(kLm-deltak)*sinh((kLm-deltak)*hingeOffsetDown);
      delta1m=sinh((kLm+deltak)*hingeOffsetDown);
      delta2m=sinh((kLm-deltak)*hingeOffsetDown);
      betam=cosh(-kLm*hingeOffsetDown);
    
      gamma1n=cosh((kLn+deltak)*hingeOffsetDown)-(Depth+hingeOffsetDown)*(kLn+deltak)*sinh((kLn+deltak)*hingeOffsetDown);
      gamma2n=cosh((kLn-deltak)*hingeOffsetDown)-(Depth+hingeOffsetDown)*(kLn-deltak)*sinh((kLn-deltak)*hingeOffsetDown);
      delta1n=sinh((kLn+deltak)*hingeOffsetDown);
      delta2n=sinh((kLn-deltak)*hingeOffsetDown);
      betan=cosh(-kLn*hingeOffsetDown);
	
      betap=cosh(-deltak*hingeOffsetDown);
    }

    const double pm=0.5*((sinh((kLm+deltak)*Depth)+delta1m)/(kLm+deltak) + (sinh((kLm-deltak)*Depth)+delta2m)/(kLm-deltak));  // pm(n)
    const double qm=0.5*((gamma1m-cosh((kLm+deltak)*Depth))/((kLm+deltak)*(kLm+deltak)) + (gamma2m-cosh((kLm-deltak)*Depth))/((kLm-deltak)*(kLm-deltak)));
    const double rm=0.5*(cosh((kLm+deltak)*Depth)/(kLm+deltak) + cosh((kLm-deltak)*Depth)/(kLm-deltak)-2.0*kLm/(kLm*kLm-deltak*deltak));
    const double jm=(cosh(kLm*Depth)*sinh(kLm*Depth)+(kLm*Depth))*kLm/(2.0*sinh(kLm*Depth)*( kLm*sinh(kLm*Depth)+(-cosh(kLm*Depth)+betam)/(Depth+hingeOffsetDown)));  // jm(n)
    const double im=WaveFang[m]*kLm*(pm+qm/(Depth+hingeOffsetDown)+rm/(kLm*(Depth+hingeOffsetDown)))/(2.0*sinh(kLm*Depth));  // im(n)

    const double pn=0.5*((sinh((kLn+deltak)*Depth)+delta1n)/(kLn+deltak)+(sinh((kLn-deltak)*Depth)+delta2n)/(kLn-deltak));  // pn(n)
    const double qn=0.5*((gamma1n-cosh((kLn+deltak)*Depth))/((kLn+deltak)*(kLn+deltak))+(gamma2n-cosh((kLn-deltak)*Depth))/((kLn-deltak)*(kLn-deltak)));
    const double rn=0.5*(cosh((kLn+deltak)*Depth)/(kLn+deltak)+cosh((kLn-deltak)*Depth)/(kLn-deltak)-2.0*kLn/(kLn*kLn-deltak*deltak));
    const double jn=(cosh(kLn*Depth)*sinh(kLn*Depth)+(kLn*Depth))*kLn/(2.0*sinh(kLn*Depth)*(kLn*sinh(kLn*Depth)+(-cosh(kLn*Depth)+betan)/(Depth+hingeOffsetDown)));  // jn(n)
    const double in=WaveFang[n]*kLn*(pn+qn/(Depth+hingeOffsetDown)+rn/(kLn*(Depth+hingeOffsetDown)))/(2.0*sinh(kLn*Depth));   // in(n)

    const double knm=(deltak*deltak)/(dnm*(deltak*sinh(deltak*Depth)+(-cosh(deltak*Depth)+betap)/(Depth+hingeOffsetDown)));  // knm(n,m)
    const double f12=knm*(im*jn+in*jm);  // f12(n,m)

    const double a11=dkL*Depth+deltak*Depth;  // a11(n,m)
    const double b11=dkL*Depth-deltak*Depth;  // b11(n,m)

    const double f11=gnm*(deltak*deltak)*((dkL-deltak)*sinh(a11)+(dkL+deltak)*sinh(b11))/(2.0*((dkL*dkL)-(deltak*deltak))*sinh(dkL*Depth)*(deltak*sinh(deltak*Depth)+(-cosh(deltak*Depth)+betap)/(Depth+hingeOffsetDown)));  // f11(n,m)
    const double f1=f11+f12;  // f1(n,m)

    //aa,bb,dnm,gnm,dkL -> eta_it(n-m)=gnm* aa*cos(dnm*time(j)-x*dkL)+gnm*bb*sin(dnm*time(j)-x*dkL); 
    //aa,bb,dnm,f1      -> e_it(n-m)  =f1*((-1.0)*bb*cos(dnm*time(j))+aa*sin(dnm*time(j)));

    ret.aa=aa;
    ret.bb=bb;
    ret.dnm=dnm;
    ret.f1=f1;
    ret.gnm=gnm;
    ret.dkl=dkL;  
  }
  return(ret);
}

//==============================================================================
// Calcula coeficientes para todas las combinaciones.
//==============================================================================
void JWaveSpectrum::ComputeWaveCoefs(){
  Log->Print("**Computing coefficients for irregular waves (2nd order).");
  //-Calcula interacciones de olas en Order2Waves[].
  if(WaveCount>65530)Run_Exceptioon("Number of waves is too high (maximum is 65530).");
  {
    unsigned cww=0;
    for(unsigned m=0;m<WaveCount;m++){
      for(unsigned n=m+1;n<WaveCount;n++,cww++){ 
        Order2Waves[cww].wave1=word(m);
        Order2Waves[cww].wave2=word(n);
      }
    }
    if(cww!=SizeWaveCoefs)Run_Exceptioon("Number of wave combinations is invalid.");
  }
  //-Calcula coeficientes para olas de 2nd orden.
  //if(UseOmp)Log->Printf("Threads for parallel execution: %d\n",omp_get_max_threads());
  //JTimer timer; timer.Start();  
  if(UseOmp && omp_get_max_threads()>1){
    //-Crea array de contadores.
    const int threads=omp_get_max_threads();
    const int ompstride=10;
    const int ompsize=threads*ompstride;
    int* thnum=new int[ompsize];
    memset(thnum,0,sizeof(int)*ompsize);
    JTimeControl tc(5,60);
    int ntot=0;
    const int nc=int(SizeWaveCoefs);
    #pragma omp parallel for schedule (static)
    for(int cww=0;cww<nc;cww++){
      const StWvOrder2Waves ww=Order2Waves[cww];
      const StWvCoefOrder2 coef=CalcCoefficientsOrder2(ww.wave1,ww.wave2);
      StWvCoefOrder2e ceta;
      ceta.dnm=coef.dnm;
      ceta.dkl=coef.dkl;
      ceta.aagnm=coef.aa*coef.gnm;
      ceta.bbgnm=coef.bb*coef.gnm;
      Order2CoefsEta[cww]=ceta;
      StWvCoefOrder2x cpos;
      cpos.dnm=coef.dnm;
      cpos.aaf1=coef.aa*coef.f1;
      cpos.bbf1=coef.bb*coef.f1;
      Order2CoefsPos[cww]=cpos;
      const int cth=omp_get_thread_num()*ompstride;
      thnum[cth]++;
      if(!cth && tc.CheckTime()){
        ntot=0;
        #pragma omp critical
        {
          for(int c=0;c<threads;c++)ntot+=thnum[c*ompstride];
        }
        Log->Print(string("  ")+tc.GetInfoFinish(double(ntot)/double(SizeWaveCoefs)));
      }
    }
    delete[] thnum;
  }
  else{
    JTimeControl tc(5,60);
    for(unsigned cww=0;cww<SizeWaveCoefs;cww++){
      const StWvOrder2Waves ww=Order2Waves[cww];
      const StWvCoefOrder2 coef=CalcCoefficientsOrder2(ww.wave1,ww.wave2);
      StWvCoefOrder2e ceta;
      ceta.dnm=coef.dnm;
      ceta.dkl=coef.dkl;
      ceta.aagnm=coef.aa*coef.gnm;
      ceta.bbgnm=coef.bb*coef.gnm;
      Order2CoefsEta[cww]=ceta;
      StWvCoefOrder2x cpos;
      cpos.dnm=coef.dnm;
      cpos.aaf1=coef.aa*coef.f1;
      cpos.bbf1=coef.bb*coef.f1;
      Order2CoefsPos[cww]=cpos;
      if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish(double(cww)/double(SizeWaveCoefs)));
    }
  }
  //timer.Stop();
  //if(UseOmp)printf("\nTime of operation: %.3f sec. (%d threads)\n",timer.GetSecs(),omp_get_max_threads());
  //else      printf("\nTime of operation: %.3f sec.\n",timer.GetSecs());
  //Run_Exceptioon("Stop");


  //-Copia coeficientes a memoria de GPU.
  if(SpectrumGpu){
    tdouble4 *d4=new tdouble4[SizeWaveCoefs];
    double *d1=new double[SizeWaveCoefs];
    tdouble2 *d2=new tdouble2[SizeWaveCoefs];
    for(unsigned c=0;c<SizeWaveCoefs;c++){
      const StWvCoefOrder2e e=Order2CoefsEta[c];
      d4[c]=TDouble4(e.dnm,e.dkl,e.aagnm,e.bbgnm);
      const StWvCoefOrder2x v=Order2CoefsPos[c];
      d1[c]=v.dnm;
      d2[c]=TDouble2(v.aaf1,v.bbf1);
    }
    SpectrumGpu->CopyCoefs(SizeWaveCoefs,d4,d1,d2);
    delete[] d4; d4=NULL;
    delete[] d1; d1=NULL;
    delete[] d2; d2=NULL;
  }
  //if(0){//DBG
  //  Log->Printf("-----> UseOmp: %s",(UseOmp? "TRUE": "FALSE"));
  //  Log->Printf("-----> UseGpu: %s",(UseGpu? "TRUE": "FALSE"));
  //  DgComputeSerie(10000,0.1);
  //  Run_Exceptioon("Stop");
  //}
}


//==============================================================================
// Genera CSV con la elevacion y movimiento de piston de la serie de olas.
//==============================================================================
void JWaveSpectrum::DgComputeSerie(unsigned ndt,double dt){
  Log->Printf("**Computing elevation ndt:%u dt:%f",ndt,dt);
  tdouble2 *data=new tdouble2[ndt];
  JTimer timer; timer.Start();
  if(1){
    for(unsigned ct=0;ct<ndt;ct++){
      const double t=dt*ct;
      double pos2=CalcPosition(t,true);
      double eta2=CalcElevation(t,0,true);
      data[ct]=TDouble2(pos2,eta2);
    }
  }
  timer.Stop();
  Log->Printf("---> Time of operation: %.3f sec. (%d threads)\n",timer.GetSecs(),omp_get_max_threads());
  //-Genera fichero CSV.
  if(1){
    Log->Printf("*****Grabando resultados en CSV.");
    const string file=AppInfo.GetDirOut()+"WaveData.csv";
    jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
    //-Graba cabecera.
    scsv.SetHead();
    scsv << "Time [s];Pos [m];Eta [m]" << jcsv::Endl();
    //-Graba detalle.
    scsv.SetData();
    scsv << jcsv::Fmt(jcsv::TpDouble1,"%20.12E");
    for(unsigned ct=0;ct<ndt;ct++)scsv << (dt*ct) << data[ct].x << data[ct].y << jcsv::Endl();
    //-Graba y cierrra fichero.
    scsv.SaveData(true);
  }
  //-Libera memoria.
  delete[] data;
}


//==============================================================================
// Calcula posicion de paddle en el intante indicado.
// (Version corregida para olas de 2nd orden)
//==============================================================================
double JWaveSpectrum::CalcPosition(double time,bool order2)const{
  #ifdef DBG_OLDCODE
    return(CalcPositionPre(piston,time,order2)); //-BORRAR.
  #endif
  //const double flapdepth=Depth+VariableDraft;
  const double flapdepth=Depth-VariableDraft; //-Fixed error 11-11-2022
  double ssum=0;
  if(!order2){
    if(Piston)for(unsigned c=0;c<WaveCount;c++)ssum+=( WaveStroke[c]/2                   *sin(WaveFang[c]*time-WavePhase[c]));
    else      for(unsigned c=0;c<WaveCount;c++)ssum+=( atan((WaveStroke[c]/2)/flapdepth) *sin(WaveFang[c]*time-WavePhase[c]));
  }
  else{
    double e1=0;
    if(Piston)for(unsigned c=0;c<WaveCount;c++)e1+=( WaveStroke[c]/2                   *sin(WaveFang[c]*time-WavePhase[c]));
    else      for(unsigned c=0;c<WaveCount;c++)e1+=( atan((WaveStroke[c]/2)/flapdepth) *sin(WaveFang[c]*time-WavePhase[c]));
    double e2=0;
    if(SpectrumGpu)e2=SpectrumGpu->CalcPosition(time,SizeWaveCoefs);
    else if(UseOmp){
      const int n=int(SizeWaveCoefs);
      #pragma omp parallel for schedule (static) reduction(+:e2)
      for(int cww=0;cww<n;cww++){
        const StWvCoefOrder2x &coef=Order2CoefsPos[cww];
        const double v=coef.dnm*time;
        e2+=coef.aaf1*sin(v) - coef.bbf1*cos(v);
      }
    }
    else{
      for(unsigned cww=0;cww<SizeWaveCoefs;cww++){
        const StWvCoefOrder2x &coef=Order2CoefsPos[cww];
        const double v=coef.dnm*time;
        e2+=coef.aaf1*sin(v) - coef.bbf1*cos(v);
      }
    }
    // The second-order correction is a waterline displacement. Flap motion is angular.
    ssum=e1+(Piston? e2: e2/flapdepth);
  }
  return(ssum);
}

//==============================================================================
// Calcula elevacion del fluido en el intante indicado y posicion indicada.
// (Version corregida para olas de 2nd orden)
//==============================================================================
double JWaveSpectrum::CalcElevation(double time,double x,bool order2)const{
  #ifdef DBG_OLDCODE
    return(CalcElevationPre(time,x,order2)); //-BORRAR.
  #endif
  //if(!order2)Log->Printf("---->t:%f x:%f or:%d\n",time,x,(order2? 2: 1));
  //  Log->Printf("------>[%d]:%f amp:%f  omega:%f  L:%f  phase:%f\n",c,esum,WaveAmp[c],WaveFang[c],WaveLength[c],WavePhase[c]);
  double eta1=0;
  for(unsigned c=0;c<WaveCount;c++)eta1+=(WaveAmp[c] * cos(WaveFang[c]*time - TWOPI*x/WaveLength[c] - WavePhase[c]));
  double eta2=0;
  if(order2){
    if(SpectrumGpu)eta2=SpectrumGpu->CalcElevation(time,x,SizeWaveCoefs);
    else if(UseOmp){
      const int n=int(SizeWaveCoefs);
      #pragma omp parallel for schedule (static) reduction(+:eta2)
      for(int cww=0;cww<n;cww++){
        const StWvCoefOrder2e &coef=Order2CoefsEta[cww];
        const double v=coef.dnm*time-x*coef.dkl;
        eta2+=coef.aagnm*cos(v) + coef.bbgnm*sin(v); 
      }
    }
    else{
      for(unsigned cww=0;cww<SizeWaveCoefs;cww++){
        const StWvCoefOrder2e &coef=Order2CoefsEta[cww];
        const double v=coef.dnm*time-x*coef.dkl;
        eta2+=coef.aagnm*cos(v) + coef.bbgnm*sin(v); 
      }    
    }
  }
  return(eta1+eta2);
}

//==============================================================================
// Calcula elevacion del fluido en el intante indicado y posicion indicada.
// (Version de codigo incorrecta para olas de 2nd orden)
//==============================================================================
double JWaveSpectrum::CalcElevationPre(double time,double x,bool order2)const{
  double esum=0;
  if(!order2)for(unsigned c=0;c<WaveCount;c++)esum+=(WaveAmp[c] * cos(WavePhase[c] + WaveFang[c]*time - TWOPI*x/WaveLength[c]));
  else for(unsigned c=0;c<WaveCount;c++){
    const double kl=TWOPI/WaveLength[c];  //-Wave number.
    const double wa=WaveAmp[c];             //-Wave amplitude.
    esum+=(wa * cos(WavePhase[c] + WaveFang[c]*time - kl*x));
    const double wh=wa+wa;                  //-Wave height.
    const double coth=fmath::coth(kl*Depth);
    esum+=(kl*wh*wh)/16 * ((3.*coth*coth*coth)-coth) * cos(2.*WaveFang[c]*time - 2.*kl*x + 2.*WavePhase[c]);   
  }
  return(esum);
}

//==============================================================================
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//==============================================================================
tdouble3 JWaveSpectrum::CalcVelocity(double time,double x,double z,bool order2)const{
  tdouble3 vel1=TDouble3(0),vel2=TDouble3(0);
  //-Computes velocity 1st order.
  for(unsigned c=0;c<WaveCount;c++){
    const double kl=TWOPI/WaveLength[c];  //-Wave number.
    const double wa=WaveAmp[c];           //-Wave amplitude.
    const double wh=wa+wa;                //-Wave height.
    const double sinhkld=sinh(kl*Depth);
    vel1.x+=wh/2.*WaveFang[c]*cosh(kl*(Depth+z))*(cos(WaveFang[c]*time-kl*x-WavePhase[c]))/sinhkld;
    vel1.z-=wh/2.*WaveFang[c]*sinh(kl*(Depth+z))*(sin(WaveFang[c]*time-kl*x-WavePhase[c]))/sinhkld;
  }
  //-Computes velocity 2nd order.
  if(order2){
    const double eta2=CalcElevation(time,x,true)-CalcElevation(time,x,false);
    vel2.x=eta2*SqrtGDepth;
  }
  return(vel1+vel2);
}

//==============================================================================
// Calcula elevacion del fluido en el intante indicado.
// Solo se usa en CalcSerieLength() para calcular la longitud de la serie.
//==============================================================================
double JWaveSpectrum::CalcElevation(double time)const{
  //return(CalcElevation(time,0.1));
  double esum=0;
  for(unsigned c=0;c<WaveCount;c++)esum+=(WaveAmp[c]*cos(WaveFang[c]*time+WavePhase[c]));
  return(esum);
}

//==============================================================================
// Devuelve la longitud minima de serie no repetetida.
// Usa el CalcElevation() simple de 1st orden.
//==============================================================================
double JWaveSpectrum::CalcSerieLength(double timemax,double errmax)const{
  const double dt=0.02;
  const unsigned ctini=50; //- 1 seg.
  const unsigned ctfin=unsigned(timemax/dt); //-Instante maxismo que se comprueba.
  //-Creacion de lista inicial.
  const unsigned sizebegin=5000;
  double *begin=new double[sizebegin];
  for(unsigned ct=0;ct<sizebegin;ct++)begin[ct]=CalcElevation(dt*ct);
  //-Busca valores repetidos en proporcion con error menor de errmax.
  unsigned longct=0,longlen=0;
  for(unsigned ct=ctini;ct<ctfin;ct++){
    const double dif=begin[0]-CalcElevation(dt*ct);
    //-Calcula tamanho de coincidencia segun begin[].
    unsigned len=1;
    for(;len<sizebegin && (begin[len]-CalcElevation(dt*(ct+len)))<errmax;len++);
    if(len==sizebegin)for(;len<ctfin && (CalcElevation(dt*len)-CalcElevation(dt*(ct+len)))<errmax;len++);//-Hay coincidencia completa con begin[] sigue comprobando hasta timemax*2.
    if(longlen<len){ 
      longlen=len; longct=ct;
      //printf("++> tini:%f  time:%f   (ct:%u len:%u)\n",dt*ct,dt*len,ct,len);
    }
  }
  //if(longlen==ctfin)printf("++> SerieLength(%u):%f\n",WaveCount,dt*longct);
  //else printf("++> SerieLength(%u):%f (unknown)\n",WaveCount,dt*longct);
  delete[] begin;
  return(longlen==ctfin? dt*longct: timemax);
}

//==============================================================================
// Devuelve la longitud minima de serie no repetetida a partir de la altura y 
// periodo de las olas.
//==============================================================================
void JWaveSpectrum::CalcSerieLengthFast(double timemax,double errmax,double &timelen,unsigned &waveslen)const{
  unsigned nwaves=0;
  //-Calcula info de olas.
  const StWvWavesData *waves=CalcWavesData(0,timemax*2.2,0,false,nwaves);
  const unsigned nwavesh=unsigned(nwaves/2);
  //-Busca valores repetidos en proporcion con error menor de errmax.
  double timeok=0;
  unsigned wavesok=0;
  double trepmax=0;
  //printf("++> nwaves:%u nwavesh:%u\n",nwaves,nwavesh);
  for(unsigned ct=1;ct<nwavesh&&!wavesok;ct++){
    //-Calcula tamanho de coincidencia segun begin[].
    unsigned len=0;
    for(;len<nwavesh && (waves[len].waveheight-waves[ct+len].waveheight)<errmax && (waves[len].waveperiod-waves[ct+len].waveperiod)<errmax;len++);
    //if(len)printf("++++> ct:%u len:%u\n",ct,len);
    if(len>=nwavesh){
      timeok=waves[ct].timeini;
      wavesok=ct;
      //printf("++> timeok:%f (waves:%u)\n",timeok,wavesok);
    }
    if(len){ 
      double trep=waves[ct+len].timeini-waves[ct].timeini;
      if(trepmax<trep){
        trepmax=trep;
        //printf("++> Repetido -> tini:%f  time:%f (waves:%u)\n",waves[ct].timeini,trepmax,len);
      }
    }
  }
  //-Guarda resultados.
  if(timeok!=0){
    timelen=timeok; waveslen=wavesok;
  }
  else{
    timelen=timemax;
    unsigned c=0;
    for(;c<nwaves && waves[c].timeini<timemax;c++);
    waveslen=c;
  }
  //-Libera info de olas.
  delete[] waves; waves=NULL;
}

