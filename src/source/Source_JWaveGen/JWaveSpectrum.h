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

//#############################################################################
//# Cambios:
//# =========
//# - Clase para la creacion de oleaje irregular Jonswap y Moskowitz. (17-05-2014)
//# - Calculo iterativo mas preciso de longitud de onda. (22-05-2014)
//# - Uses a random number generator of type Mersenne twister, independiente 
//#   de las librerias de compilacion. (26-06-2014)
//# - Genera fichero CSV con altura y periodo de olas <saveserieheight>. (20-07-2014)
//# - Calcula la longitud de la serie sin repetir mas rapido. (20-07-2014)
//# - Se remplazo <saveserieheight> con <saveseriewaves>. (24-07-2014)
//# - Se crearon 4 modos de discretizacion del espectro. (20-08-2015)
//# - Define HIDE_2NDORDER para ocultar generacion de 2nd orden. (01-10-2015)
//# - Se escriben las unidades en las cabeceras de los ficheros CSV. (26-04-2018)
//# - Se calcula la velocidad en X tambien para 2nd orden y velocidad en z 
//#   coincide con la de 1er orden. (01-06-2018)
//# - Teoria implementada para flap de segundo orden. (01-06-2018)
//#############################################################################

#ifndef _JWaveSpectrum_
#define _JWaveSpectrum_

#include "TypesDef.h"
#include "JWaveDef.h"
#include "JObject.h"
#include <string>

#ifdef _WITHGPU
  #include <cuda_runtime_api.h>
#endif

class JLog2;
class JWaveSpectrumGpu;

//##############################################################################
//# JWaveSpectrum
//##############################################################################
class JWaveSpectrum : protected JObject
{
private:
  const bool UseOmp;
  const bool UseGpu;

  JLog2 *Log;
  const std::string FileName; //-Nombre base de ficheros. 
  const bool Piston;          //-Indica si es piston o flap.
  const bool Jonswap;         //-Espectro de energia (Jonswap o Pierson-Mmoskowitz)
  const TpDiscret Discret;    //-Spectrum discretization: regular,random,stretched (def=stretched)
  const bool Wave2ndOrder;    //-Use 2nd order wave generation.
  const double WaveHeights;   //-Significant wave height.
  const double WavePeriodp;   //-Peak Wave period.
  const double GainStroke;    //-Gain factor to amplify/reduce the paddle stroke (default=1).
  const double PeakCoef;      //-Peak enhancement coefficient for JONSWAP (def=3.3) 
  const double Depth;         //-Water depth.
  const double VariableDraft; //-Position of the wavemaker hinge (above the bottom <0; below the bottom >0) (default=0)
  const double Gravity;       //-Gravity value (always positive).
  const double SqrtGDepth;    //-Coefficient for velocity calculation. SqrtGDepth=sqrt(JWaveRegular::Gravity/Depth)

  unsigned RandomSeed;   //-Random seed to initialize a pseudorandom number generator.
  double FreqMin,FreqMax;//-Rango de frecuencias con energia mayor que 0.01 x Frecuencia pico.

  //-Datos de olas basicas.
  unsigned WaveCount;  //-Numero de olas basicas con memoria dinamica.
  double *WaveFreqSize;//-Dominio de frecuencia asignado [WaveCount].
  double *WaveFang;    //-Frecuencia angular [WaveCount]. (WaveFang=Freq*TWOPI)
  double *WaveAmp;     //-Amplitud de la ola [WaveCount].
  double *WavePhase;   //-Initial phase [WaveCount].
  double *WaveStroke;  //-Stroke for piston [WaveCount].
  double *WaveLength;  //-Wave length for CalcElevation(t,x) [WaveCount].

  //-Datos de olas basicas para 2nd order (to express the water surface elevation as in Hansen et al. (1980)).
  double *WaveCoefA;             //-Coeficiente: ampli*cos(phase), phase=arctg(b/a)
  double *WaveCoefB;             //-Coeficiente: ampli*sin(phase), phase=arctg(b/a)
  unsigned SizeWaveCoefs;        //-Numero de combinaciones entre olas para 2nd orden.
  StWvOrder2Waves *Order2Waves;    //-Interaction waves for 2nd order [SizeWaveCoefs].
  StWvCoefOrder2e *Order2CoefsEta; //-Coeficientes para elevacion de cada combinacion de olas [SizeWaveCoefs].
  StWvCoefOrder2x *Order2CoefsPos; //-Coeficientes para posicion de cada combinacion de olas [SizeWaveCoefs].

  JWaveSpectrumGpu* SpectrumGpu; //-Object for GPU use.

private:
  void FreeMemoryWaves();
  void AllocMemoryWaves(unsigned wavecount);

  StWvCoefOrder2 CalcCoefficientsOrder2(unsigned i,unsigned k)const;
  void ComputeWaveCoefs();

  void DgComputeSerie(unsigned ndt,double dt);

  void CreateWithData();

public:
  JWaveSpectrum(bool useomp,bool usegpu,JLog2 *log,std::string filename
    ,bool piston,bool jonswap,TpDiscret discret,bool wave2ndorder
    ,double waveheights,double waveperiodp,double gainstroke,double peakcoef
    ,double gravity,double depth,double variabledraft);
  ~JWaveSpectrum();
  void Reset();

  void CreateWaves(unsigned nwaves,unsigned randomseed);

  void SaveCsvEnergy(std::string file);
  void SaveCsvSerie(std::string file,bool basicwaves,StWvSaveSerie sv);
  StWvWavesData* CalcWavesData(double timemin,double timemax,double xpos,bool order2,unsigned &nwaves)const;
  void SaveCsvSerieWaves(std::string file,StWvSaveSerieWaves sv,bool order2);
  void SaveCsvSerieLength(std::string file,unsigned randomseed,double timemax,double errmax,unsigned wavesini,unsigned wavesfin,unsigned wavesinc);

  double GetFreqMin()const{ return(FreqMin); }
  double GetFreqMax()const{ return(FreqMax); }
  double GetWavePeriodp()const{ return(WavePeriodp); }

  double CalcPosition(double time,bool order2)const;
  
  double CalcElevation(double time)const;
  double CalcElevationPre(double time,double x,bool order2=false)const;
  double CalcElevation(double time,double x,bool order2=false)const;
  tdouble3 CalcVelocity(double time,double x,double z,bool order2)const;
  double CalcSerieLength(double timemax,double errmax)const;
  void CalcSerieLengthFast(double timemax,double errmax,double &timelen,unsigned &waveslen)const;

  const double* GetWaveLength()const{ return(WaveLength); };
  const double* GetWaveAmp()   const{ return(WaveAmp);    };
  const double* GetWaveFang()  const{ return(WaveFang);   };
  const double* GetWavePhase() const{ return(WavePhase);  };

};


#endif

