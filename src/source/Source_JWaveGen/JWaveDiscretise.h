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
//# - Clase para discretizacion de espectros Jonswap y Moskowitz. (29-08-2022)
//#############################################################################

#ifndef _JWaveDiscretise_
#define _JWaveDiscretise_

#include "TypesDef.h"
#include "JWaveDef.h"
#include "JObject.h"
#include <string>

class JLog2;

//##############################################################################
//# JWaveDiscretise
//##############################################################################
class JWaveDiscretise : protected JObject
{
public:
  const bool Jonswap;         //-Espectro de energia (Jonswap o Pierson-Mmoskowitz)
  const TpDiscret Discret;    //-Spectrum discretization: regular,random,stretched (def=stretched)
  const double WaveHeights;   //-Significant wave height.
  const double WavePeriodp;   //-Peak Wave period.
  const double PeakCoef;      //-Peak enhancement coefficient for JONSWAP (def=3.3) 

private:
  JLog2 *Log;
  unsigned RandomSeed;     //-Random seed to initialize a pseudorandom number generator.
  double FreqMin,FreqMax;  //-Rango de frecuencias con energia mayor que 0.01 x Frecuencia pico.

  //-Datos de olas basicas.
  unsigned WaveCount;  //-Numero de olas basicas con memoria dinamica.
  double *WaveFreqSize;//-Dominio de frecuencia asignado [WaveCount].
  double *WaveFreq;    //-Frecuencia (no angular) [WaveCount].

private:
  void FreeMemoryWaves();
  void AllocMemoryWaves(unsigned wavecount);

public:
  JWaveDiscretise(JLog2 *log,bool jonswap,TpDiscret discret
    ,double waveheights,double waveperiodp,double peakcoef);
  ~JWaveDiscretise();
  void Reset();

  void DiscretiseWaves(unsigned nwaves,unsigned randomseed);
  
  static double CalcFrequencyEnergy(bool jonswap,double freq,double waveheights,double waveperiodp,double peakcoef);
  void CalcFrequecyRange(double &freqmin,double &freqmax)const;

  void SaveCsvEnergy(std::string file);
  void SaveCsvEnergyOld(std::string file,double freqmin,double freqmax,unsigned nf);

  double   GetFreqMin()const{ return(FreqMin); }
  double   GetFreqMax()const{ return(FreqMax); }
  unsigned GetWaveCount()const{ return(WaveCount); }

  const double* GetWaveFreqSize()const{ return(WaveFreqSize); }
  const double* GetWaveFreq    ()const{ return(WaveFreq);     }

  void DgLoadsFreqWaves();

};

#endif

