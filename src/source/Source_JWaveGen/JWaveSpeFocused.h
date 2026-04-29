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
//# - Clase para la creacion de Focused waves Jonswap y Moskowitz. (25-08-2022)
//# - Main focused wave theory implemented: Whittaker C., Fitzgerald C., Raby A., 
//#   Taylor P., Orszaghova J. and Borthwick A. (2017). Optimisation of focused 
//#   wave group runup on a plane beach. Coastal Engineering 121, 44–55. 
//#   https://doi.org/10.1016/j.coastaleng.2016.12.001 
//# - Se corrige calculo de velocidad. (01-10-2022)
//# - Se aplica GainStroke al stroke del piston. (27-03-2023)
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
//# JWaveSpeFocused
//##############################################################################
class JWaveSpeFocused : protected JObject
{
private:
  static const unsigned Dg_Print=0;         //-Mustra informacion para debug.
  static const unsigned Dg_LoadFreqWaves=0; //-Carga datos de frecuencias (ver DgLoadsFreqWaves()).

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

  //-Initial parameters for focused waves.
  double FocXf;        //-Focused location.
  double FocPhase;     //-Focused phase [rad] (default=0).
  double FocPreTime;   //-Initial extra time for focus generation (default=5).
  double FocWavesNum;  //-Number of waves to compute maximum wave height FocWaveMaxH (def=1000).
  double FocWavesTime; //-Time to compute maximum wave height FocWaveMaxH.

  //-Other variables for focused waves.
  double FocWaveMaxH;  //-Maximum wave height in the study period.
  double FocAmplitude; //-Focused amplitude A.
  double FocTf;        //-Time needed for the shortest wave component to reach FocXf.
  double FocTmin;      //-Mminimum time related to the fastest wave in the group.
  double FocTimef;     //-Tiempo necesario para Focused wave en FocXf.

  unsigned RandomSeed;   //-Random seed to initialize a pseudorandom number generator.
  double FreqMin,FreqMax;//-Rango de frecuencias con energia mayor que 0.01 x Frecuencia pico.

  //-Datos de olas basicas.
  unsigned WaveCount;  //-Numero de olas basicas con memoria dinamica.
  double *WaveSigma;   //-FreqSize * EnergyFreq [WaveCount].
  double *WaveKL;      //-Wave number of each linear component (TWOPI/WaveLength) [WaveCount].
  double *WaveFang;    //-Frecuencia angular [WaveCount]. (WaveFang=Freq*TWOPI)
  double *WaveAnEta;   //-Componente de Eta a partir de focused amplitude [WaveCount].
  double *WaveAnMov;   //-Componente de desplazamiento a partir de focused amplitude [WaveCount].

  //-Datos de olas para 2º orden. [WaveCount]
  double *Wave2Freq;   //-Waves frequecy (linear).
  double *Wave2Do;     //- =Do=0.5*omega/pi()*sqrt(d/9.81);
  double *Wave2A1;     //- =cos(phase_foc(m))*an(m);
  double *Wave2B1;     //- =sin(phase_foc(m))*an(m);
  unsigned SizeWaveCoefs; //-Numero de combinaciones entre olas para 2nd orden.
  StWvOrder2Waves *Order2Waves;    //-Interaction waves for 2nd order [SizeWaveCoefs].
  StWvCoefOrder2e *Order2CoefsEta; //-Coeficientes para elevacion de cada combinacion de olas [SizeWaveCoefs].
  StWvCoefOrder2x *Order2CoefsPos; //-Coeficientes para posicion de cada combinacion de olas [SizeWaveCoefs].

private:
  void FreeMemoryWaves();
  void AllocMemoryWaves(unsigned wavecount);

  StWvCoefOrder2 CalcCoefficientsOrder2(unsigned i,unsigned k)const;
  void ComputeWaveCoefs();

  void DgComputeSerie(unsigned ndt,double dt,bool order2);

  void CalcFocTimes();

public:
  JWaveSpeFocused(bool useomp,bool usegpu,JLog2 *log,std::string filename
    ,bool piston,bool jonswap,TpDiscret discret,bool wave2ndorder
    ,double waveheights,double waveperiodp,double gainstroke,double peakcoef
    ,double gravity,double depth,double variabledraft);
  ~JWaveSpeFocused();
  void Reset();

  void ConfigFocus(double xf,double fphase,double pretime
    ,double wmaxnum,double wmaxtime);

  void CreateWaves(unsigned nwaves,unsigned randomseed);

  void SaveCsvEnergy(std::string file);

  double GetFreqMin()const{ return(FreqMin); }
  double GetFreqMax()const{ return(FreqMax); }
  double GetWavePeriodp()const{ return(WavePeriodp); }
  double GetFocWaveMaxH()const{ return(FocWaveMaxH); }
  double GetFocTf()const{ return(FocTf); }

  double CalcPosition(double time,bool order2)const;
  double CalcElevation(double time,double x,bool order2)const;
  tdouble3 CalcVelocity(double time,double x,double z,bool order2)const;

  const double* GetWaveFang()  const{ return(WaveFang);   };

  static double ComputeWaveMaxNum (double waveperiodp,double wmaxnum,double wmaxtime);
  static double ComputeWaveMaxTime(double waveperiodp,double wmaxnum,double wmaxtime);
  static double ComputeWaveMaxH(double waveheights,double wmaxnum);

};


#endif

