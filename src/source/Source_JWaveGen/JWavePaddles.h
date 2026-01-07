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
//# - Clase para la creacion de oleaje regular e irregular mediante el uso de 
//#   pistones y flaps. (16-05-2014)
//# - Calculo iterativo mas preciso de longitud de onda. (22-05-2014)
//# - Uses a random number generator of type Mersenne twister, independiente 
//#   de las librerias de compilacion. (26-06-2014)
//# - Genera fichero CSV con altura y periodo de olas <saveserieheight>. (20-07-2014)
//# - Calcula la longitud de la serie sin repetir mas rapido. (20-07-2014)
//# - Se remplazo <saveserieheight> con <saveseriewaves>. (24-07-2014)
//# - Error corregido en JWavePaddleRegular::CalcElevation(). (09-02-2015)
//# - Permite generar CSVs con elevacion de 1st y 2nd orden en un punto concreto. (22-08-2015)
//# - Error corregido en JWaveAwasZsurf::Init(): El valor de Depth estaba mal en el
//#   fichero _WD_FreeSurf.csv porque se grababa antes de ajustar este valor. (22-09-2015)
//# - Implementacion de generacion con teoria de 2nd orden. (22-09-2015)
//# - El calculo de elevacion para AWAS puede ser con teoria de 1st o 2nd orden. (22-09-2015)
//# - Formulas corregidas para desplazamiento y elevacion. (23-09-2015)
//# - Calculo de velocidad en oleaje regular. (23-09-2015)
//# - Inclusion de warnings en oleaje irregular. (23-09-2015)
//# - Calculo de velocidad en oleaje irregular. (23-09-2015)
//# - Grabacion de velocidad en fichero CSV. (23-09-2015)
//# - Define HIDE_2NDORDER para ocultar generacion de 2nd orden. (01-10-2015)
//# - Opcion autofit en <serieini> para empezar con un desplazamiento proximo 
//#   a cero. (09-03-2016)
//# - Se elimino el define HIDE_2NDORDER. (09-03-2016)
//# - En comentarios se cambio "Fluid depth" por "Water depth". (15-11-2016)
//# - Se cambio fixeddepth por variabledraft (variabledraft=-fixeddepth). (15-11-2016)
//# - Se anulo el uso de variabledraft con Pistones. (15-11-2016)
//# - Error corregido en generacion regular con flap. (15-11-2016)
//# - Habilitada en generacion irregular con flap. (16-11-2016)
//# - Parameters for <savemotion> in solitary waves definition were 
//#   changed (time, timedt). (06-09-2017)
//# - JWavePaddleRegular::SaveMotion() ya graba la velocidad de 1er y 2nd orden
//#   tambien para paddles de tipo flap. (01-06-2018)
//# - Se cambia la numeracion para elegir teoria de ola solitaria. (02-04-2019)
//#############################################################################

#ifndef _JWavePaddles_
#define _JWavePaddles_

#include "JWaveDef.h"
#include "JObject.h"
#include <string>
#include <vector>

class JXml;
class TiXmlElement;
class JLog2;
class JWavePaddle;

//##############################################################################
//# XML format in _FmtXML_WavePaddles.xml.
//# XML format (only solitary waves) in _FmtXML_WavePaddlesSolitary.xml.
//##############################################################################

//##############################################################################
//# JWavePaddles
//##############################################################################
class JWavePaddles : protected JObject
{
private:
  const double Gravity;  //-Gravity value (always positive).
  const bool UseOmp;
  const bool UseGpu;
  JLog2 *Log;
  const std::string DirData;

  std::vector<JWavePaddle*> List;

  bool Use_Awas;       //-Use of AWAS-Zsurf.

  void ReadXml(const JXml *sxml,TiXmlElement* lis);

public:
  JWavePaddles(JLog2 *log,std::string dirdata,bool useomp,bool usegpu,double gravity);
  ~JWavePaddles();
  void Reset();
  llong GetAllocMemoryCpu()const;

  void LoadFileXml(const std::string &filexml,const std::string &place);
  void LoadXml(const JXml *sxml,const std::string &place);

  void InitSimple(double timemax,double timeout);

  void VisuConfig(std::string txhead,std::string txfoot);

  unsigned GetCount()const{ return(unsigned(List.size())); }
  JWavePaddle* GetPaddle(unsigned num)const;
  JWavePaddle* GetPaddleByMk(word mkbound)const;

  bool UseAwas()const{ return(Use_Awas); } 

  bool UseWavesType(TpWaves type)const;
};


#endif

