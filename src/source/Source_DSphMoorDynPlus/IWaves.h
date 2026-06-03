/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2026 by Ivan Martinez Estevez

Ivan Martinez Estevez and Jose M. Dominguez (Universidade de Vigo, Spain)
Matt Hall (github.com/mattEhall)

This file is part of MoorDynPlus. MoorDynPlus is free software: you can 
redistribute it and/or modify it under the terms of the GNU General Public 
License as published by the Free Software Foundation, either version 3 of 
the License, or (at your option) any later version.

Linking the MoorDynPlus library statically or dynamically with other modules is
making a combined work based on this library. Thus, the terms and conditions
of the GNU General Public License cover the whole combination. As a special
exception, the copyright holders of MoorDynPlus give you permission to dynamically
link this library with the program DualSPHysics to produce a combined model
featuring the capabilities of both DualSPHysics and MoorDynPlus. This exception
is strictly limited to linking between the compiled MoorDynPlus library and
DualSPHysics. It does not extend to other programs or the use of the MoorDynPlus
source code beyond the stipulations of the GPL. When the exception is used,
this paragraph must be included in the copyright notice.

MoorDynPlus is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for details.

You should have received a copy of the GNU General Public License along with
MoorDynPlus. If not, see <http://www.gnu.org/licenses/>.
===================================================================================*/

///<\file IWaves.h \brief Defines the class \ref IWaves.

#ifndef _Waves_
#define _Waves_

//-Tools from DualSPHysics
#include "JXml.h"
#include "TypesDef.h"
#include "JObject.h"
#include "JLog2.h"

//-Standard library
#include <algorithm>
#include <cmath>
#include <iostream>

class IWaves : protected JObject
{
private:
	JLog2* Log;
	tdouble3 PistonPos; ///<Absolute position of the wave maker
	double Depth; ///<Water depth [m]
	double WaveH; ///<Wave height [m]
	double WaveT; ///<Wave period [s]
	double WaveL; ///<Wavelength  [m]
	double Start; ///<Start time  [s]
	
	void ReadXml(JXml* sxml,TiXmlElement* lis); ///<Reads the Xml file

public:
	IWaves(JLog2* log); 
	virtual ~IWaves(); 
	
	void Reset();
	void LoadXml(JXml* sxml,const std::string& place);
  static std::string GetXmlFormat();
	void Setup(double gravity);
  void VisuConfig()const; 

	double   GetWaveH()const        { return WaveH;     }; ///<Returns the Wave height [m]
	double   GetWaveT()const        { return WaveT;     }; ///<Returns the Wave period [s]
	double   GetWaveL()const        { return WaveL;     }; ///<Returns the Wavelength  [m]
	double   GetDepth()const        { return Depth;     }; ///<Returns the Depth  [m]
	double   GetStart()const        { return Start;     }; ///<Returns the Start time  [s]
	tdouble3 GetWavePistonPos()const{ return PistonPos; }; ///<Returns the absolute position of the wave maker

	void SetH           (double wh)         { WaveH=wh;    }; ///<Sets the Wave height [m]
  void SetT           (double wt)         { WaveT=wt;    }; ///<Sets the Wave period [s]		
  void SetL           (double wl)         { WaveL=wl;    }; ///<Sets he Wavelength  [m]	
  void SetWavePistonPos(const tdouble3 wm){ PistonPos=wm;}; ///<Sets the absolute position of the wave maker
	
	tdouble3 CalculateWaveVel(double gravity,double hswl,double depth
     ,double time,tdouble3 node)const;
	double CalculateEtaS(tdouble3 node,double time,double depth)const;
};
#endif
