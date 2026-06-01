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

/// \file IFloorGeo.h \brief Defines the class \ref IFloorGeo.

#ifndef _IFloorGeo_
#define _IFloorGeo_

#include "TypesDef.h"

//-Tools from DualSPHysics
#include "JObject.h"
#include "JLog2.h"

//-Standard library
#include <cfloat>
#include <string>

class IBathymetryContact;
class JXml;
class TiXmlElement;

class IFloorGeo : protected JObject
{
private:
  JLog2* Log;
  IBathymetryContact* BathyContact; ///<Bathymetry contact geometry
  std::string FileName;
  std::string MkFilter;
  std::string VtkName;
  std::string VtkPointsFile;
  std::string VtkShapeFile;
  double Scell; //< Characteristic cell size for interpolation of bathymetry data (resolution of the grid)
  double ZminDef; //< Minimum depth definition
  double FreeSurface; //< Free surface elevation (z=0 at mean sea level, positive upwards)
  double WaterDepth; //< Water depth (positive value, used if bathymetry data is not provided)
  bool Enabled; //< Indicates if external sea floor geometry is enabled
  bool Interpolate; //< Indicates if interpolation of bathymetry data is enabled
  bool SaveVtk; //< Indicates if the contact geometry must be saved in VTK format

public:
  IFloorGeo(JLog2* log);
  virtual ~IFloorGeo();

  void Reset();
  void LoadXml(JXml* sxml,TiXmlElement* eleSolverOptions,double freesurface,double waterdepth);
  static std::string GetXmlFormat();
  void SaveVtkContactGeometry(const std::string& dirout)const;
  void VisuConfig()const;

  bool IsEnabled()const{ return Enabled; }
  double GetBottomZ(double x,double y)const;
  double GetDepth(const tdouble3& p)const;
  bool IsPointAboveOrTouching(const tdouble3& p)const;
};

#endif
