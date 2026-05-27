/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2025 by Ivan Martinez-Estevez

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

/// \file IBathymetryContact.h \brief Defines the class \ref IBathymetryContact.

#ifndef _IBathymetryContact_
#define _IBathymetryContact_

//-Tools from DualSPHysics
#include "JBathymetryPos.h"

//-Standard library
#include <string>

//##############################################################################
//# IBathymetryContact
//##############################################################################
/// \brief MoorDynPlus seabed contact bathymetry from external VTK geometry.

class IBathymetryContact : public JBathymetryPos
{
protected:
  bool Interpolate;  ///<Uses bilinear interpolation when querying Z.

public:
  IBathymetryContact();
  ~IBathymetryContact();

  void Config(std::string file,double scell,double zmindef,bool interpolate=true
    ,std::string mkfilter="");
  double GetBottomZ(double px,double py)const{ return(Interpolate? GetPoszInterpolate(px,py): GetPosz(px,py)); }
  unsigned GetCellCount()const{ return(Ncx*Ncy); }
  bool IsConfigured()const{ return(PosZ!=NULL && Ncx && Ncy); }
  void SaveVtkSurface(std::string file)const;
};

#endif
