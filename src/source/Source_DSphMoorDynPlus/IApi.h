/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2026 by I. Martinez-Estevez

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


/// \file IApi.h \brief Defines the information of the application.

//-Tools from DualSPHysics
#include "JLog2.h"

//-Standard library
#include <string>
#include <cstdlib>
#include <iostream>
#include <iomanip>      // std::setfill,std::setw -> For refill
#include <sstream>
#include <fstream>

#ifndef _IApi_
#define _IApi_

class IApi{

#define MOORDYNPLUS_VERSION "v2.3.12 (11-12-2026)"

public:

static std::string GetLicense() {
  std::string tx="";
  tx=tx+"\n\n<MOORDYNPLUS> Copyright (c) 2026 by I. Martinez-Estevez";
  tx=tx+"\n\nIvan Martinez Estevez and Jose M. Dominguez (Universidade de Vigo, Spain)";
  tx=tx+"\nMatt Hall (github.com/mattEhall)\n";
  tx=tx+"\nThis file is part of MoorDynPlus. MoorDynPlus is free software: you can";
  tx=tx+"\nredistribute it and/or modify it under the terms of the GNU General Public";
  tx=tx+"\nLicense as published by the Free Software Foundation, either version 3 of";
  tx=tx+"\nthe License, or (at your option) any later version.\n";
  tx=tx+"\nLinking the MoorDynPlus library statically or dynamically with other modules is";
  tx=tx+"\nmaking a combined work based on this library. Thus, the terms and conditions";
  tx=tx+"\nof the GNU General Public License cover the whole combination. As a special";
  tx=tx+"\nexception, the copyright holders of MoorDynPlus give you permission to dynamically";
  tx=tx+"\nlink this library with the program DualSPHysics to produce a combined model";
  tx=tx+"\nfeaturing the capabilities of both DualSPHysics and MoorDynPlus .This exception";
  tx=tx+"\nis strictly limited to linking between the compiled MoorDynPlus library and";
  tx=tx+"\nDualSPHysics.It does not extend to other programs or the use of the MoorDynPlus";
  tx=tx+"\nsource code beyond the stipulations of the GPL.When the exception is used,";
  tx=tx+"\nthis paragraph must be included in the copyright notice.\n";
  tx=tx+"\nMoorDynPlus is distributed in the hope that it will be useful, but WITHOUT ANY";
  tx=tx+"\nWARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS";
  tx=tx+"\nFOR A PARTICULAR PURPOSE.See the GNU General Public License for details.\n";
  tx=tx+"\nYou should have received a copy of the GNU General Public License along with ";
  tx=tx+"\nMoorDynPlus.  If not, see <http://www.gnu.org/licenses/>.\n";
  tx=tx+"\n\nRunning MoorDynPlus "+MOORDYNPLUS_VERSION+" GPL v3";
  tx=tx+"\n===================================================";
  return tx;
}


//==============================================================================
/// Creates the progress bar during the dynamic relaxation calculation
//==============================================================================
static std::string BuildIcProgressdBar(const unsigned p=100) {
  std::stringstream ss;
  //ss << "Progress: "  << std::setw(3) << p << "% [";
  //for(unsigned i=0; i<100; i+=2) {
  //  if(i <= p)ss << '#';
  //  else ss << '-';
  //}
  //ss << ']';
  ss << "Computing IC generation [ Progress: "  << std::setw(3) << p << " % ]";
  return ss.str();
}

//==============================================================================
/// Prints in console the progress bar
//==============================================================================
static void ShowIcProgressBar(const unsigned p=100) {
  std::string bar=BuildIcProgressdBar(p);
  std::string endLine="\r";
  const std::string backspace(bar.size(),'\b');
  if(p >= 100)endLine="\n";
  std::cout << backspace << bar << endLine;
}

//==============================================================================
/// Progress bar for dynamic relaxation of initial conditions.
//==============================================================================
static bool& ProgressHeaderShown() {
  static bool shown=false;
  return shown;
}

//==============================================================================
/// Maximum time for dynamic relaxation of initial conditions, used to compute the progress percentage.
//==============================================================================
static double& ProgressTimeMax() {
  static double maxTime=0.0;
  return maxTime;
}

//==============================================================================
/// Sets the maximum time for dynamic relaxation of initial conditions, 
/// used to compute the progress percentage.
//==============================================================================
static void SetProgressTimeMax(double timeMax) {
  ProgressTimeMax()=timeMax;
  ProgressHeaderShown()=false;
}

//==============================================================================
/// Prints the header for the progress bar of dynamic relaxation of initial conditions.
//==============================================================================
static std::string PrintHeader() {
  const unsigned width=58;
  std::ostringstream ss;
  ss << std::string(width, '=') << '\n';
  ss << std::left << std::setw(18) << "Time [s]"
     << std::setw(18) << "TimeMax [s]"
     << std::setw(18) << "Progress [%]" << '\n';
  ss << std::string(width, '=');
  return ss.str();
}

//==============================================================================
/// Computes the percentage of progress for dynamic relaxation of initial conditions.
//==============================================================================
static double PrintPercent(double time) {
  const double timeMax=ProgressTimeMax();
  return (timeMax > 0.0 ? 100.0 * time / timeMax : 0.0);
}

//==============================================================================
/// Prints the progress for dynamic relaxation of initial conditions,
/// including the header and the percentage.
//==============================================================================
static std::string PrintProgress(double time) {
  std::ostringstream ss;

  if(!ProgressHeaderShown()) {
    ss << PrintHeader() << '\n';
    ProgressHeaderShown()=true;
  }

  std::ostringstream percent;
  percent << std::fixed << std::setprecision(2)
    << PrintPercent(time) << " %";

  ss << std::left << std::fixed << std::setprecision(2)
    << std::setw(18) << time
    << std::setw(18) << ProgressTimeMax()
    << std::setw(18) << percent.str();

  return ss.str();
}

//==============================================================================
/// Saves an XML format file.
//==============================================================================
#define SAVE_XML  ///<Enable or disable the saving of XML format files for debugging purposes.
static bool SaveXmlFormat(const std::string& file,const std::string& xml,std::string& error) {
#ifdef SAVE_XML
  error="";
  std::ofstream pf(file.c_str(),std::ios::out|std::ios::binary);
  if(!pf) {
    error="Cannot create MoorDynPlus XML format file.";
    return false;
  }
  pf << xml;
  if(!pf) {
    error="Error writing MoorDynPlus XML format file.";
    return false;
  }
  pf.close();
  return true;
#else
  return false;
#endif // SAVE_XML
}


};
#endif
