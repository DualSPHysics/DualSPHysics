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

/// \file main.cpp \brief Implements the class \ref main.

#ifdef BUILD_EXEC

#include "MoorDynPlus.h"
#include "Functions.h"

//-Standard libraries
#include <iostream>
#include <string>

int main(int argc,char** argv){
  int errcode=1;
  std::string filexml="moordynplus.xml";
  std::string nodexml="moordynplus";
  std::string dirout="";
  std::string restartfile="";
  std::string saverestartfile="";
  std::string fmtfile="_FmtXML_MoorDynPlus.xml";
  bool staticmode=false;
  bool savefmt=false;

  for(int c=1;c<argc;c++){
    const std::string arg=argv[c];
    const std::string arglow=fun::StrLower(arg);
    if(arglow=="-h" || arglow=="--help" || arglow=="-help"){
      std::cout << "Usage: MoorDynPlus [xmlfile] [-root:<xml_node>] [-dirout:<output_dir>] [-static] [-restart:<file>] [-saverestart:<file>] [-fmt[:file]]\n";
      std::cout << "Example: MoorDynPlus moordynplus.xml -dirout:MoorDynPlus_out\n";
      std::cout << "Example: MoorDynPlus moordynplus.xml -dirout:MoorDynPlus_part1 -saverestart:restart.bi4\n";
      std::cout << "Example: MoorDynPlus moordynplus.xml -dirout:MoorDynPlus_part2 -restart:restart.bi4\n";
      std::cout << "Example: MoorDynPlus -fmt:doc/xml_format/_FmtXML_MoorDynPlus.xml\n";
      return 0;
    }
    else if(arglow=="-static")staticmode=true;
    else if(arglow=="-fmt" || arglow=="--fmt" || arglow=="-savefmt" || arglow=="--savefmt")savefmt=true;
    else if(fun::StrEqualBegin(arglow,"-fmt:")){savefmt=true; fmtfile=arg.substr(5);}
    else if(fun::StrEqualBegin(arglow,"--fmt:")){savefmt=true; fmtfile=arg.substr(6);}
    else if(fun::StrEqualBegin(arglow,"-savefmt:")){savefmt=true; fmtfile=arg.substr(9);}
    else if(fun::StrEqualBegin(arglow,"--savefmt:")){savefmt=true; fmtfile=arg.substr(10);}
    else if(fun::StrEqualBegin(arglow,"-root:"))nodexml=arg.substr(6);
    else if(fun::StrEqualBegin(arglow,"-dirout:"))dirout=arg.substr(8);
    else if(fun::StrEqualBegin(arglow,"-restart:"))restartfile=arg.substr(9);
    else if(fun::StrEqualBegin(arglow,"--restart:"))restartfile=arg.substr(10);
    else if(fun::StrEqualBegin(arglow,"-saverestart:"))saverestartfile=arg.substr(13);
    else if(fun::StrEqualBegin(arglow,"--saverestart:"))saverestartfile=arg.substr(14);
    else filexml=arg;
  }

  try{
    MoorDynPlus* moordynplus=new MoorDynPlus;
    if(savefmt){
      moordynplus->SaveXmlFormat(fmtfile);
      std::cout << "MoorDynPlus XML format saved: " << fmtfile << std::endl;
    }
    else moordynplus->Run(filexml,nodexml,dirout,staticmode,restartfile,saverestartfile);
    delete moordynplus;
    errcode=0;
  }
  catch(const char* e){
    std::cerr << "\n*** Exception(chr): " << e << std::endl;
  }
  catch(const std::string& e){
    std::cerr << "\n*** Exception(str): " << e << std::endl;
  }
  catch(const std::exception& e){
    std::cerr << "\n*** Exception(exc): " << e.what() << std::endl;
  }
  catch(...){
    std::cerr << "\n*** Attention: Unknown exception..." << std::endl;
  }
  return errcode;
}

#endif // BUILD_EXEC
