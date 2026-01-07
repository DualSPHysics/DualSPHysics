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
//# - Clase para facilitar la lectura de ficheros csv. (15-04-2013)
//# - Mejora la gestion de excepciones. (10-11-2019)
//# - Opcion CheckType para comprobar tipo de dato de forma automatica. (10-11-2019)
//# - Nuevo metodo FirstRowRealValue(). (13-05-2024)
//#############################################################################

#ifndef _JReadCsv_
#define _JReadCsv_

#include <string>
#include <vector>
#include "JObject.h"
#include "TypesDef.h"

//##############################################################################
//# JReadCsv
//##############################################################################
class JReadCsv  : protected JObject
{
private:
  unsigned SizeFile;
  unsigned Size;
  char* Data; //-Contiene datos del fichero csv.

  unsigned CellCount;
  unsigned* CellBegin; //-Inicio de cada celda en Data[] con tamanho [CellCount+1].

  unsigned RowCount;
  unsigned* RowBegin; //-Primera celda de cada fila [RowCount+1].

  std::string File;
  bool CheckType;

  void MakeDataBegin();
  void CheckIntegerValue(const std::string &v)const;
  void CheckRealValue(const std::string &v)const;

public:
  const char Sep;
  JReadCsv(bool checktype=false,char sep=';');
  ~JReadCsv();
  void Reset();

  void LoadFile(const std::string &file);

  void SetCheckType(bool active){ CheckType=active; }
  bool GetCheckType()const{ return(CheckType); }

  unsigned Rows()const{ return(RowCount); }
  unsigned Cols(unsigned row)const;

  unsigned FirstRowRealValue(unsigned col=1)const;

  std::string GetValue(unsigned row,unsigned col)const;
  unsigned GetValueUint(unsigned row,unsigned col)const;
  int GetValueInt(unsigned row,unsigned col)const;
  long long GetValueLong(unsigned row,unsigned col)const;
  float GetValueFloat(unsigned row,unsigned col)const;
  double GetValueDouble(unsigned row,unsigned col)const;
};

#endif


