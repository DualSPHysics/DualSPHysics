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

#include "JReadCsv.h"
#include "Functions.h"
#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <sstream>
#include <iostream>
#include <fstream>

using namespace std;

//==============================================================================
/// Constructor.
//==============================================================================
JReadCsv::JReadCsv(bool checktype,char sep):CheckType(checktype),Sep(sep){
  ClassName="JReadCsv";
  Data=NULL; CellBegin=NULL; RowBegin=NULL;
  Reset();
}
//==============================================================================
/// Destructor.
//==============================================================================
JReadCsv::~JReadCsv(){
  DestructorActive=true;
  Reset();
}
//==============================================================================
/// Initialisation of variables.
//==============================================================================
void JReadCsv::Reset(){
  delete[] Data; Data=NULL;
  delete[] CellBegin; CellBegin=NULL;
  delete[] RowBegin; RowBegin=NULL;
  SizeFile=Size=CellCount=RowCount=0;
  File="";
}

//==============================================================================
/// Carga contenido de fichero CSV.
//==============================================================================
void JReadCsv::LoadFile(const std::string &file){
  Reset();
  File=file;
  ifstream pf;
  pf.open(file.c_str(),ios::binary); //pf.open(file.c_str(),ios::binary|fstream::in|fstream::out);
  if(pf){
    pf.seekg(0,ios::end);
    SizeFile=unsigned(pf.tellg());
    if(SizeFile>1024*1024*100)Run_ExceptioonFile("The file must be less than 100M.",file);
    Data=new char[SizeFile];
    pf.seekg(0,ios::beg);
    pf.read(Data,SizeFile);
    pf.close();
  }
  else Run_ExceptioonFile("Cannot open the file.",file);
  //printf("++>Fichero cargado size:%u\n",Size);
  MakeDataBegin();
}

//==============================================================================
/// Calcula principio y final de cada columna.
//==============================================================================
void JReadCsv::MakeDataBegin(){
  //-Elimina caracter \r y cuenta numero de celdas y filas.
  CellCount=RowCount=0;
  unsigned c2=0;
  for(unsigned c=0;c<SizeFile;c++){
    char let=Data[c];
    if(let==Sep)CellCount++;
    if(let=='\n'){ CellCount++; RowCount++; }
    if(c!=c2)Data[c2]=let;
    if(let!='\r')c2++;
  }
  Size=c2;
  //printf("++> CellCount:%u RowCount:%u Size:%u -> %u\n",CellCount,RowCount,SizeFile,Size);
  //-Reserva memoria.
  CellBegin=new unsigned[CellCount+1];
  RowBegin=new unsigned[RowCount+1];
  //-Carga CellBegin[] y RowBegin[].
  unsigned cells=0;
  unsigned rows=0;
  CellBegin[0]=RowBegin[0]=0;
  for(unsigned c=0;c<Size;c++){
    char let=Data[c];
    if(let==Sep||let=='\n'){
      cells++; CellBegin[cells]=c+1;
      if(let=='\n'){
        rows++; RowBegin[rows]=cells;
      }
    }
  }
  if(cells!=CellCount||rows!=RowCount)Run_Exceptioon("Error in counting the cells or Rows.");
  CellBegin[CellCount]=Size;
  RowBegin[RowCount]=CellCount;
}

//==============================================================================
/// Devuelve el numero de columnas en una fila (1..n).
//==============================================================================
unsigned JReadCsv::Cols(unsigned row)const{
  row--;
  if(row>=RowCount)Run_Exceptioon("Row requested does not exist.");
  return(RowBegin[row+1]-RowBegin[row]);
}

//==============================================================================
/// Devuelve el valor indicado (las filas y columnas empiezan en 1).
//==============================================================================
std::string JReadCsv::GetValue(unsigned row,unsigned col)const{
  row--; col--;
  if(row>=RowCount)Run_Exceptioon("Row requested does not exist.");
  if(col>=Cols(row+1))Run_Exceptioon(fun::PrintStr("The value requested (%u,%u) does not exist.",row+1,col+1));
  const unsigned cell=RowBegin[row]+col;
  const unsigned ini=CellBegin[cell];
  const unsigned len=CellBegin[cell+1]-ini-1;
  string tex;
  tex.resize(len);
  memcpy((char*)tex.c_str(),Data+ini,len);
  return(tex);
}

//==============================================================================
/// Returns first row with real value in column col (or RowCount+1).
//==============================================================================
unsigned JReadCsv::FirstRowRealValue(unsigned col)const{
  unsigned cyok=0;
  for(unsigned cy=1;cy<RowCount && !cyok;cy++){
    const unsigned ncol=Cols(cy);
    if(col<=ncol){
      const string tex=GetValue(cy,col);
      if(!tex.empty() && fun::StrIsRealNumber(tex))cyok=cy;
    }
  }
  return(cyok? cyok: RowCount+1);
}

//==============================================================================
/// Throw exception when v is not a valid integer value.
//==============================================================================
void JReadCsv::CheckIntegerValue(const std::string &v)const{
  if(!fun::StrIsIntegerNumber(v))Run_ExceptioonFile(fun::PrintStr("The value [%s] is not a valid integer value.",v.c_str()),File);
}

//==============================================================================
/// Throw exception when v is not a valid real value.
//==============================================================================
void JReadCsv::CheckRealValue(const std::string &v)const{
  if(!fun::StrIsRealNumber(v))Run_ExceptioonFile(fun::PrintStr("The value [%s] is not a valid real value.",v.c_str()),File);
}

//==============================================================================
/// Devuelve el valor indicado como unsigned (las filas y columnas empiezan en 1).
//==============================================================================
unsigned JReadCsv::GetValueUint(unsigned row,unsigned col)const{
  const string v=GetValue(row,col);
  if(CheckType)CheckIntegerValue(v);
  return(unsigned(atoi(v.c_str())));
}

//==============================================================================
/// Devuelve el valor indicado como int (las filas y columnas empiezan en 1).
//==============================================================================
int JReadCsv::GetValueInt(unsigned row,unsigned col)const{
  const string v=GetValue(row,col);
  if(CheckType)CheckIntegerValue(v);
  return(int(atoi(v.c_str())));
}

//==============================================================================
/// Devuelve el valor indicado como long (las filas y columnas empiezan en 1).
//==============================================================================
long long JReadCsv::GetValueLong(unsigned row,unsigned col)const{
  const string v=GetValue(row,col);
  if(CheckType)CheckIntegerValue(v);
  return((long long)(atof(v.c_str())));
}

//==============================================================================
/// Devuelve el valor indicado como float (las filas y columnas empiezan en 1).
//==============================================================================
float JReadCsv::GetValueFloat(unsigned row,unsigned col)const{
  const string v=GetValue(row,col);
  if(CheckType)CheckRealValue(v);
  return(float(atof(v.c_str())));
}

//==============================================================================
/// Devuelve el valor indicado como double (las filas y columnas empiezan en 1).
//==============================================================================
double JReadCsv::GetValueDouble(unsigned row,unsigned col)const{
  const string v=GetValue(row,col);
  if(CheckType)CheckRealValue(v);
  return(double(atof(v.c_str())));
}




