/*!
 * \file CFileWriter.hpp
 * \brief Headers fo the file writer class.
 * \author T. Albring
 * \version 8.6.0 "Harrier"
 *
 * SU2 Project Website: https://su2code.github.io
 *
 * The SU2 Project is maintained by the SU2 Foundation
 * (http://su2foundation.org)
 *
 * Copyright 2012-2026, SU2 Contributors (cf. AUTHORS.md)
 *
 * SU2 is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * SU2 is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with SU2. If not, see <http://www.gnu.org/licenses/>.
 */

#pragma once
#include "../../../../Common/include/parallelization/mpi_structure.hpp"
#include "../../../../Common/include/option_structure.hpp"
#include <sys/stat.h>
#include <vector>
#include <string>
#include <cstring>
#include <fstream>
#include <utility>

#include "../../output/filewriter/CParallelDataSorter.hpp"

using namespace std;

class CFileWriter{
protected:
  /*!
   * \brief Wall-clock time in seconds, also without MPI and OpenMP (where SU2_MPI::Wtime measures CPU time).
   */
  static passivedouble WallTime();

  passivedouble fileStartTime = 0.0; /*!< \brief Time when the file was opened, to time the whole write. */

  /*!
   * \brief Set the write time to the largest one over all ranks and compute the bandwidth with the file size.
   * \param[in] elapsed - Write time of this rank.
   */
  void UpdateBandwidth(passivedouble elapsed);

  /*!
   * \brief The MPI rank
   */
  int rank;

  /*!
   * \brief The MPI size, aka the number of processors.
   */
  int size;

  /*!
   * \brief The file extension to be attached to the filename.
   */
  std::string fileExt;

  su2double startTime, /*!< \brief Start time for time measurement  */
            stopTime , /*!< \brief Stop time for time measurement  */
            usedTime , /*!< \brief Used time for time measurement  */
            bandwidth, /*!< \brief Used bandwidth  */
            fileSize; /*!< \brief Size of the last written file  */

  /*!
   * \brief Determine the file size
   * \param[in] filename - Name of the file.
   * \return
   */
  inline unsigned long DetermineFilesize(std::string filename){
      struct stat stat_buf;
      int rc = stat(filename.c_str(), &stat_buf);
      return rc == 0 ? stat_buf.st_size : -1;
  }

  /*!
   * \brief The parallel data sorter
   */
  CParallelDataSorter* dataSorter;

#ifdef HAVE_MPI
  /*!
   * \brief The displacement that every process has in the current file view
   */
  MPI_Offset disp;

  /*!
   * \brief The file handle for writing
   */
  MPI_File fhw;
#else

  /*!
   * \brief The file handle for writing
   */
  FILE* fhw;
#endif

public:

  /*!
   * \brief How a volume output field is written by writers that group vector and tensor components.
   */
  enum class FieldKind {
    SCALAR, /*!< \brief Written as a scalar array. */
    VECTOR, /*!< \brief First component of a vector (<name>_x, _y[, _z]). */
    TENSOR, /*!< \brief First component of a symmetric tensor (<name>_xx, _xy, _yy[, _xz, _yz, _zz]). */
    SKIP    /*!< \brief Other component of a vector or tensor; written with its first component. */
  };

  /*!
   * \brief Construct a file writer using field names, the data sorter and the file extension.
   * \param[in] valDataSorter - The parallel sorted data to write
   * \param[in] valFileExt - The file extension.
   */
  CFileWriter(CParallelDataSorter* valDataSorter, string valFileExt);

  /*!
   * \brief Construct a file writer using field names, file extension.
   * \param[in] valFileExt - The file extension to be attached to the filename
   */
  CFileWriter(string valFileExt);

  /*!
   * \brief Destructor
   */
  virtual ~CFileWriter();

  /*!
   * \brief Write sorted data to file
   * \param[in] val_filename - The name of the file
   */
  virtual void WriteData(string val_filename){}

  /*!
   * \brief Get the bandwith used for the last writing
   */
  su2double GetBandwidth() const {return bandwidth;}

  /*!
   * \brief Get the filesize of the last written file.
   */
  su2double GetFilesize() const {return fileSize;}

  /*!
   * \brief Get the used time of the last file writing.
   * \return The time used to write to file.
   */
  su2double GetUsedTime() const {return usedTime;}

protected:

  /*!
   * \brief Collectively write a binary data array distributed over all processors to file using MPI I/O.
   * \param[in] data - Pointer to the data to write.
   * \param sizeInBytes - The size of the data in bytes on this processor.
   * \param totalSizeInBytes - The total size of the array accumulated over all processors.
   * \param offset - The offset in bytes of the chunk of data the current processor owns within the global array.
   * \return Boolean indicating whether the writing was successful.
   */
  bool WriteMPIBinaryDataAll(const void *data, unsigned long sizeInBytes, unsigned long totalSizeInBytes, unsigned long offset);

  /*!
   * \brief Write a binary data array to a currently opened file using MPI I/O. Note: routine must be called collectively,
   * although only one processor writes its data.
   * \param[in] data - Pointer to the beginning of the data. Can be NULL for all processors that do not write.
   * \param[in] sizeInBytes - The size of the data in bytes.
   * \param[in] processor - Rank of the processor that should write its data.
   * \return Boolean indicating whether the writing was successful.
   */
  bool WriteMPIBinaryData(const void *data, unsigned long sizeInBytes, unsigned short processor);

  /*!
   * \brief Write a string to a currently opened file using MPI I/O. Note: routine must be called collectively,
   *  although only one processor writes the string.
   * \param[in] str - The string to write to file.
   * \param[in] processor - Rank of the processor that should the string.
   * \return
   */
  bool WriteMPIString(const std::string& str, unsigned short processor);

  /*!
   * \brief Get the position of the data of this rank in an array that holds the data of all ranks in rank order.
   * \note Collective call, all ranks must call it.
   * \param[in] localCount - The size of the data of this rank.
   * \return The offset of this rank (the size of the data of the ranks before it) and the total size over all ranks.
   */
  std::pair<unsigned long, unsigned long> GetRankOffset(unsigned long localCount) const;

  /*!
   * \brief Write a string of each rank to the file, one after the other in rank order.
   * \param[in] str - The string of this rank.
   * \return <code>TRUE</code> if the writing was successful.
   */
  bool WriteMPIStringAll(const std::string& str);

  /*!
   * \brief Open a file to write using MPI I/O. Already existing file is deleted.
   * \param[in] val_filename - The name of the file
   * \return Boolean indicating whether the opening was successful.
   */
  bool OpenMPIFile(string val_filename, bool append = false);

  /*!
   * \brief Close a file using MPI I/O.
   * \return Boolean indicating whether the closing was successful.
   */
  bool CloseMPIFile();

  /*!
   * \brief Remove the double quotes from a field name.
   * \param[in] name - Field name.
   * \return Field name without quotes.
   */
  static string UnquotedFieldName(string name);

  /*!
   * \brief Group the fields into vectors (<name>_x, _y[, _z]) and symmetric tensors (<name>_xx, _xy, _yy[, _xz, _yz,
   *        _zz]). Fields are grouped only if the components are adjacent, in that order, and share the same prefix;
   *        every other field is a scalar.
   * \param[in] fieldNames - Names of all the output fields.
   * \param[in] varStart - Index of the first field after the coordinates.
   * \param[in] nDim - Number of spatial dimensions.
   * \return Kind of each field.
   */
  static vector<FieldKind> ClassifyFields(const vector<string>& fieldNames, unsigned long varStart,
                                          unsigned short nDim);

  /*!
   * \brief Get the full 3x3 symmetric tensor whose lower-triangular components (xx, xy, yy[, xz, yz, zz]) are the
   *        fields starting at firstVar. In 2D, the zz, xz and yz components are 0.
   * \param[in] firstVar - Index of the xx component.
   * \param[in] iPoint - Point index.
   * \param[out] tensor - Full symmetric tensor.
   */
  void GetSymmetricTensor(unsigned long firstVar, unsigned long iPoint, passivedouble (&tensor)[3][3]) const;

};

