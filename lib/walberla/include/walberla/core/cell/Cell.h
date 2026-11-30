//======================================================================================================================
//
//  This file is part of waLBerla. waLBerla is free software: you can
//  redistribute it and/or modify it under the terms of the GNU General Public
//  License as published by the Free Software Foundation, either version 3 of
//  the License, or (at your option) any later version.
//
//  waLBerla is distributed in the hope that it will be useful, but WITHOUT
//  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
//  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
//  for more details.
//
//  You should have received a copy of the GNU General Public License along
//  with waLBerla (see COPYING.txt). If not, see <http://www.gnu.org/licenses/>.
//
//! \file Cell.h
//! \ingroup core
//! \author Christian Godenschwager <christian.godenschwager@fau.de>
//! \author Florian Schornbaum <florian.schornbaum@fau.de>
//
//======================================================================================================================

#pragma once

#include "walberla/core/DeviceSupport.h"
#include "walberla/core/DataTypes.h"
#include "walberla/core/debug/Debug.h"
#include "walberla/core/math/Vector3.h"
#include "walberla/core/mpi/BufferSizeTrait.h"
#include "walberla/core/mpi/RecvBuffer.h"
#include "walberla/core/mpi/SendBuffer.h"

#include <array>
#include <algorithm>
#include <iterator>
#include <iostream>


namespace walberla {
namespace cell {



/*******************************************************************************************************************//**
 * \brief   A representation of a Cell's coordinates (in 3D)
 * \ingroup v8core-device
 **********************************************************************************************************************/
class Cell
{
public:

   /*! \name Constructors */
   //@{
   WALBERLA_HOST_DEVICE Cell() = default;
   WALBERLA_HOST_DEVICE inline Cell( const cell_idx_t _x, const cell_idx_t _y, const cell_idx_t _z ) { cell[0] = _x; cell[1] = _y; cell[2] = _z; }
   /* TODO: Device Support */   inline Cell( const Vector3<cell_idx_t> _vec ) {cell[0] = _vec[0]; cell[1] = _vec[1]; cell[2] = _vec[2];}

   WALBERLA_HOST_DEVICE inline Cell( const uint_t     _x, const uint_t     _y, const uint_t     _z );
   /* TODO: Device Support */   inline Cell( const Vector3<uint_t> _vec );
   //@}

   /*! \name Arithmetic operators */
   //@{
   WALBERLA_HOST_DEVICE inline Cell operator+( const Cell & rhs ) const;
   WALBERLA_HOST_DEVICE inline Cell operator-( const Cell & rhs ) const;

   WALBERLA_HOST_DEVICE inline Cell & operator+=( const Cell & rhs );
   WALBERLA_HOST_DEVICE inline Cell & operator-=( const Cell & rhs );

   WALBERLA_HOST_DEVICE inline Cell operator+() const;
   WALBERLA_HOST_DEVICE inline Cell operator-() const;
   //@}

   /*! \name Comparison operators */
   //@{
   WALBERLA_HOST_DEVICE bool operator< ( const Cell & rhs ) const;
   WALBERLA_HOST_DEVICE bool operator==( const Cell & rhs ) const;
   WALBERLA_HOST_DEVICE bool operator!=( const Cell & rhs ) const { return !operator==( rhs ); }
   //@}

   /*! \name Access operators */
   //@{
   WALBERLA_HOST_DEVICE cell_idx_t   operator[]( std::size_t idx ) const;
   WALBERLA_HOST_DEVICE cell_idx_t & operator[]( std::size_t idx );

   WALBERLA_HOST_DEVICE cell_idx_t   x() const { return cell[0]; }
   WALBERLA_HOST_DEVICE cell_idx_t & x()       { return cell[0]; }
   WALBERLA_HOST_DEVICE cell_idx_t   y() const { return cell[1]; }
   WALBERLA_HOST_DEVICE cell_idx_t & y()       { return cell[1]; }
   WALBERLA_HOST_DEVICE cell_idx_t   z() const { return cell[2]; }
   WALBERLA_HOST_DEVICE cell_idx_t & z()       { return cell[2]; }
   //@}

   WALBERLA_HOST_DEVICE bool positiveIndicesOnly() const { return x() >= cell_idx_c(0) && y() >= cell_idx_c(0) && z() >= cell_idx_c(0); }

private:
   cell_idx_t cell[3];  // NOLINT(modernize-avoid-c-arrays)
};



/*! \name Stream operators */
//@{
std::ostream & operator<<( std::ostream & os, const Cell & cell );
std::istream & operator>>( std::istream & is,       Cell & cell );
//@}

WALBERLA_HOST_DEVICE inline Cell::Cell( const uint_t _x, const uint_t _y, const uint_t _z )
{
   cell[0] = cell_idx_c( _x );
   cell[1] = cell_idx_c( _y );
   cell[2] = cell_idx_c( _z );
}

inline Cell::Cell( const Vector3<uint_t> _vec )
{
   cell[0] = cell_idx_c( _vec[0] );
   cell[1] = cell_idx_c( _vec[1] );
   cell[2] = cell_idx_c( _vec[2] );
}


/*******************************************************************************************************************//**
 * \brief   Less-than comparison operator for Cells.
 *
 * Compares a cell's coordinates lexicographically (first z, then y, then x).
 *
 * \param [in] rhs  the cell compared to *this.
 *
 * \return  true if this cell is lexicographically smaller than rhs when comparing coordinates in the order z, then y, then x.
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE inline bool Cell::operator<( const Cell & rhs ) const
{
   if( cell[2] != rhs.z() ) return cell[2] < rhs.z();
   if( cell[1] != rhs.y() ) return cell[1] < rhs.y();
   return cell[0] < rhs.x();
}



 /******************************************************************************************************************//**
 * \brief   Equal comparison operator for Cells.
 *
 * Compares a cell's coordinates for equality (first x, then eventually y and (if necessary) finally z).
 *
 * \param [in] rhs  The cell compared to *this.
 *
 * \return  \code (this->x == rhs.x) && (this->y == rhs.y) && (this->z == rhs.z) \endcode
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE inline bool Cell::operator==( const Cell & rhs ) const
{
   return ( this->x() == rhs.x() ) && ( this->y() == rhs.y() ) && ( this->z() == rhs.z() );
}



/*******************************************************************************************************************//**
 * \brief   Operator providing read-only element access of a const Cell.
 *
 * \param [in] idx  Zero-based index of the cell's coordinate component.
 *
 * \return  The idx-th coordinate component. This is equal to this->cell[i].
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE inline cell_idx_t Cell::operator[]( std::size_t idx ) const
{
   /* TODO: Device Support */   WALBERLA_ASSERT_LESS( idx, 3, "Index 'idx' = " << idx << " out of bounds! Cell: " << *this )
   return cell[idx];
}

/*******************************************************************************************************************//**
 * \brief   Operator for component-wise addition of two cells.
 *
 * \param [in] rhs  The cell added to this.
 *
 * \return  a Cell which components are the sum of this and rhs components
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE Cell Cell::operator+( const Cell & rhs ) const
{
   Cell result;
   result.cell[0] = cell[0] + rhs.cell[0];
   result.cell[1] = cell[1] + rhs.cell[1];
   result.cell[2] = cell[2] + rhs.cell[2];
   return result;
}

/*******************************************************************************************************************//**
 * \brief   Operator for component-wise subtraction of two cells.
 *
 * \param [in] rhs  The cell subtracted from this.
 *
 * \return  a Cell which components are the difference of this and rhs components
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE Cell Cell::operator-( const Cell & rhs ) const
{
   Cell result;
   result.cell[0] = cell[0] - rhs.cell[0];
   result.cell[1] = cell[1] - rhs.cell[1];
   result.cell[2] = cell[2] - rhs.cell[2];
   return result;
}

/*******************************************************************************************************************//**
 * \brief   Additive compound assignment operator.
 *
 * \param [in] rhs  The cell added to this.
 *
 * \return  Reference to this.
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE Cell & Cell::operator+=( const Cell & rhs )
{
   cell[0] += rhs.cell[0];
   cell[1] += rhs.cell[1];
   cell[2] += rhs.cell[2];

   return *this;
}

/*******************************************************************************************************************//**
 * \brief   Subtractive compound assignment operator.
 *
 * \param [in] rhs  The cell subtracted from this.
 *
 * \return  Reference to this.
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE Cell & Cell::operator-=( const Cell & rhs )
{
   cell[0] -= rhs.cell[0];
   cell[1] -= rhs.cell[1];
   cell[2] -= rhs.cell[2];

   return *this;
}

/*******************************************************************************************************************//**
 * \brief   Unary plus operator.
 *
 * \return  *this unmodified.
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE inline Cell Cell::operator+() const
{
   return *this;
}

/*******************************************************************************************************************//**
 * \brief   Unary negation operator.
 *
 * \return  Cell with negated components.
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE inline Cell Cell::operator-() const
{
   return { -x(), -y(), -z() };
}



 /******************************************************************************************************************//**
 * \brief   Operator providing element access of a Cell.
 *
 * \param [in] idx  Zero-based index of the cell's coordinate component.
 *
 * \return  The idx-th coordinate component. This is equal to this->cell[i].
 **********************************************************************************************************************/
WALBERLA_HOST_DEVICE inline cell_idx_t & Cell::operator[]( std::size_t idx )
{
   /* TODO: Device Support */   WALBERLA_ASSERT_LESS( idx, 3, "Index 'idx' = " << idx << " out of bounds! Cell: " << *this )
   return cell[idx];
}



/*******************************************************************************************************************//**
 * \brief   Stream output operator for a Cell object.
 *
 * Serializes a Cell like (x,y,z). Example: (7,36,1211).
 *
 * \param [in,out] os  The output stream.
 * \param [in]   cell  The cell to be serialized.
 *
 * \return  A reference to the modified output stream.
 **********************************************************************************************************************/
inline std::ostream & operator<<( std::ostream & os, const Cell & cell )
{
   os << "(" << cell.x() << "," << cell.y() << "," << cell.z() << ")";
   return os;
}

/*******************************************************************************************************************//**
 * \brief   Stream input operator for a Cell object.
 *
 * Deserializes a Cell like (x,y,z). Example: (7,36,1211). Whitespaces between commas or brackets
 * are ignored.
 *
 * \param [in,out] is  The input stream.
 * \param [out]  cell  The result cell.
 *
 * \return  A reference to the modified input stream.
 **********************************************************************************************************************/
inline std::istream & operator>>( std::istream & is, Cell & cell )
{
   if( !is ) return is;

   char bracket1, bracket2, comma1, comma2;
   cell_idx_t x(0), y(0), z(0);
   const std::istream::pos_type pos( is.tellg() );
   const std::istream::fmtflags oldFlags( is.flags() );

   // Setting the 'skip whitespaces' flag
   is >> std::skipws;

   // Extracting the vector
   if( !(is >> bracket1 >> x >> comma1 >> y >> comma2 >> z >> bracket2) ||
       bracket1 != '(' || comma1 != ',' || comma2 != ',' || bracket2 != ')' )
   {
         is.clear();
         is.seekg( pos );
         is.setstate( std::istream::failbit );
         is.flags( oldFlags );
         return is;
   }

   // Transferring the input to the vector values
   cell.x() = x; cell.y() = y; cell.z() = z;

   // Resetting the flags
   is.flags( oldFlags );

   return is;
}


/*******************************************************************************************************************//**
 * \brief   Provides a hash value for a Cell based on its coordinates.
 *
 * \param [in]   cell  The cell to be hashed.
 *
 * \return  a hash that is unique for cell indices from 0 to 2 million
 *          (64bit architectures) or from 0 to 1000 (32bit architectures)
 *          in all three dimensions.
 **********************************************************************************************************************/
inline std::size_t hash_value( const Cell & cell )
{
   std::size_t seed;

   if( sizeof(std::size_t) >= 8 )
   {
      seed = (static_cast<std::size_t>(cell.x()) << 42) +
             (static_cast<std::size_t>(cell.y()) << 21) +
             (static_cast<std::size_t>(cell.z()) << 0);
   }
   else
   {
      seed = (static_cast<std::size_t>(cell.x()) << 21) +
             (static_cast<std::size_t>(cell.y()) << 10) +
             (static_cast<std::size_t>(cell.z()) << 0);
   }

   return seed;
}



//======================================================================================================================
//
//  Send/Recv Buffer Serialization Specialization
//
//======================================================================================================================

template< typename T,    // Element type of SendBuffer
          typename G >   // Growth policy of SendBuffer
mpi::GenericSendBuffer<T,G>& operator<<( mpi::GenericSendBuffer<T,G> & buf, const Cell & cell )
{
   return buf << cell.x() << cell.y() << cell.z();
}

template< typename T >   // Element type  of RecvBuffer
mpi::GenericRecvBuffer<T>& operator>>( mpi::GenericRecvBuffer<T> & buf, Cell & cell )
{
   return buf >> cell.x() >> cell.y() >> cell.z();
}


} // namespace cell

using cell::Cell;

namespace mpi
{
   template<>
   struct BufferSizeTrait< Cell> {
      static const bool constantSize = true;
      static const uint_t size = 3 * sizeof(cell_idx_t) + BUFFER_DEBUG_OVERHEAD;
   };
}


} // namespace walberla

namespace std
{
   template<>
   struct hash< walberla::Cell >
   {
      std::size_t operator()( walberla::Cell const & cell ) const noexcept
      {
         return walberla::cell::hash_value( cell );
      }
   };
} // namespace std
