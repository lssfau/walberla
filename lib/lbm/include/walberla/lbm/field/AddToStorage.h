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
//! \file AddToStorage.h
//! \ingroup lbm
//! \author Florian Schornbaum <florian.schornbaum@fau.de>
//
//======================================================================================================================

#pragma once

#include "PdfField.h"
#include "walberla/core/debug/CheckFunctions.h"
#include "walberla/core/debug/Debug.h"
#include "walberla/core/uid/SUID.h"
#include "walberla/field/blockforest/BlockDataHandling.h"

namespace walberla {
namespace lbm {



namespace internal {
   
template< typename LatticeModel_T >
class PdfFieldHandling : public field::BlockDataHandling< PdfField<LatticeModel_T>,
                                                          LatticeModel_T::Stencil::D == 2 >
{
public:

   using PdfField_T = PdfField<LatticeModel_T>;
   using Base_T = field::BlockDataHandling<PdfField_T, LatticeModel_T::Stencil::D == 2>;

   PdfFieldHandling( const weak_ptr< StructuredBlockStorage > & blocks, const LatticeModel_T & latticeModel,
                     const bool _initialize, const Vector3<real_t> & initialVelocity, const real_t initialDensity,
                     const uint_t nrOfGhostLayers, const field::Layout & layout, const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr ) :
      blocks_( blocks ), latticeModel_( latticeModel ),
      initialize_( _initialize ), initialVelocity_( initialVelocity ), initialDensity_( initialDensity ),
      nrOfGhostLayers_( nrOfGhostLayers ), layout_( layout ), alloc_( alloc ){}

   inline void serialize( IBlock * const block, const BlockDataID & id, mpi::SendBuffer & buffer ) override
   {
      packLatticeModel( block, id, buffer );
      Base_T::serialize( block, id, buffer );
   }

   void serializeCoarseToFine( Block * const block, const BlockDataID & id, mpi::SendBuffer & buffer, const uint_t child ) override
   {
      packLatticeModel( block, id, buffer );
      Base_T::serializeCoarseToFine( block, id, buffer, child );
   }

   void serializeFineToCoarse( Block * const block, const BlockDataID & id, mpi::SendBuffer & buffer ) override
   {
      packLatticeModel( block, id, buffer );
      Base_T::serializeFineToCoarse( block, id, buffer );
   }

   void deserialize( IBlock * const block, const BlockDataID & id, mpi::RecvBuffer & buffer ) override
   {
      unpackLatticeModel( block, id, buffer );
      Base_T::deserialize( block, id, buffer );
   }

   void deserializeCoarseToFine( Block * const block, const BlockDataID & id, mpi::RecvBuffer & buffer ) override
   {
      unpackLatticeModel( block, id, buffer );
      Base_T::deserializeCoarseToFine( block, id, buffer );
   }

   void deserializeFineToCoarse( Block * const block, const BlockDataID & id, mpi::RecvBuffer & buffer, const uint_t child ) override
   {
      unpackLatticeModel( block, id, buffer );
      Base_T::deserializeFineToCoarse( block, id, buffer, child );
   }

protected:

   PdfField<LatticeModel_T> * allocate( IBlock * const block ) override
   {
      return allocateDispatch( block, initialize_, initialDensity_ );
   }

   PdfField<LatticeModel_T> * reallocate( IBlock * const block ) override
   {
#ifdef NDEBUG
      return allocateDispatch( block, false, initialDensity_ );
#else
      return allocateDispatch( block, true, std::numeric_limits<real_t>::quiet_NaN() );
#endif
   }

private:

   void packLatticeModel( IBlock * const block, const BlockDataID & id, mpi::SendBuffer & buffer ) const
   {
      const PdfField_T * field = block->template getData< PdfField_T >(id);
      WALBERLA_CHECK_NOT_NULLPTR( field );
      buffer << field->latticeModel();
   }

   void unpackLatticeModel( IBlock * const block, const BlockDataID & id, mpi::RecvBuffer & buffer ) const
   {
      PdfField_T * field = block->template getData< PdfField_T >(id);
      WALBERLA_CHECK_NOT_NULLPTR( field );

      LatticeModel_T latticeModel = field->latticeModel();
      buffer >> latticeModel;

      auto blocks = blocks_.lock();
      WALBERLA_CHECK_NOT_NULLPTR( blocks );

      latticeModel.configure( *block, *blocks );
      field->resetLatticeModel( latticeModel );
   }

   PdfField<LatticeModel_T> * allocateDispatch( IBlock * const block, const bool _initialize, const real_t initialDensity )
   {
      WALBERLA_ASSERT_NOT_NULLPTR( block );

      auto blocks = blocks_.lock();
      WALBERLA_CHECK_NOT_NULLPTR( blocks );

      latticeModel_.configure( *block, *blocks );

      return new PdfField_T( blocks->getNumberOfXCells( *block ), blocks->getNumberOfYCells( *block ), blocks->getNumberOfZCells( *block ),
                             latticeModel_, _initialize, initialVelocity_, initialDensity, nrOfGhostLayers_, layout_, alloc_ );
   }

   weak_ptr< StructuredBlockStorage > blocks_;

   LatticeModel_T    latticeModel_;
   bool              initialize_;
   Vector3< real_t > initialVelocity_;
   real_t            initialDensity_;
   uint_t            nrOfGhostLayers_;
   field::Layout     layout_;
   shared_ptr< field::FieldAllocator<real_t> > alloc_;

}; // class PdfFieldHandling

} // namespace internal



template< typename LatticeModel_T, typename BlockStorage_T >
BlockDataID addPdfFieldToStorage( const shared_ptr< BlockStorage_T > & blocks, const std::string & identifier,
                                  const LatticeModel_T & latticeModel,
                                  const field::Layout & layout = field::fzyx,
                                  const Set<SUID> & requiredSelectors     = Set<SUID>::emptySet(),
                                  const Set<SUID> & incompatibleSelectors = Set<SUID>::emptySet(),
                                  const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr)
{
   return blocks->addBlockData( make_shared< internal::PdfFieldHandling< LatticeModel_T > >(
                                   blocks, latticeModel, true, Vector3<real_t>(0), 1_r, uint_t{1}, layout, alloc ),
                                identifier, requiredSelectors, incompatibleSelectors );
}


template< typename LatticeModel_T, typename BlockStorage_T >
BlockDataID addPdfFieldToStorage( const shared_ptr< BlockStorage_T > & blocks, const std::string & identifier,
                                  const LatticeModel_T & latticeModel,
                                  const uint_t ghostLayers,
                                  const field::Layout & layout = field::fzyx,
                                  const Set<SUID> & requiredSelectors     = Set<SUID>::emptySet(),
                                  const Set<SUID> & incompatibleSelectors = Set<SUID>::emptySet(),
                                  const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr)
{
   return blocks->addBlockData( make_shared< internal::PdfFieldHandling< LatticeModel_T > >(
                                   blocks, latticeModel, true, Vector3<real_t>(0), 1_r, ghostLayers, layout, alloc ),
                                identifier, requiredSelectors, incompatibleSelectors );
}



template< typename LatticeModel_T, typename BlockStorage_T >
BlockDataID addPdfFieldToStorage( const shared_ptr< BlockStorage_T > & blocks, const std::string & identifier,
                                  const LatticeModel_T & latticeModel,
                                  const Vector3< real_t > & initialVelocity, const real_t initialDensity,
                                  const field::Layout & layout = field::fzyx,
                                  const Set<SUID> & requiredSelectors     = Set<SUID>::emptySet(),
                                  const Set<SUID> & incompatibleSelectors = Set<SUID>::emptySet(),
                                  const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr)
{
   return blocks->addBlockData( make_shared< internal::PdfFieldHandling< LatticeModel_T > >(
                                   blocks, latticeModel, true, initialVelocity, initialDensity, uint_t{1}, layout, alloc ),
                                identifier, requiredSelectors, incompatibleSelectors );
}



template< typename LatticeModel_T, typename BlockStorage_T >
BlockDataID addPdfFieldToStorage( const shared_ptr< BlockStorage_T > & blocks, const std::string & identifier,
                                  const LatticeModel_T & latticeModel,
                                  const Vector3< real_t > & initialVelocity, const real_t initialDensity,
                                  const uint_t ghostLayers,
                                  const field::Layout & layout = field::fzyx,
                                  const Set<SUID> & requiredSelectors     = Set<SUID>::emptySet(),
                                  const Set<SUID> & incompatibleSelectors = Set<SUID>::emptySet(),
                                  const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr)
{
   return blocks->addBlockData( make_shared< internal::PdfFieldHandling< LatticeModel_T > >(
                                   blocks, latticeModel, true, initialVelocity, initialDensity, ghostLayers, layout, alloc ),
                                identifier, requiredSelectors, incompatibleSelectors );
}






template< typename LatticeModel_T >
struct PdfFieldCreator : public domain_decomposition::BlockDataCreator< lbm::PdfField< LatticeModel_T > >
{
   PdfFieldCreator( const shared_ptr< StructuredBlockStorage > & blocks,
                    const std::string & identifier, const Set<SUID> & requiredSelectors, const Set<SUID> & incompatibleSelectors,
                    const LatticeModel_T & latticeModel,
                    const field::Layout & layout = field::fzyx,
                    const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr) :
      domain_decomposition::BlockDataCreator< lbm::PdfField< LatticeModel_T > >( make_shared< internal::PdfFieldHandling< LatticeModel_T > >(
                                                                                    blocks, latticeModel, false, Vector3<real_t>(0), 1_r, uint_t{1}, layout, alloc ),
                                                                                 identifier, requiredSelectors, incompatibleSelectors )
   {}

   PdfFieldCreator( const shared_ptr< StructuredBlockStorage > & blocks,
                    const std::string & identifier, const Set<SUID> & requiredSelectors, const Set<SUID> & incompatibleSelectors,
                    const LatticeModel_T & latticeModel, const uint_t ghostLayers,
                    const field::Layout & layout = field::fzyx,
                    const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr) :
      domain_decomposition::BlockDataCreator< lbm::PdfField< LatticeModel_T > >( make_shared< internal::PdfFieldHandling< LatticeModel_T > >(
                                                                                    blocks, latticeModel, false, Vector3<real_t>(0), 1_r, ghostLayers, layout, alloc ),
                                                                                 identifier, requiredSelectors, incompatibleSelectors )
   {}

   PdfFieldCreator( const shared_ptr< StructuredBlockStorage > & blocks,
                    const std::string & identifier, const Set<SUID> & requiredSelectors, const Set<SUID> & incompatibleSelectors,
                    const LatticeModel_T & latticeModel, const Vector3< real_t > & initialVelocity, const real_t initialDensity,
                    const field::Layout & layout = field::fzyx,
                    const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr) :
      domain_decomposition::BlockDataCreator< lbm::PdfField< LatticeModel_T > >( make_shared< internal::PdfFieldHandling< LatticeModel_T > >(
                                                                                    blocks, latticeModel, true, initialVelocity, initialDensity, uint_t{1}, layout, alloc ),
                                                                                 identifier, requiredSelectors, incompatibleSelectors )
   {}

   PdfFieldCreator( const shared_ptr< StructuredBlockStorage > & blocks,
                    const std::string & identifier, const Set<SUID> & requiredSelectors, const Set<SUID> & incompatibleSelectors,
                    const LatticeModel_T & latticeModel, const Vector3< real_t > & initialVelocity, const real_t initialDensity, const uint_t ghostLayers,
                    const field::Layout & layout = field::fzyx,
                    const shared_ptr< field::FieldAllocator<real_t> > alloc = nullptr) :
      domain_decomposition::BlockDataCreator< lbm::PdfField< LatticeModel_T > >( make_shared< internal::PdfFieldHandling< LatticeModel_T > >(
                                                                                    blocks, latticeModel, true, initialVelocity, initialDensity, ghostLayers, layout, alloc ),
                                                                                 identifier, requiredSelectors, incompatibleSelectors )
   {}
};



} // namespace lbm
} // namespace walberla
