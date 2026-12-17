# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2025 Frederik Hennig <frederik.hennig@fau.de>

from __future__ import annotations

from typing import cast

from pystencils import Field, DynamicType, FieldType, Target
from pystencils.grids import TensorField, SparseVector
from pystencils.types import (
    UserTypeSpec,
    create_type,
    PsCustomType,
    PsPointerType,
    PsType,
    PsStructType,
)
from pystencilssfg.lang import (
    AugExpr,
    SupportsFieldExtraction,
    SupportsVectorExtraction,
    Ref,
    ExprLike,
    cpptype,
    CppClass,
)
from pystencilssfg.lang.types import CppTypeFactory, CppType
from pystencilssfg.lang.cpp import std

from lbmpy.velocityspace.standardstencils import StandardStencil
import lbmpy.lattice as lattice

real_t = PsCustomType("walberla::real_t")
cell_idx_t = PsCustomType("walberla::cell_idx_t")
uint_t = PsCustomType("walberla::uint_t")


class _PlainCppClass(AugExpr):
    _type: CppTypeFactory

    def __init__(self, const: bool = False, ref: bool = False):
        dtype = self._type(const=const, ref=ref)
        super().__init__(dtype)


class Vector2(AugExpr, SupportsVectorExtraction):
    _template = cpptype(
        "walberla::Vector2< {element_type} >", "walberla/core/math/Vector2.h"
    )

    def __init__(
        self, element_type: UserTypeSpec, const: bool = False, ref: bool = False
    ):
        self._element_type = create_type(element_type)
        dtype = self._template(element_type=element_type, const=const, ref=ref)
        super().__init__(dtype)

    def _extract_component(self, coordinate: int) -> AugExpr:
        if coordinate > 1:
            raise ValueError(f"Cannot extract component {coordinate} from Vector2")

        return AugExpr(self._element_type).bind("{}[{}]", self, coordinate)


class Vector3(AugExpr, SupportsVectorExtraction):
    _template = cpptype(
        "walberla::Vector3< {element_type} >", "walberla/core/math/Vector3.h"
    )

    def __init__(
        self, element_type: UserTypeSpec, const: bool = False, ref: bool = False
    ):
        self._element_type = create_type(element_type)
        dtype = self._template(element_type=element_type, const=const, ref=ref)
        super().__init__(dtype)

    def _extract_component(self, coordinate: int) -> AugExpr:
        if coordinate > 2:
            raise ValueError(f"Cannot extract component {coordinate} from Vector3")

        return AugExpr(self._element_type).bind("{}[{}]", self, coordinate)

    def __getitem__(self, idx: int | ExprLike):
        return AugExpr(self._element_type).bind("{}[{}]", self, idx)


class AABB(_PlainCppClass):
    _type = cpptype("walberla::AABB", "walberla/core/math/AABB.h")

    def min(self) -> Vector3:
        return Vector3(real_t).bind("{}.min()", self)

    def max(self) -> Vector3:
        return Vector3(real_t).bind("{}.max()", self)


class Cell(_PlainCppClass):
    _type = cpptype("walberla::Cell", "walberla/core/cell/Cell.h")

    def x(self) -> AugExpr:
        return AugExpr.format("{}.x()", self)

    def y(self) -> AugExpr:
        return AugExpr.format("{}.y()", self)

    def z(self) -> AugExpr:
        return AugExpr.format("{}.z()", self)

    def __getitem__(self, coord: int | ExprLike) -> AugExpr:
        return AugExpr.format("{}[{}]", self, coord)


class CellInterval(_PlainCppClass):
    _type = cpptype("walberla::CellInterval", "walberla/core/cell/CellInterval.h")

    def min(self) -> Cell:
        return Cell(ref=True).bind("{}.min()", self)

    def max(self) -> Cell:
        return Cell(ref=True).bind("{}.max()", self)


class Direction(_PlainCppClass):
    _type = cpptype("walberla::stencil::Direction", "walberla/stencil/Directions.h")

    @staticmethod
    def from_offset(offset: tuple[int, int, int]) -> str:
        from pystencils.stencil import offset_to_direction_string

        return f"walberla::stencil::Direction::{offset_to_direction_string(offset)}"


class Layout(_PlainCppClass):
    _type = cpptype("walberla::field::Layout", "walberla/field/Layout.h")

    fzyx: Layout
    zyxf: Layout


Layout.fzyx = Layout().bind("walberla::field::Layout::fzyx")
Layout.zyxf = Layout().bind("walberla::field::Layout::zyxf")


class BlockDataID(_PlainCppClass):
    _type = cpptype(
        "walberla::BlockDataID", "walberla/domain_decomposition/BlockDataID.h"
    )


class IBlock(_PlainCppClass):
    _type = cpptype("walberla::IBlock", "walberla/domain_decomposition/IBlock.h")

    def getData(self, dtype: str | PsType, id: BlockDataID) -> AugExpr:
        return AugExpr.format("{}.template getData< {} >({})", self, dtype, id)

    def getAABB(self) -> AABB:
        return AABB().bind("{}.getAABB()", self)


class IBlockPtr(_PlainCppClass):
    _type = cpptype("walberla::IBlock *", "walberla/domain_decomposition/IBlock.h")

    def getData(self, dtype: str | PsType, id: BlockDataID) -> AugExpr:
        return AugExpr.format("{}->template getData< {} >({})", self, dtype, id)

    def getAABB(self) -> AABB:
        return AABB().bind("{}->getAABB()", self)

    def deref(self) -> IBlock:
        return IBlock(ref=True).bind("*{}", self)


class SharedPtr(CppClass):
    template = cpptype("std::shared_ptr< {} >", "<memory>")


class StructuredBlockForest(AugExpr):
    typename = cpptype(
        "walberla::StructuredBlockForest",
        "walberla/blockforest/StructuredBlockForest.h",
    )

    def __init__(self, ref: bool = True, const: bool = False):
        dtype = self.typename(const=const, ref=ref)
        super().__init__(dtype)

    @staticmethod
    def shared_ptr(name: str = "blocks", const: bool = False):
        dtype = StructuredBlockForest.typename(const=const)
        return SharedPtr(dtype).var(name)

    @staticmethod
    def shared_ptr_ref(name: str = "blocks", const: bool = False):
        dtype = StructuredBlockForest.typename(const=const)
        return SharedPtr(dtype, const=True, ref=True).var(name)

    @staticmethod
    def ref(name: str = "blocks", const: bool = False):
        return StructuredBlockForest(ref=True).var(name)

    def getDomain(self) -> AABB:
        return AABB().bind("{}.getDomain()", self)

    def dx(self, level: int | AugExpr = 0) -> AugExpr:
        return AugExpr(real_t).bind("{}.dx({})", self, level)

    def dy(self, level: int | AugExpr = 0) -> AugExpr:
        return AugExpr(real_t).bind("{}.dy({})", self, level)

    def dz(self, level: int | AugExpr = 0) -> AugExpr:
        return AugExpr(real_t).bind("{}.dz({})", self, level)

    def cell_extents(self, coord: int, level: int | AugExpr = 0) -> AugExpr:
        dx_getter = [self.dx, self.dy, self.dz][coord]
        return dx_getter(level)

    def cellsPerBlock(self, coord: int, block: AugExpr) -> AugExpr:
        x = ["X", "Y", "Z"][coord]
        return AugExpr(uint_t).bind("{}.getNumberOf{}Cells({})", self, x, block)

    def getDomainCellBB(self, level: ExprLike) -> CellInterval:
        return CellInterval(ref=True).bind("{}.getDomainCellBB({})", self, level)

    def getBlockCellBB(self, block: IBlock) -> CellInterval:
        return CellInterval().bind("{}.getBlockCellBB({})", self, block)

    def getLevel(self, block: AugExpr) -> AugExpr:
        return AugExpr(uint_t).bind("{}.getLevel({})", self, block)


class GenericWalberlaField(AugExpr, SupportsFieldExtraction):
    """Common base class for GhostLayerField and GpuField defining their shared interface."""

    def __init__(
        self,
        element_type: PsType,
        field_type: PsType,
        spatial_rank: int,
        ptr: bool = False,
        ref: bool = False,
    ):
        if ptr and ref:
            raise ValueError("At most one of `ptr` and `ref` may be true.")

        self._element_type = element_type
        self._field_type = field_type
        self._spatial_rank = spatial_rank

        obj_type: PsType
        if ptr:
            obj_type = PsPointerType(self._field_type)
        elif ref:
            obj_type = Ref(self._field_type)
        else:
            obj_type = self._field_type

        super().__init__(obj_type)

        self._extraction = GhostLayerFieldExtraction(self, None)

    @property
    def _a(self) -> AugExpr:
        """Member access"""
        if isinstance(self.dtype, PsPointerType):
            return AugExpr.format("{}->", self)
        else:
            return AugExpr.format("{}.", self)

    @property
    def field_type(self) -> PsType:
        return self._field_type

    def _extract_ptr(self) -> AugExpr:
        return self._extraction._extract_ptr()

    def _extract_size(self, coordinate: int) -> AugExpr | None:
        return self._extraction._extract_size(coordinate)

    def _extract_stride(self, coordinate: int) -> AugExpr | None:
        return self._extraction._extract_stride(coordinate)

    def with_cell_interval(self, ci: CellInterval | None) -> GhostLayerFieldExtraction:
        return GhostLayerFieldExtraction(self, ci)

    def cloneUninitialized(self) -> AugExpr:
        return AugExpr.format("{}cloneUninitialized()", self._a)

    def swapDataPointers(self, other: AugExpr) -> AugExpr:
        return AugExpr.format("{}swapDataPointers({})", self._a, other)


class GhostLayerFieldPtr(GenericWalberlaField):
    _template = cpptype(
        "walberla::field::GhostLayerField< {element_type}, {fsize} >",
        "walberla/field/GhostLayerField.h",
    )

    @staticmethod
    def create(field: Field, const: bool = False):
        if field.index_dimensions > 1:
            raise ValueError(
                "Cannot map fields with more than one index dimension to field::GhostLayerField."
            )

        element_type = field.dtype

        if isinstance(element_type, DynamicType):
            raise ValueError(
                f"Cannot create GhostLayerField from dynamically typed field {field}"
            )

        fsize = field.index_shape[0] if field.index_shape else 1

        return GhostLayerFieldPtr(
            element_type, field.spatial_dimensions, fsize, const=const
        ).var(field.name)

    def __init__(
        self,
        element_type: UserTypeSpec,
        spatial_rank: int,
        fsize: int,
        const: bool = False,
    ):
        element_type = create_type(element_type)
        field_type = self._template(element_type=element_type, fsize=fsize, const=const)

        super().__init__(element_type, field_type, spatial_rank, ptr=True)


class GpuFieldPtr(GenericWalberlaField):
    _template = cpptype(
        "walberla::gpu::GPUField< {element_type} >",
        "walberla/gpu/GPUField.h",
    )

    @staticmethod
    def create(field: Field, const: bool = False):
        if field.index_dimensions > 1:
            raise ValueError(
                "Cannot map fields with more than one index dimension to gpu::GpuField."
            )

        element_type = field.dtype

        if isinstance(element_type, DynamicType):
            raise ValueError(
                f"Cannot create GpuField from dynamically typed field {field}"
            )

        fsize = field.index_shape[0] if field.index_shape else 1

        return GpuFieldPtr(
            element_type, field.spatial_dimensions, fsize, const=const
        ).var(field.name)

    def __init__(
        self,
        element_type: UserTypeSpec,
        spatial_rank: int,
        fsize: int,
        const: bool = False,
    ):
        element_type = create_type(element_type)
        field_type = self._template(element_type=element_type, const=const)

        super().__init__(element_type, field_type, spatial_rank, ptr=True)


class GhostLayerFieldExtraction(SupportsFieldExtraction):
    def __init__(
        self,
        field_ptr: GenericWalberlaField,
        cell_interval: AugExpr | None = None,
    ) -> None:
        self._field_ptr = field_ptr
        self._ci = cell_interval

        self._size_calls = ("xSize()", "ySize()", "zSize()")[
            : field_ptr._spatial_rank
        ] + ("fSize()",)
        self._stride_calls = ("xStride()", "yStride()", "zStride()")[
            : field_ptr._spatial_rank
        ] + ("fStride()",)

    def _extract_ptr(self) -> AugExpr:
        data_at: AugExpr | str
        if self._ci is not None:
            ci = self._ci
            data_at = AugExpr.format("{ci}.xMin(), {ci}.yMin(), {ci}.zMin(), 0", ci=ci)
        else:
            data_at = "0, 0, 0, 0"

        return AugExpr.format("{}->dataAt({})", self._field_ptr, data_at)

    def _extract_size(self, coordinate: int) -> AugExpr | None:
        if coordinate > self._field_ptr._spatial_rank:
            d = self._field_ptr._spatial_rank
            raise IndexError(
                f"Invalid coordinate for {d}-dimensional waLBerla field: {coordinate}"
            )

        size_call = self._size_calls[coordinate]

        if self._ci is not None and coordinate < 3:
            return AugExpr.format("{}.{}", self._ci, size_call)
        else:
            return AugExpr.format("{}->{}", self._field_ptr, size_call)

    def _extract_stride(self, coordinate: int) -> AugExpr | None:
        if coordinate > self._field_ptr._spatial_rank:
            d = self._field_ptr._spatial_rank
            raise IndexError(
                f"Invalid coordinate for {d}-dimensional waLBerla field: {coordinate}"
            )

        stride_call = self._stride_calls[coordinate]
        return AugExpr.format("{}->{}", self._field_ptr, stride_call)


def glfield(field: Field, ci: str | AugExpr | None = None):
    field_ptr = GhostLayerFieldPtr.create(field)

    if ci is not None and not isinstance(ci, AugExpr):
        ci = AugExpr(PsCustomType("walberla::CellInterval", const=True)).var(ci)

    assert not isinstance(ci, str)

    return GhostLayerFieldExtraction(field_ptr, ci)


class MemTags:
    _header = "walberla/v8/Memory.hpp"

    stdmem = cpptype("walberla::v8::memory::memtag::stdmem", _header)()
    host = cpptype("walberla::v8::memory::memtag::host", _header)()
    unified = cpptype("walberla::v8::memory::memtag::unified", _header)()


class SparseIndexList(AugExpr):
    _template = cpptype(
        "walberla::v8::sweep::SparseIndexList< {IndexStruct}, {memtag_t} >",
        "walberla/v8/sweep/SparseIndexList.hpp",
    )

    def __init__(
        self,
        idx_struct: PsStructType,
        memtag_t: PsType = MemTags.host,
        const: bool = False,
        ref: bool = False,
    ):
        self._idx_struct = idx_struct
        dtype = self._template(
            IndexStruct=idx_struct, memtag_t=memtag_t, const=const, ref=ref
        )
        super().__init__(dtype)

    def view_type(self) -> std.span:
        return std.span(self._idx_struct)

    def view(self, block: IBlock) -> std.span:
        return std.span(self._idx_struct).bind("{}.view({})", self, block)

    def bufferId(self) -> BlockDataID:
        return BlockDataID().bind("{}.bufferId()", self)

    @staticmethod
    def from_field(
        field: Field | SparseVector,
        target: Target | None = None,
        const: bool = False,
        ref: bool = False,
    ):
        if not isinstance(field.dtype, PsStructType) or (
            isinstance(field, Field) and field.field_type != FieldType.INDEXED
        ):
            raise ValueError(
                "Can only create instances of SparseIndexList from index fields holding structures."
            )

        if target is not None and target.is_gpu():
            memtag = MemTags.unified
        else:
            memtag = MemTags.host

        return SparseIndexList(field.dtype, memtag_t=memtag, const=const, ref=ref).var(
            field.name
        )


class IndexListBufferPtr(AugExpr, SupportsFieldExtraction):
    _template = cpptype(
        "walberla::v8::sweep::internal::IndexListBuffer< {IndexStruct} >",
        "walberla/v8/sweep/SparseIndexList.hpp",
    )

    def __init__(self, idx_struct: PsStructType):
        self._idx_struct = idx_struct
        dtype = self._template(IndexStruct=idx_struct)
        self._base_type = dtype
        super().__init__(PsPointerType(dtype))

    @property
    def field_type(self) -> CppType:
        return cast(CppType, self._base_type)

    def pointerCpu(self) -> AugExpr:
        return AugExpr().format("{}->pointerCpu()", self)

    def vector(self) -> AugExpr:
        return AugExpr().format("{}->vector()", self)

    def _extract_ptr(self) -> AugExpr:
        return self.pointerCpu()

    def _extract_size(self, coordinate: int) -> AugExpr | None:
        if coordinate == 0:
            return AugExpr.format("{}.size()", self.vector())
        elif coordinate == 1:
            return AugExpr.format("1")
        else:
            raise ValueError()

    def _extract_stride(self, coordinate: int) -> AugExpr | None:
        if coordinate <= 1:
            return AugExpr.format("1")
        else:
            raise ValueError()


CellIdx = PsStructType(
    (
        ("x", create_type("int64_t")),
        ("y", create_type("int64_t")),
        ("z", create_type("int64_t")),
    ),
    "walberla::v8::sweep::CellIdx",
)

#   SweepGen internal apis


class SweepConstraintError(CppClass):
    template = cpptype(
        "walberla::sweepgen::SweepConstraintError", "walberla/sweepgen/Exceptions.hpp"
    )

    def ctor(self, message: str) -> SweepConstraintError:
        return self.ctor_bind(message)


class sweep_parts:
    class ShadowBufferCache(CppClass):
        template = cpptype(
            "walberla::sweepgen::sweep_parts::ShadowBufferCache< {TField} >",
            "walberla/sweepgen/SweepParts.hpp",
        )

        def view(self, field: AugExpr) -> AugExpr:
            return AugExpr.format("{}.view({})", self, field)

        def swapBuffers(self, field: AugExpr, block: IBlock) -> AugExpr:
            return AugExpr.format("{}.swapBuffers({}, {})", self, field, block)


#   v8 Field and Buffer APIs


class v8:

    class exec_tag:
        class GPU(CppClass):
            template = cpptype(
                "walberla::v8::sweep::exectag::GPU",
                "walberla/v8/sweep/ExecutionTags.hpp",
            )

            def block(self) -> AugExpr:
                return AugExpr.format("{}.block()", self)

            def stream(self) -> AugExpr:
                return AugExpr.format("{}.stream()", self)

    class BufferView(AugExpr, SupportsFieldExtraction):
        _template = cpptype(
            "walberla::v8::memory::BufferView< {TElement}, {TRank}, {TMemTag} >",
            "walberla/v8/memory/BufferSystem.hpp",
        )

        def __init__(
            self,
            element_type: PsType,
            rank: int,
            memtag_t: PsType,
            const: bool = False,
            ref: bool = False,
        ):
            dtype = self._template(
                TElement=element_type,
                TRank=rank,
                TMemTag=memtag_t,
                const=const,
                ref=ref,
            )

            self._element_type = element_type
            self._rank = rank
            self._memtag_t = memtag_t

            super().__init__(dtype)

        def data(self) -> AugExpr:
            return AugExpr.format("{}.data()", self)

        def dataAt(self, indices: AugExpr) -> AugExpr:
            return AugExpr.format("{}.dataAt({})", self, indices)

        def shape(self) -> std.span:
            return std.span("const uint64_t").bind("{}.shape()", self)

        def strides(self) -> std.span:
            return std.span("const uint64_t").bind("{}.strides()", self)

        def _extract_ptr(self):
            return self.data()

        def _extract_size(self, coordinate):
            if coordinate >= self._rank:
                raise ValueError(
                    f"Invalid coordinate: {coordinate}. Must be < {self._rank}"
                )
            return AugExpr.format("{}[{}]", self.shape(), coordinate)

        def _extract_stride(self, coordinate):
            if coordinate >= self._rank:
                raise ValueError(
                    f"Invalid coordinate: {coordinate}. Must be < {self._rank}"
                )
            return AugExpr.format("{}[{}]", self.strides(), coordinate)

    class BufferKernelParamsAdaptor(SupportsFieldExtraction):
        def __init__(
            self,
            buffer_view: v8.BufferView,
            cell_interval: CellInterval | None = None,
            emulate_spatial_rank: int = 3,
        ) -> None:
            self._buffer_view = buffer_view
            self._ci = cell_interval
            self._emulate_spatial_rank = emulate_spatial_rank

            self._ci_size_calls = ("xSize()", "ySize()", "zSize()")

        def _extract_ptr(self) -> AugExpr:
            data_at: AugExpr | str
            if self._ci is not None:
                ci = self._ci
                data_at = AugExpr.format(
                    "{ci}.xMin(), {ci}.yMin(), {ci}.zMin(), 0", ci=ci
                )
                return self._buffer_view.dataAt(data_at)
            else:
                return self._buffer_view._extract_ptr()

        def _extract_size(self, coordinate: int) -> AugExpr | None:
            if coordinate > self._emulate_spatial_rank:
                d = self._emulate_spatial_rank
                raise IndexError(
                    f"Invalid coordinate for pseudo-{d}-dimensional waLBerla field: {coordinate}"
                )

            actual_index: int = (
                coordinate
                if coordinate < self._emulate_spatial_rank
                else 3  # fix index of f-dimension in non-3D fields
            )

            if self._ci is not None and actual_index < 3:
                return AugExpr.format(
                    "{}.{}", self._ci, self._ci_size_calls[actual_index]
                )
            else:
                return self._buffer_view._extract_size(actual_index)

        def _extract_stride(self, coordinate: int) -> AugExpr | None:
            if coordinate > self._emulate_spatial_rank:
                d = self._emulate_spatial_rank
                raise IndexError(
                    f"Invalid coordinate for {d}-dimensional waLBerla field: {coordinate}"
                )

            actual_index: int = (
                coordinate
                if coordinate < self._emulate_spatial_rank
                else 3  # fix index of f-dimension in non-3D fields
            )
            return self._buffer_view._extract_stride(actual_index)

    class BufferSystem(AugExpr):
        _template = cpptype(
            "walberla::v8::memory::BufferSystem< {TElement}, {TRank}, {TMemTag} >",
            "walberla/v8/memory/BufferSystem.hpp",
        )

        def __init__(
            self,
            element_type: PsType,
            rank: int,
            memtag_t: PsType,
            const: bool = False,
            ref: bool = False,
        ):
            dtype = self._template(
                TElement=element_type,
                TRank=rank,
                TMemTag=memtag_t,
                const=const,
                ref=ref,
            )

            self._element_type = element_type
            self._rank = rank
            self._memtag_t = memtag_t

            super().__init__(dtype)

        @property
        def buffer_type(self):
            return cpptype(f"{self._dtype}::BufferType")

        def view(self, block: IBlock) -> v8.BufferView:
            return v8.BufferView(self._element_type, self._rank, self._memtag_t).bind(
                "{}.view({})", self, block
            )

        def buffer(self, block: IBlock) -> AugExpr:
            return AugExpr(
                self.buffer_type(const=self.get_dtype().const, ref=True)
            ).bind("{}.buffer({})", self, block)

    class Field(AugExpr):
        _template = cpptype(
            "walberla::v8::memory::Field< {TElement}, {fSize}, {TMemTag} >",
            "walberla/v8/memory/Field.hpp",
        )

        def __init__(
            self,
            element_type: PsType,
            f_size: int,
            memtag_t: PsType,
            const: bool = False,
            ref: bool = False,
        ):
            dtype = self._template(
                TElement=element_type,
                fSize=f_size,
                TMemTag=memtag_t,
                const=const,
                ref=ref,
            )

            self._element_type = element_type
            self._f_size = f_size
            self._memtag_t = memtag_t

            super().__init__(dtype)

        def bufferViewType(
            self, const: bool = False, ref: bool = False
        ) -> v8.BufferView:
            return v8.BufferView(
                self._element_type, 4, self._memtag_t, const=const, ref=ref
            )

        def bufferSystem(self) -> v8.BufferSystem:
            return v8.BufferSystem(self._element_type, 4, self._memtag_t).bind(
                "{}.bufferSystem()", self
            )

        def numGhostLayers(self) -> AugExpr:
            return AugExpr.format("{}.numGhostLayers()", self)

        def layout(self) -> AugExpr:
            return AugExpr.format("{}.layout()", self)

        @staticmethod
        def from_field(
            field: Field | TensorField,
            memtag_t: PsType,
            const: bool = False,
            ref: bool = False,
        ) -> v8.Field:
            """Create an `walberla::v8::Field` instance from a pystencils field"""

            if isinstance(field.dtype, DynamicType):
                raise ValueError(
                    "Cannot map dynamically typed field to walberla::v8::Field"
                )

            element_type = field.dtype
            index_shape = (
                field.index_shape if isinstance(field, Field) else field.tensor_shape
            )

            match index_shape:
                case []:
                    f_size = 1
                case [q]:
                    f_size = q
                case _:
                    raise ValueError(
                        f"Cannot map field with index shape {index_shape} to a waLBerla field"
                    )

            return v8.Field(element_type, f_size, memtag_t, const=const, ref=ref).var(
                field.name
            )

    class Lattice(AugExpr):
        def __init__(
            self,
            element_type: PsType,
            stencil: StandardStencil,
            memtag_t: PsType,
            const: bool = False,
            ref: bool = False,
        ):
            if not isinstance(stencil, StandardStencil):
                raise ValueError(
                    "Only standard stencils are supported by `v8::boltzmann::Lattice`"
                )

            if stencil.ordering != "walberla":
                raise ValueError("Stencil ordering must be `walberla`!")

            stencil_name = stencil.name.upper()

            template = cpptype(
                "walberla::v8::boltzmann::Lattice< {TElement}, {TStencil}, {TMemTag} >",
                [
                    "walberla/v8/boltzmann/Lattice.hpp",
                    f"walberla/stencil/{stencil_name}.h",
                ],
            )

            dtype = template(
                TElement=element_type,
                TStencil=f"walberla::stencil::{stencil_name}",
                TMemTag=memtag_t,
                const=const,
                ref=ref,
            )

            self._element_type = element_type
            self._stencil = stencil
            self._memtag_t = memtag_t

            super().__init__(dtype)

        def bufferViewType(
            self, const: bool = False, ref: bool = False
        ) -> v8.BufferView:
            return v8.BufferView(
                self._element_type, 4, self._memtag_t, const=const, ref=ref
            )

        def bufferSystem(self) -> v8.BufferSystem:
            return v8.BufferSystem(self._element_type, 4, self._memtag_t).bind(
                "{}.bufferSystem()", self
            )

        def numGhostLayers(self) -> AugExpr:
            return AugExpr.format("{}.numGhostLayers()", self)

        def layout(self) -> AugExpr:
            return AugExpr.format("{}.layout()", self)

        def timestep(self, block: IBlock) -> AugExpr:
            return AugExpr.format("{}.timestep({})", self, block)

        def advance(self, block: IBlock) -> AugExpr:
            return AugExpr.format("{}.advance({})", self, block)

        @staticmethod
        def from_lattice(
            lattice: lattice.Lattice,
            memtag_t: PsType,
            const: bool = False,
            ref: bool = False,
        ) -> v8.Lattice:
            """Create an `walberla::v8::boltzmann::Lattice` instance from an lbmpy Lattice object"""

            if isinstance(lattice.dtype, DynamicType):
                raise ValueError(
                    "Cannot map dynamically typed lattices to walberla::v8::Lattice"
                )

            element_type = lattice.dtype

            return v8.Lattice(
                element_type, lattice.stencil, memtag_t, const=const, ref=ref
            ).var(lattice.name)

    FieldVariant = Field | Lattice
