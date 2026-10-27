# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2025 Frederik Hennig <frederik.hennig@fau.de>

from __future__ import annotations

from typing import cast
from dataclasses import dataclass
from collections import defaultdict
from abc import ABC, abstractmethod
import warnings

from pystencilssfg.composer.custom import CustomGenerator

from pystencils import (
    AssignmentCollection,
    CreateKernelConfig,
    Field,
    FieldType,
    Target,
    create_type,
)
from pystencils.types import deconstify, PsCustomType, PsStructType, PsType
from pystencils.codegen.driver import SymbolicKernel
from pystencils.flow import FlowgraphNode, Flowgraph, tie
from pystencils.grids import TensorField, IField, MemoryLayout

from pystencilssfg import SfgComposer
from pystencilssfg.lang import (
    asvar,
    SfgVar,
    AugExpr,
    SupportsFieldExtraction,
    SupportsVectorExtraction,
)
from pystencilssfg.lang.cpp import std
from pystencilssfg.ir import SfgKernelHandle, SfgCallTreeNode
from .build_config import WalberlaBuildConfig
from .core.reflection import GeneratedClassWrapperBase
from .api import (
    StructuredBlockForest,
    GenericWalberlaField,
    GhostLayerFieldPtr,
    GpuFieldPtr,
    SparseIndexList,
    IBlockPtr,
    BlockDataID,
    Vector2,
    Vector3,
    CellInterval,
    CellIdx,
    MemTags,
    sweep_parts,
    v8,
    Layout,
)

from .core.properties import (
    PropertiesContainerBuilder,
    PropertiesContainer,
    PropertyConstraint,
)
from .core.blockforest_extraction import BlockforestParamExtraction
from .core.suppress_diagnostics import SuppressDiagnostics


@dataclass
class FieldInfo(ABC):
    field: Field | TensorField

    @property
    @abstractmethod
    def entity(self) -> AugExpr: ...

    @property
    @abstractmethod
    def view(self) -> AugExpr: ...

    @abstractmethod
    def create_view(self, block: IBlockPtr) -> AugExpr: ...

    @property
    def _spatial_rank(self) -> int:
        match self.field:
            case Field():
                return self.field.spatial_dimensions
            case TensorField():
                return self.field.spatial_rank

    def view_extraction(self) -> SupportsFieldExtraction:
        assert isinstance(self.view, SupportsFieldExtraction)
        return self.view


class DomainFieldInfo:
    @abstractmethod
    def with_cell_interval(
        self, ci: CellInterval | None
    ) -> SupportsFieldExtraction: ...


@dataclass
class GlFieldInfo(DomainFieldInfo, FieldInfo):
    glfield: GenericWalberlaField
    data_id: BlockDataID

    @property
    def entity(self) -> AugExpr:
        return self.data_id

    @property
    def view(self) -> AugExpr:
        return self.glfield

    def create_view(self, block: IBlockPtr) -> AugExpr:
        return block.getData(self.glfield.field_type, self.data_id)

    def with_cell_interval(self, ci: CellInterval | None) -> SupportsFieldExtraction:
        return self.glfield.with_cell_interval(ci)


@dataclass
class IndexListInfo(FieldInfo):
    idx_list: SparseIndexList
    idx_vector_view: std.span

    @property
    def entity(self) -> AugExpr:
        return self.idx_list

    @property
    def view(self) -> AugExpr:
        return self.idx_vector_view

    def create_view(self, block: IBlockPtr) -> AugExpr:
        return self.idx_list.view(block.deref())


@dataclass
class V8FieldInfo(DomainFieldInfo, FieldInfo):
    ex_field: v8.Field
    buffer_view: v8.BufferView

    @property
    def entity(self) -> AugExpr:
        return self.ex_field

    @property
    def view(self) -> AugExpr:
        return self.buffer_view

    def create_view(self, block):
        return self.ex_field.bufferSystem().view(block.deref())

    def view_extraction(self) -> SupportsFieldExtraction:
        return v8.BufferKernelParamsAdaptor(
            self.buffer_view,
            cell_interval=None,
            emulate_spatial_rank=self._spatial_rank,
        )

    def with_cell_interval(self, ci: CellInterval | None) -> SupportsFieldExtraction:
        return v8.BufferKernelParamsAdaptor(
            self.buffer_view,
            cell_interval=ci,
            emulate_spatial_rank=self._spatial_rank,
        )


class ShadowFieldsManager:
    """
    Information needed:
        - Name and data type of field
        - Name of shadow field
    """

    def __init__(self, block_ptr: IBlockPtr) -> None:
        self._block_ptr = block_ptr
        self._originals: dict[str, GlFieldInfo | V8FieldInfo] = dict()
        self._caches: dict[str, sweep_parts.ShadowBufferCache] = dict()

    def add_shadow(self, original: GlFieldInfo | V8FieldInfo):
        self._originals[original.field.name] = original

    def view_shadow(self, original_name: str) -> AugExpr:
        original = self._originals[original_name]
        match original:
            case GlFieldInfo():
                return AugExpr.format(
                    "this->{}({})", self._getter(original.field.name), original.glfield
                )
            case V8FieldInfo():
                return self._cache_member(original).view(original.ex_field)

    def perform_swap(
        self, original_name: str, shadow_info: GlFieldInfo | V8FieldInfo
    ) -> AugExpr:
        match shadow_info:
            case GlFieldInfo():
                original = cast(GlFieldInfo, self._originals[original_name])
                return AugExpr.format(
                    "{};", original.glfield.swapDataPointers(shadow_info.glfield)
                )
            case V8FieldInfo():
                original_info = cast(V8FieldInfo, self._originals[original_name])
                return AugExpr.format(
                    "{};",
                    self._cache_member(original_info).swapBuffers(
                        original_info.ex_field, self._block_ptr.deref()
                    ),
                )

    def render(self, sfg: SfgComposer):
        if not self._originals:
            return ()

        sfg.include("<memory>")

        cache_ptrs = []
        getters = []

        for orig_name, orig in self._originals.items():
            match orig:
                case GlFieldInfo():
                    unique_ptr_type = PsCustomType(
                        f"std::unique_ptr< {orig.glfield.field_type} >"
                    )
                    cache_ptr_name = self._cache_member_name(orig.field.name)
                    cache_ptrs.append(sfg.var(cache_ptr_name, unique_ptr_type))

                    getters.append(
                        sfg.method(self._getter(orig_name))
                        .returns(orig.glfield.get_dtype())
                        .inline()(
                            sfg.branch(f"{cache_ptr_name} == nullptr")(
                                AugExpr.format(
                                    "{}.reset({});",
                                    cache_ptr_name,
                                    orig.glfield.cloneUninitialized(),
                                )
                            ),
                            f"return {cache_ptr_name}.get();",
                        )
                    )
                case V8FieldInfo():
                    cache_ptrs.append(self._cache_member_var(orig))

        return (sfg.private(*cache_ptrs, *getters),)

    def _getter(self, orig_name: str) -> str:
        return f"_getShadow_{orig_name}"

    def _cache_member_name(self, orig_name: str) -> str:
        return f"shadow_{orig_name}_"

    def _cache_member_var(self, orig: V8FieldInfo) -> sweep_parts.ShadowBufferCache:
        if orig.field.name not in self._caches:
            self._caches[orig.field.name] = sweep_parts.ShadowBufferCache(
                TField=orig.ex_field.get_dtype()
            ).var(self._cache_member_name(orig.field.name))

        return self._caches[orig.field.name]

    def _cache_member(self, orig: V8FieldInfo) -> sweep_parts.ShadowBufferCache:
        return sweep_parts.ShadowBufferCache(TField=orig.ex_field.get_dtype()).bind(
            f"this->{self._cache_member_name(orig.field.name)}"
        )


def combine_vectors(
    scalars: set[SfgVar],
) -> dict[SupportsVectorExtraction, tuple[SfgVar, ...]]:
    """Attempt to combine vector component symbols into vectors.

    This function modifies the `scalars` parameter in-place by removing grouped scalar
    components and replacing them by their vectors.
    """
    potential_vectors: defaultdict[str, list[tuple[int, SfgVar]]] = defaultdict(list)

    for s in scalars:
        tokens = s.name.split("_")
        try:
            coord = int(tokens[-1])
            vec_name = "_".join(tokens[:-1])
            potential_vectors[vec_name].append((coord, s))
        except ValueError:
            pass

    all_vectors: dict[SupportsVectorExtraction, tuple[SfgVar, ...]] = dict()

    for name, entries in potential_vectors.items():
        entries = sorted(entries, key=lambda t: t[0])
        coords = [e[0] for e in entries]
        components = tuple(e[1] for e in entries)
        scalar_types = set(e[1].dtype for e in entries)

        vec_type: type[AugExpr]
        if set(coords) == {0, 1}:
            vec_type = Vector2
        elif set(coords) == {0, 1, 2}:
            vec_type = Vector3
        else:
            continue

        if len(scalar_types) > 1:
            warnings.warn(
                f"Skipping vector grouping for vector {name}: "
                f"Encountered vector components {components} with conflicting data types {scalar_types}.",
                UserWarning,
            )
            continue

        name_conflict = False
        for s in scalars:
            if s.name == name:
                warnings.warn(
                    f"Skipping vector grouping for vector {name}: "
                    f"Vector name conflicts with existing scalar parameter {s}.",
                    UserWarning,
                )
                name_conflict = True

        if name_conflict:
            continue

        scalar_type = deconstify(scalar_types.pop())
        vector = vec_type(scalar_type).var(name)
        all_vectors[vector] = components

        for c in components:
            scalars.remove(c)
        scalars.add(asvar(vector))

    return all_vectors


class Sweep(CustomGenerator):
    """Generate a waLBerla sweep from a pystencils kernel.

    Args:
        name: Name of the sweep class
        assignments: Assignment collection defining the pystencils kernel
        config: Optional code generator configuration. Options specified in this configuration
            override options from the `WalberlaBuildConfig`.
    """

    _use_v8_fields: bool = False

    class _UseV8Fields:
        def __init__(self, reset_to: bool):
            self._reset_to = reset_to

        def __enter__(self):
            pass

        def __exit__(self, exc_type, exc_value, traceback):
            Sweep._use_v8_fields = self._reset_to

    @staticmethod
    def use_v8core_fields(use: bool = True):
        """Generate code for the experimental field system in ``walberla::v8::memory``."""
        prev_value = Sweep._use_v8_fields
        Sweep._use_v8_fields = use
        return Sweep._UseV8Fields(prev_value)

    def __init__(
        self,
        name: str,
        symbolic_kernel: SymbolicKernel,
        config: CreateKernelConfig | None = None,
    ):
        self._name = name

        #   Normalize kernel

        self._symbolic_kernel: AssignmentCollection | Flowgraph
        match symbolic_kernel:
            case AssignmentCollection() | Flowgraph():
                self._symbolic_kernel = symbolic_kernel
            case FlowgraphNode():
                self._symbolic_kernel = tie(symbolic_kernel, name=name)
            case _:
                self._symbolic_kernel = AssignmentCollection(symbolic_kernel)  # type: ignore

        #   Prepare codegen config
        if isinstance(self._symbolic_kernel, AssignmentCollection):
            if config is not None:
                cfg = config.copy()

                if cfg.get_option("ghost_layers") is not None:
                    raise ValueError(
                        "Specifying `ghost_layers` in your codegen config is invalid when generating a waLBerla sweep."
                    )

                if (
                    cfg.get_option("iteration_slice") is None
                    and cfg.get_option("index_field") is None
                ):
                    cfg.ghost_layers = 0
            else:
                cfg = CreateKernelConfig(ghost_layers=0)
        else:
            cfg = CreateKernelConfig()

        manual_grid: bool = cfg.gpu.get_option("manual_launch_grid")
        if manual_grid:
            raise ValueError(
                "Setting `gpu.manual_launch_grid = True` is invalid for waLBerla sweeps."
            )

        self._gen_config = cfg

        #   Set only later once the full codegen config is known
        self._glfield_type: type[GpuFieldPtr] | type[GhostLayerFieldPtr]
        self._memtag_t: PsType

        #   Map from shadow field to shadowed field
        self._shadow_fields: dict[Field, Field] = dict()

        #   RESULTS - unset at this point
        self._generated_class: type[GeneratedClassWrapperBase] | None = None
        self._properties_container: type[PropertiesContainer] | None = None

    #   CONFIGURATION

    @property
    def sparse(self) -> bool:
        """If set to ``True``, the sweep is generated as a sparse sweep.

        Instead of iterating over all cells on a block,
        sparse sweeps process only cells from a given *index vector*.
        They can be used to implement phenomena that should only be applied
        in small regions of the simulation space,
        such as boundary conditions.

        If the ``config`` argument passed to the constructor has an
        `index_field <pystencils.codegen.config.CreateKernelConfig.index_field>` set,
        the sweep is automatically marked *sparse*.
        """
        return self._gen_config.get_option("index_field") is not None

    @sparse.setter
    def sparse(self, sparse_iteration: bool):
        if sparse_iteration:
            if self._gen_config.get_option("index_field") is not None:
                return

            if self._gen_config.get_option("index_dtype") != create_type("int64"):
                raise ValueError(
                    "Sparse sweeps require `int64_t` as their index data type. Check your code generator config."
                )

            self._gen_config.index_field = Field.create_generic(
                "indexList", 1, CellIdx, field_type=FieldType.INDEXED
            )
            self._gen_config.ghost_layers = None
        else:
            self._gen_config.index_field = None
            self._gen_config.ghost_layers = 0

    def swap_fields(self, field: Field, shadow_field: Field):
        """Register two fields as a swapping pair.

        The generated sweep will treat ``shadow_field`` as a temporary shadow of ``field``.
        The shadow field will not occur in the sweep's public API,
        but me managed internally.
        The data arrays of ``field`` and ``shadow_field`` will be swapped
        after each invocation of the sweep, such that data written to the shadow field
        overwrites the old content of ``field``.
        """
        if field in self._shadow_fields:
            raise ValueError(f"Field swap for {field} was already registered.")
        if shadow_field in self._shadow_fields:
            raise ValueError(f"Field swap for {shadow_field} was already registered.")
        if field.dtype != shadow_field.dtype:
            raise ValueError(
                "Field and its shadow must have the same element type for swapping"
            )

        self._shadow_fields[shadow_field] = field

    #   CODE GENERATION

    def _set_field_interface(self, target: Target):
        if target.is_gpu():
            self._glfield_type = GpuFieldPtr
            self._memtag_t = MemTags.unified
        elif target.is_cpu():
            self._glfield_type = GhostLayerFieldPtr
            self._memtag_t = MemTags.host
        else:
            raise ValueError(
                f"Cannot generate sweep for target {self._gen_config.target}"
            )

    def _make_field_info(self, f: Field | IField, target: Target) -> FieldInfo:
        match f:
            case Field():
                match f.field_type:
                    case FieldType.GENERIC | FieldType.CUSTOM:
                        if self._use_v8_fields:
                            ex_field = v8.Field.from_field(f, self._memtag_t)
                            buffer_view = ex_field.bufferViewType().var(
                                f.name + "_view"
                            )
                            return V8FieldInfo(f, ex_field, buffer_view)
                        else:
                            glfield = self._glfield_type.create(f)
                            data_id = BlockDataID().var(f"{f.name}Id")
                            return GlFieldInfo(f, glfield, data_id)
                    case FieldType.INDEXED:
                        assert isinstance(f.dtype, PsStructType)
                        idx_list = SparseIndexList.from_field(f, target=target)
                        view = idx_list.view_type().var(f"{f.name}_view")
                        return IndexListInfo(f, idx_list, view)
                    case _:
                        raise ValueError(
                            f"Unexpected field type: {f.field_type} at field  {f}"
                        )
            case TensorField():
                if not self._use_v8_fields:
                    raise RuntimeError(
                        "Can only use new-style algebraic fields together with V8 core fields.\n"
                        "Call `Sweep.use_v8core_fields()` first."
                    )

                if f.layout not in (MemoryLayout.FZYX, MemoryLayout.ZYXF):
                    raise ValueError(
                        f"Invalid field memory layout {f.layout} of field {f}"
                    )

                ex_field = v8.Field.from_field(f, self._memtag_t)
                buffer_view = ex_field.bufferViewType().var(f.name + "_view")
                return V8FieldInfo(f, ex_field, buffer_view)
            case _:
                raise ValueError(
                    f"Algebraic field type {type(f)} not supported by SweepGen"
                )

    def _render_invocation(
        self,
        sfg: SfgComposer,
        target: Target,
        khandle: SfgKernelHandle,
        exec_tag: v8.exec_tag.GPU | None = None,
    ) -> SfgCallTreeNode:
        """Render and return the kernel invocation plus a set of additional parameters required
        at the call site."""

        if target.is_gpu():
            assert exec_tag is not None

            from pystencilssfg.composer.gpu_composer import GpuInvocationBuilder
            from pystencils.codegen.gpu_indexing import (
                DynamicBlockSizeLaunchConfiguration,
                AutomaticLaunchConfiguration,
            )

            invoker = GpuInvocationBuilder(sfg.context, khandle)
            invoker.stream = exec_tag.stream()

            match invoker._launch_config:
                case DynamicBlockSizeLaunchConfiguration():
                    return sfg.seq(
                        sfg.branch(sfg.expr("{}.has_value()", exec_tag.block()))(
                            invoker(block_size=sfg.expr("{}.value()", exec_tag.block()))
                        )(invoker())
                    )

                case AutomaticLaunchConfiguration():
                    return sfg.seq(
                        sfg.branch(AugExpr.format("{}.has_value()", exec_tag.block()))(
                            'throw std::runtime_error{"Cannot customize GPU block size for this sweep"};'
                        ),
                        invoker(),
                    )
                case _:
                    assert False, "unreachable code"

        else:
            return sfg.call(khandle)

    def generate(self, sfg: SfgComposer) -> None:
        build_config = WalberlaBuildConfig.from_sfg(sfg)
        gen_config = build_config.get_pystencils_config()
        gen_config.override(self._gen_config)

        target = gen_config.get_target()
        self._set_field_interface(target)

        assignments = BlockforestParamExtraction.process(self._symbolic_kernel)

        with SuppressDiagnostics(sfg, "unused-variable"):
            knamespace = sfg.kernel_namespace(f"{self._name}_kernels")
            khandle = knamespace.create(assignments, self._name, gen_config)

        exec_tag: v8.exec_tag.GPU | None = None
        if target.is_gpu():
            sfg.include("walberla/v8/sweep/ExecutionTags.hpp")

            default_exec_tag = "walberla::v8::sweep::exectag::GPU{}"
            exec_tag = v8.exec_tag.GPU().var("exTag")
        else:
            exec_tag = None

        ker_invocation = self._render_invocation(
            sfg, target, khandle, exec_tag=exec_tag
        )

        all_fields: dict[str, FieldInfo] = {
            f.name: self._make_field_info(f, target) for f in khandle.fields
        }

        block = IBlockPtr().var("block")

        swaps: dict[str, GlFieldInfo | V8FieldInfo] = dict()
        shadows_cache = ShadowFieldsManager(block)

        for shadow, orig in self._shadow_fields.items():
            shadow_fi = all_fields[shadow.name]
            assert isinstance(shadow_fi, GlFieldInfo | V8FieldInfo)
            original_fi = all_fields[orig.name]
            assert isinstance(original_fi, GlFieldInfo | V8FieldInfo)
            swaps[orig.name] = shadow_fi
            shadows_cache.add_shadow(original_fi)

        block_fields = sorted(
            (fi for fi in all_fields.values() if fi.field not in self._shadow_fields),
            key=lambda fi: fi.field.name,
        )

        props_builder = PropertiesContainerBuilder()

        parameters = khandle.scalar_parameters

        blockforest_ref = StructuredBlockForest(ref=True).var("blocks")
        blockforest_params = BlockforestParamExtraction(blockforest_ref, block)
        parameters, need_blockforest = blockforest_params.filter_params(parameters)

        if need_blockforest:
            blockforest_ptr = props_builder.add_blockforest_shared_ptr()

        vector_groups = combine_vectors(parameters)

        for fi in block_fields:
            constraints: tuple[PropertyConstraint, ...]
            if isinstance(fi, V8FieldInfo) and isinstance(fi.field, TensorField):
                assert isinstance(fi.entity, v8.Field)

                expected_layout = (
                    Layout.fzyx if fi.field.layout == MemoryLayout.FZYX else Layout.zyxf
                )

                constraints = (
                    PropertyConstraint.equals(
                        fi.entity.numGhostLayers(),
                        str(fi.field.ghost_layers),
                        f"Invalid number of ghost layers on field {fi.field.name}. Expected {fi.field.ghost_layers}",
                    ),
                    PropertyConstraint.equals(
                        fi.entity.layout(),
                        expected_layout,
                        f"Invalid memory layout of field {fi.field.name}. Expected {expected_layout}",
                    ),
                )
            else:
                constraints = ()

            props_builder.add_property(
                fi.entity, setter=False, getter=True, constraints=constraints
            )

        for s in sorted(parameters, key=lambda p: p.name):
            props_builder.add_property(s, setter=True, getter=True)

        with sfg.namespace("detail"):
            props_struct = props_builder.render_struct(sfg, self._name + "Properties")

        property_cache = props_struct().var("properties_")
        property_cache_ref = props_struct(ref=True).bind(f"this->{property_cache}")

        def render_runmethod(
            ci: CellInterval | None = None, generate_swap: bool = True
        ):
            return [
                #   Get IDs from class
                *(
                    sfg.init(fi.entity)(property_cache_ref.get(fi.entity))
                    for fi in block_fields
                ),
                #   Extract field views
                *(sfg.init(fi.view)(fi.create_view(block)) for fi in block_fields),
                #   Get shadow fields from cache
                *(
                    sfg.init(shadow_info.view)(shadows_cache.view_shadow(orig_name))
                    for orig_name, shadow_info in swaps.items()
                ),
                #   Map domain fields to pystencils fields
                *(
                    sfg.map_field(fi.field, fi.with_cell_interval(ci))
                    for fi in all_fields.values()
                    if isinstance(fi, DomainFieldInfo)
                ),
                #   Extract indexing information from field view for all remaining fields
                *(
                    sfg.map_field(fi.field, fi.view_extraction())
                    for fi in all_fields.values()
                    if not isinstance(fi, DomainFieldInfo)
                ),
                #   Get parameters from class
                *(
                    sfg.init(param)(property_cache_ref.get(param))
                    for param in parameters
                ),
                #   Extract scalars from vectors
                *(
                    sfg.map_vector(components, vector)
                    for vector, components in vector_groups.items()
                ),
                #   Extract geometry information
                *(
                    (
                        sfg.init(blockforest_ref)(
                            AugExpr.format(
                                "*({})", property_cache_ref.get(blockforest_ptr)
                            )
                        ),
                    )
                    if need_blockforest
                    else ()
                ),
                *(blockforest_params.render_extractions(sfg, ci)),
                #   Invoke the kernel
                ker_invocation,
                #   Perform field swaps
                *(
                    (
                        shadows_cache.perform_swap(orig_name, shadow_info)
                        for orig_name, shadow_info in swaps.items()
                    )
                    if generate_swap
                    else ()
                ),
            ]

        def render_swap_only():
            return [
                *(
                    sfg.init(fi.entity)(property_cache_ref.get(fi.entity))
                    for fi in block_fields
                    if fi.field.name in swaps
                ),
                *(
                    (
                        shadows_cache.perform_swap(orig_name, shadow_info)
                        for orig_name, shadow_info in swaps.items()
                    )
                ),
            ]

        if target.is_gpu():
            runmethods = [
                sfg.method("operator()")(*render_runmethod()).params(
                    block, (exec_tag, default_exec_tag)
                ),
            ]

            if not self.sparse:
                ci_var = CellInterval(const=True, ref=True).var("ci")
                runmethods.append(
                    sfg.method("runOnCellInterval")(
                        *render_runmethod(ci_var, generate_swap=False)
                    ).params(block, ci_var, (exec_tag, default_exec_tag))
                )

        else:
            runmethods = [sfg.method("operator()")(*render_runmethod())]

            if not self.sparse:
                ci_var = CellInterval(const=True, ref=True).var("ci")
                runmethods.append(
                    sfg.method("runOnCellInterval")(
                        *render_runmethod(ci_var, generate_swap=False)
                    )
                )

        if swaps:
            runmethods.append(sfg.method("swapShadowBuffers")(*render_swap_only()))

        sfg.klass(self._name)(
            sfg.public(
                property_cache.render_forwarding_ctor(sfg),
                *property_cache.render_public_interface(sfg),
                *runmethods,
            ),
            sfg.private(property_cache),
            *shadows_cache.render(sfg),
        )

        gen_class = sfg._cursor.get_entity(self._name)
        assert gen_class is not None
        from pystencilssfg.ir.entities import SfgClass

        assert isinstance(gen_class, SfgClass)

        class GenClassWrapper(GeneratedClassWrapperBase):
            _class = cast(SfgClass, gen_class)

        self._generated_class = GenClassWrapper
        self._properties_container = props_struct

    #   CODE-GENERATION RESULTS
    #   These properties are only available after the sweep was generated

    @property
    def generated_class(self) -> type[GeneratedClassWrapperBase]:
        if self._generated_class is None:
            raise AttributeError(
                "Generated class is unavailable - code generation was not run yet."
            )

        return self._generated_class

    @property
    def properties_container(self) -> type[PropertiesContainer]:
        if self._properties_container is None:
            raise AttributeError(
                "Properties container is unavailable - code generation was not run yet."
            )

        return self._properties_container
