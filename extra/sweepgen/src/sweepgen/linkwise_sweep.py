from __future__ import annotations

from typing import cast

from pystencils import DEFAULTS
from pystencils.types import PsStructType
from pystencils.grids import SparseIspaceSpec
from lbmpy.lattice import LinkwiseOperator

from pystencilssfg import SfgComposer, SfgVar
from pystencilssfg.composer.custom import CustomGenerator

from .sweep import Sweep
from .api import SparseIndexList, MemTags, cell_idx_t
from .core.properties import PropertiesContainerBuilder


class LinkwiseSweep(CustomGenerator):
    """Extension of `Sweep` for linkwise operators.

    `LinkwiseSweep` is to `Sweep` as `LinkwiseOperator <lbmpy.lattice.LinkwiseOperator>`
    is to `Operator <pystencils.flow.operators.Operator>`.
    It generates a sparse sweep with a link-wise iteration list from a ``LinkwiseOperator``.
    In addition, `LinkwiseSweep` also generates a factory class exposing member functions
    to prepare and populate the sweep's iteration list from various sources.

    Args:
        operator: The sweep's linkwise operator
    """

    def __init__(self, operator: LinkwiseOperator, *, name: str | None = None):
        self._operator = operator
        self._name = name if name is not None else operator.graph.name

    @property
    def operator(self) -> LinkwiseOperator:
        return self._operator

    def generate(self, sfg: SfgComposer) -> None:
        sweep = Sweep(self._operator)

        ispace = cast(SparseIspaceSpec, self._operator.ispace)
        index_field = ispace.index_vector
        assert index_field is not None
        index_struct_type = cast(PsStructType, index_field.dtype)
        self._render_link_struct(sfg, index_struct_type)

        sfg.generate(sweep)

        target = sweep.kernel_handle.kernel.target
        stencil = self._operator.stencil

        #   Build factory
        sfg.include("walberla/sweepgen/boundaries/GenericBoundary.hpp")

        factory_name = f"{self._name}Factory"
        factory_crtp_base = (
            f"walberla::sweepgen::GenericBoundaryFactory< {factory_name} >"
        )
        memtag_t = MemTags.unified if target.is_gpu() else MemTags.host

        index_vector_name = index_field.name
        index_vector = SparseIndexList(
            index_struct_type, memtag_t=memtag_t, ref=True
        ).var(index_vector_name)

        #   Create a property cache for forwarding all sweep parameters
        #   except the index vector
        sweep_type = sweep.generated_class()
        sweep_props_container = sweep.properties_container

        factory_args_factory = PropertiesContainerBuilder()
        for param in sweep_props_container.ctor_params:
            if param.name != index_vector_name:
                factory_args_factory.add_property(param, getter=False, setter=False)

        with sfg.namespace("detail"):
            factory_args_struct = factory_args_factory.render_struct(
                sfg, f"{self._name}FactoryArgs"
            )
            factory_args_cache = factory_args_struct().var("factory_args_")
            factory_args_cache_ref = factory_args_struct().bind(
                f"this->{factory_args_cache}"
            )

        #   Factory constructor

        blockforest_ptr = PropertiesContainerBuilder.blockforest_shared_ptr
        args_without_blockforest = tuple(
            filter(lambda p: p != blockforest_ptr, factory_args_struct.ctor_params)
        )
        factory_ctor = (
            sfg.constructor(blockforest_ptr, *args_without_blockforest)
            .init("Base")(blockforest_ptr)
            .init(factory_args_cache)(*factory_args_cache.ctor_params)
        )

        sweep_ctor_args = {
            index_field.name: index_vector,
        } | {
            p.name: factory_args_cache_ref.get(p.var)
            for p in factory_args_struct.properties.values()
        }

        stencil_name = stencil.name
        sfg.include(f"walberla/stencil/{stencil_name}.h")

        sfg.klass(factory_name, bases=[f"public {factory_crtp_base}"])(
            sfg.public(
                f"using Base = {factory_crtp_base};",
                f"friend class {factory_crtp_base};",
                f"using Stencil = walberla::stencil::{stencil_name};",
                f"using Sweep = {sweep_type.get_dtype().c_string()};",
                f"using memtag_t = {memtag_t.c_string()};",
                f"using IdxStruct = {index_struct_type.name};",
                "using DataStruct =  void;",
                factory_ctor,
            ),
            sfg.private(
                factory_args_cache,
                sfg.method(
                    "irregularFromIndexVector",
                )
                .returns(sweep_type.get_dtype())
                .inline()(sfg.expr("return {};", sweep_type.ctor(**sweep_ctor_args))),
            ),
        )

    def _render_link_struct(self, sfg: SfgComposer, struct_type: PsStructType):
        ctor = sfg.constructor()

        member_names = set(m.name for m in struct_type.members)

        ctor_args = [
            sfg.var(c + "_" if c in member_names else "", cell_idx_t)
            for c in DEFAULTS.index_struct_coordinate_names
        ] + [sfg.var("dir_", cell_idx_t)]

        for p in ctor_args:
            ctor.add_param(p)

        for member in struct_type.members:
            d_name, d_type = member.name, member.dtype
            var = SfgVar(d_name, d_type)
            var_ = SfgVar(d_name + "_", d_type)
            ctor.init(var)(sfg.expr("static_cast< {} >({})", d_type.c_string(), var_))

        sfg.struct(struct_type.name)(
            *(SfgVar(m.name, m.dtype) for m in struct_type.members),
            ctor,
        )
