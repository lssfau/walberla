import pystencils as ps
import sweepgen as sg

from pystencilssfg import SourceFileGenerator, SfgComposer

from lbmpy import LBMConfig, create_lb_method
from lbmpy.velocityspace import D2Q9, D3Q19
from lbmpy.lattice import Lattice, linkwise_operator

sg.build_config.DEBUG.use_cpu_default()


def test_2d_operator(sfg: SfgComposer):
    with sfg.namespace("test_2d_operator"):
        d2q9 = D2Q9()
        f = Lattice("f", d2q9, layout="fzyx", dtype="int64")

        @linkwise_operator(d2q9)
        def set_sparse(_eq, i):
            _eq.store[f.post(i)] = i

        set_sparse.config.target = ps.Target.GenericCPU

        sfg.generate(sg.LinkwiseSweep(set_sparse))


def test_3d_operator(sfg: SfgComposer):
    with sfg.namespace("test_3d_operator"):
        d3q19 = D3Q19()
        f = Lattice("f", d3q19, layout="fzyx", dtype="int64")

        @linkwise_operator(d3q19)
        def set_sparse(_eq, i):
            _eq.store[f.post(i)] = i

        set_sparse.config.target = ps.Target.GenericCPU

        sfg.generate(sg.LinkwiseSweep(set_sparse))


with SourceFileGenerator() as sfg:
    sg.Sweep.use_v8core_fields()

    sfg.namespace("gen")

    test_2d_operator(sfg)
    test_3d_operator(sfg)
