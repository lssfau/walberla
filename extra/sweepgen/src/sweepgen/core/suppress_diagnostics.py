# This file is part of waLBerla. waLBerla is free software: you can
# redistribute it and/or modify it under the terms of the GNU General Public
# License as published by the Free Software Foundation, either version 3 of
# the License, or (at your option) any later version.
#
# waLBerla is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
# for more details.
#
# You should have received a copy of the GNU General Public License along
# with waLBerla (see COPYING.txt). If not, see <http://www.gnu.org/licenses/>.


from __future__ import annotations

from typing import Iterable
from abc import ABC, abstractmethod
from warnings import warn
from dataclasses import dataclass

from enum import Enum, auto

from pystencilssfg import SfgComposer

from ..build_config import get_build_config


class Diagnostic(Enum):
    UNUSED_VARIABLE = auto()
    "Unused variable diagnostic (GCC: -Wunused-variable)"

    UNUSED_PARAMETER = auto()
    "Unused parameter diagnostic (GCC: -Wunused-parameter)"

    CONVERSION = auto()
    "Conversion diagnostic (GCC: -Wconversion)"

    PARENTHESES = auto()
    "Parentheses diagnostic (GCC: -Wparentheses)"


class Preprocessor(ABC):
    """Compiler-specific preprocessor handling"""

    AVAILABLE: dict[str, type[Preprocessor]] = dict()
    """Dictionary mapping compiler IDs to available preprocessors.

    Automatically built from subclasses of ``Preprocessor``.
    """

    priority: int
    """Priority of this preprocessor."""

    def __init_subclass__(cls, hidden: bool = False) -> None:
        if not hidden:
            Preprocessor.AVAILABLE[cls.__name__] = cls

    @abstractmethod
    def detection(self) -> str:
        """A preprocessor boolean expression that evaluates to true if this preprocessor is active"""

    @abstractmethod
    def enter(
        self, sfg: SfgComposer, diagnostics: tuple[Diagnostic, ...], impl: bool = True
    ):
        """Emit preprocessor directives to enter the suppression region."""

    @abstractmethod
    def exit(
        self, sfg: SfgComposer, diagnostics: tuple[Diagnostic, ...], impl: bool = True
    ):
        """Emit preprocessor directives to exit the suppression region."""

    @staticmethod
    def type_from_compiler_id(compiler_id: str) -> type[Preprocessor]:
        if compiler_id not in Preprocessor.AVAILABLE:
            raise ValueError(f"Unknown or unsupported compiler id: {compiler_id}")

        return Preprocessor.AVAILABLE[compiler_id]


class GccLike(Preprocessor, hidden=True):

    priority = 0

    #   See https://gcc.gnu.org/onlinedocs/gcc/Diagnostic-Pragmas.html

    def detection(self) -> str:
        return "defined(__GNUC__)"

    def enter(
        self, sfg: SfgComposer, diagnostics: tuple[Diagnostic, ...], impl: bool = True
    ):
        sfg.code("#pragma GCC diagnostic push", impl=impl)

        for diag in diagnostics:
            diag_text = "-W" + diag.name.lower().replace("_", "-")
            sfg.code(f'#pragma GCC diagnostic ignored "{diag_text}"', impl=impl)

    def exit(
        self, sfg: SfgComposer, diagnostics: tuple[Diagnostic, ...], impl: bool = True
    ):
        sfg.code("#pragma GCC diagnostic pop", impl=impl)


class GNU(GccLike):
    pass


class Clang(GccLike):
    pass


class IntelLLVM(GccLike):
    pass


class NVIDIA(Preprocessor):

    #   NVCC preprocessor must be checked before host preprocessor
    priority = 1

    def detection(self) -> str:
        return "defined(__NVCC__) && defined(__NVCC_DIAG_PRAGMA_SUPPORT__)"

    def enter(
        self, sfg: SfgComposer, diagnostics: tuple[Diagnostic, ...], impl: bool = True
    ):
        sfg.code("#pragma nv_diagnostic push", impl=impl)

        for diag in diagnostics:
            diag_text = self._diag_id(diag)
            sfg.code(f"#pragma nv_diag_suppress {diag_text}", impl=impl)

    def exit(
        self, sfg: SfgComposer, diagnostics: tuple[Diagnostic, ...], impl: bool = True
    ):
        sfg.code("#pragma nv_diagnostic pop", impl=impl)

    def _diag_id(self, diag: Diagnostic) -> str:
        match diag:
            case Diagnostic.UNUSED_VARIABLE:
                return "177 // unused variable"
            case _:
                raise ValueError(f"Unknown NVCC diagnostic ID for {diag}")


@dataclass(frozen=True)
class DiagnosticSetting:
    diagnostic: Diagnostic
    only: frozenset[type[Preprocessor]] | None

    @staticmethod
    def make(
        diag: str | Diagnostic, only: Iterable[str | type[Preprocessor]] | None = None
    ):
        if isinstance(diag, str):
            diag = Diagnostic[diag.upper().replace("-", "_")]

        only_preprocessors = (
            frozenset(
                (
                    Preprocessor.type_from_compiler_id(prep)
                    if isinstance(prep, str)
                    else prep
                )
                for prep in only
            )
            if only is not None
            else None
        )

        return DiagnosticSetting(diag, only_preprocessors)


class SuppressDiagnostics:
    """Context manager that suppresses compiler diagnostics."""

    def __init__(
        self,
        sfg: SfgComposer,
        *diags: str | Diagnostic,
        impl: bool = True,
        preprocessors: list[Preprocessor] | None = None,
    ):
        self._sfg = sfg

        self._diagnostics: set[DiagnosticSetting] = set()
        self._impl = impl

        if preprocessors is None:
            preprocessors = []

            cfg = get_build_config(sfg)

            main_prep = Preprocessor.AVAILABLE.get(cfg.cxx_compiler_id)
            if main_prep is None:
                warn(
                    f"Compiler {cfg.cxx_compiler_id} not supported by SuppressDiagnostics. "
                    "Diagnostics will not be suppressed.",
                    UserWarning,
                )
            else:
                preprocessors.append(main_prep())

            if cfg.cuda_enabled:
                preprocessors.append(NVIDIA())

        self._preprocessors = tuple(
            sorted(preprocessors, key=lambda p: p.priority, reverse=True)
        )

        self.suppress(*diags)

    def suppress(
        self,
        *diags: str | Diagnostic,
        only: Iterable[str | type[Preprocessor]] | None = None,
    ) -> SuppressDiagnostics:
        for diag in diags:
            self._diagnostics.add(DiagnosticSetting.make(diag, only))
        return self

    def _diags_for_preprocessor(self, prep: Preprocessor) -> tuple[Diagnostic, ...]:
        return tuple(
            sorted(
                (
                    d.diagnostic
                    for d in self._diagnostics
                    if (d.only is None or type(prep) in d.only)
                ),
                key=lambda d: d.name,
            )
        )

    def __enter__(self):
        if self._diagnostics:
            for i, prep in enumerate(self._preprocessors):
                selected_diags = self._diags_for_preprocessor(prep)

                if_ = "if" if i == 0 else "elif"
                self._sfg.code(f"#{if_} {prep.detection()}", impl=self._impl)
                prep.enter(self._sfg, selected_diags, self._impl)

                if i == len(self._preprocessors) - 1:
                    self._sfg.code("#endif", impl=self._impl)

    def __exit__(self, exc_type, exc_val, exc_tb):
        if exc_type is None and self._diagnostics:
            for i, prep in enumerate(self._preprocessors):
                selected_diags = self._diags_for_preprocessor(prep)

                if_ = "if" if i == 0 else "elif"
                self._sfg.code(f"#{if_} {prep.detection()}", impl=self._impl)
                prep.exit(self._sfg, selected_diags, self._impl)

                if i == len(self._preprocessors) - 1:
                    self._sfg.code("#endif", impl=self._impl)
