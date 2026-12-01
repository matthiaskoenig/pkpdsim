"""The SBML writing kit: every name it holds has one module, the kit's.

The kit (`pkpdsim.sbml`) is the layer below the PBPK library, the zonation
engine and the machine perfusion library, and it was filled by moving the
pieces the three shared out of them. A moved name lives in the kit only: the
modules it moved out of do not re-export it, and the kit has one name per
object. The layering itself is pinned by `tests/zonation/test_limits.py`.

The checks are generated and not listed: the public names of the kit
(`KIT_MODULES`) are collected from their `__all__`, and every module of the
libraries is walked over its own `__all__`. A name of the kit added to a
module of a library later is caught the day it is added.
"""

import importlib.util
import pkgutil
from importlib import import_module
from typing import Any

import pytest

KIT_MODULES = (
    "pkpdsim.sbml.annotation",
    "pkpdsim.sbml.domains",
    "pkpdsim.sbml.objects",
    "pkpdsim.sbml.parameters",
    "pkpdsim.sbml.units",
    "pkpdsim.sbml.values",
)
"""The modules of the kit, which own the moved names."""

LIBRARIES = ("pkpdsim.pbpk", "pkpdsim.perfusion", "pkpdsim.zonation")
"""The packages above the kit. Their package modules are the public faces of
the libraries, whose `__all__` gathers the names a model uses, the kit's
among them, and are not walked."""

REMOVED_MODULES = ("pkpdsim.pbpk.values", "pkpdsim.perfusion.units")
"""The modules which only re-exported names of the kit, removed in 0.55.0."""


def _kit_names() -> dict[str, Any]:
    """The public names of the kit, by name, each public in one kit module."""
    out: dict[str, Any] = {}
    owner: dict[str, str] = {}
    for name in KIT_MODULES:
        module = import_module(name)
        for public in module.__all__:
            assert public not in out, (
                f"'{public}' is public in both {owner[public]} and {name}"
            )
            out[public] = getattr(module, public)
            owner[public] = name
    return out


KIT = _kit_names()
"""The public names of the kit, by name."""


def _library_modules() -> list[str]:
    """The modules of the libraries, without their package modules."""
    names = []
    for package in LIBRARIES:
        path = import_module(package).__path__
        for info in pkgutil.walk_packages(path, prefix=f"{package}."):
            if not info.ispkg:
                names.append(info.name)
    return sorted(names)


@pytest.mark.parametrize("module", _library_modules())
def test_a_module_of_a_library_re_exports_no_name_of_the_kit(module: str) -> None:
    """A name of the kit is imported from the kit, never from a library module."""
    loaded = import_module(module)
    owned = sorted(
        name
        for name in getattr(loaded, "__all__", ())
        if name in KIT and getattr(loaded, name) is KIT[name]
    )
    assert owned == [], f"{module} re-exports the names of the kit {owned}"


@pytest.mark.parametrize("module", REMOVED_MODULES)
def test_a_module_which_only_re_exported_the_kit_is_gone(module: str) -> None:
    assert importlib.util.find_spec(module) is None


def test_an_object_of_the_kit_has_one_name() -> None:
    """No alias: the units of an organ are `OrganUnits`, the objects `SbmlObjects`."""
    classes = [id(value) for value in KIT.values() if isinstance(value, type)]
    assert len(classes) == len(set(classes))
    assert not hasattr(import_module("pkpdsim.sbml.units"), "PU")
    assert not hasattr(import_module("pkpdsim.perfusion.core"), "CoreObjects")


def test_the_engine_names_its_flows_alone() -> None:
    """`flow` and `is_zone` are the engine's, not names of the perfusion ids."""
    perfusion_ids = import_module("pkpdsim.perfusion.ids")
    assert "flow" not in perfusion_ids.__all__
    assert "is_zone" not in perfusion_ids.__all__
