"""Shared helpers of the perfusion tests."""

import dataclasses
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING

from pbpk.conftest import compiled
from sbmlutils.factory import Compartment, FactoryResult, Model, Parameter, create_model
from sbmlutils.metadata import SBO

from pkpdsim.perfusion import core, ids
from pkpdsim.perfusion.definition import (
    Circuit,
    GenericOrgan,
    KidneyOrgan,
    LiverOrgan,
    Organ,
    Perfusate,
    PerfusionDefinition,
)
from pkpdsim.sbml.objects import SbmlObjects
from pkpdsim.sbml.units import MODEL_UNITS, OrganUnits, U
from pkpdsim.sbml.values import Value
from pkpdsim.species import Species as BuildSpecies

if TYPE_CHECKING:
    from core_runner import CoreRunner

__all__ = [
    "CELLS",
    "VASCULAR",
    "ZONE",
    "generic_definition",
    "kidney_definition",
    "liver_definition",
    "load_circuit",
    "load_zone",
    "zone_model",
    "zone_objects",
]

ZONE = "z1"
CELLS = ids.cells(ZONE)
VASCULAR = ids.vascular(ZONE)
CELL_VOLUME = 0.0069
"""The cells of a liver of 10 g (l), 0.69 of its volume."""
VASCULAR_VOLUME = 0.1
"""The closed vascular space of the test zone (l), as large as a reservoir."""


def zone_objects(
    zone: str,
    cells: str,
    vascular: str,
    params: core.CoreParameters,
    *,
    profile: Mapping[str, float] | None = None,
    composition: core.Composition | None = None,
    bile: bool = True,
    released: tuple[str, ...] = ids.RELEASABLE,
) -> SbmlObjects:
    """Get the cellular core of a zone and its vascular space (the objects of a kidney zone)."""
    return core.core_objects(
        core.CoreNames(zone),
        cells,
        vascular,
        params,
        profile=profile,
        composition=composition,
        bile=bile,
        released=released,
    )


def zone_model(
    path: Path,
    params: core.CoreParameters | None = None,
    composition: core.Composition | None = None,
    bile: bool = True,
    zones: tuple[str, ...] = (ZONE,),
    profiles: Mapping[str, Mapping[str, float]] | None = None,
) -> FactoryResult:
    """Write a model of closed zones: the core with fixed vascular spaces.

    The temperature factor `f_T` is a constant 1, the constants of the core
    and of the buffer are defined once; nothing flows in or out.
    """
    params = params or core.CoreParameters.default()
    objects = SbmlObjects()
    compartments = []
    for zone in zones:
        cells, vascular = ids.cells(zone), ids.vascular(zone)
        objects += zone_objects(
            zone,
            cells,
            vascular,
            params,
            profile=(profiles or {}).get(zone),
            composition=composition,
            bile=bile,
        )
        compartments += [
            Compartment(
                cells,
                CELL_VOLUME,
                unit=U.litre,
                name=f"cells of {zone}",
                sboTerm=SBO.PHYSICAL_COMPARTMENT,
            ),
            Compartment(
                vascular,
                VASCULAR_VOLUME,
                unit=U.litre,
                name=f"vascular space of {zone}",
                sboTerm=SBO.PHYSICAL_COMPARTMENT,
            ),
        ]
    model = Model(
        "perfusion_zone",
        name="closed zones of a perfused organ",
        units=U,
        model_units=MODEL_UNITS,
        compartments=compartments,
        parameters=[
            Parameter(
                ids.F_T,
                1.0,
                U.dimensionless,
                constant=True,
                name="temperature factor",
                sboTerm=SBO.QUANTITATIVE_SYSTEMS_DESCRIPTION_PARAMETER,
            ),
            *core.buffer_parameters(),
            *core.core_parameters(params, bile=bile),
            *objects.parameters,
        ],
        species=objects.species,
        reactions=objects.reactions,
        rules=objects.rules,
        rate_rules=objects.rate_rules,
        assignments=objects.assignments,
    )
    return create_model(model, filepath=path, sbml_level=3, sbml_version=2)


def load_zone(path: Path) -> CoreRunner:
    """Load a written zone model at `O0` with tight integrator tolerances."""
    r = compiled(path)
    r.integrator.absolute_tolerance = 1e-14
    r.integrator.relative_tolerance = 1e-10
    return r


def liver_definition(
    zones: int = 1,
    *,
    profiles: Mapping[str, Sequence[float]] | None = None,
    tracers: Sequence[str] = (),
    temperature: float = 37.0,
    sid: str = "perfusion_liver",
) -> PerfusionDefinition:
    """Get the rat liver in the circuit of the parameter database."""
    perfusate = Perfusate.default()
    if tracers:
        perfusate = dataclasses.replace(perfusate, tracers=tuple(tracers))
    return PerfusionDefinition(
        sid=sid,
        name="perfused rat liver",
        species=BuildSpecies.RAT,
        organ=LiverOrgan.default(zones=zones, profiles=profiles or {}),
        circuit=Circuit.default(),
        perfusate=perfusate,
        temperature=Value(
            temperature, OrganUnits.delta_degC, "ModelChoice", "the test temperature"
        ),
        core=core.CoreParameters.default(),
    )


def _definition(
    organ: Organ,
    core_section: str,
    *,
    tracers: Sequence[str],
    sid: str,
    name: str,
) -> PerfusionDefinition:
    """Get an organ in the circuit of the parameter database."""
    perfusate = Perfusate.default()
    if tracers:
        perfusate = dataclasses.replace(perfusate, tracers=tuple(tracers))
    return PerfusionDefinition(
        sid=sid,
        name=name,
        species=BuildSpecies.RAT,
        organ=organ,
        circuit=Circuit.default(),
        perfusate=perfusate,
        temperature=Value(
            37.0, OrganUnits.delta_degC, "ModelChoice", "the test temperature"
        ),
        core=core.CoreParameters.default(core_section),
    )


def kidney_definition(
    zones: int = 1, *, tracers: Sequence[str] = (), sid: str = "perfusion_kidney"
) -> PerfusionDefinition:
    """Get the rat kidney in the circuit of the parameter database."""
    return _definition(
        KidneyOrgan.default(zones=zones),
        "kidney_rat",
        tracers=tracers,
        sid=sid,
        name="perfused rat kidney",
    )


def generic_definition(
    key: str = "mu",
    mass: float = 5.0,
    *,
    tracers: Sequence[str] = (),
    sid: str = "perfusion_muscle",
) -> PerfusionDefinition:
    """Get a generic organ (the muscle by default) of `mass` g in the circuit."""
    organ = GenericOrgan(key, Value(mass, OrganUnits.g, "ModelChoice", "the test mass"))
    return _definition(
        organ, "generic", tracers=tracers, sid=sid, name=f"perfused rat {key}"
    )


def load_circuit(path: Path) -> CoreRunner:
    """Load a built circuit at `O0` with tight integrator tolerances."""
    return load_zone(path)
