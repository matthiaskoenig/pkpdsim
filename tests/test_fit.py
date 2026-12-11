"""The fit settings and the helpers of the mapping collections."""

import copy
import dataclasses

import pytest
from sbmlsim.experiment import ExperimentRunner
from sbmlsim.fit import ErrorModel, FitMapping, FitSettings
from sbmlsim.fit.objects import MappingMetaData
from sbmlsim.fit.options import (
    DataAtChangeType,
    LossFunctionType,
    ObjectiveType,
    ResidualType,
    WeightingCurvesType,
    WeightingPointsType,
)
from sbmlsim.model.tolerances import AbsoluteTolerance

from pkpdsim.fit import (
    PK_ERROR_MODEL,
    check_sampling_sites,
    default_fit_settings,
    mapping_metadata,
    metadata_filter,
)
from pkpdsim.metadata import (
    Coadministration,
    Dosing,
    PKPDMappingMetaData,
    Route,
    SamplingSite,
    Tissue,
)
from pkpdsim_toy import DATA_PATHS, TOY_PATH
from pkpdsim_toy.experiments.decay import ToyDecay


def test_the_default_settings_are_those_of_the_models() -> None:
    """The settings the models of pkdb_models share apart from the tolerances."""
    tolerance = AbsoluteTolerance(amount=1e-12, concentration=1e-12, other=1e-6)
    least_squares = FitSettings(
        residual=ResidualType.NORMALIZED,
        loss_function=LossFunctionType.LINEAR,
        weighting_curves=(WeightingCurvesType.MAPPING, WeightingCurvesType.POINTS),
        weighting_points=WeightingPointsType.ERROR_WEIGHTING,
        relative_tolerance=1e-6,
        absolute_tolerance=tolerance,
    )
    # the likelihood with the log-normal error model of the pharmacokinetics
    assert default_fit_settings(absolute_tolerance=tolerance) == dataclasses.replace(
        least_squares,
        objective=ObjectiveType.LIKELIHOOD,
        error_model=ErrorModel(
            kind="log", on_nonpositive="exclude", on_predose="exclude"
        ),
    )
    assert PK_ERROR_MODEL.excludes_nonpositive
    assert PK_ERROR_MODEL.excludes_predose
    # least squares on request, without an error model
    assert (
        default_fit_settings(tolerance, objective=ObjectiveType.LEAST_SQUARES)
        == least_squares
    )
    assert (
        default_fit_settings(tolerance, objective=ObjectiveType.POSTERIOR).error_model
        is PK_ERROR_MODEL
    )
    # the value of an objective selects it as well
    assert default_fit_settings(tolerance, objective="least_squares") == least_squares
    assert (
        default_fit_settings(1e-6, relative_tolerance=1e-8).relative_tolerance == 1e-8
    )


def test_the_data_at_a_change_is_compared_with_the_state_before_it() -> None:
    """sbmlsim's default, written out so that a change of it does not change the fits."""
    assert default_fit_settings(1e-8).data_at_change is DataAtChangeType.BEFORE


@pytest.fixture(scope="module")
def fit_mapping() -> FitMapping:
    runner = ExperimentRunner(
        experiment_classes=[ToyDecay],
        base_path=TOY_PATH,
        data_path=DATA_PATHS,
        simulator=None,
    )
    return runner.experiments["ToyDecay"]._fit_mappings["fm_decay_A"]


def test_the_metadata_of_a_mapping(fit_mapping: FitMapping) -> None:
    metadata = mapping_metadata(fit_mapping, PKPDMappingMetaData)
    assert metadata.route == "iv"


def test_other_metadata_is_an_error(fit_mapping: FitMapping) -> None:
    class OtherMetaData(MappingMetaData):
        pass

    with pytest.raises(TypeError, match="OtherMetaData required on"):
        mapping_metadata(fit_mapping, OtherMetaData)


def with_metadata(fit_mapping: FitMapping, **changes: object) -> FitMapping:
    """A copy of the mapping whose metadata differs in some fields."""
    metadata = mapping_metadata(fit_mapping, PKPDMappingMetaData)
    other = copy.copy(fit_mapping)
    other.metadata = dataclasses.replace(metadata, **changes)
    return other


def test_metadata_filter_defaults_to_the_shared_metadata() -> None:
    f = metadata_filter(route={Route.IV})
    assert f.metadata_type is PKPDMappingMetaData
    assert repr(
        metadata_filter(
            route={Route.PO, Route.IV},
            coadministration={Coadministration.NONE},
            excluded={"dosing": {Dosing.MULTIPLE}},
        )
    ) == (
        "MetadataFilter(PKPDMappingMetaData: route in [IV, PO] "
        "and coadministration in [NONE] and dosing not in [MULTIPLE])"
    )


def test_metadata_filter_takes_a_local_subclass() -> None:
    @dataclasses.dataclass(kw_only=True)
    class LocalMetaData(PKPDMappingMetaData):
        diplotype: str | None = None

    f = metadata_filter(LocalMetaData, diplotype={"*1/*1"})
    assert f.metadata_type is LocalMetaData


def test_mapping_metadata_defaults_to_the_shared_metadata(
    fit_mapping: FitMapping,
) -> None:
    assert mapping_metadata(fit_mapping).route == "iv"


def test_check_sampling_sites_names_every_mismatch(fit_mapping: FitMapping) -> None:
    assert not check_sampling_sites([fit_mapping], {"A": SamplingSite.ARM_VEIN})
    wrong = check_sampling_sites([fit_mapping], {"A": SamplingSite.VENOUS})
    assert len(wrong) == 1
    assert "'A'" in wrong[0]
    assert "ARM_VEIN" in wrong[0]
    assert "VENOUS" in wrong[0]
    other = with_metadata(fit_mapping, sampling_site=SamplingSite.ARTERIAL)
    problems = check_sampling_sites([fit_mapping, other], {"A": SamplingSite.ARM_VEIN})
    assert len(problems) == 1
    unknown = check_sampling_sites([fit_mapping, other], {"B": SamplingSite.ARM_VEIN})
    assert len(unknown) == 2
    assert all("no sampling site" in problem for problem in unknown)


def test_a_filter_on_the_sampling_site_compares_the_resolved_site(
    fit_mapping: FitMapping,
) -> None:
    arm = metadata_filter(sampling_site={SamplingSite.ARM_VEIN})
    not_applicable = metadata_filter(sampling_site={SamplingSite.NOT_APPLICABLE})
    assert arm("k", fit_mapping)
    assert not not_applicable("k", fit_mapping)
    urine = with_metadata(fit_mapping, tissue=Tissue.URINE)
    assert not_applicable("k", urine)
    assert not arm("k", urine)


def test_the_filter_value_of_the_sampling_site_is_the_resolved_site(
    fit_mapping: FitMapping,
) -> None:
    metadata = mapping_metadata(fit_mapping)
    assert metadata.sampling_site is None
    assert metadata.filter_value("sampling_site") is SamplingSite.ARM_VEIN
    assert metadata.filter_value("route") is Route.IV
