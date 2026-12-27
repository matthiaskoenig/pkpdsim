"""Tests of the figure of a model, the SVG schematic of a definition.

The figure is checked as a drawing: valid SVG, every organ and substance
labelled, every label inside the canvas and inside its box, no two labels
overlapping. A label is a box from its position, its font size and the
width of a character of the monospace fonts of the figure (`CHAR_WIDTH`).
"""

import dataclasses
from pathlib import Path
from xml.etree import ElementTree

import pytest
from pymetadata.omex import EntryFormat
from svg_labels import (
    SVG,
    assert_inside_and_apart,
    assert_inside_box,
    parse_labels,
)

from pkpdsim.pbpk import (
    MM,
    Binding,
    CustomReaction,
    Direction,
    DoseDependentDissolution,
    Excretion,
    FirstOrderDissolution,
    Formula,
    Inhibition,
    Kp,
    LumenConversion,
    Membrane,
    Metabolism,
    Mode,
    ModelParameter,
    Organ,
    Part,
    PBPKDefinition,
    RegionalAbsorption,
    Route,
    SegmentedIntestine,
    Sex,
    SlowPool,
    Substance,
    Transport,
    U,
    Variants,
    create_archive,
    model_figure,
)
from pkpdsim.pbpk.visual.anatomy import anatomy_figure
from pkpdsim.sbml.domains import NONNEGATIVE

from .conftest import cardiac_pd, definition

#: the organ names of the rows of the figure
ORGANS = (
    "lung",
    "heart",
    "brain",
    "muscle",
    "skin",
    "adipose",
    "bone",
    "gonads",
    "kidney",
    "liver",
    "spleen",
    "pancreas",
    "stomach",
)


def seven_substances() -> PBPKDefinition:
    """A definition of seven substances with every kind of process of the figure.

    A drug with three metabolites (CYP3A4 into two, CYP1A2 into one, which
    the liver excretes into the bile; P-gp efflux into the lumen), an
    inhibitor of CYP3A4, an endogenous substance with a production in the
    muscle and a slow pool, given orally and converted in the stomach into a
    seventh substance; the zonated liver, the nephron kidney and a PD
    component.
    """
    substances = [
        Substance(
            "api",
            name="apixaban",
            mr=459.5,
            binding=Binding(0.13, protein="albumin", ckd=False),
            distribution=Kp(2.0, ftissue=1.0),
            excretion=Excretion(urine=True),
        ),
        Substance(
            "api_m1",
            name="O-desmethyl apixaban",
            mr=445.5,
            excretion=Excretion(urine=True),
        ),
        Substance(
            "api_m2",
            name="hydroxy apixaban",
            mr=475.5,
            excretion=Excretion(urine=True, fraction_reabsorbed=0.2),
        ),
        Substance("api_m7", name="O-desmethyl apixaban sulfate", mr=525.6),
        Substance(
            "keto",
            name="ketoconazole",
            mr=531.4,
            binding=Binding(0.01, protein="albumin"),
            distribution=Kp(1.0, mode=Mode.PERFUSION),
            inhibits=(Inhibition("CYP3A4", "competitive", ki=1e-5),),
        ),
        Substance(
            "cr",
            name="creatine",
            mr=131.1,
            distribution=Kp(1.0, ftissue=1.0, overrides={Organ.MUSCLE: 50.0}),
            baseline=0.03,
        ),
        Substance(
            "crtn",
            name="creatinine",
            mr=113.1,
            distribution=Kp(0.8, ftissue=1.0),
            excretion=Excretion(urine=True),
        ),
    ]
    chemistry = [
        Metabolism(
            "API3A4",
            Organ.LIVER,
            "api",
            {"api_m1": 0.6, "api_m2": 0.4},
            MM(vmax=1e-3, km=0.01),
            protein="CYP3A4",
        ),
        Metabolism(
            "API1A2",
            Organ.LIVER,
            "api",
            {"api_m7": 1.0},
            MM(vmax=1e-4, km=0.01),
            protein="CYP1A2",
        ),
        Transport(
            "APIM7BILE",
            Organ.LIVER,
            "api_m7",
            Direction.EFFLUX,
            Membrane.APICAL,
            MM(vmax=1e-3, km=0.1),
            protein="ABCC2",
        ),
        Transport(
            "APIPGP",
            Organ.SMALL_INTESTINE,
            "api",
            Direction.EFFLUX,
            Membrane.APICAL,
            MM(vmax=1e-4, km=0.05),
            protein="ABCB1",
        ),
        CustomReaction(
            "CR2CRTN",
            Organ.MUSCLE,
            Part.TISSUE,
            "Cti_cr -> Cti_crtn",
            "k_cr2crtn * Vtissue * Cti_cr",
        ),
    ]
    return PBPKDefinition(
        sid="seven",
        name="seven substances",
        substances=substances,
        chemistry=chemistry,
        variants=Variants(
            {
                Organ.LIVER: "zonated",
                Organ.KIDNEY: "nephron",
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    f_ka_colon={"api": 0.1},
                    conversions=[LumenConversion("cr", "crtn", 0.5, ["st"])],
                ),
            }
        ),
        routes=[
            Route.iv("api"),
            Route.oral("api", FirstOrderDissolution(k=2.0, fed=0.5)),
            Route.oral_solution("keto"),
            Route.oral_solution("cr"),
        ],
        pd=[cardiac_pd(reads="api")],
        parameters=[ModelParameter("k_cr2crtn", 1e-5, U.per_min, domain=NONNEGATIVE)],
        slow_pools=[SlowPool("cr", frozenset({Organ.MUSCLE}), k=0.001, kp=2.0)],
    )


def _reabsorbed() -> PBPKDefinition:
    """The drug given iv, its metabolite excreted into the bile and reabsorbed."""
    bile = Transport(
        "MBILE",
        Organ.LIVER,
        "drg_m",
        Direction.EFFLUX,
        Membrane.APICAL,
        MM(vmax=1e-3, km=0.1),
    )
    return definition(
        sid="reabsorbed",
        routes=[Route.iv("drg")],
        chemistry=[*definition().chemistry, bile],
        variants=Variants(
            {Organ.SMALL_INTESTINE: SegmentedIntestine(ka={"drg_m": 1.0})}
        ),
    )


def _definitions() -> dict[str, PBPKDefinition]:
    """The definitions of the figure tests by id.

    The simple definition (segmented intestine, iv and oral), the seven
    substances, the single lumen with an oral route only, and the standard
    intestine without a lumen (small and large intestine as organs), the
    reabsorption after the bile (bile and absorption arrows).
    """
    return {
        "reabsorbed": _reabsorbed(),
        "simple": definition(),
        "seven": seven_substances(),
        "single": definition(
            sid="single",
            variants=Variants({Organ.SMALL_INTESTINE: "single_lumen"}),
            routes=[Route.oral("drg")],
        ),
        "standard": definition(
            sid="standard",
            variants=Variants({Organ.SMALL_INTESTINE: "standard"}),
            routes=[Route.iv("drg")],
        ),
        # a name longer than a line of the legend wraps
        "long_name": definition(
            sid="long_name",
            name="a whole-body PBPK model of a drug with its metabolites and routes",
        ),
    }


@pytest.fixture(
    params=["simple", "seven", "single", "standard", "reabsorbed", "long_name"]
)
def figure(
    request: pytest.FixtureRequest, tmp_path: Path
) -> tuple[PBPKDefinition, Path]:
    """The figure of a definition of `_definitions`."""
    d = _definitions()[request.param]
    return d, model_figure(d, tmp_path / f"{d.sid}.svg")


def test_the_seven_substances_are_a_valid_definition() -> None:
    """The definition of the figure test validates, so it is a model the library builds."""
    seven_substances().validate()


def test_the_figure_is_valid_svg(
    figure: tuple[PBPKDefinition, Path], tmp_path: Path
) -> None:
    """An SVG of the size of its view box with a title, the same bytes for the same definition."""
    d, path = figure
    root, _ = parse_labels(path)
    assert root.tag == f"{SVG}svg"
    width, height = float(root.attrib["width"]), float(root.attrib["height"])
    assert (
        root.attrib["viewBox"] == f"0 0 {root.attrib['width']} {root.attrib['height']}"
    )
    assert width > 0 and height > 0
    assert root.find(f"{SVG}title") is not None
    again = model_figure(d, tmp_path / "again.svg")
    assert again.read_bytes() == path.read_bytes()


def test_every_organ_and_substance_is_labelled(
    figure: tuple[PBPKDefinition, Path],
) -> None:
    """Every organ has a row with its name, every substance a chip in every organ row."""
    d, path = figure
    _, labels = parse_labels(path)
    texts = [label.text for label in labels]
    for organ in ORGANS:
        assert any(t.startswith(f"{organ} ") for t in texts), organ
    if d.sid == "standard":
        intestine = ("small intestine si", "large intestine la")
    else:
        intestine = ("intestine si la",)
    for title in intestine:
        assert title in texts, title
    rows = 10 + 2 + len(intestine)  # lung, 8 systemic, liver, spleen, pancreas, ...
    for s in d.substances:
        # the chip of the legend and one chip per organ row
        assert texts.count(s.sid) >= 1 + rows, s.sid


def test_the_labels_are_inside_the_canvas_and_do_not_overlap(
    figure: tuple[PBPKDefinition, Path],
) -> None:
    """Every label box lies in the canvas and no two label boxes overlap."""
    _, path = figure
    root, labels = parse_labels(path)
    assert_inside_and_apart(root, labels)


def test_the_labels_of_a_box_are_inside_it(figure: tuple[PBPKDefinition, Path]) -> None:
    """The labels of an organ, a blood column or the lumen lie inside its rectangle."""
    _, path = figure
    root, _ = parse_labels(path)
    boxes = [g for g in root.iter(f"{SVG}g") if g.attrib.get("class") == "pkf-box"]
    assert len(boxes) > 15
    for g in boxes:
        assert_inside_box(g)


def test_the_figure_shows_the_processes_and_routes(tmp_path: Path) -> None:
    """The processes, the variants, the routes and the lumen of the seven substances."""
    path = model_figure(seven_substances(), tmp_path / "seven.svg")
    text = " ".join(label.text for label in parse_labels(path)[1])
    for expected in (
        "API3A4: api -> api_m1, api_m2 by CYP3A4",
        "APIM7BILE: api_m7 cell -> bile by ABCC2",
        "APIPGP: api cell -> lumen by ABCB1",
        "CR2CRTN: Cti_cr -> Cti_crtn",
        "slow pool of cr: tissue <-> pool",
        "api_m2 (reabsorbed)",
        "zonated, 10 zones",
        "nephron",
        "12 segments",
        "cr -> crtn in st",
        "into the intestinal wall: api (colon factor); keto; cr",
        "bile into du: api_m7",
        "iv: api",
        "inhibits CYP3A4 (competitive)",
        "PD cardio",
    ):
        assert expected in text, expected


def test_the_archive_carries_the_figure(tmp_path: Path) -> None:
    """`create_archive` writes the figure next to the models and adds it; `figure=False` leaves it out."""
    readme = tmp_path / "README.md"
    readme.write_text("# simple\n", encoding="utf-8")
    results = create_archive(
        definition(),
        tmp_path / "models",
        model="simple",
        copyright="2024-2026 Matthias König",
        readme=readme,
    )
    entry = results["simple_svg"]["entry"]
    assert entry.location == "./models/simple.svg"
    assert entry.format == EntryFormat.SVG
    assert results["simple_svg"]["path"] == tmp_path / "models" / "simple.svg"
    body = results["simple_body_svg"]["entry"]
    assert body.location == "./models/simple_body.svg"
    assert body.format == EntryFormat.SVG
    plain = tmp_path / "plain"
    results = create_archive(
        definition(),
        plain / "models",
        model="simple",
        copyright="2024-2026 Matthias König",
        figure=False,
    )
    assert "simple_svg" not in results
    assert "simple_body_svg" not in results
    assert not (plain / "models" / "simple.svg").exists()
    assert not (plain / "models" / "simple_body.svg").exists()


def test_without_an_oral_route_the_lumen_absorbs_nothing(tmp_path: Path) -> None:
    """The lumen of a model without an oral route and `ka` has no absorption.

    A substance without an oral route has `ka_<s> = 0`; the lumen only
    carries the bile to the feces.
    """
    bile = Transport(
        "MBILE",
        Organ.LIVER,
        "drg_m",
        Direction.EFFLUX,
        Membrane.APICAL,
        MM(vmax=1e-3, km=0.1),
    )
    d = definition(routes=[Route.iv("drg")], chemistry=[*definition().chemistry, bile])
    texts = _texts(model_figure(d, tmp_path / "iv.svg"))
    assert {"lumen", "bile", "BIL"} <= set(texts)
    assert not {"absorption", "oral", "ABS"} & set(texts)
    texts = _texts(model_figure(definition(), tmp_path / "oral.svg"))
    assert {"absorption", "oral", "ABS"} <= set(texts)
    assert "bile" not in texts


def _texts(path: Path) -> list[str]:
    """The texts of the labels of a figure."""
    return [label.text for label in parse_labels(path)[1]]


def test_the_reabsorption_after_the_bile_is_drawn(tmp_path: Path) -> None:
    """A substance which a model reabsorbs after its biliary excretion is absorbed.

    Given iv only, the metabolite goes into the bile (an apical efflux of the
    liver) and `SegmentedIntestine(ka={...})` reabsorbs it (enterohepatic
    circulation): the absorption, the bile and their arrows are drawn, as the
    build has `ka_drg_m` (the rules of `luminal_substances`,
    `bile_substances` and `absorbed_substances`).
    """
    d = _reabsorbed()
    d.validate()
    path = model_figure(d, tmp_path / "ehc.svg")
    texts = _texts(path)
    assert "into the intestinal wall: drg_m" in texts
    assert {"ABS", "BIL", "absorption", "bile"} <= set(texts)
    assert "oral" not in texts
    root, _ = parse_labels(path)
    assert len(list(root.iter(f"{SVG}polyline"))) == 1


def test_a_custom_bile_reaction_and_an_intestinal_influx_are_drawn(
    tmp_path: Path,
) -> None:
    """A custom reaction into the bile and an influx of the intestine reach the lumen."""
    custom = CustomReaction(
        "DRGBILE",
        Organ.LIVER,
        Part.TISSUE,
        "Cti_drg -> Cbile_drg",
        "k_bile * Cti_drg",
    )
    influx = Transport(
        "MABS",
        Organ.SMALL_INTESTINE,
        "drg_m",
        Direction.INFLUX,
        Membrane.APICAL,
        MM(vmax=1e-3, km=0.1),
        protein="SLC6A8",
    )
    d = definition(
        routes=[Route.iv("drg")],
        chemistry=[*definition().chemistry, custom, influx],
        parameters=[ModelParameter("k_bile", 1e-3, U.l_per_min, domain=NONNEGATIVE)],
    )
    texts = _texts(model_figure(d, tmp_path / "custom.svg"))
    # a process line wraps at the measure of the figure (`MAX_TEXT`)
    text = " ".join(texts)
    assert "DRGBILE: Cti_drg -> Cbile_drg" in text
    assert "MABS: drg_m lumen -> cell by SLC6A8 (Michaelis-Menten)" in text
    assert "bile into du: drg" in text
    assert "from the last segment: drg, drg_m" in text
    assert "ABS" not in texts


def test_the_options_of_the_absorption_are_per_substance(tmp_path: Path) -> None:
    """`fabs` of one substance is named for that substance only (creatinine)."""
    d = definition(
        routes=[Route.oral_solution("drg"), Route.oral_solution("drg_m")],
        variants=Variants(
            {
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    fabs={"drg_m": 0.5}, f_ka_colon={"drg": 0.2}
                )
            }
        ),
    )
    text = " ".join(_texts(model_figure(d, tmp_path / "options.svg")))
    assert (
        "into the intestinal wall: drg (colon factor); drg_m (fraction absorbed)"
        in text
    )


def test_a_lumen_which_nothing_reaches_is_not_drawn(tmp_path: Path) -> None:
    """Without an oral route, bile or transport of the intestine there is no lumen."""
    texts = _texts(
        model_figure(definition(routes=[Route.iv("drg")]), tmp_path / "a.svg")
    )
    assert "lumen" not in texts
    assert "intestine si la" in texts


def test_the_text_of_the_legend_and_the_processes(tmp_path: Path) -> None:
    """Legend dots (not the chips of the key), the distribution and a custom equation."""
    drug = dataclasses.replace(
        definition().substances[0],
        distribution=Kp(
            2.0,
            ftissue=1.0,
            organs=frozenset({Organ.LIVER, Organ.MUSCLE}),
            overrides={Organ.MUSCLE: 3.0},
            ps={Organ.LIVER: 40.0},
        ),
    )
    source = CustomReaction("SRC", Organ.LIVER, Part.TISSUE, " -> Cti_drg", "k_src")
    d = definition(
        substances=[drug, definition().substances[1]],
        chemistry=[*definition().chemistry, source],
        parameters=[ModelParameter("k_src", 1e-6, U.mmole_per_min, domain=NONNEGATIVE)],
    )
    path = model_figure(d, tmp_path / "legend.svg")
    text = " ".join(_texts(path))
    assert (
        "Kp, tissue exchange, in li, mu only, own Kp in mu, own exchange in li" in text
    )
    assert "SRC: -> Cti_drg" in text
    root, _ = parse_labels(path)
    # the dots of the legend (the circles of the icons have no style)
    dots = [c for c in root.iter(f"{SVG}circle") if "style" in c.attrib]
    assert len(dots) == len(d.substances)


def test_an_absorption_fixed_at_zero_is_not_drawn(tmp_path: Path) -> None:
    """A substance with `ka` fixed at 0 is not absorbed (creatinine's creatine).

    Creatine enters only by a transport of the intestine, its `ka_cr` is 0:
    the absorption names the other substance with its own options.
    """
    d = definition(
        routes=[Route.oral_solution("drg"), Route.oral_solution("drg_m")],
        variants=Variants(
            {
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    ka={"drg": 0.0}, fabs={"drg_m": 0.5}
                )
            }
        ),
    )
    texts = _texts(model_figure(d, tmp_path / "zero.svg"))
    assert "into the intestinal wall: drg_m (fraction absorbed)" in texts
    d = dataclasses.replace(
        d,
        variants=Variants({Organ.SMALL_INTESTINE: SegmentedIntestine(ka=0.0)}),
    )
    texts = _texts(model_figure(d, tmp_path / "none.svg"))
    assert "ABS" not in texts
    assert "absorption" not in texts


def test_the_figure_shows_the_source_of_a_slow_pool(tmp_path: Path) -> None:
    """A pool fed from the plasma has its exchange with the plasma."""
    pool = SlowPool("cr", frozenset({Organ.MUSCLE}), k=0.001, kp=2.0, source="plasma")
    d = dataclasses.replace(seven_substances(), slow_pools=[pool])
    text = " ".join(
        label.text for label in parse_labels(model_figure(d, tmp_path / "p.svg"))[1]
    )
    assert "slow pool of cr: plasma <-> pool" in text
    assert "tissue <-> pool" not in text


@pytest.mark.parametrize(
    ("factors", "text"),
    [
        ({"ile2": 0.5}, "drg (factor of ile2)"),
        ({"ile2": 0.5, "asc": 0.2}, "drg (factors of ile2, asc)"),
        ({"ile2": 0.5, "colon": 0.2}, "drg (colon factor, factor of ile2)"),
    ],
)
def test_one_factor_of_a_segment_is_singular(
    tmp_path: Path, factors: dict[str, float], text: str
) -> None:
    """ "factor of" for the factor of one segment, "factors of" for several."""
    d = definition(
        routes=[Route.oral_solution("drg")],
        variants=Variants(
            {
                Organ.SMALL_INTESTINE: SegmentedIntestine(
                    regional=RegionalAbsorption(factors)
                )
            }
        ),
    )
    texts = " ".join(_texts(model_figure(d, tmp_path / "regional.svg")))
    assert f"into the intestinal wall: {text}" in texts


def _title(path: Path) -> str:
    """The text of the figure up to the substances, its title and the builds."""
    texts = _texts(path)
    return " ".join(texts[: texts.index("substances")])


def test_the_title_names_the_builds_of_the_archive(tmp_path: Path) -> None:
    """One build is "male build"; an archive of both sexes names both."""
    d = definition()
    one = create_archive(
        d, tmp_path / "one" / "models", model="simple", copyright="2026 M"
    )
    assert "simple: male build," in _title(one["simple_svg"]["path"])
    both = create_archive(
        d,
        tmp_path / "both" / "models",
        model="simple",
        copyright="2026 M",
        sexes=(Sex.MALE, Sex.FEMALE),
    )
    title = _title(both["simple_svg"]["path"])
    assert "simple: male and female builds," in title
    assert "male build," not in title
    female = dataclasses.replace(d, sex=Sex.FEMALE)
    path = model_figure(female, tmp_path / "female.svg")
    assert "simple: female build," in _title(path)


def _subtitle(path: Path) -> str:
    """The subtitle of an anatomical figure, the line under its title."""
    root = ElementTree.parse(path).getroot()
    texts = [e.text or "" for e in root.iter("{http://www.w3.org/2000/svg}text")]
    return next(s for s in texts if "reference individuals" in s)


def _captions(path: Path) -> list[str]:
    """The captions of the bodies of an anatomical figure."""
    root = ElementTree.parse(path).getroot()
    texts = root.iter("{http://www.w3.org/2000/svg}text")
    return [e.text or "" for e in texts if e.attrib.get("class") == "bc"]


def test_the_anatomical_figure_names_the_builds_of_the_archive(tmp_path: Path) -> None:
    """The subtitle and the bodies are the builds, not both sexes for a model built once.

    The bodies of the figure are the reference individuals of the builds, the
    man alone for a model of the male build (both bodies were drawn for every
    model until pkpdsim 0.58.0); the subtitle says which builds exist (it
    named both sexes for every model until 2026-11-10), and without the sexes
    the figure names no build and draws both reference individuals.
    """
    d = definition()
    one = create_archive(
        d, tmp_path / "one" / "models", model="simple", copyright="2026 M"
    )
    assert _subtitle(one["simple_body_svg"]["path"]) == (
        "simple · male build · reference individuals"
    )
    assert _captions(one["simple_body_svg"]["path"]) == ["male build"]
    both = create_archive(
        d,
        tmp_path / "both" / "models",
        model="simple",
        copyright="2026 M",
        sexes=(Sex.MALE, Sex.FEMALE),
    )
    assert _subtitle(both["simple_body_svg"]["path"]) == (
        "simple · male and female builds · reference individuals"
    )
    assert _captions(both["simple_body_svg"]["path"]) == ["male build", "female build"]
    plain = anatomy_figure(d, tmp_path / "plain.svg")
    assert _subtitle(plain) == "simple · reference individuals"
    assert _captions(plain) == ["male build", "female build"]


def test_the_figure_refuses_builds_without_the_sex_of_the_definition(
    tmp_path: Path,
) -> None:
    """The builds of the figure contain the sex of the definition, each once."""
    with pytest.raises(ValueError, match="each sex once, the sex of the definition"):
        model_figure(definition(), tmp_path / "f.svg", sexes=(Sex.FEMALE,))
    with pytest.raises(ValueError, match="each sex once"):
        model_figure(definition(), tmp_path / "f.svg", sexes=(Sex.MALE, Sex.MALE))


def test_a_produced_substance_with_a_solved_baseline_is_endogenous(
    tmp_path: Path,
) -> None:
    """A substance which a declared rate produces, baseline solved, is marked endogenous.

    Creatinine: produced in the muscle, without a baseline of its own; the
    library solves the baseline. A drug of the same definition is not marked.
    """
    end = Substance(
        "end",
        name="endogenous substance",
        mr=113.1,
        distribution=Kp(0.6, ftissue=6.0),
        excretion=Excretion(urine=True),
    )
    production = CustomReaction(
        "PROD",
        Organ.MUSCLE,
        Part.TISSUE,
        "-> Cti_end",
        "k_prod",
        stationary=Formula("k_prod", U.mmole_per_min),
    )
    d = definition(
        substances=[*definition().substances, end],
        chemistry=[*definition().chemistry, production],
        parameters=[
            ModelParameter("k_prod", 0.0074, U.mmole_per_min, domain=NONNEGATIVE)
        ],
    )
    text = " ".join(_texts(model_figure(d, tmp_path / "produced.svg")))
    assert "endogenous (production, baseline solved)" in text
    assert text.count("endogenous (") == 1


def _box_texts(root: ElementTree.Element, cls: str) -> list[str]:
    """The texts of the boxes whose rectangle has a class."""
    out = []
    for g in root.iter(f"{SVG}g"):
        rect = g.find(f"{SVG}rect")
        if (
            g.attrib.get("class") == "pkf-box"
            and rect is not None
            and rect.attrib.get("class") == cls
        ):
            out += [t.text or "" for t in g.iter(f"{SVG}text")]
    return out


def test_the_blood_columns_list_the_circulating_substances(tmp_path: Path) -> None:
    """Venous and arterial blood and the portal vein carry a chip of every substance."""
    d = seven_substances()
    root, _ = parse_labels(model_figure(d, tmp_path / "seven.svg"))
    for cls in ("pkf-ven", "pkf-art", "pkf-por"):
        texts = _box_texts(root, cls)
        for s in d.substances:
            assert s.sid in texts, (cls, s.sid)


def test_urine_and_feces_are_compartments(tmp_path: Path) -> None:
    """The urine at the kidney and the feces at the end of the lumen hold their substances."""
    d = seven_substances()
    root, _ = parse_labels(model_figure(d, tmp_path / "seven.svg"))
    sinks = {
        g.attrib["data-k"]: [t.text for t in g.iter(f"{SVG}text")]
        for g in root.iter(f"{SVG}g")
        if g.attrib.get("class") == "pkf-sink"
    }
    urine = [s.sid for s in d.substances if s.excretion.urine]
    assert sinks["urine"] == ["urine", *urine]
    assert sinks["feces"][0] == "feces"
    assert set(sinks["feces"][1:]) <= {s.sid for s in d.substances}


def test_every_organ_row_has_its_icon(tmp_path: Path) -> None:
    """A row of an organ carries the icon of the organ, a nested drawing on a circle."""
    root, _ = parse_labels(model_figure(definition(), tmp_path / "simple.svg"))
    keyed = [
        g
        for g in root.iter(f"{SVG}g")
        if g.attrib.get("class") == "pkf-box" and g.attrib.get("data-k")
    ]
    assert len(keyed) >= 15
    for g in keyed:
        assert g.find(f"{SVG}svg") is not None, g.attrib["data-k"]


def test_the_legend_is_a_column_and_the_compact_figure_has_none(tmp_path: Path) -> None:
    """The legend sits right of the diagram; the compact figure carries the key in its band."""
    full, _ = parse_labels(model_figure(seven_substances(), tmp_path / "full.svg"))
    compact, labels = parse_labels(
        model_figure(seven_substances(), tmp_path / "c.svg", compact=True)
    )
    full_texts = [t.text for t in full.iter(f"{SVG}text")]
    texts = [label.text for label in labels]
    assert "substances" in full_texts and "substances" not in texts
    assert "enters the tissue" in texts and "metabolism" in texts
    assert float(compact.attrib["width"]) < float(full.attrib["width"])


def test_the_figure_names_the_options_of_a_tablet(tmp_path: Path) -> None:
    """The route of a tablet names its dissolution, the fed factor and the enteric coat."""
    d = definition(
        routes=[
            Route.oral(
                "drg",
                DoseDependentDissolution(k=2.0, dose50=50.0, fed=0.5, enteric=True),
            ),
            Route.oral("drg_m", FirstOrderDissolution(k=2.0, release=1.0)),
        ]
    )
    _, labels = parse_labels(model_figure(d, tmp_path / "tablets.svg"))
    text = " ".join(label.text for label in labels)
    for expected in (
        "tablet drg (dose-dependent dissolution, fed factor, enteric-coated)",
        "tablet drg_m (first order dissolution, release factor)",
    ):
        assert expected in text, expected
