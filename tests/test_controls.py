"""Local parser and control invariants. No installed tools are required."""

import pytest
from scxrd_flow.records import Stop
from scxrd_flow.robustness import native, scaling


def axis():
    return {"card": "Q7", "column": 2, "starts": [.1, .6], "endpoints": [0, 1],
            "grid": [0, .2, .5, 1]}


def test_avoid_control_as_parameter():
    native.validate_axis(axis())
    for setting in (dict(card="LIST", column=1), dict(starts=[.1, .1000001]),
                    dict(endpoints=[.25, .8]), dict(card="bad\nkeyword")):
        with pytest.raises(Stop):
            native.validate_axis(dict(axis(), **setting))


def test_response_rounding_and_single_control():
    for values in ([[1, 2, 3], [1.000000001, 2, 3]], [[1, 2, 3], [2, 3, 3]],
                   [[1, 2], [1, 3]]):
        with pytest.raises(Stop):
            native.validate_axis(dict(axis(), response={"label": "X", "values": values}))


def test_fixed_field_and_card_boundaries(tmp_path):
    text = "UNIT 1\nQ7 1 .2 .1 .1 11 .04\nHKLF 4\nEND\nQ7 1 .1 .1 .1 11 .04\n"
    fixed = native.prepare(text, axis(), "grid", .6)
    assert native.select(fixed, axis())[2] == pytest.approx(10.6)
    assert native.select(native.prepare(text, axis(), "starts", .6), axis())[2] == .6
    (tmp_path/"model.res").write_text(fixed, encoding="ascii")
    assert native.check_axis(tmp_path, axis(), "grid", .6, 1) == pytest.approx(.6)
    with pytest.raises(Stop):
        native.check_axis(tmp_path, axis(), "grid", .6, 0)
    with pytest.raises(Stop):
        native.check_axis(tmp_path, axis(), "grid", .9, 1)


def test_displacement_tensor_and_exclusions():
    text = ("WGHT 1 2 3 4 5 0.5\nQ1 1 .2 .3 .4 11 .03 .03 .03 0 0 0\n"
            "Q2 1 .2 .3 .4 11 .01 .02 .01 =\n  .03 0 0\nQ3 1 0 0 0 11 .04\n"
            "HKLF 4\nEND\nQ4 1 0 0 0 11 .15\n")
    a = native.displacement(text)
    assert a["scalar_count"] == 1 and a["tensor_count"] == 2
    assert a["nonpositive"] == 1 and a["scalar_range"] == [.04, .04]


def test_correlation_and_final_uncertainty(tmp_path):
    assert not native.correlations(" 0.721 input\n\n")
    assert native.correlations("Largest correlation matrix elements\n\n -0.812 x Q1 / z Q2\n") == [.812]
    (tmp_path/"model.lst").write_text(" ATOM x y z sof U\nQ7 .6 .2 .3 1 .04\n.002 .001 .004 .003 0 .01\n",
                                      encoding="ascii")
    assert native.axis_error(tmp_path, axis()) == .001


def test_one_control_requires_unambiguous_listing():
    assert scaling.group_readback(" Point group = 1\n") == "1"
    assert scaling.group_readback("Point group = 1\nPoint group = 2\n") is None
    assert scaling.group_readback("Suggested point group = 1\n") is None
    sample = {"solve": False, "integration": {"sigma": 2, "resolution": 1, "seconds": 1,
                                              "hardware": False}, "trials": [{"cycles": 4}],
              "scaling": {"lattice": "X", "point_group": "1"}}
    changed = scaling.validate_request(sample, "2")
    assert sample["scaling"]["point_group"] == "1" and changed["scaling"]["point_group"] == "2"
    with pytest.raises(Stop):
        scaling.validate_request(sample, "1")
    with pytest.raises(Stop):
        scaling.validate_request(dict(sample, solve=True), "2")


@pytest.mark.parametrize("printed,valid", [("10.723001", True), ("10.723002", False)])
def test_fixed_readback_decimal_boundary(tmp_path, printed, valid):
    (tmp_path/"model.res").write_text(f"Q7 1 {printed} 0 0 11 .04\nHKLF 4\n", encoding="ascii")
    if valid:
        assert native.check_axis(tmp_path, axis(), "grid", .723, 1) == .723001
    else:
        with pytest.raises(Stop):
            native.check_axis(tmp_path, axis(), "grid", .723, 1)


def test_next_coordinate_is_not_an_uncertainty(tmp_path):
    (tmp_path/"model.lst").write_text("ATOM x y z sof U\nQ7 .6 .2 .3 1 .04\nQ8 .5 .3 .4 1 .06\n"
                                      "1 0.2 0.9 0.1 Q7\n", encoding="ascii")
    assert native.axis_error(tmp_path, axis()) is None
    assert native.axis_error(tmp_path, dict(axis(), column=1)) is None
