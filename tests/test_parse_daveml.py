import importlib.util

import numpy as np
import pytest
import sympy as sp
from lxml import etree

from simupy_flight.parse_daveml import ProcessDaveML


def _build_daveml(calculation_xml):
    return (
        '<?xml version="1.0"?>\n'
        '<DAVEfunc xmlns="http://daveml.org/2010/DAVEML">\n'
        '  <variableDef name="x" varID="x" units="nd"><isInput/></variableDef>\n'
        '  <variableDef name="y" varID="y" units="nd"><isInput/></variableDef>\n'
        '  <variableDef name="res" varID="res" units="nd">\n'
        "    <calculation>\n"
        '      <math xmlns="http://www.w3.org/1998/Math/MathML">\n'
        f"        {calculation_xml}\n"
        "      </math>\n"
        "    </calculation>\n"
        "    <isOutput/>\n"
        "  </variableDef>\n"
        "</DAVEfunc>\n"
    )


def _compile_daveml(tmp_path, name, calculation_xml):
    dml_path = tmp_path / f"{name}.dml"
    dml_path.write_text(_build_daveml(calculation_xml), encoding="utf-8")
    ProcessDaveML(str(dml_path), outdir=str(tmp_path))

    py_path = tmp_path / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, py_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, name)


@pytest.mark.parametrize(
    "x_val,y_val,expected",
    [
        (1.0, 2.0, True),
        (-2.0, -1.0, True),
        (1.0, 1.0, False),
        (0.0, 0.0, False),
        (-1.5, -1.5, False),
        (2.0, 1.0, False),
    ],
)
def test_lt_scalar_comparison(tmp_path, x_val, y_val, expected):
    fn = _compile_daveml(
        tmp_path,
        "lt_scalar",
        "<apply><lt/><ci>x</ci><ci>y</ci></apply>",
    )
    result = fn(x_val, y_val)
    assert bool(result[0]) is expected


def test_lt_array_comparison(tmp_path):
    fn = _compile_daveml(
        tmp_path,
        "lt_array",
        "<apply><lt/><ci>x</ci><ci>y</ci></apply>",
    )
    x_arr = np.array([0.0, 1.0, 2.0])
    y_arr = np.array([1.0, 1.0, 1.0])
    result = fn(x_arr, y_arr)
    np.testing.assert_array_equal(result[0], np.array([True, False, False]))


@pytest.mark.parametrize(
    "x_val,expected",
    [
        (-0.5, 10.0),
        (0.0, 20.0),
        (0.5, 20.0),
    ],
)
def test_lt_piecewise_boundary(tmp_path, x_val, expected):
    fn = _compile_daveml(
        tmp_path,
        "lt_piecewise",
        (
            "<apply><piecewise>"
            "<piece><cn>10.0</cn>"
            "<apply><lt/><ci>x</ci><cn>0.0</cn></apply>"
            "</piece>"
            "<otherwise><cn>20.0</cn></otherwise>"
            "</piecewise></apply>"
        ),
    )
    result = fn(x_val, 0.0)
    assert result[0] == pytest.approx(expected)


def test_lt_with_arithmetic_operands(tmp_path):
    fn = _compile_daveml(
        tmp_path,
        "lt_arith",
        (
            "<apply><lt/>"
            "<apply><plus/><ci>x</ci><cn>1.0</cn></apply>"
            "<apply><times/><cn>2.0</cn><ci>y</ci></apply>"
            "</apply>"
        ),
    )
    assert bool(fn(0.5, 1.0)[0]) is True
    assert bool(fn(1.0, 1.0)[0]) is False
    assert bool(fn(1.5, 1.0)[0]) is False


@pytest.mark.parametrize(
    "tag,expected_at_lt,expected_at_eq,expected_at_gt",
    [
        ("lt", True, False, False),
        ("leq", True, True, False),
        ("gt", False, False, True),
        ("geq", False, True, True),
    ],
)
def test_comparison_operators_truth_table(
    tmp_path, tag, expected_at_lt, expected_at_eq, expected_at_gt
):
    fn = _compile_daveml(
        tmp_path,
        f"cmp_{tag}",
        f"<apply><{tag}/><ci>x</ci><ci>y</ci></apply>",
    )
    assert bool(fn(1.0, 2.0)[0]) is expected_at_lt
    assert bool(fn(1.0, 1.0)[0]) is expected_at_eq
    assert bool(fn(2.0, 1.0)[0]) is expected_at_gt


def test_lt_symbolic_expression(tmp_path):
    dml_path = tmp_path / "lt_sym.dml"
    dml_path.write_text(
        _build_daveml("<apply><lt/><ci>x</ci><ci>y</ci></apply>"),
        encoding="utf-8",
    )
    parsed = ProcessDaveML(str(dml_path), outdir=str(tmp_path))
    res_sym = parsed.symbol_table["res"]
    x_sym = parsed.symbol_table["x"]
    y_sym = parsed.symbol_table["y"]
    assert parsed.extra_assignments[res_sym] == sp.Lt(x_sym, y_sym)


@pytest.mark.parametrize(
    "math_xml",
    [
        '<apply xmlns="http://www.w3.org/1998/Math/MathML"><lt/><ci>x</ci></apply>',
        (
            '<apply xmlns="http://www.w3.org/1998/Math/MathML">'
            "<lt/><ci>x</ci><ci>y</ci><ci>z</ci></apply>"
        ),
    ],
)
def test_lt_requires_binary_arity(tmp_path, math_xml):
    dml_path = tmp_path / "valid.dml"
    dml_path.write_text(
        _build_daveml("<apply><lt/><ci>x</ci><ci>y</ci></apply>"),
        encoding="utf-8",
    )
    parsed = ProcessDaveML(str(dml_path), outdir=str(tmp_path))
    node = etree.XML(math_xml)
    with pytest.raises(ValueError, match="binary operation"):
        parsed.xml_to_sympy_expr(node)
