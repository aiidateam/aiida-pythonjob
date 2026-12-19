import pytest
from node_graph.socket_spec import infer_specs_from_callable
from node_graph.utils.struct_utils import coerce_inputs_from_spec

from aiida_pythonjob import utils as pj_utils
from aiida_pythonjob.utils import build_function_data

try:
    from pydantic import BaseModel as _BaseModel
except ImportError:  # pragma: no cover - optional dependency
    _BaseModel = None

if _BaseModel is not None:

    class _InnerModel(_BaseModel):
        x: int

    class _OuterModel(_BaseModel):
        inner: _InnerModel | None = None

    class _OuterRequiredNullableModel(_BaseModel):
        inner: _InnerModel | None


def test_build_function_data(aiida_profile):
    """Test the build_function_data function behavior."""

    with pytest.raises(TypeError, match="Provided object is not a callable function or class."):
        build_function_data(1)

    function_data = build_function_data(build_function_data)
    assert function_data["name"] == "build_function_data"
    assert "source_code" in function_data
    assert "pickled_function" in function_data
    assert b"cloudpickle" not in function_data["pickled_function"]
    function_data = build_function_data(build_function_data, register_pickle_by_value=True)
    assert function_data["name"] == "build_function_data"
    assert "source_code" in function_data
    assert "pickled_function" in function_data
    assert b"cloudpickle" in function_data["pickled_function"]

    def local_function(x, y):
        return x + y

    function_data = build_function_data(local_function)
    assert function_data["name"] == "local_function"
    assert "source_code" in function_data
    assert function_data["mode"] == "use_pickled_function"

    def outer_function():
        def nested_function(x, y):
            return x + y

        return nested_function

    nested_func = outer_function()
    function_data = build_function_data(nested_func)
    assert function_data["name"] == "nested_function"
    assert function_data["mode"] == "use_pickled_function"


def test_serialize_ports_nullable_nested_pydantic(monkeypatch):
    """Test serialize_ports handles None for nullable nested and top-level Pydantic namespaces."""
    pytest.importorskip("pydantic")

    def consume(a: _OuterModel, b: _OuterRequiredNullableModel, c: _OuterModel | None = None):
        return a, b, c

    class DummyNoneNode:
        value = None

    class DummyIntNode:
        def __init__(self, value: int):
            self.value = value

    def fake_general_serializer(data, serializers=None, store=True, user=None):
        if data is None:
            return DummyNoneNode()
        if isinstance(data, int):
            return DummyIntNode(data)
        return data

    monkeypatch.setattr(pj_utils, "general_serializer", fake_general_serializer)

    in_spec, _ = infer_specs_from_callable(consume, inputs=None, outputs=None)
    serialized = pj_utils.serialize_ports(
        {"a": _OuterModel(), "b": _OuterRequiredNullableModel(inner=None), "c": None},
        in_spec,
    )

    assert isinstance(serialized["a"]["inner"], DummyNoneNode)
    assert isinstance(serialized["b"]["inner"], DummyNoneNode)
    assert isinstance(serialized["c"], DummyNoneNode)

    def unwrap(obj):
        if hasattr(obj, "value"):
            return obj.value
        if isinstance(obj, dict):
            return {k: unwrap(v) for k, v in obj.items()}
        return obj

    coerced = coerce_inputs_from_spec(unwrap(serialized), in_spec)
    assert coerced["a"] == _OuterModel(inner=None)
    assert coerced["b"] == _OuterRequiredNullableModel(inner=None)
    assert coerced["c"] is None

    serialized_set = pj_utils.serialize_ports(
        {
            "a": _OuterModel(inner=_InnerModel(x=7)),
            "b": _OuterRequiredNullableModel(inner=_InnerModel(x=3)),
            "c": _OuterModel(),
        },
        in_spec,
    )
    coerced_set = coerce_inputs_from_spec(unwrap(serialized_set), in_spec)
    assert coerced_set["a"] == _OuterModel(inner=_InnerModel(x=7))
    assert coerced_set["b"] == _OuterRequiredNullableModel(inner=_InnerModel(x=3))
    assert coerced_set["c"] == _OuterModel(inner=None)
